"""Scientifically explicit annotation addition and intersection workflows."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Iterable, Mapping

from .matching import MatchPolicy, candidate_matches, match_features
from .model import Feature, make_self_contained, stable_feature_ids


@dataclass(slots=True)
class CompositionReport:
    reference_count: int
    additional_count: int
    output_count: int
    matched_reference_count: int = 0
    added_count: int = 0
    suppressed_overlap_count: int = 0
    collapsed_duplicate_count: int = 0
    alternative_frame_added_count: int = 0
    per_tool_input: dict[str, int] = field(default_factory=dict)
    per_tool_support: dict[str, int] = field(default_factory=dict)
    conflicts: list[dict[str, object]] = field(default_factory=list)


def _support_attributes(feature: Feature, tools: Iterable[str], prefix: str = "ORForise") -> Feature:
    attrs = {key: list(value) for key, value in feature.attributes.items()}
    support = sorted(set(tools))
    attrs[f"{prefix}_support"] = support
    attrs[f"{prefix}_support_count"] = [str(len(support))]
    return feature.copy(attributes=attrs)


def add_annotations(
    references: Iterable[Feature],
    additions: Mapping[str, Iterable[Feature]],
    *,
    support_policy: MatchPolicy = MatchPolicy(mode="reference", threshold=0.75),
    maximum_allowed_overlap: int = 50,
    overlap_strand_policy: str = "same",
    mark_support: bool = True,
    allow_shorter_alternative_frames: bool = False,
) -> tuple[list[Feature], CompositionReport]:
    """Add non-redundant predictions and annotate supported references.

    The paper-compatible default admits an additional feature only when its
    maximum overlap with a reference feature is at most ``maximum_allowed_overlap``.
    A separately documented 75% same-strand/same-frame policy identifies
    reference support. When explicitly enabled, a shorter supplementary ORF
    can also be retained if it substantially overlaps only longer reference
    features and has a known, different strand/frame relationship. The
    reference features are never displaced by this alternative-frame option.
    """
    refs = list(references)
    if maximum_allowed_overlap < 0:
        raise ValueError("maximum_allowed_overlap cannot be negative")
    if overlap_strand_policy not in {"same", "any"}:
        raise ValueError("overlap_strand_policy must be 'same' or 'any'")
    rows: list[tuple[str, Feature]] = [
        (tool, feature.copy(tool=tool)) for tool, features in additions.items() for feature in features
    ]
    per_tool_input = Counter(tool for tool, _feature in rows)
    flat = [feature for _tool, feature in rows]
    candidates = candidate_matches(refs, flat, support_policy)
    support: dict[int, set[str]] = defaultdict(set)
    matched_additions: set[int] = set()
    for ref_index, matches in candidates.items():
        for match in matches:
            tool = rows[match.prediction_index][0]
            support[ref_index].add(tool)
            matched_additions.add(match.prediction_index)

    output_refs = [
        _support_attributes(feature, support.get(index, ())) if mark_support and support.get(index) else feature.copy()
        for index, feature in enumerate(refs)
    ]
    accepted: list[tuple[str, Feature, str]] = []
    conflicts: list[dict[str, object]] = []
    suppressed = 0
    for add_index, (tool, feature) in enumerate(rows):
        if add_index in matched_additions:
            continue
        overlaps = [
            (index, reference.overlap_length(feature))
            for index, reference in enumerate(refs)
            if overlap_strand_policy == "any" or reference.strand == feature.strand
        ]
        overlaps = [(index, length) for index, length in overlaps if length]
        max_overlap = max((length for _index, length in overlaps), default=0)
        status = "additional_only"
        if max_overlap > maximum_allowed_overlap:
            # A supplementary ORF may be retained despite substantial overlap
            # only when it is shorter than every materially overlapping base
            # feature and has a known, different strand/frame relationship.
            conflicting_refs = [
                refs[index] for index, length in overlaps
                if length > maximum_allowed_overlap
            ]
            is_shorter_alternative = (
                allow_shorter_alternative_frames
                and bool(conflicting_refs)
                and all(
                    feature.length < reference.length
                    and feature.frame() is not None
                    and reference.frame() is not None
                    and (feature.strand, feature.frame()) != (reference.strand, reference.frame())
                    for reference in conflicting_refs
                )
            )
            if not is_shorter_alternative:
                suppressed += 1
                conflicts.append(
                    {
                        "status": "suppressed_overlap",
                        "tool": tool,
                        "feature": feature.to_gff3(),
                        "maximum_overlap_nt": max_overlap,
                        "reference_indices": [index for index, length in overlaps if length == max_overlap],
                    }
                )
                continue
            status = "alternative_frame_added"
        accepted.append((tool, feature, status))

    clusters: dict[tuple[str, int, int, str, str, tuple[tuple[int, int, str], ...]], list[tuple[str, Feature, str]]] = defaultdict(list)
    for tool, feature, status in accepted:
        clusters[(feature.seqid, feature.start, feature.end, feature.strand, feature.type, feature.segments)].append((tool, feature, status))
    additions_out: list[Feature] = []
    collapsed = 0
    alternative_frame_added_count = 0
    for cluster in clusters.values():
        cluster.sort(key=lambda row: (row[0], row[1].source, row[1].id or ""))
        representative = cluster[0][1].copy()
        tools = [tool for tool, _feature, _status in cluster]
        if mark_support:
            representative = _support_attributes(representative, tools)
        attrs = {key: list(value) for key, value in representative.attributes.items()}
        is_alternative_frame = any(status == "alternative_frame_added" for _tool, _feature, status in cluster)
        attrs["ORForise_status"] = ["alternative_frame_added" if is_alternative_frame else "additional_only"]
        representative = representative.copy(attributes=attrs)
        additions_out.append(representative)
        collapsed += len(cluster) - 1
        alternative_frame_added_count += int(is_alternative_frame)

    output = make_self_contained(stable_feature_ids([*output_refs, *additions_out], prefix="orforise"))
    report = CompositionReport(
        reference_count=len(refs),
        additional_count=len(rows),
        output_count=len(output),
        matched_reference_count=len(support),
        added_count=len(additions_out),
        suppressed_overlap_count=suppressed,
        collapsed_duplicate_count=collapsed,
        alternative_frame_added_count=alternative_frame_added_count,
        per_tool_input=dict(per_tool_input),
        per_tool_support=dict(Counter(tool for tools in support.values() for tool in tools)),
        conflicts=conflicts,
    )
    return output, report


def intersect_annotations(
    references: Iterable[Feature],
    additions: Iterable[Feature],
    *,
    policy: MatchPolicy = MatchPolicy(mode="reference", threshold=0.75),
    additional_tool: str | None = None,
) -> tuple[list[Feature], CompositionReport]:
    refs, adds = list(references), list(additions)
    matches = match_features(refs, adds, policy)
    match_by_ref = {match.reference_index: match for match in matches}
    output: list[Feature] = []
    conflicts: list[dict[str, object]] = []
    mismatched_additions: set[int] = set()
    for ref_index, reference in enumerate(refs):
        match = match_by_ref.get(ref_index)
        if match is None:
            overlaps = [
                (index, reference.overlap_length(addition))
                for index, addition in enumerate(adds)
                if reference.overlap_length(addition) > 0
            ]
            if overlaps:
                for add_index, overlap in overlaps:
                    addition = adds[add_index]
                    mismatched_additions.add(add_index)
                    conflicts.append({
                        "status": "mismatch", "reference_feature": reference.to_gff3(),
                        "additional_feature": addition.to_gff3(), "overlap_nt": overlap,
                        "reference_coverage": overlap / reference.length,
                        "additional_coverage": overlap / addition.length,
                        "same_strand": reference.strand == addition.strand,
                        "same_frame": (
                            reference.frame() is not None
                            and addition.frame() is not None
                            and reference.frame() == addition.frame()
                        ),
                    })
            else:
                conflicts.append({"status": "only_in_reference", "feature": reference.to_gff3()})
            continue
        addition = adds[match.prediction_index]
        attrs = {key: list(value) for key, value in reference.attributes.items()}
        attrs["ORForise_support"] = [additional_tool or addition.tool or addition.source]
        attrs["ORForise_reference_coverage"] = [f"{match.reference_coverage:.6f}"]
        attrs["ORForise_additional_coordinates"] = [f"{addition.seqid}:{addition.start}-{addition.end}:{addition.strand}"]
        output.append(reference.copy(attributes=attrs))
    matched_add_indices = {match.prediction_index for match in matches}
    for index, addition in enumerate(adds):
        if index not in matched_add_indices and index not in mismatched_additions:
            conflicts.append({"status": "only_in_additional", "feature": addition.to_gff3()})
    report = CompositionReport(
        reference_count=len(refs), additional_count=len(adds), output_count=len(output),
        matched_reference_count=len(output), conflicts=conflicts,
    )
    return make_self_contained(stable_feature_ids(output, prefix="orforise-intersection")), report
