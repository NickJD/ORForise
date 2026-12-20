"""Explicit, deterministic policies for matching genomic intervals."""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from typing import Iterable, Literal

from .model import Feature


MatchMode = Literal["exact", "nucleotide", "reference", "reciprocal", "jaccard"]
AssignmentMode = Literal["many", "one-to-one"]


@dataclass(frozen=True, slots=True)
class MatchPolicy:
    mode: MatchMode = "reference"
    threshold: float = 0.75
    min_overlap: int = 1
    strand: Literal["require", "ignore"] = "require"
    frame: Literal["require", "ignore"] = "require"
    feature_type: Literal["require", "ignore"] = "ignore"
    assignment: AssignmentMode = "many"

    def __post_init__(self) -> None:
        if self.mode not in {"exact", "nucleotide", "reference", "reciprocal", "jaccard"}:
            raise ValueError(f"Unknown match mode: {self.mode!r}")
        if self.strand not in {"require", "ignore"}:
            raise ValueError(f"Unknown strand policy: {self.strand!r}")
        if self.frame not in {"require", "ignore"}:
            raise ValueError(f"Unknown frame policy: {self.frame!r}")
        if self.feature_type not in {"require", "ignore"}:
            raise ValueError(f"Unknown feature-type policy: {self.feature_type!r}")
        if self.assignment not in {"many", "one-to-one"}:
            raise ValueError(f"Unknown assignment mode: {self.assignment!r}")
        if self.mode in {"reference", "reciprocal", "jaccard"} and not 0 <= self.threshold <= 1:
            raise ValueError("Fractional match thresholds must be between 0 and 1")
        if self.min_overlap < 0:
            raise ValueError("Minimum overlap cannot be negative")


@dataclass(frozen=True, slots=True)
class Match:
    reference_index: int
    prediction_index: int
    overlap: int
    reference_coverage: float
    prediction_coverage: float
    reciprocal_coverage: float
    jaccard: float
    exact_coordinates: bool
    same_strand: bool
    same_frame: bool
    endpoint_error: int = 0


class IntervalIndex:
    """Contig-partitioned interval lookup; contig identity is always exact."""

    def __init__(self, features: Iterable[Feature]) -> None:
        buckets: dict[str, list[tuple[int, int, int]]] = {}
        for index, feature in enumerate(features):
            buckets.setdefault(feature.seqid, []).append((feature.start, feature.end, index))
        self._buckets = {key: sorted(values) for key, values in buckets.items()}
        self._starts = {key: [value[0] for value in values] for key, values in self._buckets.items()}
        self._max_lengths = {
            key: max((end - start + 1 for start, end, _index in values), default=0)
            for key, values in self._buckets.items()
        }

    def overlaps(self, feature: Feature) -> list[int]:
        bucket = self._buckets.get(feature.seqid, [])
        starts = self._starts.get(feature.seqid, [])
        # Any overlapping interval must start no earlier than query.start minus
        # the longest interval in this contig. This keeps annotation queries near
        # O(log n + k) without sacrificing correctness for long features.
        lower = bisect_left(starts, feature.start - self._max_lengths.get(feature.seqid, 0) + 1)
        upper = bisect_right(starts, feature.end)
        return [index for _start, end, index in bucket[lower:upper] if end >= feature.start]


def _covered_intervals(feature: Feature) -> tuple[tuple[int, int], ...]:
    """Return the merged genomic intervals actually covered by a feature."""
    intervals = sorted(
        (start, end) for start, end, _phase in feature.segments
    ) if feature.segments else [(feature.start, feature.end)]
    merged: list[list[int]] = []
    for start, end in intervals:
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return tuple((start, end) for start, end in merged)


def _qualifies(reference: Feature, prediction: Feature, policy: MatchPolicy) -> Match | None:
    overlap = reference.overlap_length(prediction)
    same_strand = reference.strand == prediction.strand
    reference_frame, prediction_frame = reference.frame(), prediction.frame()
    same_frame = reference_frame is not None and prediction_frame is not None and reference_frame == prediction_frame
    if policy.strand == "require" and not same_strand:
        return None
    if policy.frame == "require" and not same_frame:
        return None
    if policy.feature_type == "require" and reference.type != prediction.type:
        return None
    exact = _covered_intervals(reference) == _covered_intervals(prediction)
    endpoint_error = abs(reference.start - prediction.start) + abs(reference.end - prediction.end)
    ref_cov = overlap / reference.length if reference.length else 0.0
    pred_cov = overlap / prediction.length if prediction.length else 0.0
    reciprocal = min(ref_cov, pred_cov)
    union = reference.length + prediction.length - overlap
    jaccard = overlap / union if union else 0.0
    accepted = {
        "exact": exact,
        "nucleotide": overlap >= policy.min_overlap,
        "reference": overlap >= policy.min_overlap and ref_cov >= policy.threshold,
        "reciprocal": overlap >= policy.min_overlap and reciprocal >= policy.threshold,
        "jaccard": overlap >= policy.min_overlap and jaccard >= policy.threshold,
    }[policy.mode]
    if not accepted:
        return None
    return Match(-1, -1, overlap, ref_cov, pred_cov, reciprocal, jaccard, exact, same_strand, same_frame, endpoint_error)


def _rank(match: Match, reference: Feature, prediction: Feature) -> tuple[float, int, float, int, int, str]:
    """Best coverage, then endpoint accuracy, reciprocal coverage, stable coordinates."""
    return (
        -match.reference_coverage,
        match.endpoint_error,
        -match.reciprocal_coverage,
        prediction.start,
        prediction.end,
        prediction.strand,
    )


def candidate_matches(
    references: list[Feature], predictions: list[Feature], policy: MatchPolicy
) -> dict[int, list[Match]]:
    index = IntervalIndex(predictions)
    candidates: dict[int, list[Match]] = {}
    for ref_index, reference in enumerate(references):
        matches: list[Match] = []
        prediction_indices = index.overlaps(reference)
        if policy.mode == "exact" and not prediction_indices:
            prediction_indices = []
        for pred_index in prediction_indices:
            raw = _qualifies(reference, predictions[pred_index], policy)
            if raw is not None:
                matches.append(
                    Match(
                        ref_index,
                        pred_index,
                        raw.overlap,
                        raw.reference_coverage,
                        raw.prediction_coverage,
                        raw.reciprocal_coverage,
                        raw.jaccard,
                        raw.exact_coordinates,
                        raw.same_strand,
                        raw.same_frame,
                        raw.endpoint_error,
                    )
                )
        matches.sort(key=lambda item: _rank(item, reference, predictions[item.prediction_index]))
        candidates[ref_index] = matches
    return candidates


def match_features(
    references: Iterable[Feature], predictions: Iterable[Feature], policy: MatchPolicy = MatchPolicy()
) -> list[Match]:
    refs, preds = list(references), list(predictions)
    candidates = candidate_matches(refs, preds, policy)
    if policy.assignment == "many":
        return [matches[0] for matches in candidates.values() if matches]

    # Successive shortest augmenting paths optimize, in order: maximum number
    # of matched pairs, maximum total reference coverage, minimum total endpoint
    # error, maximum total reciprocal coverage, then stable candidate rank.
    # This gives the one-to-one mode a global objective rather than greedy local
    # preferences. Residual reverse edges allow an earlier assignment to move.
    source = 0
    reference_offset = 1
    prediction_offset = reference_offset + len(refs)
    sink = prediction_offset + len(preds)
    graph: list[list[list[int]]] = [[] for _ in range(sink + 1)]

    def add_edge(start: int, end: int, capacity: int, cost: int, match: Match | None = None) -> None:
        forward = [end, len(graph[end]), capacity, cost, match]
        reverse = [start, len(graph[start]), 0, -cost, None]
        graph[start].append(forward)
        graph[end].append(reverse)

    for ref_index in range(len(refs)):
        add_edge(source, reference_offset + ref_index, 1, 0)
    for pred_index in range(len(preds)):
        add_edge(prediction_offset + pred_index, sink, 1, 0)

    # Bound the largest Manhattan endpoint error in O(R + P), rather than
    # enumerating every reference/prediction pair (which is quadratic).
    if refs and preds:
        max_start_error = max(
            abs(min(ref.start for ref in refs) - max(pred.start for pred in preds)),
            abs(max(ref.start for ref in refs) - min(pred.start for pred in preds)),
        )
        max_end_error = max(
            abs(min(ref.end for ref in refs) - max(pred.end for pred in preds)),
            abs(max(ref.end for ref in refs) - min(pred.end for pred in preds)),
        )
        max_error = max_start_error + max_end_error
    else:
        max_error = 0
    max_pairs = min(len(refs), len(preds))
    tie_scale = max_pairs * max((len(items) for items in candidates.values()), default=0) + 1
    reciprocal_scale = max_pairs * 1_000_000 * tie_scale + 1
    error_scale = max_pairs * max_error * reciprocal_scale + reciprocal_scale
    coverage_scale = max_pairs * max_error * error_scale + max_pairs * 1_000_000 * reciprocal_scale + reciprocal_scale

    for ref_index, matches in candidates.items():
        reference = refs[ref_index]
        for rank, match in enumerate(matches):
            prediction = preds[match.prediction_index]
            endpoint_error = match.endpoint_error
            coverage_loss = round((1.0 - match.reference_coverage) * 1_000_000)
            reciprocal_loss = round((1.0 - match.reciprocal_coverage) * 1_000_000)
            cost = coverage_loss * coverage_scale + endpoint_error * error_scale + reciprocal_loss * reciprocal_scale + rank
            add_edge(reference_offset + ref_index, prediction_offset + match.prediction_index, 1, cost, match)

    node_count = len(graph)
    while True:
        distance: list[int | None] = [None] * node_count
        previous: list[tuple[int, int] | None] = [None] * node_count
        in_queue = [False] * node_count
        queue = [source]
        distance[source] = 0
        in_queue[source] = True
        head = 0
        while head < len(queue):
            node = queue[head]
            head += 1
            in_queue[node] = False
            for edge_index, edge in enumerate(graph[node]):
                target, _reverse, capacity, cost, _match = edge
                if capacity <= 0:
                    continue
                candidate_distance = distance[node] + cost  # type: ignore[operator]
                if distance[target] is None or candidate_distance < distance[target]:
                    distance[target] = candidate_distance
                    previous[target] = (node, edge_index)
                    if not in_queue[target]:
                        queue.append(target)
                        in_queue[target] = True
        if previous[sink] is None:
            break
        node = sink
        while node != source:
            parent, edge_index = previous[node]  # type: ignore[misc]
            edge = graph[parent][edge_index]
            edge[2] -= 1
            graph[node][edge[1]][2] += 1
            node = parent

    chosen: list[Match] = []
    for ref_index in range(len(refs)):
        for edge in graph[reference_offset + ref_index]:
            target, _reverse, capacity, _cost, match = edge
            if prediction_offset <= target < sink and capacity == 0 and match is not None:
                chosen.append(match)
    return sorted(chosen, key=lambda match: match.reference_index)
