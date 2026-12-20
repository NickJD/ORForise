"""GFF3 semantic validation used by every writing workflow."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from typing import Iterable, Mapping

from .model import Feature

_DNA_IUPAC = frozenset("ACGTRYSWKMBDHVN")


@dataclass(frozen=True, slots=True)
class ValidationIssue:
    severity: str
    code: str
    message: str
    seqid: str | None = None
    line_number: int | None = None

    def __str__(self) -> str:
        location = ""
        if self.seqid:
            location = f" [{self.seqid}"
            if self.line_number:
                location += f":line {self.line_number}"
            location += "]"
        return f"{self.severity.upper()} {self.code}{location}: {self.message}"


def validate_features(
    features: Iterable[Feature], sequences: Mapping[str, str] | None = None, *, check_parents: bool = True
) -> list[ValidationIssue]:
    rows = list(features)
    issues: list[ValidationIssue] = []
    ids: dict[str, Feature] = {}
    for feature in rows:
        def add(severity: str, code: str, message: str) -> None:
            issues.append(ValidationIssue(severity, code, message, feature.seqid, feature.line_number))

        if not feature.seqid:
            add("error", "EMPTY_SEQID", "Sequence identifier is empty")
        elif any(char.isspace() for char in feature.seqid):
            add("error", "SEQID_ENCODING", "Sequence identifier contains unescaped whitespace")
        if not feature.source:
            add("error", "EMPTY_SOURCE", "Source is empty; use '.' when unknown")
        if not feature.type or feature.type == ".":
            add("error", "FEATURE_TYPE", "Feature type must be a Sequence Ontology term or accession")
        if feature.start < 1:
            add("error", "COORDINATE_RANGE", "Start must be at least 1")
        if feature.end < feature.start:
            add("error", "COORDINATE_ORDER", "End is less than start")
        if feature.strand not in {"+", "-", ".", "?"}:
            add("error", "STRAND", f"Invalid strand {feature.strand!r}")
        if feature.phase not in {"0", "1", "2", "."}:
            add("error", "PHASE", f"Invalid phase {feature.phase!r}")
        if feature.segments:
            ordered_segments = sorted(feature.segments)
            previous_end: int | None = None
            for segment_start, segment_end, segment_phase in ordered_segments:
                if segment_start < 1 or segment_end < segment_start:
                    add("error", "SEGMENT_COORDINATE", f"Invalid segment coordinates {segment_start}-{segment_end}")
                if segment_start < feature.start or segment_end > feature.end:
                    add("error", "SEGMENT_OUTSIDE_FEATURE", f"Segment {segment_start}-{segment_end} lies outside feature span {feature.start}-{feature.end}")
                if segment_phase not in {"0", "1", "2", "."}:
                    add("error", "SEGMENT_PHASE", f"Invalid segment phase {segment_phase!r}")
                if feature.type == "CDS" and segment_phase not in {"0", "1", "2"}:
                    add("error", "CDS_SEGMENT_PHASE", "CDS segment phase must be 0, 1, or 2")
                if previous_end is not None and segment_start <= previous_end:
                    add("error", "OVERLAPPING_SEGMENTS", "Segments within one feature must not overlap")
                previous_end = max(previous_end or segment_end, segment_end)
        if feature.score != ".":
            try:
                if not isfinite(float(feature.score)):
                    raise ValueError
            except ValueError:
                add("error", "SCORE", f"Score must be numeric or '.', found {feature.score!r}")
        if feature.type == "CDS" and feature.phase not in {"0", "1", "2"}:
            add("error", "CDS_PHASE", "CDS phase must be 0, 1, or 2")
        if sequences is not None:
            if feature.seqid not in sequences:
                add("error", "UNKNOWN_SEQID", "Sequence identifier is absent from FASTA")
            elif feature.end > len(sequences[feature.seqid]):
                add("error", "OUT_OF_BOUNDS", f"End exceeds sequence length {len(sequences[feature.seqid])}")
        if feature.id:
            if feature.id in ids:
                add("error", "DUPLICATE_ID", f"ID {feature.id!r} is not unique")
            else:
                ids[feature.id] = feature
        elif "ID" in feature.attributes:
            add("error", "EMPTY_ID", "ID attribute must not be empty")

    if check_parents:
        for feature in rows:
            for parent in feature.attributes.get("Parent", []):
                if parent not in ids:
                    issues.append(
                        ValidationIssue(
                            "error", "MISSING_PARENT", f"Parent {parent!r} is not defined", feature.seqid, feature.line_number
                        )
                    )
                elif ids[parent].seqid != feature.seqid:
                    issues.append(
                        ValidationIssue(
                            "error", "PARENT_SEQID", f"Parent {parent!r} is on a different sequence", feature.seqid, feature.line_number
                        )
                    )
    return issues


def validate_sequences(sequences: Mapping[str, str]) -> list[ValidationIssue]:
    issues: list[ValidationIssue] = []
    for seqid, sequence in sequences.items():
        if not sequence:
            issues.append(ValidationIssue("error", "EMPTY_SEQUENCE", "FASTA sequence is empty", seqid))
            continue
        invalid = sorted(set(sequence.upper()) - _DNA_IUPAC)
        if invalid:
            issues.append(
                ValidationIssue("error", "FASTA_ALPHABET", f"Invalid DNA/IUPAC character(s): {''.join(invalid)}", seqid)
            )
    return issues


def assert_valid(features: Iterable[Feature], sequences: Mapping[str, str] | None = None) -> None:
    issues = validate_features(features, sequences)
    errors = [issue for issue in issues if issue.severity == "error"]
    if errors:
        preview = "\n".join(str(issue) for issue in errors[:20])
        suffix = f"\n... and {len(errors) - 20} more" if len(errors) > 20 else ""
        raise ValueError(f"GFF3 validation failed with {len(errors)} error(s):\n{preview}{suffix}")
