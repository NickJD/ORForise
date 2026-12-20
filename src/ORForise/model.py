"""Core annotation model shared by all ORForise workflows."""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Iterable, Mapping
from urllib.parse import quote, unquote


_SAFE_GFF3 = ":@|+-._~"


def _values(value: object) -> list[str]:
    if isinstance(value, (list, tuple, set)):
        return [str(item) for item in value]
    return [str(value)]


def parse_attributes(text: str) -> dict[str, list[str]]:
    """Parse GFF3 column 9, decoding percent escapes and comma-separated values."""
    attributes: dict[str, list[str]] = {}
    if not text or text == ".":
        return attributes
    for field in text.rstrip().split(";"):
        if not field:
            continue
        if "=" not in field:
            # GTF-like or malformed flags are retained rather than discarded.
            attributes.setdefault("Note", []).append(unquote(field.strip()))
            continue
        key, raw = field.split("=", 1)
        key = unquote(key.strip())
        attributes.setdefault(key, []).extend(unquote(v) for v in raw.split(","))
    return attributes


def format_attributes(attributes: Mapping[str, object]) -> str:
    """Serialize attributes using the escaping rules required by GFF3."""
    if not attributes:
        return "."
    fields: list[str] = []
    for key, value in attributes.items():
        encoded_key = quote(str(key), safe=_SAFE_GFF3)
        encoded_values = ",".join(quote(v, safe=_SAFE_GFF3) for v in _values(value))
        fields.append(f"{encoded_key}={encoded_values}")
    return ";".join(fields)


@dataclass(slots=True)
class Feature:
    """A one-based, closed genomic feature.

    Coordinates always satisfy ``start <= end``. Strand retains ``.`` and ``?``
    for non-directional or unknown features. Phase is the GFF3 CDS phase.
    """

    seqid: str
    start: int
    end: int
    strand: str = "."
    type: str = "CDS"
    source: str = "ORForise"
    score: str = "."
    phase: str = "."
    attributes: dict[str, list[str]] = field(default_factory=dict)
    tool: str | None = None
    line_number: int | None = None
    segments: tuple[tuple[int, int, str], ...] = ()

    def __post_init__(self) -> None:
        self.start = int(self.start)
        self.end = int(self.end)
        if self.start > self.end:
            raise ValueError(f"Feature start {self.start} exceeds end {self.end}")
        self.strand = str(self.strand or ".")
        self.score = str(self.score if self.score not in (None, "") else ".")
        self.phase = str(self.phase if self.phase not in (None, "") else ".")
        self.attributes = {str(k): _values(v) for k, v in self.attributes.items()}
        self.segments = tuple((int(start), int(end), str(phase)) for start, end, phase in self.segments)
        if self.tool is None:
            self.tool = self.source

    @property
    def length(self) -> int:
        if self.segments:
            return sum(end - start + 1 for start, end, _phase in self.segments)
        return self.end - self.start + 1

    @property
    def id(self) -> str | None:
        values = self.attributes.get("ID")
        return values[0] if values else None

    def attribute(self, name: str, default: str | None = None) -> str | None:
        values = self.attributes.get(name)
        return values[0] if values else default

    def copy(self, **changes: object) -> "Feature":
        if "attributes" not in changes:
            changes["attributes"] = {k: list(v) for k, v in self.attributes.items()}
        return replace(self, **changes)

    def frame(self) -> int | None:
        """Return translation frame accounting for GFF3 phase, if meaningful."""
        if self.strand not in {"+", "-"}:
            return None
        if self.segments:
            ordered = sorted(self.segments, reverse=self.strand == "-")
            start, end, phase_value = ordered[0]
        else:
            start, end, phase_value = self.start, self.end, self.phase
        if phase_value not in {"0", "1", "2"}:
            return None
        phase = int(phase_value)
        if self.strand == "+":
            return (start - 1 + phase) % 3
        return (end - 1 - phase) % 3

    def overlap_length(self, other: "Feature") -> int:
        if self.seqid != other.seqid:
            return 0
        def merged_parts(feature: "Feature") -> list[tuple[int, int]]:
            intervals = sorted((start, end) for start, end, _phase in feature.segments) if feature.segments else [(feature.start, feature.end)]
            merged: list[list[int]] = []
            for start, end in intervals:
                if merged and start <= merged[-1][1] + 1:
                    merged[-1][1] = max(merged[-1][1], end)
                else:
                    merged.append([start, end])
            return [(start, end) for start, end in merged]

        left = merged_parts(self)
        right = merged_parts(other)
        return sum(max(0, min(left_end, right_end) - max(left_start, right_start) + 1)
                   for left_start, left_end in left for right_start, right_end in right)

    def reference_coverage(self, prediction: "Feature") -> float:
        return self.overlap_length(prediction) / self.length if self.length else 0.0

    def reciprocal_coverage(self, other: "Feature") -> float:
        overlap = self.overlap_length(other)
        return min(overlap / self.length, overlap / other.length) if overlap else 0.0

    def jaccard(self, other: "Feature") -> float:
        overlap = self.overlap_length(other)
        union = self.length + other.length - overlap
        return overlap / union if union else 0.0

    def to_gff3(self) -> str:
        columns = (
            self.seqid,
            self.source,
            self.type,
            str(self.start),
            str(self.end),
            self.score,
            self.strand,
            self.phase,
            format_attributes(self.attributes),
        )
        return "\t".join(columns)


def stable_feature_ids(features: Iterable[Feature], prefix: str = "orforise") -> list[Feature]:
    """Return copies with deterministic, unique IDs; retain unique input IDs."""
    ordered = sorted(features, key=lambda f: (f.seqid, f.start, f.end, f.strand, f.type, f.source))
    counts: dict[str, int] = {}
    result: list[Feature] = []
    for feature in ordered:
        base = feature.id or f"{prefix}:{feature.seqid}:{feature.type}:{feature.start}-{feature.end}:{feature.strand}"
        counts[base] = counts.get(base, 0) + 1
        identifier = base if counts[base] == 1 else f"{base}.{counts[base]}"
        attrs = {k: list(v) for k, v in feature.attributes.items()}
        attrs["ID"] = [identifier]
        result.append(feature.copy(attributes=attrs))
    return result


def make_self_contained(features: Iterable[Feature]) -> list[Feature]:
    """Remove dangling Parent links while retaining their provenance.

    This is necessary when a user intentionally exports only selected feature
    types (for example CDS without mRNA). Keeping a dangling Parent would make
    the subset invalid GFF3; silently discarding it would lose provenance.
    """
    rows = list(features)
    known_ids = {feature.id for feature in rows if feature.id}
    result: list[Feature] = []
    for feature in rows:
        parents = feature.attributes.get("Parent", [])
        dangling = [parent for parent in parents if parent not in known_ids]
        if not dangling:
            result.append(feature)
            continue
        attrs = {key: list(value) for key, value in feature.attributes.items()}
        retained = [parent for parent in parents if parent in known_ids]
        if retained:
            attrs["Parent"] = retained
        else:
            attrs.pop("Parent", None)
        attrs["ORForise_original_Parent"] = dangling
        result.append(feature.copy(attributes=attrs))
    return result
