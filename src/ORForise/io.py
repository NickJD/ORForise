"""Streaming FASTA and GFF3 I/O with gzip and standard-stream support."""

from __future__ import annotations

import gzip
import sys
from collections import OrderedDict
from contextlib import contextmanager
from pathlib import Path
from typing import Iterable, Iterator, TextIO

from .model import Feature, parse_attributes


class ParseError(ValueError):
    """Raised when an input cannot be parsed without scientific ambiguity."""


@contextmanager
def open_text(path: str | Path | TextIO, mode: str = "rt") -> Iterator[TextIO]:
    if hasattr(path, "read") or hasattr(path, "write"):
        yield path  # type: ignore[misc]
        return
    name = str(path)
    if name == "-":
        yield sys.stdin if "r" in mode else sys.stdout
        return
    opener = gzip.open if name.endswith(".gz") else open
    with opener(name, mode, encoding="utf-8", newline="") as handle:
        yield handle


def read_fasta(path: str | Path | TextIO) -> OrderedDict[str, str]:
    sequences: OrderedDict[str, str] = OrderedDict()
    current: str | None = None
    chunks: list[str] = []
    in_embedded_fasta = True
    with open_text(path) as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line == "##FASTA":
                in_embedded_fasta = True
                continue
            if line.startswith("##") and current is None:
                in_embedded_fasta = False
                continue
            if line.startswith(">"):
                in_embedded_fasta = True
                if current is not None:
                    sequences[current] = "".join(chunks).upper()
                current = line[1:].split()[0]
                if not current:
                    raise ParseError(f"FASTA line {line_number}: empty sequence identifier")
                if current in sequences:
                    raise ParseError(f"FASTA line {line_number}: duplicate sequence identifier {current!r}")
                chunks = []
            elif in_embedded_fasta and current is not None:
                chunks.append("".join(line.split()))
        if current is not None:
            sequences[current] = "".join(chunks).upper()
    if not sequences:
        raise ParseError("No FASTA records found")
    return sequences


def read_gff3(
    path: str | Path | TextIO,
    feature_types: Iterable[str] | None = None,
    *,
    strict: bool = True,
) -> list[Feature]:
    allowed = set(feature_types) if feature_types else None
    features: list[Feature] = []
    with open_text(path) as handle:
        for line_number, raw in enumerate(handle, 1):
            stripped = raw.lstrip()
            if stripped.startswith("##FASTA"):
                break
            if not stripped or stripped.startswith("#"):
                continue
            fields = raw.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                message = f"GFF line {line_number}: expected 9 tab-separated columns, found {len(fields)}"
                if strict:
                    raise ParseError(message)
                continue
            seqid, source, type_, start, end, score, strand, phase, attributes = fields
            if allowed is not None and type_ not in allowed:
                continue
            try:
                feature = Feature(
                    seqid=seqid,
                    source=source,
                    type=type_,
                    start=int(start),
                    end=int(end),
                    score=score,
                    strand=strand,
                    phase=phase,
                    attributes=parse_attributes(attributes),
                    tool=source,
                    line_number=line_number,
                )
            except (TypeError, ValueError) as exc:
                if strict:
                    raise ParseError(f"GFF line {line_number}: {exc}") from exc
                continue
            features.append(feature)
    return features


def write_gff3(
    features: Iterable[Feature],
    path: str | Path | TextIO,
    *,
    directives: Iterable[str] = (),
    sort: bool = True,
) -> None:
    rows = list(features)
    if sort:
        rows.sort(key=lambda f: (f.seqid, f.start, f.end, f.strand, f.type, f.source))
    with open_text(path, "wt") as handle:
        handle.write("##gff-version 3\n")
        for directive in directives:
            text = directive.rstrip("\n")
            handle.write((text if text.startswith("#") else f"##{text}") + "\n")
        for feature in rows:
            handle.write(feature.to_gff3() + "\n")


def reverse_complement(sequence: str) -> str:
    return sequence.upper().translate(str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN"))[::-1]


def feature_sequence(feature: Feature, sequences: dict[str, str], *, circular: bool = False) -> str:
    try:
        sequence = sequences[feature.seqid]
    except KeyError as exc:
        raise ParseError(f"Feature refers to absent sequence {feature.seqid!r}") from exc
    if feature.start < 1:
        raise ParseError(f"Feature starts before coordinate 1: {feature.seqid}:{feature.start}-{feature.end}")
    if feature.segments:
        # Concatenate in reference genomic order; reverse-complementing the full
        # sequence below yields 5' to 3' transcript order on the minus strand.
        ordered = sorted(feature.segments)
        pieces = []
        for start, end, _phase in ordered:
            if start < 1 or end > len(sequence):
                raise ParseError(f"CDS segment exceeds sequence bounds: {feature.seqid}:{start}-{end}")
            pieces.append(sequence[start - 1 : end])
        result = "".join(pieces)
        return reverse_complement(result) if feature.strand == "-" else result
    if feature.end <= len(sequence):
        result = sequence[feature.start - 1 : feature.end]
    elif circular:
        overhang = feature.end - len(sequence)
        if overhang > len(sequence):
            raise ParseError("Circular feature spans more than two sequence copies")
        result = sequence[feature.start - 1 :] + sequence[:overhang]
    else:
        raise ParseError(
            f"Feature exceeds sequence length {len(sequence)}: {feature.seqid}:{feature.start}-{feature.end}"
        )
    return reverse_complement(result) if feature.strand == "-" else result

