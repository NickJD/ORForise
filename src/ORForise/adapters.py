"""Standards-first annotation adapters and tabular conversion presets."""

from __future__ import annotations

import csv
import re
from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping

from .io import ParseError, feature_sequence, open_text, read_gff3
from .model import Feature


def normalise_tool_name(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", name.lower())


@dataclass(frozen=True, slots=True)
class ToolCapability:
    name: str
    aliases: tuple[str, ...]
    input_formats: tuple[str, ...]
    status: str = "supported"
    note: str = ""


_CAPABILITIES = (
    ToolCapability("GFF", ("gff3", "generic-gff"), ("gff3",), note="Any valid GFF3; no source-name filter"),
    ToolCapability("Augustus", (), ("gff3",)),
    ToolCapability("Balrog", (), ("gff3",)),
    ToolCapability("Bakta", (), ("gff3",), note="Uses the standards-first GFF3 adapter; no Bakta-specific parser"),
    ToolCapability("EasyGene", (), ("gff3", "legacy-table")),
    ToolCapability("FGENESB", (), ("legacy-table",)),
    ToolCapability("FragGeneScan", ("FGS",), ("gff3",)),
    ToolCapability("GLIMMER3", ("GLIMMER_3", "glimmer"), ("glimmer-predict",)),
    ToolCapability("GeneMark", (), ("gff3", "genemark-table"), note="Tested against bundled GeneMark 2.x alternative-start report dialect"),
    ToolCapability("GeneMarkHA", ("GeneMark_HA",), ("gff3",), note="GFF output; no claim of compatibility with all GeneMarkHA table dialects"),
    ToolCapability("GeneMarkHMM", ("GeneMark_HMM",), ("gff3",), note="GFF output; no claim of compatibility with all GeneMarkHMM table dialects"),
    ToolCapability("GeneMarkS", ("GeneMark_S",), ("gff3",), note="GFF output; no claim of compatibility with all GeneMarkS table dialects"),
    ToolCapability("GeneMarkS2", ("GeneMark_S_2",), ("gff3",)),
    ToolCapability("MetaGene", (), ("legacy-table",)),
    ToolCapability("MetaGeneAnnotator", ("MGA",), ("legacy-table", "gff3")),
    ToolCapability("MetaGeneMark", (), ("gff3",)),
    ToolCapability("Prodigal", ("Pyrodigal",), ("gff3",)),
    ToolCapability("Prokka", (), ("gff3",)),
    ToolCapability("StORF-Reporter", ("StORF_Reporter", "StORFReporter"), ("gff3",)),
    ToolCapability("TransDecoder", (), ("gff3",)),
)

TOOL_CAPABILITIES = {capability.name: capability for capability in _CAPABILITIES}
_ALIASES = {
    normalise_tool_name(alias): capability.name
    for capability in _CAPABILITIES
    for alias in (capability.name, *capability.aliases)
}


def resolve_tool(name: str) -> ToolCapability:
    canonical = _ALIASES.get(normalise_tool_name(name))
    if canonical is None:
        available = ", ".join(sorted(TOOL_CAPABILITIES))
        raise ValueError(f"Unknown tool {name!r}. Available tools: {available}")
    return TOOL_CAPABILITIES[canonical]


def _looks_like_gff(path: str | Path) -> bool:
    with open_text(path) as handle:
        for raw in handle:
            if not raw.strip() or raw.lstrip().startswith("#"):
                continue
            fields = raw.rstrip().split("\t")
            return len(fields) == 9 and fields[3].lstrip("-").isdigit() and fields[4].lstrip("-").isdigit()
    return False


def _parse_glimmer(path: str | Path, tool: str) -> list[Feature]:
    features: list[Feature] = []
    seqid: str | None = None
    with open_text(path) as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                seqid = line[1:].split()[0]
                continue
            fields = line.split()
            if len(fields) < 4 or not fields[1].lstrip("-").isdigit() or not fields[2].lstrip("-").isdigit():
                continue
            if seqid is None:
                # Single-contig legacy files often encode no header. Use the ORF
                # prefix only as a last-resort identifier and report it clearly.
                seqid = fields[0].rsplit("_", 1)[0] or "unknown"
            raw_start, raw_end = int(fields[1]), int(fields[2])
            strand = "-" if raw_start > raw_end or fields[3].startswith("-") else "+"
            start, end = sorted((raw_start, raw_end))
            features.append(
                Feature(seqid, start, end, strand, "CDS", tool, ".", "0", {"ID": [fields[0]]}, tool, line_number)
            )
    return features


def _parse_genemark_table(path: str | Path, tool: str) -> list[Feature]:
    features: list[Feature] = []
    seqid = Path(str(path)).name.split(".")[0]
    group: list[tuple[int, int, str, int, float, float]] = []

    def flush() -> None:
        if not group:
            return
        # In this documented dialect, columns 6 and 7 are coding average and
        # start probability. Prefer those scores; length is only the final tie.
        start, end, strand, line_number, _coding_score, _start_score = max(
            group, key=lambda row: (row[4], row[5], row[1] - row[0] + 1, -row[0])
        )
        features.append(
            Feature(seqid, start, end, strand, "CDS", tool, ".", "0", {"ID": [f"{tool}:{line_number}"]}, tool, line_number)
        )
        group.clear()

    with open_text(path) as handle:
        for line_number, raw in enumerate(handle, 1):
            fields = raw.split()
            if raw.startswith("Sequence:") and len(fields) > 1:
                seqid = fields[1]
            if not fields:
                flush()
                continue
            integers = [(index, int(value)) for index, value in enumerate(fields) if value.lstrip("-").isdigit()]
            if len(integers) < 2:
                if fields[0].startswith(">"):
                    seqid = fields[0][1:]
                continue
            start, end = sorted((integers[0][1], integers[1][1]))
            strand = "-" if any("complement" in value.lower() for value in fields) or "-" in fields else "+"
            try:
                coding_score = float(fields[-2])
            except (ValueError, IndexError):
                continue
            try:
                start_score = float(fields[-1])
            except (ValueError, IndexError):
                start_score = float("-inf")
            group.append((start, end, strand, line_number, coding_score, start_score))
        flush()
    return features


def _parse_fgenesb(path: str | Path, tool: str) -> list[Feature]:
    table_features: list[Feature] = []
    protein_headers: list[Feature] = []
    seqid = Path(str(path)).stem
    with open_text(path) as handle:
        for line_number, raw in enumerate(handle, 1):
            fields = raw.split()
            if len(fields) >= 3 and fields[0:2] == ["Seq", "name:"]:
                seqid = fields[2]
                continue
            if "CDS" in fields:
                cds_index = fields.index("CDS")
                if cds_index < 1 or cds_index + 1 >= len(fields):
                    continue
                strand = fields[cds_index - 1] if fields[cds_index - 1] in {"+", "-"} else "."
                coordinates = [int(value) for value in fields[cds_index + 1:] if value.isdigit()]
                if len(coordinates) >= 2:
                    table_features.append(Feature(seqid, coordinates[0], coordinates[1], strand, "CDS", tool, ".", "0", {"ID": [f"{tool}:{line_number}"]}, tool, line_number))
            elif fields and fields[0].startswith(">GENE") and len(fields) >= 10:
                protein_headers.append(Feature(seqid, int(fields[2]), int(fields[4]), fields[9], "CDS", tool, ".", "0", {"ID": [f"{tool}:{line_number}"]}, tool, line_number))
    # Some FGENESB reports repeat every prediction in a protein FASTA section.
    # Prefer the coordinate table and use protein headers only when it is absent.
    return table_features or protein_headers


def _parse_metagene_table(path: str | Path, tool: str) -> list[Feature]:
    features: list[Feature] = []
    seqid: str | None = None
    with open_text(path) as handle:
        for line_number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith("#") or line.startswith(">"):
                candidate = line.lstrip("#>").strip().split()[0] if line.lstrip("#>").strip() else None
                if seqid is None and candidate and not candidate.lower().startswith(("gene", "seq", "gc", "self")):
                    seqid = candidate
                continue
            fields = line.split()
            integers = [int(value) for value in fields if value.lstrip("-").isdigit()]
            if len(integers) < 2:
                continue
            start, end = sorted(integers[:2])
            strand = next((value for value in fields if value in {"+", "-"}), "+")
            feature_seqid = seqid or (fields[0] if not fields[0].lstrip("-").isdigit() else "unknown")
            features.append(
                Feature(feature_seqid, start, end, strand, "CDS", tool, ".", "0", {"ID": [f"{tool}:{line_number}"]}, tool, line_number)
            )
    return features


def read_tool_annotation(
    path: str | Path,
    tool: str = "GFF",
    feature_types: Iterable[str] = ("CDS",),
    *,
    strict: bool = True,
) -> list[Feature]:
    try:
        capability = resolve_tool(tool)
    except ValueError as unknown_tool_error:
        # Issue #17: allow newly released/unlisted predictors to be compared
        # when their output is valid GFF3. Keep the supplied name for attribution
        # rather than relabelling every generic-GFF input as simply "GFF".
        requested_name = str(tool).strip()
        if not requested_name:
            raise ValueError("Tool name must not be empty") from unknown_tool_error
        try:
            generic_features = read_gff3(path, feature_types, strict=strict)
        except ParseError as parse_error:
            raise ValueError(
                f"Unknown tool {requested_name!r}, and its input is not valid GFF3. "
                "Use a supported tool name or provide a standards-compliant GFF3 file."
            ) from parse_error
        return [feature.copy(tool=requested_name) for feature in generic_features]

    if _looks_like_gff(path):
        features = read_gff3(path, feature_types, strict=strict)
        # Several historical GeneMark GFF2 files contain an unescaped verbose
        # sequence description in column 1. It is not a valid GFF3 seqid; the
        # first token is the actual FASTA identifier used by those files.
        if capability.name != "GFF":
            normalised: list[Feature] = []
            for feature in features:
                if any(char.isspace() for char in feature.seqid):
                    attrs = {key: list(value) for key, value in feature.attributes.items()}
                    attrs["ORForise_original_seqid"] = [feature.seqid]
                    feature = feature.copy(seqid=feature.seqid.split()[0], attributes=attrs)
                normalised.append(feature)
            features = normalised
        return [feature.copy(tool=capability.name) for feature in features]
    if capability.name == "FGENESB":
        return _parse_fgenesb(path, capability.name)
    if "glimmer-predict" in capability.input_formats:
        return _parse_glimmer(path, capability.name)
    if "genemark-table" in capability.input_formats:
        return _parse_genemark_table(path, capability.name)
    if "legacy-table" in capability.input_formats:
        return _parse_metagene_table(path, capability.name)
    raise ParseError(f"{capability.name} input is not valid GFF3 and no applicable legacy parser was found")


def comparison_units(features: Iterable[Feature]) -> list[Feature]:
    """Combine CDS segments with one shared Parent into transcript-level units.

    Ambiguous multi-parent segments remain separate and can be excluded or
    resolved by a caller. This changes comparison units only; input GFF3 rows
    remain intact for composition and output.
    """
    rows = list(features)
    groups: dict[tuple[str, str, str, str], list[Feature]] = {}
    passthrough: list[Feature] = []
    for feature in rows:
        parents = feature.attributes.get("Parent", [])
        if feature.type != "CDS" or len(parents) != 1:
            passthrough.append(feature)
            continue
        key = (feature.seqid, feature.strand, parents[0], feature.type)
        groups.setdefault(key, []).append(feature)
    for (seqid, strand, parent, type_), parts in groups.items():
        parts.sort(key=lambda item: (item.start, item.end))
        if len(parts) == 1:
            passthrough.append(parts[0])
            continue
        if strand not in {"+", "-"}:
            # Without transcriptional orientation, segment order and phase are
            # undefined; do not fabricate a transcript model.
            passthrough.extend(parts)
            continue
        first = parts[0] if strand == "+" else parts[-1]
        attrs = {key: list(value) for key, value in first.attributes.items()}
        attrs["ID"] = [parent]
        attrs.pop("Parent", None)
        attrs["ORForise_transcript_parent"] = [parent]
        attrs["ORForise_CDS_segment_count"] = [str(len(parts))]
        passthrough.append(
            Feature(
                seqid=seqid,
                start=min(part.start for part in parts),
                end=max(part.end for part in parts),
                strand=strand,
                type=type_,
                source=first.source,
                score=first.score,
                phase=first.phase,
                attributes=attrs,
                tool=first.tool,
                line_number=first.line_number,
                segments=tuple((part.start, part.end, part.phase) for part in parts),
            )
        )
    return sorted(passthrough, key=lambda item: (item.seqid, item.start, item.end, item.strand, item.type))


def legacy_adapter(tool: str, path: str | Path, dna_regions: Mapping[str, object], feature_types=("CDS",)):
    """Compatibility bridge for the historical adapter callable contract."""
    if isinstance(feature_types, str):
        feature_types = tuple(item.strip() for item in feature_types.split(",") if item.strip())
    features = read_tool_annotation(path, tool, feature_types, strict=False)
    if not dna_regions:
        return OrderedDict((feature.seqid, []) for feature in features)
    result = OrderedDict((seqid, OrderedDict()) for seqid in dna_regions)
    sequences: dict[str, str] = {}
    for seqid, record in dna_regions.items():
        if isinstance(record, str):
            sequences[seqid] = record
        elif isinstance(record, (list, tuple)) and record:
            sequences[seqid] = str(record[0])
    for feature in features:
        if feature.seqid not in result:
            continue
        start_codon = stop_codon = ""
        if feature.seqid in sequences:
            sequence = feature_sequence(feature, sequences)
            start_codon, stop_codon = sequence[:3], sequence[-3:]
        key = f"{feature.start},{feature.end}"
        # The legacy mapping cannot represent duplicate coordinates. Keep every
        # feature through a stable numeric suffix while preserving parseable coords.
        if key in result[feature.seqid]:
            duplicate = 2
            while f"{key},{duplicate}" in result[feature.seqid]:
                duplicate += 1
            key = f"{key},{duplicate}"
        result[feature.seqid][key] = [
            feature.strand,
            start_codon,
            stop_codon,
            feature.type,
            capability_name(tool),
            feature.score,
            feature.phase,
            feature.start,
            feature.end,
            {k: list(v) for k, v in feature.attributes.items()},
        ]
    return result


def capability_name(tool: str) -> str:
    return resolve_tool(tool).name


TABULAR_FORMATS = (
    "auto", "abricate", "amrfinder", "bed", "blast", "diamond", "mmseqs", "nhmmer", "genemark", "generic"
)


def detect_tabular_format(path: str | Path) -> tuple[str, float]:
    lines: list[str] = []
    with open_text(path) as handle:
        for raw in handle:
            if raw.strip():
                lines.append(raw.rstrip())
            if len(lines) == 100:
                break
    if not lines:
        raise ParseError("Input is empty")
    headers = [line.lstrip("#").split("\t") for line in lines]
    if any({"SEQUENCE", "START", "END", "%IDENTITY"}.issubset({field.strip().upper() for field in header}) for header in headers):
        return "abricate", 1.0
    if any({"CONTIG ID", "START", "STOP", "ELEMENT SYMBOL"}.issubset({field.strip().upper() for field in header}) for header in headers):
        return "amrfinder", 1.0
    data = [line for line in lines if not line.startswith("#")]
    if not data:
        raise ParseError("Input has a header but no data rows")

    blast_valid = True
    bed_valid = True
    nhmmer_valid = True
    for line in data:
        fields = line.split("\t")
        try:
            blast_valid = blast_valid and len(fields) >= 12 and float(fields[2]) >= 0 and int(fields[6]) > 0 and int(fields[7]) > 0 and int(fields[8]) > 0 and int(fields[9]) > 0 and float(fields[10]) >= 0 and float(fields[11]) >= 0
        except (ValueError, IndexError):
            blast_valid = False
        try:
            bed_valid = bed_valid and 3 <= len(fields) <= 12 and int(fields[1]) >= 0 and int(fields[2]) > int(fields[1]) and (len(fields) <= 5 or fields[4] == "" or float(fields[4]) >= 0) and (len(fields) <= 5 or fields[5] in {"+", "-", "."})
        except (ValueError, IndexError):
            bed_valid = False
        values = line.split()
        nhmmer_valid = nhmmer_valid and len(values) >= 18 and values[11] in {"+", "-"} and values[6].isdigit() and values[7].isdigit()
    candidates = [name for name, valid in (("blast", blast_valid), ("bed", bed_valid), ("nhmmer", nhmmer_valid)) if valid]
    if len(candidates) == 1:
        return candidates[0], 1.0
    if len(candidates) > 1:
        raise ParseError(f"Ambiguous tabular format ({', '.join(candidates)}); specify --format explicitly")
    raise ParseError("Could not identify tabular format; specify --format and, for custom tables, --columns")


def _feature(
    seqid: str, start: object, end: object, strand: str, type_: str, source: str,
    attributes: Mapping[str, object], score: object = ".", phase: object = ".", *, zero_based: bool = False,
) -> Feature:
    raw_start, raw_end = int(start), int(end)
    if zero_based:
        raw_start += 1
    if raw_start > raw_end:
        raw_start, raw_end = raw_end, raw_start
        strand = "-" if strand in {".", "?", ""} else strand
    return Feature(seqid, raw_start, raw_end, strand or ".", type_, source, str(score), str(phase), dict(attributes), source)


def convert_tabular(
    path: str | Path,
    fmt: str,
    *,
    feature_type: str = "region",
    source: str | None = None,
    coordinate_target: str = "subject",
    columns: Mapping[str, int] | None = None,
    delimiter: str = "\t",
    zero_based: bool = False,
    skip_header: bool = False,
) -> tuple[list[Feature], str, float]:
    if fmt == "auto":
        fmt, confidence = detect_tabular_format(path)
    else:
        confidence = 1.0
    fmt = fmt.lower()
    source = source or fmt
    features: list[Feature] = []

    if fmt in {"abricate", "amrfinder"}:
        with open_text(path) as handle:
            expected = ("SEQUENCE", "START", "END") if fmt == "abricate" else ("Contig id", "Start", "Stop")
            header_fields = None
            for raw in handle:
                candidate = raw.rstrip("\r\n").lstrip("#").split("\t")
                if all(name in candidate for name in expected):
                    header_fields = candidate
                    break
            if header_fields is None:
                raise ParseError(f"Could not find the {fmt} header")
            reader = csv.DictReader(handle, fieldnames=header_fields, delimiter="\t")
            for index, row in enumerate(reader, 1):
                if fmt == "abricate":
                    attrs = {
                        "ID": row.get("GENE") or f"abricate:{index}", "Name": row.get("GENE") or "unknown",
                        "accession": row.get("ACCESSION", ""), "database": row.get("DATABASE", ""),
                        "identity": row.get("%IDENTITY", ""), "coverage": row.get("%COVERAGE", ""),
                        "product": row.get("PRODUCT", ""), "resistance": row.get("RESISTANCE", ""),
                    }
                    features.append(_feature(row.get("SEQUENCE", "unknown"), row["START"], row["END"], row.get("STRAND", "."), feature_type, source, attrs))
                else:
                    attrs = {
                        "ID": row.get("Protein id") or f"amrfinder:{index}",
                        "Name": row.get("Element symbol") or row.get("Element name") or "unknown",
                        "element_name": row.get("Element name", ""), "class": row.get("Class", ""),
                        "subclass": row.get("Subclass", ""), "method": row.get("Method", ""),
                        "identity": row.get("% Identity to reference", ""),
                        "coverage": row.get("% Coverage of reference", ""),
                    }
                    features.append(_feature(row.get("Contig id", "unknown"), row["Start"], row["Stop"], row.get("Strand", "."), feature_type, source, attrs))
        return features, fmt, confidence

    if fmt == "genemark":
        # GeneMark reports are space-aligned with an optional "Sequence: <name>" preamble and
        # blank-line-delimited groups of alternative ORFs. Delegate to the canonical parser so
        # conversion and comparison produce identical features; GeneMark output is always CDS.
        return _parse_genemark_table(path, source), fmt, confidence

    with open_text(path) as handle:
        header_skipped = False
        for line_number, raw in enumerate(handle, 1):
            if not raw.strip() or raw.startswith("#"):
                continue
            if skip_header and not header_skipped:
                header_skipped = True
                continue
            fields = raw.rstrip("\r\n").split(delimiter) if fmt != "nhmmer" else raw.split(maxsplit=18)
            try:
                if fmt in {"blast", "diamond", "mmseqs"}:
                    if len(fields) < 12:
                        raise ParseError(f"Line {line_number}: expected at least 12 BLAST tabular columns")
                    if coordinate_target == "query":
                        seqid, raw_start, raw_end, target = fields[0], fields[6], fields[7], fields[1]
                        target_start, target_end = fields[8], fields[9]
                    else:
                        seqid, raw_start, raw_end, target = fields[1], fields[8], fields[9], fields[0]
                        target_start, target_end = fields[6], fields[7]
                    strand = "+" if int(raw_start) <= int(raw_end) else "-"
                    target_strand = "+" if int(target_start) <= int(target_end) else "-"
                    attrs = {"ID": f"{fmt}:{line_number}", "Target": f"{target} {min(int(target_start), int(target_end))} {max(int(target_start), int(target_end))} {target_strand}", "identity": fields[2], "evalue": fields[10], "bitscore": fields[11]}
                    features.append(_feature(seqid, raw_start, raw_end, strand, feature_type, source, attrs, fields[11]))
                elif fmt == "bed":
                    if len(fields) < 3:
                        raise ParseError(f"Line {line_number}: BED requires at least 3 columns")
                    strand = fields[5] if len(fields) > 5 else "."
                    attrs = {"ID": fields[3] if len(fields) > 3 and fields[3] else f"bed:{line_number}"}
                    score = fields[4] if len(fields) > 4 else "."
                    features.append(_feature(fields[0], fields[1], fields[2], strand, feature_type, source, attrs, score, zero_based=True))
                elif fmt == "nhmmer":
                    if len(fields) < 15:
                        raise ParseError(f"Line {line_number}: expected nhmmer --tblout columns")
                    attrs = {"ID": f"nhmmer:{line_number}", "Name": fields[2], "evalue": fields[12], "bias": fields[14]}
                    features.append(_feature(fields[0], fields[6], fields[7], fields[11], feature_type, source, attrs, fields[13]))
                elif fmt == "generic":
                    if not columns or not {"seqid", "start", "end"}.issubset(columns):
                        raise ParseError("Generic conversion requires seqid, start, and end column mappings")
                    def value(name: str, default: str = "") -> str:
                        position = columns.get(name)
                        return fields[position - 1] if position and position <= len(fields) else default
                    attributes = {"ID": value("id", f"generic:{line_number}")}
                    features.append(_feature(value("seqid"), value("start"), value("end"), value("strand", "."), value("type", feature_type), value("source", source), attributes, value("score", "."), value("phase", "."), zero_based=zero_based))
                else:
                    raise ParseError(f"Unsupported format {fmt!r}")
            except (KeyError, IndexError, ValueError) as exc:
                raise ParseError(f"Line {line_number}: cannot parse {fmt} record: {exc}") from exc
    return features, fmt, confidence
