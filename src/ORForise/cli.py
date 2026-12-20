"""Unified command line interface for all supported ORForise workflows."""

from __future__ import annotations

import argparse
import csv
import glob
import json
import sys
import tempfile
from dataclasses import asdict
from pathlib import Path
from typing import Iterable

from . import __version__
from .adapters import TABULAR_FORMATS, TOOL_CAPABILITIES, comparison_units, convert_tabular, read_tool_annotation, resolve_tool
from .composition import add_annotations, intersect_annotations
from .io import ParseError, read_fasta, read_gff3, write_gff3
from .matching import MatchPolicy
from .model import Feature, make_self_contained, parse_attributes, stable_feature_ids
from .reporting import compare_by_contig, file_sha256, write_comparison_report
from .validation import validate_features, validate_sequences


def _types(value: str) -> tuple[str, ...]:
    result = tuple(item.strip() for item in value.split(",") if item.strip())
    if not result:
        raise argparse.ArgumentTypeError("At least one feature type is required")
    return result


def _columns(value: str) -> dict[str, int]:
    result: dict[str, int] = {}
    try:
        for field in value.split(","):
            name, index = field.split("=", 1)
            result[name.strip().lower()] = int(index)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("Use NAME=1,NAME=2 with one-based columns") from exc
    if any(index < 1 for index in result.values()):
        raise argparse.ArgumentTypeError("Column indices are one-based and must be positive")
    return result


def _fraction(value: str) -> float:
    number = float(value)
    if number > 1:
        number /= 100
    if not 0 <= number <= 1:
        raise argparse.ArgumentTypeError("Coverage must be a fraction 0-1 or percent 0-100")
    return number


def _nonnegative_int(value: str) -> int:
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("Value must be non-negative")
    return number


def _positive_int(value: str) -> int:
    number = int(value)
    if number < 1:
        raise argparse.ArgumentTypeError("Value must be positive")
    return number


def _policy_from_args(args: argparse.Namespace) -> MatchPolicy:
    return MatchPolicy(
        mode=args.match_mode,
        threshold=args.coverage,
        min_overlap=args.min_overlap,
        strand=args.strand_policy,
        frame=args.frame_policy,
        feature_type=args.type_policy,
        assignment=args.assignment,
    )


def _add_policy_arguments(parser: argparse.ArgumentParser, *, assignment: str = "many") -> None:
    parser.add_argument("--match-mode", choices=("exact", "nucleotide", "reference", "reciprocal", "jaccard"), default="reference")
    parser.add_argument("--coverage", "-cov", type=_fraction, default=0.75, help="Threshold as fraction or percent (default: 0.75)")
    parser.add_argument("--min-overlap", type=_nonnegative_int, default=1, help="Minimum overlap in nucleotides")
    parser.add_argument("--strand-policy", choices=("require", "ignore"), default="require")
    parser.add_argument("--frame-policy", choices=("require", "ignore"), default="require", help="Use 'ignore' for non-CDS features")
    parser.add_argument("--type-policy", choices=("require", "ignore"), default="ignore")
    parser.add_argument("--assignment", choices=("many", "one-to-one"), default=assignment)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="orforise", description="Compare, validate, convert, and compose genome annotations")
    parser.add_argument("--version", action="version", version=f"ORForise {__version__}")
    subparsers = parser.add_subparsers(dest="command", required=True)

    compare = subparsers.add_parser("compare", help="Compare one prediction set with a reference")
    compare.add_argument("-dna", "--genome", dest="genome_dna", required=True)
    compare.add_argument("-ref", "--reference", dest="reference_annotation", required=True)
    compare.add_argument("-t", "--tool", required=True)
    compare.add_argument("-tp", "--prediction", dest="tool_prediction", required=True)
    compare.add_argument("-o", "--output", dest="outdir", required=True)
    compare.add_argument("-n", "--name", dest="outname", help="Optional report subdirectory name")
    compare.add_argument("-rt", "--reference-tool", default="GFF")
    compare.add_argument("-gene_ident", "--types", type=_types, default=("CDS",))
    compare.add_argument("--short-orf-length", type=_positive_int, default=100, help="Features shorter than this are short (default: 100 nt)")
    compare.add_argument("--translation-table", type=int, choices=(1, 4, 11), default=11)
    compare.add_argument("--output-format", choices=("tsv", "json", "both"), default="both")
    compare.add_argument("--strict", action=argparse.BooleanOptionalAction, default=True)
    compare.add_argument("--dry-run", action="store_true")
    compare.add_argument("-v", "--verbose", action="store_true")
    _add_policy_arguments(compare)

    aggregate = subparsers.add_parser("aggregate", help="Compare the union of multiple prediction sets")
    aggregate.add_argument("-dna", "--genome", dest="genome_dna", required=True)
    aggregate.add_argument("-ref", "--reference", dest="reference_annotation", required=True)
    aggregate.add_argument("-t", "--tools", required=True, help="Comma-separated tool names")
    aggregate.add_argument("-tp", "--predictions", dest="tool_predictions", required=True, help="Comma-separated paths in tool order")
    aggregate.add_argument("-o", "--output", dest="outdir", required=True)
    aggregate.add_argument("-n", "--name", dest="outname", help="Optional report subdirectory name")
    aggregate.add_argument("-rt", "--reference-tool", default="GFF")
    aggregate.add_argument("-gene_ident", "--types", type=_types, default=("CDS",))
    aggregate.add_argument("--short-orf-length", type=_positive_int, default=100)
    aggregate.add_argument("--translation-table", type=int, choices=(1, 4, 11), default=11)
    aggregate.add_argument("--output-format", choices=("tsv", "json", "both"), default="both")
    aggregate.add_argument("--strict", action=argparse.BooleanOptionalAction, default=True)
    aggregate.add_argument("--dry-run", action="store_true")
    aggregate.add_argument("-v", "--verbose", action="store_true")
    _add_policy_arguments(aggregate)

    convert = subparsers.add_parser("convert", help="Convert a tabular annotation to validated GFF3")
    convert.add_argument("-i", "--input", dest="input_annotation", action="append", required=True, help="Input path; repeat or use comma-separated paths with --batch")
    convert.add_argument("-fmt", "--format", choices=TABULAR_FORMATS, default="auto")
    convert.add_argument("-o", "--output", required=True, help="Output .gff3[.gz] path or '-' for stdout")
    convert.add_argument("-dna", "--genome", dest="genome_dna")
    convert.add_argument("-gi", "--feature-type", default="region")
    convert.add_argument("--source")
    convert.add_argument("--coordinate-target", choices=("query", "subject"), default="subject", help="Coordinate side for BLAST-like formats")
    convert.add_argument("--columns", type=_columns, help="Generic mapping, e.g. seqid=1,start=2,end=3,strand=4")
    convert.add_argument("--delimiter", default="\t")
    convert.add_argument("--skip-header", action="store_true", help="Skip the first non-comment record (generic/BED input)")
    convert.add_argument("--zero-based", action="store_true", help="Generic input is zero-based half-open")
    convert.add_argument("--batch", action="store_true", help="Convert multiple inputs; OUTPUT is a directory")
    convert.add_argument("--strict", action=argparse.BooleanOptionalAction, default=True)
    convert.add_argument("--dry-run", action="store_true")

    add = subparsers.add_parser("add", help="Add non-redundant features to a reference GFF3")
    add.add_argument("-ref", "--reference", dest="reference_annotation", required=True)
    add.add_argument("-add", "--additional", dest="additional_annotation", required=True, help="Comma-separated paths")
    add.add_argument("-at", "--additional-tools", dest="additional_tool", required=True, help="Comma-separated tool names")
    add.add_argument("-o", "--output", dest="output_file", required=True)
    add.add_argument("-dna", "--genome", dest="genome_dna")
    add.add_argument("-rt", "--reference-tool", default="GFF")
    add.add_argument("--types", "--gene_ident", type=_types, default=("CDS",))
    add.add_argument("--maximum-overlap", "--max-overlap", type=_nonnegative_int, default=50, help="Suppress additional-only features overlapping a reference by more than this many nt")
    add.add_argument("--overlap-strand-policy", choices=("same", "any"), default="same", help="Apply the admission overlap threshold to same-strand features, or to either strand")
    add.add_argument("--allow-shorter-alternative-frames", action="store_true", help="Also retain a supplementary ORF that overlaps a longer reference feature but is in a different known strand/frame")
    add.add_argument("--annotate", action=argparse.BooleanOptionalAction, default=True)
    add.add_argument("--report", help="JSON composition report (default: OUTPUT.report.json)")
    add.add_argument("--strict", action=argparse.BooleanOptionalAction, default=True)
    add.add_argument("--dry-run", action="store_true")
    _add_policy_arguments(add)

    intersect = subparsers.add_parser("intersect", help="Retain reference features supported by an additional annotation")
    intersect.add_argument("-ref", "--reference", dest="reference_annotation", required=True)
    intersect.add_argument("-add", "--additional", dest="additional_annotation", required=True)
    intersect.add_argument("-at", "--additional-tool", dest="additional_tool", required=True)
    intersect.add_argument("-o", "--output", dest="output_file", required=True)
    intersect.add_argument("-dna", "--genome", dest="genome_dna")
    intersect.add_argument("-rt", "--reference-tool", default="GFF")
    intersect.add_argument("-gi", "--types", type=_types, default=("CDS",))
    intersect.add_argument("--report", help="JSON discordance report (default: OUTPUT.report.json)")
    intersect.add_argument("--strict", action=argparse.BooleanOptionalAction, default=True)
    intersect.add_argument("--dry-run", action="store_true")
    _add_policy_arguments(intersect)

    validate = subparsers.add_parser("validate", help="Validate GFF3 syntax, IDs, phase, parents, and optional FASTA bounds")
    validate.add_argument("gff")
    validate.add_argument("-dna", "--genome", dest="genome_dna")
    validate.add_argument("--json", dest="json_output")
    validate.add_argument("--warnings-as-errors", action="store_true")

    tools = subparsers.add_parser("tools", help="List adapters and optionally test an input")
    tools.add_argument("--check", metavar="PATH")
    tools.add_argument("--tool", default="GFF")
    tools.add_argument("--json", action="store_true")
    tools.add_argument("--types", type=_types, default=("CDS",))
    return parser


def _print_dry_run(command: str, **counts: object) -> None:
    print(json.dumps({"status": "ready", "command": command, **counts}, indent=2, sort_keys=True))


def _ensure_parent(path: str | Path) -> None:
    if str(path) != "-":
        Path(path).parent.mkdir(parents=True, exist_ok=True)


def _warn_issues(issues: list[object], strict: bool) -> None:
    if issues and not strict:
        print(f"orforise: continuing with {len(issues)} validation issue(s) because --no-strict was used", file=sys.stderr)
        for issue in issues[:20]:
            print(f"  {issue}", file=sys.stderr)


def _write_manifest(path: str | Path, command: str, inputs: dict[str, str], **settings: object) -> None:
    def portable_path(value: str) -> str:
        candidate = Path(value)
        return candidate.as_posix() if not candidate.is_absolute() else candidate.name

    manifest = {
        "orforise_version": __version__, "command": command, "coordinate_convention": "one-based closed",
        "argv": [Path(value).name if Path(value).is_absolute() else value for value in sys.argv],
        "settings": settings,
        "inputs": {
            role: {"path": portable_path(value), "sha256": file_sha256(value)}
            for role, value in inputs.items() if value != "-" and Path(value).is_file()
        },
    }
    target = Path(path)
    _ensure_parent(target)
    with open(target, "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True); handle.write("\n")


def _feature_from_row(row: str) -> Feature:
    fields = row.split("\t")
    return Feature(fields[0], int(fields[3]), int(fields[4]), fields[6], fields[2], fields[1], fields[5], fields[7], parse_attributes(fields[8]))


def _write_conflicts(report_path: Path, conflicts: list[dict[str, object]]) -> None:
    tsv_path = report_path.with_suffix(".tsv")
    keys = sorted({key for conflict in conflicts for key in conflict}) or ["status"]
    with open(tsv_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys, delimiter="\t")
        writer.writeheader()
        writer.writerows(conflicts)


def _comparison(args: argparse.Namespace, aggregate: bool = False) -> None:
    sequences = read_fasta(args.genome_dna)
    references = comparison_units(read_tool_annotation(args.reference_annotation, args.reference_tool, args.types, strict=args.strict))
    predictions: list[Feature] = []
    input_paths: dict[str, str] = {"genome": args.genome_dna, "reference": args.reference_annotation}
    if aggregate:
        tools = [item.strip() for item in args.tools.split(",") if item.strip()]
        paths = [item.strip() for item in args.tool_predictions.split(",") if item.strip()]
        if len(tools) != len(paths):
            raise ValueError(f"Received {len(tools)} tools but {len(paths)} prediction files")
        for index, (tool, path) in enumerate(zip(tools, paths), 1):
            predictions.extend(comparison_units(read_tool_annotation(path, tool, args.types, strict=args.strict)))
            try:
                tool_label = resolve_tool(tool).name
            except ValueError:
                tool_label = tool.strip()
            input_paths[f"prediction_{index}_{tool_label}"] = path
    else:
        predictions = comparison_units(read_tool_annotation(args.tool_prediction, args.tool, args.types, strict=args.strict))
        input_paths["prediction"] = args.tool_prediction
    issues = [
        *validate_sequences(sequences),
        *validate_features(references, sequences, check_parents=False),
        *validate_features(predictions, sequences, check_parents=False),
    ]
    if args.strict and any(issue.severity == "error" for issue in issues):
        raise ValueError("Input validation failed:\n" + "\n".join(str(issue) for issue in issues[:20]))
    _warn_issues(issues, args.strict)
    policy = _policy_from_args(args)
    comparisons = compare_by_contig(references, predictions, sequences, policy, args.short_orf_length, args.translation_table)
    if args.dry_run:
        _print_dry_run("aggregate" if aggregate else "compare", references=len(references), predictions=len(predictions), contigs=len(comparisons), validation_issues=len(issues))
        return
    output_dir = Path(args.outdir) / args.outname if args.outname else Path(args.outdir)
    write_comparison_report(comparisons, output_dir, sequences=sequences, policy=policy, inputs=input_paths, command=sys.argv, output_format=args.output_format, short_orf_length=args.short_orf_length, translation_table=args.translation_table)
    print(f"Wrote comparison report to {output_dir.resolve()}")


def _convert(args: argparse.Namespace) -> None:
    raw_inputs = [item.strip() for value in args.input_annotation for item in value.split(",") if item.strip()]
    inputs: list[str] = []
    for value in raw_inputs:
        matches = sorted(glob.glob(value)) if any(char in value for char in "*?[") else [value]
        if not matches:
            raise ValueError(f"Batch pattern matched no files: {value}")
        inputs.extend(matches)
    if len(inputs) > 1 and not args.batch:
        raise ValueError("Multiple inputs require --batch")
    if args.batch and args.output == "-":
        raise ValueError("Batch conversion cannot write multiple files to stdout")
    if args.batch and not args.dry_run:
        Path(args.output).mkdir(parents=True, exist_ok=True)
    sequences = read_fasta(args.genome_dna) if args.genome_dna else None
    summaries: list[dict[str, object]] = []
    for input_path in inputs:
        parse_path = input_path
        temporary_path: str | None = None
        if input_path == "-" and args.format == "auto":
            with tempfile.NamedTemporaryFile("w", encoding="utf-8", delete=False) as temporary:
                temporary.write(sys.stdin.read())
                parse_path = temporary.name
                temporary_path = temporary.name
        try:
            features, detected, confidence = convert_tabular(
                parse_path, args.format, feature_type=args.feature_type, source=args.source,
                coordinate_target=args.coordinate_target, columns=args.columns, delimiter=args.delimiter,
                zero_based=args.zero_based, skip_header=args.skip_header,
            )
        finally:
            if temporary_path:
                Path(temporary_path).unlink(missing_ok=True)
        features = stable_feature_ids(features, prefix=f"orforise-{detected}")
        issues = [*(validate_sequences(sequences) if sequences else []), *validate_features(features, sequences)]
        if args.strict and any(issue.severity == "error" for issue in issues):
            raise ValueError("Converted features failed validation:\n" + "\n".join(str(issue) for issue in issues[:20]))
        _warn_issues(issues, args.strict)
        output = args.output
        if args.batch:
            name = Path(input_path).name
            if name.endswith(".gz"): name = name[:-3]
            output = str(Path(args.output) / f"{Path(name).stem}.gff3")
        summaries.append({"input": input_path, "output": output, "detected_format": detected, "detection_confidence": confidence, "features": len(features), "validation_issues": len(issues)})
        if not args.dry_run:
            _ensure_parent(output)
            write_gff3(features, output, directives=(f"# ORForise convert; format={detected}; confidence={confidence:.2f}",))
            if output != "-":
                _write_manifest(f"{output}.manifest.json", "convert", {"annotation": input_path, **({"genome": args.genome_dna} if args.genome_dna else {})}, input_format=detected, detection_confidence=confidence, feature_type=args.feature_type, coordinate_target=args.coordinate_target, zero_based=args.zero_based, skip_header=args.skip_header)
                print(f"Wrote {len(features)} features to {Path(output).resolve()}")
    if args.dry_run:
        print(json.dumps({"status": "ready", "command": "convert", "files": summaries}, indent=2, sort_keys=True))


def _add(args: argparse.Namespace) -> None:
    if args.output_file == "-":
        raise ValueError("Add output requires a file path because audit sidecars are mandatory")
    paths = [item.strip() for item in args.additional_annotation.split(",") if item.strip()]
    tools = [item.strip() for item in args.additional_tool.split(",") if item.strip()]
    if len(paths) != len(tools):
        raise ValueError(f"Received {len(tools)} tools but {len(paths)} additional files")
    references = read_tool_annotation(args.reference_annotation, args.reference_tool, args.types, strict=args.strict)
    additions: dict[str, list[Feature]] = {}
    for tool, path in zip(tools, paths):
        additions.setdefault(tool, []).extend(
            read_tool_annotation(path, tool, args.types, strict=args.strict)
        )
    sequences = read_fasta(args.genome_dna) if args.genome_dna else None
    input_issues = [
        *(validate_sequences(sequences) if sequences else []),
        *validate_features(references, sequences, check_parents=False),
        *(issue for features in additions.values() for issue in validate_features(features, sequences, check_parents=False)),
    ]
    if args.strict and any(issue.severity == "error" for issue in input_issues):
        raise ValueError("Input validation failed:\n" + "\n".join(str(issue) for issue in input_issues[:20]))
    output, report = add_annotations(
        references, additions, support_policy=_policy_from_args(args),
        maximum_allowed_overlap=args.maximum_overlap,
        overlap_strand_policy=args.overlap_strand_policy,
        mark_support=args.annotate,
        allow_shorter_alternative_frames=args.allow_shorter_alternative_frames,
    )
    issues = [*input_issues, *validate_features(output, sequences)]
    if args.strict and any(issue.severity == "error" for issue in issues):
        raise ValueError("Composed GFF3 failed validation:\n" + "\n".join(str(issue) for issue in issues[:20]))
    _warn_issues(issues, args.strict)
    if args.dry_run:
        _print_dry_run("add", **asdict(report), validation_issues=len(issues))
        return
    _ensure_parent(args.output_file)
    write_gff3(output, args.output_file, directives=("# ORForise add",))
    report_path = Path(args.report or f"{args.output_file}.report.json")
    _ensure_parent(report_path)
    with open(report_path, "w", encoding="utf-8") as handle:
        json.dump(asdict(report), handle, indent=2, sort_keys=True); handle.write("\n")
    _write_conflicts(report_path, report.conflicts)
    _write_manifest(
        f"{args.output_file}.manifest.json", "add",
        {"reference": args.reference_annotation, **{f"additional_{i + 1}": path for i, path in enumerate(paths)}, **({"genome": args.genome_dna} if args.genome_dna else {})},
        match_policy=asdict(_policy_from_args(args)), maximum_allowed_overlap=args.maximum_overlap,
        overlap_strand_policy=args.overlap_strand_policy,
        allow_shorter_alternative_frames=args.allow_shorter_alternative_frames,
        feature_types=args.types,
    )
    print(f"Wrote {len(output)} features to {Path(args.output_file).resolve()}")


def _intersect(args: argparse.Namespace) -> None:
    if args.output_file == "-":
        raise ValueError("Intersection output requires a file path because discordance sidecars are mandatory")
    refs = read_tool_annotation(args.reference_annotation, args.reference_tool, args.types, strict=args.strict)
    adds = read_tool_annotation(args.additional_annotation, args.additional_tool, args.types, strict=args.strict)
    sequences = read_fasta(args.genome_dna) if args.genome_dna else None
    input_issues = [
        *(validate_sequences(sequences) if sequences else []),
        *validate_features(refs, sequences, check_parents=False),
        *validate_features(adds, sequences, check_parents=False),
    ]
    if args.strict and any(issue.severity == "error" for issue in input_issues):
        raise ValueError("Input validation failed:\n" + "\n".join(str(issue) for issue in input_issues[:20]))
    try:
        additional_tool_label = resolve_tool(args.additional_tool).name
    except ValueError:
        # Standards-valid GFF3 from an unlisted predictor is supported by the
        # generic adapter; retain the supplied name in provenance.
        additional_tool_label = args.additional_tool.strip()
    output, report = intersect_annotations(refs, adds, policy=_policy_from_args(args), additional_tool=additional_tool_label)
    issues = [*input_issues, *validate_features(output, sequences)]
    if args.strict and any(issue.severity == "error" for issue in issues):
        raise ValueError("Intersection GFF3 failed validation:\n" + "\n".join(str(issue) for issue in issues[:20]))
    _warn_issues(issues, args.strict)
    if args.dry_run:
        _print_dry_run("intersect", **asdict(report), validation_issues=len(issues))
        return
    _ensure_parent(args.output_file)
    write_gff3(output, args.output_file, directives=("# ORForise intersect",))
    report_path = Path(args.report or f"{args.output_file}.report.json")
    _ensure_parent(report_path)
    with open(report_path, "w", encoding="utf-8") as handle:
        json.dump(asdict(report), handle, indent=2, sort_keys=True); handle.write("\n")
    _write_conflicts(report_path, report.conflicts)
    _write_manifest(f"{args.output_file}.manifest.json", "intersect", {"reference": args.reference_annotation, "additional": args.additional_annotation, **({"genome": args.genome_dna} if args.genome_dna else {})}, match_policy=asdict(_policy_from_args(args)), feature_types=args.types)
    stem = Path(args.output_file)
    if stem.suffix in {".gff", ".gff3", ".gz"}:
        stem = stem.with_suffix("")
    only_reference = [_feature_from_row(str(c["feature"])) for c in report.conflicts if c["status"] == "only_in_reference"]
    only_additional = [_feature_from_row(str(c["feature"])) for c in report.conflicts if c["status"] == "only_in_additional"]
    mismatches = [
        _feature_from_row(str(c[key]))
        for c in report.conflicts if c["status"] == "mismatch"
        for key in ("reference_feature", "additional_feature")
    ]
    write_gff3(make_self_contained(stable_feature_ids(only_reference, "orforise-only-ref")), f"{stem}.only_in_reference.gff3")
    write_gff3(make_self_contained(stable_feature_ids(only_additional, "orforise-only-add")), f"{stem}.only_in_additional.gff3")
    write_gff3(make_self_contained(stable_feature_ids(mismatches, "orforise-mismatch")), f"{stem}.mismatches.gff3")
    print(f"Wrote {len(output)} intersecting features to {Path(args.output_file).resolve()}")


def _validate(args: argparse.Namespace) -> None:
    features = read_gff3(args.gff, strict=True)
    sequences = read_fasta(args.genome_dna) if args.genome_dna else None
    issues = [*(validate_sequences(sequences) if sequences else []), *validate_features(features, sequences)]
    result = {"features": len(features), "errors": sum(i.severity == "error" for i in issues), "warnings": sum(i.severity == "warning" for i in issues), "issues": [asdict(issue) for issue in issues]}
    if args.json_output:
        with open(args.json_output, "w", encoding="utf-8") as handle:
            json.dump(result, handle, indent=2, sort_keys=True); handle.write("\n")
    else:
        for issue in issues:
            print(issue)
        print(f"Validated {len(features)} features: {result['errors']} error(s), {result['warnings']} warning(s)")
    if result["errors"] or (args.warnings_as_errors and result["warnings"]):
        raise SystemExit(3)


def _tools(args: argparse.Namespace) -> None:
    rows = [asdict(value) for value in sorted(TOOL_CAPABILITIES.values(), key=lambda item: item.name.lower())]
    check: dict[str, object] | None = None
    if args.check:
        features = read_tool_annotation(args.check, args.tool, args.types)
        try:
            checked_tool_name = resolve_tool(args.tool).name
        except ValueError:
            checked_tool_name = args.tool.strip()
        check = {"tool": checked_tool_name, "path": args.check, "status": "usable", "features": len(features), "seqids": len({f.seqid for f in features})}
    if args.json:
        print(json.dumps({"tools": rows, "check": check}, indent=2, sort_keys=True))
        return
    print("TOOL\tSTATUS\tINPUT FORMATS\tALIASES\tNOTES")
    for row in rows:
        print(f"{row['name']}\t{row['status']}\t{','.join(row['input_formats'])}\t{','.join(row['aliases']) or '-'}\t{row['note'] or '-'}")
    if check:
        print(f"\nConformance check: {check['status']} ({check['features']} features across {check['seqids']} seqids)")


def main(argv: Iterable[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(list(argv) if argv is not None else None)
    try:
        if args.command == "compare": _comparison(args)
        elif args.command == "aggregate": _comparison(args, aggregate=True)
        elif args.command == "convert": _convert(args)
        elif args.command == "add": _add(args)
        elif args.command == "intersect": _intersect(args)
        elif args.command == "validate": _validate(args)
        elif args.command == "tools": _tools(args)
        return 0
    except FileNotFoundError as exc:
        parser.exit(4, f"orforise: input file not found: {exc.filename}\n")
    except OSError as exc:
        parser.exit(4, f"orforise: file operation failed: {exc}\n")
    except (ParseError, ValueError) as exc:
        parser.exit(3, f"orforise: {exc}\n")
    return 3


if __name__ == "__main__":
    raise SystemExit(main())
