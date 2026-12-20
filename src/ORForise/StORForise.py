"""Compare StORF predictions with a FASTA file of missed reference genes."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

if __package__ in (None, ""):  # allow direct script execution: make the package importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ORForise.adapters import read_tool_annotation
from ORForise.io import ParseError, open_text, read_fasta
from ORForise.matching import MatchPolicy
from ORForise.model import Feature
from ORForise.reporting import compare_by_contig, write_comparison_report


def _missed_features(path: str, seqids: tuple[str, ...]) -> list[Feature]:
    """Read modern ORForise and historical missed-gene FASTA headers.

    Modern reports use ``seqid|reference:start-end:strand``. Older
    StORForise inputs commonly encode coordinates as ``seqid_start_end_strand``.
    Prefer an exact known-contig prefix so contig names containing underscores
    remain unambiguous.
    """
    features: list[Feature] = []
    ordered_seqids = sorted(seqids, key=len, reverse=True)
    modern_pattern = re.compile(r"^(\d+)-(\d+):([+-])$")
    legacy_pattern = re.compile(r"^(\d+)_(\d+)_([+-])(?:_|$)")
    with open_text(path) as handle:
        for line_number, raw in enumerate(handle, 1):
            if not raw.startswith(">"):
                continue
            header = raw[1:].strip().split()[0]
            parsed: tuple[str, int, int, str] | None = None

            for seqid in ordered_seqids:
                prefix = f"{seqid}|reference:"
                if header.startswith(prefix):
                    match = modern_pattern.match(header[len(prefix):])
                    if match:
                        start, end, strand = match.groups()
                        parsed = (seqid, int(start), int(end), strand)
                    break

            if parsed is None:
                for seqid in ordered_seqids:
                    prefix = f"{seqid}_"
                    if header.startswith(prefix):
                        match = legacy_pattern.match(header[len(prefix):])
                        if match:
                            start, end, strand = match.groups()
                            parsed = (seqid, int(start), int(end), strand)
                        break

            if parsed is None:
                # Retain support for historical headers that did not begin
                # with the full contig ID, but reject ambiguous identifiers.
                matches = re.findall(r"(?:^|_)(\d+)_(\d+)_([+-])(?:_|$)", header)
                containing = [seqid for seqid in ordered_seqids if seqid in header]
                if matches and len(containing) == 1:
                    start, end, strand = matches[-1]
                    parsed = (containing[0], int(start), int(end), strand)
                elif matches and len(seqids) == 1:
                    start, end, strand = matches[-1]
                    parsed = (seqids[0], int(start), int(end), strand)

            if parsed is None:
                raise ParseError(
                    f"Missed-gene FASTA line {line_number}: cannot parse contig and coordinates from {header!r}"
                )
            seqid, start, end, strand = parsed
            features.append(
                Feature(seqid, start, end, strand, "CDS", "missed-reference", ".", "0", {"ID": [header]})
            )
    if not features:
        raise ParseError("No missed-gene FASTA headers were found")
    return features


def comparator(tool, input_to_analyse, storfs_to_find_missing, genome_to_compare, output="storforise_report"):
    sequences = read_fasta(genome_to_compare)
    references = _missed_features(input_to_analyse, tuple(sequences))
    predictions = read_tool_annotation(storfs_to_find_missing, tool, ("CDS", "StORF"))
    policy = MatchPolicy(mode="reference", threshold=0.75, strand="require", frame="require")
    comparisons = compare_by_contig(references, predictions, sequences, policy)
    write_comparison_report(
        comparisons, output, sequences=sequences, policy=policy,
        inputs={"genome": genome_to_compare, "missed_reference": input_to_analyse, "storf_predictions": storfs_to_find_missing},
        command=sys.argv,
    )
    return comparisons


def main(argv=None):
    parser = argparse.ArgumentParser(description="Evaluate whether StORF predictions recover previously missed genes")
    parser.add_argument("-t", "--tool", default="GFF")
    parser.add_argument("-i", "--input_to_analyse", required=True, help="FASTA of missed genes; headers use modern ORForise report or historical START_END_STRAND format")
    parser.add_argument("-stf", "--storfs_to_find_missing", required=True, help="StORF prediction GFF3")
    parser.add_argument("-g", "--genome_to_compare", required=True, help="Genome FASTA")
    parser.add_argument("-o", "--output", default="storforise_report")
    args = parser.parse_args(argv)
    try:
        comparator(args.tool, args.input_to_analyse, args.storfs_to_find_missing, args.genome_to_compare, args.output)
    except (OSError, ParseError, ValueError) as exc:
        parser.exit(3, f"storforise: {exc}\n")
    print(f"Wrote StORForise report to {Path(args.output).resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
