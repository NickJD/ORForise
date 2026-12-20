"""Legacy helper for finding missed genes overlapped by a tool prediction.

The original script used ``orderedset`` to materialise every genomic base in
both intervals. Inclusive interval arithmetic is equivalent and uses constant
memory per comparison.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re


def _coordinates_from_header(header: str) -> tuple[int, int] | None:
    """Extract START/END from modern or legacy missed-gene FASTA headers."""
    text = header.strip().lstrip(">")
    modern = re.search(r"\|reference:(\d+)-(\d+):[+-]", text)
    if modern:
        return int(modern.group(1)), int(modern.group(2))
    legacy = re.search(r"(?:^|_)(\d+)_(\d+)_([+-])(?:_|$)", text)
    if legacy:
        return int(legacy.group(1)), int(legacy.group(2))
    return None


def un_Genes(undetected_Genes, tool_ORFs):
    count = 0
    genes = []
    with open(undetected_Genes, "r", encoding="utf-8") as undetected_handle:
        for line in undetected_handle:
            if not line.startswith(">"):
                continue
            coordinates = _coordinates_from_header(line)
            if coordinates is None:
                continue
            g_start, g_stop = coordinates
            genes.append((g_start, g_stop))
            for tool_orf in tool_ORFs:
                try:
                    t_start, t_stop = (int(value) for value in tool_orf.split(",", 1))
                except (TypeError, ValueError):
                    continue
                overlap = max(0, min(t_stop, g_stop) - max(t_start, g_start) + 1)
                if overlap >= 1:
                    print(overlap)
                    print(line.rstrip())
                    count += 1
                    break
    print(
        "Number of Undetected Genes: " + str(len(genes))
        + " Number of Spoiled Undetected Genes By Tool: " + str(count)
    )
    return len(genes), count


def tool(tool, undetected_Genes):
    tool_orfs = []
    with open(tool, "r", encoding="utf-8") as input_handle:
        for line in input_handle:
            fields = line.split()
            if len(fields) >= 5 and fields[1] == "Prodigal" and fields[2] == "CDS":
                try:
                    t_start, t_stop = int(fields[3]), int(fields[4])
                except ValueError:
                    continue
                tool_orfs.append(f"{t_start},{t_stop}")
    return un_Genes(undetected_Genes, tool_orfs)


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--undetected_Genes", default="", help="Undetected genes FASTA.")
    parser.add_argument("-t", "--tool", default="", help="Tool GFF prediction file.")
    args = parser.parse_args(argv)
    if not args.undetected_Genes or not args.tool:
        parser.error("both --undetected_Genes and --tool are required")
    tool(args.tool, args.undetected_Genes)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
