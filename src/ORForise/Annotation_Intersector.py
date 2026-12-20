"""Compatibility entry point for :command:`orforise intersect`."""

import sys
from pathlib import Path

if __package__ in (None, ""):  # allow direct script execution: make the package importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ORForise._legacy import legacy_main

def comparator(options):
    argv = ["-ref", options.reference_annotation, "-at", options.additional_tool,
            "-add", options.additional_annotation, "-o", options.output_file]
    if getattr(options, "genome_DNA", None): argv.extend(("-dna", options.genome_DNA))
    if getattr(options, "reference_tool", None): argv.extend(("-rt", options.reference_tool))
    if getattr(options, "gene_ident", None): argv.extend(("-gi", options.gene_ident))
    if hasattr(options, "coverage"): argv.extend(("--coverage", str(options.coverage)))
    return legacy_main("intersect", argv)

def main():
    return legacy_main("intersect")

if __name__ == "__main__":
    raise SystemExit(main())
