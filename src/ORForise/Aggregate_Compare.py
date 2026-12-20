"""Compatibility entry point for :command:`orforise aggregate`."""

import sys
from pathlib import Path

if __package__ in (None, ""):  # allow direct script execution: make the package importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ORForise._legacy import legacy_main

def comparator(options):
    argv = ["-dna", options.genome_dna, "-ref", options.reference_annotation, "-t", options.tools,
            "-tp", options.tool_predictions, "-o", options.outdir]
    if getattr(options, "outname", None): argv.extend(("-n", options.outname))
    if getattr(options, "reference_tool", None): argv.extend(("-rt", options.reference_tool))
    if getattr(options, "verbose", False): argv.append("-v")
    return legacy_main("aggregate", argv)

def main():
    return legacy_main("aggregate")

if __name__ == "__main__":
    raise SystemExit(main())
