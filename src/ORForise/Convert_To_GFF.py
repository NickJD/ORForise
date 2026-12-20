"""Compatibility entry point for :command:`orforise convert`."""

import sys
from pathlib import Path

if __package__ in (None, ""):  # allow direct script execution: make the package importable
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ORForise._legacy import legacy_main

def main():
    return legacy_main("convert")

if __name__ == "__main__":
    raise SystemExit(main())
