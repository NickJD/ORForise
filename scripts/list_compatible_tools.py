#!/usr/bin/env python3
"""List declared capabilities; optionally run a real parser conformance check."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from ORForise.cli import main as orforise_main


def main():
    return orforise_main(["tools"])


if __name__ == '__main__':
    sys.exit(main())
