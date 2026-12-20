"""Argument translation for the published executable names."""

from __future__ import annotations

import sys
from pathlib import Path

from .cli import main as unified_main


def _normalise_verbose(arguments: list[str]) -> list[str]:
    result: list[str] = []
    index = 0
    while index < len(arguments):
        value = arguments[index]
        if value in {"-v", "--verbose"} and index + 1 < len(arguments) and arguments[index + 1].lower() in {"true", "false"}:
            if arguments[index + 1].lower() == "true":
                result.append(value)
            index += 2
            continue
        result.append(value)
        index += 1
    return result


def legacy_main(command: str, argv: list[str] | None = None) -> int:
    arguments = _normalise_verbose(list(sys.argv[1:] if argv is None else argv))
    if command == "add":
        translated: list[str] = []
        index = 0
        while index < len(arguments):
            value = arguments[index]
            if value == "--olap" and index + 1 < len(arguments):
                translated.extend(("--coverage", arguments[index + 1]))
                index += 2
                continue
            if value in {"--mark-consensus", "-mc", "--meta"}:
                index += 1
                continue
            if value == "--no-consensus":
                translated.append("--no-annotate")
                index += 1
                continue
            translated.append(value)
            index += 1
        arguments = translated
    elif command == "intersect":
        translated = []
        index = 0
        while index < len(arguments):
            value = arguments[index]
            if value == "--report-discordance":
                index += 1
                continue
            if value == "--report-discordance-file" and index + 1 < len(arguments):
                translated.extend(("--report", arguments[index + 1] + ".json"))
                index += 2
                continue
            translated.append(value)
            index += 1
        arguments = translated
    elif command == "convert":
        try:
            output_index = arguments.index("-o") if "-o" in arguments else arguments.index("--output")
            input_index = arguments.index("-i") if "-i" in arguments else arguments.index("--input")
            output = Path(arguments[output_index + 1])
            if output.suffix.lower() not in {".gff", ".gff3", ".gz"}:
                if "--dry-run" not in arguments:
                    output.mkdir(parents=True, exist_ok=True)
                arguments[output_index + 1] = str(output / (Path(arguments[input_index + 1]).stem + ".gff3"))
        except (ValueError, IndexError):
            pass
    return unified_main([command, *arguments])
