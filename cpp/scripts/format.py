#!/usr/bin/env python3
"""Check or fix the formatting of the C++ port, as DuckDB's scripts/format.py does for its tree.

clang-format 11.0.1 exactly, the version DuckDB pins: other versions format some constructs
differently, so a check run with one would fail a tree formatted with another. The version is
checked before anything is formatted. Third-party headers are left alone.

    python3 scripts/format.py --check --clang-format .cache/format-venv/bin/clang-format
    python3 scripts/format.py --fix   --clang-format .cache/format-venv/bin/clang-format
"""

from __future__ import annotations

import argparse
import difflib
import pathlib
import subprocess
import sys

REQUIRED_VERSION = "11.0.1"
ROOT = pathlib.Path(__file__).resolve().parent.parent
FORMATTED_DIRECTORIES = ("src", "test")
EXTENSIONS = (".cpp", ".hpp")


def sources() -> list[pathlib.Path]:
    return sorted(
        path
        for directory in FORMATTED_DIRECTORIES
        for path in (ROOT / directory).rglob("*")
        if path.suffix in EXTENSIONS
    )


def formatted(clang_format: str, path: pathlib.Path) -> str:
    return subprocess.run(
        [clang_format, "--sort-includes=0", "-style=file", str(path)],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    ).stdout


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true", help="report files that need formatting")
    mode.add_argument("--fix", action="store_true", help="format files in place")
    parser.add_argument("--clang-format", default="clang-format", help="the clang-format binary")
    args = parser.parse_args()

    version = subprocess.run(
        [args.clang_format, "--version"], check=True, capture_output=True, text=True
    ).stdout
    if f"version {REQUIRED_VERSION}" not in version:
        print(f"clang-format {REQUIRED_VERSION} is required, found: {version.strip()}", file=sys.stderr)
        return 2

    unformatted = []
    for path in sources():
        original = path.read_text()
        result = formatted(args.clang_format, path)
        if result == original:
            continue
        unformatted.append(path)
        if args.fix:
            path.write_text(result)
        else:
            sys.stdout.writelines(
                difflib.unified_diff(
                    original.splitlines(keepends=True),
                    result.splitlines(keepends=True),
                    fromfile=str(path.relative_to(ROOT)),
                    tofile=f"{path.relative_to(ROOT)} (formatted)",
                )
            )

    verb = "reformatted" if args.fix else "need formatting"
    print(f"{len(unformatted)} of {len(sources())} files {verb}")
    return 1 if (unformatted and args.check) else 0


if __name__ == "__main__":
    sys.exit(main())
