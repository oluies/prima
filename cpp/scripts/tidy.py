#!/usr/bin/env python3
"""Run clang-tidy over the library sources and fail on any diagnostic.

The role DuckDB's scripts/run-clang-tidy.py plays in its `make tidy-check`: clang-tidy on every
translation unit in the compile database, in parallel, with .clang-tidy's `WarningsAsErrors: '*'`
making each diagnostic an error. Only the library is in the compile database (CMake configured
with -DCLANG_TIDY=1 leaves the tests out), so the tests and third-party headers are not checked;
MISRA.md says why.

    python3 scripts/tidy.py --build build/tidy --clang-tidy clang-tidy -j 8
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import pathlib
import platform
import subprocess
import sys


def sysroot_arguments() -> list[str]:
    """On macOS, the SDK the compiler would use: a clang-tidy that is not Apple's (the PyPI
    wheel, or Homebrew's) does not find the C++ standard library headers without it."""
    if platform.system() != "Darwin":
        return []
    sdk = subprocess.run(["xcrun", "--show-sdk-path"], check=True, capture_output=True, text=True).stdout.strip()
    return [f"--extra-arg=-isysroot{sdk}"]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--build", required=True, help="directory holding compile_commands.json")
    parser.add_argument("--clang-tidy", default="clang-tidy", help="the clang-tidy binary")
    parser.add_argument("-j", type=int, default=1, help="parallel jobs")
    args = parser.parse_args()

    database = pathlib.Path(args.build) / "compile_commands.json"
    files = sorted({entry["file"] for entry in json.loads(database.read_text())})
    if not files:
        print(f"no translation units in {database}", file=sys.stderr)
        return 2

    extra = sysroot_arguments()

    def tidy(path: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [args.clang_tidy, "-p", args.build, "--quiet", *extra, path],
            capture_output=True,
            text=True,
        )

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.j)) as pool:
        results = list(pool.map(tidy, files))

    failed = [
        (f, r)
        for f, r in zip(files, results)
        if r.returncode != 0 or "warning:" in r.stdout or "error:" in r.stdout
    ]
    for path, result in failed:
        sys.stdout.write(result.stdout)
        sys.stderr.write(result.stderr)
    print(f"clang-tidy: {len(files) - len(failed)} of {len(files)} translation units clean")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
