"""Time one solve in every implementation, and write what site/benchmarks.html shows.

    uv run bench/run.py [--rounds N] [--out site/benchmarks.json]

Each implementation solves TIMES demo12 as it stands, without presolve, for exactly 30,000
iterations, so all do the same arithmetic: the script stops if one ends on other bits. Its
README says what is needed to build them, and how the numbers are taken.
"""

import argparse
import datetime
import gzip
import json
import os
import platform
import re
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEMO12 = ROOT / "modules/prima-validation/src/test/resources/times/demo12/demo12.mps.gz"
PRIMA = json.loads((ROOT / "rust/prima-wasm/js/package.json").read_text())["version"]
# In one process; the first two of the JVM's are its warm-up and are dropped.
SOLVES, WARM_UP = 5, 2
# The Scala solve again on `ParallelKernels`, beside the one-threaded one.
SCALA, THREADS = "Scala 3 (JVM)", (2, 4, 6)
LINE = re.compile(r"^(IterationLimit \d+ \d+ -?\d+) ([\d.]+)$")


def sh(*command: str | Path, cwd: Path = ROOT, quiet: bool = False) -> str:
    result = subprocess.run([str(c) for c in command], cwd=cwd, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        sys.exit(f"{' '.join(map(str, command))}\n{result.stdout[-3000:]}\n{result.stderr[-3000:]}")
    if not quiet:
        print("  built", " ".join(map(str, command))[:90], file=sys.stderr)
    return result.stdout


def version(*command: str) -> str:
    """The first version number a tool prints."""
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    found = re.search(r"\d+\.\d+(\.\d+)*", result.stdout + result.stderr)
    return found.group(0) if found else "?"


def cpu() -> str:
    if platform.system() == "Darwin":
        return sh("sysctl", "-n", "machdep.cpu.brand_string", quiet=True).strip()
    found = re.search(r"model name\s*: (.*)", Path("/proc/cpuinfo").read_text())
    return found.group(1) if found else platform.machine()


def class_path(export: str) -> list[str]:
    """The jars sbt names, which it writes relative to its output and to coursier's cache."""
    caches = [Path.home() / "Library/Caches/Coursier/v1", Path.home() / ".cache/coursier/v1"]
    cache = os.environ.get("COURSIER_CACHE") or next((c for c in caches if c.is_dir()), caches[-1])
    base = {"OUT": ROOT / "target/out", "CSR_CACHE": cache}
    jars = [f"{base[kind]}{path}" for kind, path in re.findall(r"\$\{(OUT|CSR_CACHE)\}([^,>)\s]+\.jar)", export)]
    missing = [jar for jar in jars if not Path(jar).is_file()]
    if missing or not jars:
        sys.exit(f"sbt's class path has no jars, or some that are not there: {missing}")
    return jars


def threaded(threads: int) -> str:
    return f"{SCALA}, {threads} threads"


def build(work: Path) -> dict[str, dict]:
    """Build each implementation; for each, its toolchain and the command that times it."""
    mps, problem = work / "demo12.mps", work / "demo12.json"
    mps.write_bytes(gzip.decompress(DEMO12.read_bytes()))
    sh("cargo", "build", "--release", cwd=ROOT / "bench/rust")
    rust = ROOT / "bench/rust/target/release/prima-bench"
    problem.write_text(sh(rust, mps, "--json", quiet=True))

    sh("make", "release", cwd=ROOT / "cpp")
    cxx = os.environ.get("CXX", "c++")
    cpp = work / "cpp"
    sh(cxx, "-std=c++17", "-O3", "-I", ROOT / "cpp/src/include", ROOT / "bench/cpp/bench.cpp",
       ROOT / "cpp/build/release/libprima.a", "-o", cpp)
    # The published package: building it needs a wasm32 toolchain that not everyone has.
    sh("npm", "install", "--prefix", work, "--no-audit", "--no-fund", f"prima-lp@{PRIMA}")
    script = work / "bench.mjs"
    script.write_text((ROOT / "bench/js/bench.mjs").read_text())
    sh("alr", "--non-interactive", "build", cwd=ROOT / "ada/tests")
    blood = work / "blood"
    sh("blood", "build", "prima.bench.main", "--release", "-o", blood, cwd=ROOT / "blood")
    # The class path, so that the JVM is timed without sbt around it.
    export = sh("sbt", "--server", "--batch", "export primaValidation/Test/fullClasspath")
    jars = os.pathsep.join(class_path(export))

    main = "io.github.oluies.prima.validation.SolveBench"
    scala = ["--add-modules=jdk.incubator.vector", "-cp", jars, main, mps]
    jdk = f"JDK {version('java', '-version')}"
    return {
        "C++17": {"toolchain": sh(cxx, "--version", quiet=True).splitlines()[0].split(" (")[0], "command": [cpp, mps]},
        "Rust": {"toolchain": f"rustc {version('rustc', '--version')}", "command": [rust, mps]},
        SCALA: {"toolchain": jdk, "command": ["java", *scala]},
        **{threaded(n): {"toolchain": jdk, "command": ["java", f"-Dprima.threads={n}", *scala]} for n in THREADS},
        "JavaScript (WebAssembly)": {"toolchain": f"Node {version('node', '--version')}",
                                     "command": ["node", script, problem]},
        "Blood": {"toolchain": f"Blood {version('blood', '--version')}", "command": [blood, problem]},
        "SPARK Ada": {"toolchain": "GNAT 15.3", "command": [ROOT / "ada/tests/bin/solve_bench", problem]},
    }


def measure(programs: dict[str, dict], rounds: int) -> tuple[str, dict[str, list[float]]]:
    """Every program once a round, so that a busy moment falls on all of them alike."""
    times: dict[str, list[float]] = {name: [] for name in programs}
    answers: dict[str, str] = {}
    for i in range(rounds):
        for name, program in programs.items():
            lines = [LINE.match(line) for line in sh(*program["command"], SOLVES, quiet=True).splitlines()]
            solves = [m for m in lines if m]
            if len(solves) != SOLVES or len({m.group(1) for m in solves}) != 1:
                sys.exit(f"{name} did not give {SOLVES} equal solves")
            answers[name] = solves[0].group(1)
            times[name] += [float(m.group(2)) for m in solves[WARM_UP:]]
        print(f"  round {i + 1} of {rounds}", file=sys.stderr)
    if len(set(answers.values())) != 1:
        sys.exit("the implementations do not agree:\n" + "\n".join(f"{v}  {k}" for k, v in answers.items()))
    return answers["Rust"], times


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--rounds", type=int, default=5)
    parser.add_argument("--out", type=Path, default=ROOT / "site/benchmarks.json")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        programs = build(work)
        answer, times = measure(programs, args.rounds)
        highs = json.loads(sh("uv", "run", "--no-project", "--with", f"prima-lp=={PRIMA}", "--with", "scipy",
                              "bench/highs.py", work / "demo12.json", 3, quiet=True).splitlines()[-1])
    _, iterations, restarts, bits = answer.split()
    system = "macOS " + platform.mac_ver()[0] if platform.system() == "Darwin" else platform.system()

    def summary(name: str) -> dict[str, float]:
        return {"best_ms": round(min(times[name]), 1), "median_ms": round(statistics.median(times[name]), 1)}

    parallel = {threaded(n): n for n in THREADS}
    result = {
        "date": datetime.date.today().isoformat(),
        "machine": {"cpu": cpu(), "system": system},
        "prima": PRIMA,
        "commit": sh("git", "rev-parse", "--short", "HEAD", quiet=True).strip(),
        "solve": {"iterations": int(iterations), "restarts": int(restarts), "objective_bits": bits,
                  "solves": args.rounds * (SOLVES - WARM_UP)},
        "implementations": sorted(
            ({"name": name, "toolchain": programs[name]["toolchain"], **summary(name)}
             for name in times if name not in parallel),
            key=lambda row: row["best_ms"]),
        "threads": [{"threads": 1, **summary(SCALA)},
                    *({"threads": n, **summary(name)} for name, n in parallel.items())],
        "highs": highs,
    }
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
