"""Replay checks and compare the captured standard outputs with frozen logs."""

import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true", help="include SAT, FLINT and nauty tests")
    parser.add_argument("--labelg", default="labelg", help="path to nauty labelg")
    parser.add_argument("--designs", type=Path, help="Uyar's designs_r2.txt for the application")
    parser.add_argument("--lean", help="Lean executable (4.32.2 for exact log comparison)")
    args = parser.parse_args()
    for row in (ROOT / "SHA256SUMS").read_text().splitlines():
        digest, name = row.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit(f"Hash mismatch for {name}")
    print("File hashes OK", flush=True)
    py = [sys.executable, "-B"]
    jobs = [
        ("minimal", py + ["minimal.py"]),
        ("small", py + ["check_small.py"]),
    ]
    if args.designs:
        jobs += [(s, py + [s + ".py", str(args.designs.resolve())]) for s in ("extremal", "walks")]
    if args.full:
        jobs += [
            ("sat", py + ["check_sat.py"]),
            ("counts", py + ["check_counts.py", args.labelg]),
            ("signs", py + ["check_signs.py", args.labelg]),
            ("quadratic", py + ["check_quadratic.py"]),
        ]
    if args.lean:
        jobs.append(("lean", [args.lean, "Square.lean"]))
    for name, cmd in jobs:
        result = subprocess.run(cmd, cwd=ROOT, stdout=subprocess.PIPE, check=True, text=True)
        if result.stdout != (ROOT / (name + ".log")).read_text():
            raise SystemExit(f"Output mismatch for {name}\n" + result.stdout)
        print(name, "PASS", flush=True)
    print("Compared", len(jobs), "logs out of 9")


if __name__ == "__main__":
    main()
