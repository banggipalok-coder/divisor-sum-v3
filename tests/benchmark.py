#!/usr/bin/env python3
"""Correctness + single-core CPU benchmark for Divisor Sum v3.

- Verifies solver output on suite128 and the robustness suite against
  sigma values derived from the construction factorisations.
- Measures child CPU time (rusage of children, user+system) under
  `taskset -c 0`, best of 5 runs, on suite128.
- Writes benchmark_results.json next to this script's parent folder.
"""

import json
import os
import resource
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MAIN = os.path.join(ROOT, "main.py")
TARGET = 0.32


def run_solver(input_text, pinned=True):
    cmd = []
    if pinned:
        cmd += ["taskset", "-c", "0"]
    cmd += [sys.executable, MAIN]
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    wall0 = time.perf_counter()
    proc = subprocess.run(cmd, input=input_text, capture_output=True,
                          text=True, cwd="/tmp")
    wall = time.perf_counter() - wall0
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = (after.ru_utime + after.ru_stime) - (before.ru_utime + before.ru_stime)
    if proc.returncode != 0:
        raise RuntimeError(f"solver failed: {proc.stderr}")
    return proc.stdout, cpu, wall


def check_suite(stem):
    with open(os.path.join(HERE, stem + ".in"), encoding="utf-8") as fh:
        input_text = fh.read()
    with open(os.path.join(HERE, stem + ".expected"), encoding="utf-8") as fh:
        expected = fh.read().split()
    out, cpu, wall = run_solver(input_text)
    got = out.split()
    ok = got == expected
    print(f"{stem}: {'PASS' if ok else 'FAIL'} "
          f"({len(got)}/{len(expected)} lines, cpu={cpu:.3f}s wall={wall:.3f}s)")
    if not ok:
        for i, (g, e) in enumerate(zip(got, expected)):
            if g != e:
                print(f"  first mismatch line {i}: got {g} expected {e}")
                break
    return ok, input_text


def main():
    ok128, input128 = check_suite("suite128")
    ok_robust, _ = check_suite("suite_robust")

    # Small edge cases via stdin: n=1, duplicates, small values.
    edge_in = "6\n1\n2\n6\n6\n97\n999999937\n"
    edge_expected = ["1", "3", "12", "12", "98", "999999938"]
    out, _, _ = run_solver(edge_in)
    ok_edge = out.split() == edge_expected
    print(f"edge cases: {'PASS' if ok_edge else 'FAIL'} -> {out.split()}")

    trials = []
    for t in range(5):
        out, cpu, wall = run_solver(input128)
        assert out.split() == open(
            os.path.join(HERE, "suite128.expected"),
            encoding="utf-8").read().split()
        trials.append({"trial": t + 1, "cpu_s": round(cpu, 4),
                       "wall_s": round(wall, 4)})
        print(f"trial {t + 1}: cpu={cpu:.4f}s wall={wall:.4f}s")
    best = min(t["cpu_s"] for t in trials)
    print(f"best-of-5 CPU (taskset -c 0): {best:.4f}s "
          f"(target <= {TARGET:.2f}s: {'MET' if best <= TARGET else 'NOT MET'})")

    results = {
        "suite128_correct": ok128,
        "robustness_correct": ok_robust,
        "edge_correct": ok_edge,
        "trials": trials,
        "best_cpu_s": best,
        "target_s": TARGET,
        "target_met": best <= TARGET,
        "python": sys.version.split()[0],
        "method": "taskset -c 0, child rusage user+system, best of 5",
    }
    out_path = os.path.join(ROOT, "benchmark_results.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=1)
    print(f"wrote {out_path}")
    return 0 if (ok128 and ok_robust and ok_edge) else 1


if __name__ == "__main__":
    sys.exit(main())
