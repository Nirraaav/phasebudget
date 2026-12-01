"""Does `select_whatshap` choose WhatsHap 2.8's reads, and does the published procedure?

Runs WhatsHap's own `readselection` (through `whatshap_bridge.py`) on simulated
instances and compares its selection with `select_whatshap` (the port of the
shipped code) and with `select_fischer_marschall` (the procedure of Fischer and
Marschall 2016). Instance `i` has `30 + i % 50` variants, coverage `6 + i % 10`,
read span `3 + i % 6`, gap rate `(0, 0.1, 0.2)[i % 3]`, error rate 0.1, quality
spread 2.0 and seed `i`: the recipe of `tests/fixtures/whatshap_readselection.json`,
whose 40 instances are the first 40 here. Weights are scaled by 10 and rounded,
as WhatsHap takes integer qualities, so all three solve the same instance.

Usage: `PYTHONPATH=src:benchmarks python benchmarks/benchmark_whatshap_check.py
[--instances 300] [--caps 1 2 3 4 6]`; needs `whatshap==2.8`.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import subprocess
from pathlib import Path

import whatshap_bridge as bridge

from phasebudget.selection import select_fischer_marschall, select_whatshap
from phasebudget.simulate import simulate


def instance(i: int):
    return simulate(30 + i % 50, coverage=6 + i % 10, read_span=3 + i % 6, error_rate=0.1,
                    quality_spread=2.0, gap_rate=(0.0, 0.1, 0.2)[i % 3], seed=i)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--instances", type=int, default=300)
    parser.add_argument("--caps", type=int, nargs="+", default=[1, 2, 3, 4, 6])
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    commit = subprocess.run(["git", "-C", str(root), "rev-parse", "--short", "HEAD"],
                            capture_output=True, text=True).stdout.strip()
    print(f"WhatsHap read-selection check: whatshap {importlib.metadata.version('whatshap')}, "
          f"commit {commit}, instances {args.instances} (variants 30-79, coverage 6-15, "
          f"span 3-8, gap rate 0-0.2, error 0.1, quality spread 2.0, seeds 0-"
          f"{args.instances - 1}), caps {' '.join(map(str, args.caps))}, weight scale 10")
    port = paper = total = 0
    by_cap = {cap: [0, 0, 0] for cap in args.caps}
    port_misses = []
    for i in range(args.instances):
        sim = instance(i)
        matrix = bridge.integer_weights(sim.matrix)
        informative = bridge.phase_informative(matrix)
        for cap in args.caps:
            expected = bridge.whatshap_selection(informative, cap, sim.positions)
            same_port = select_whatshap(matrix, cap, positions=sim.positions).selected == expected
            same_paper = tuple(select_fischer_marschall(matrix, cap).selected) == expected
            port += same_port
            paper += same_paper
            total += 1
            by_cap[cap][0] += same_port
            by_cap[cap][1] += same_paper
            by_cap[cap][2] += 1
            if not same_port:
                port_misses.append((i, cap))
    print("\ncap  pairs  port = WhatsHap  paper = WhatsHap")
    for cap, (a, b, n) in by_cap.items():
        print(f"{cap:>3}  {n:>5}  {a:>15}  {b:>16}")
    print(f"all  {total:>5}  {port:>15}  {paper:>16}")
    print(f"\nport = WhatsHap on {port} of {total} pairs; published procedure = WhatsHap on "
          f"{paper} of {total}")
    if port_misses:
        print("port mismatches (instance, cap):", port_misses[:50])


if __name__ == "__main__":
    main()
