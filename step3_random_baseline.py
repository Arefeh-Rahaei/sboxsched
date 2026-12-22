"""Baseline for the chaos search: the same number of uniformly random 5-bit permutations, same tests.
Answers: does the tent-logistic generator give better S-boxes than random permutations?
Output: step3_random_baseline.txt
"""
import random
from collections import Counter

from sbox_tools import fixed_points, ddt_max, walsh_max, SIZE

RUNS = 178_821                     # same number of runs as the chaos search
rng = random.Random(2026)
seen = set()
stats = Counter()
for _ in range(RUNS):
    s = list(range(SIZE))
    rng.shuffle(s)
    t = tuple(s)
    if t in seen:
        continue
    seen.add(t)
    du = ddt_max(s)
    nl = (SIZE - walsh_max(s)) // 2
    stats[(len(fixed_points(s)) == 0, du, nl)] += 1

n = len(seen)
with open("step3_random_baseline.txt", "w") as f:
    def out(line=""):
        print(line)
        f.write(line + "\n")
    out(f"Random permutations: {RUNS} draws, {n} distinct (seed 2026)")
    out(f"{'DU':>3} {'NL':>3} {'no fixed pt':>12} {'with fixed pt':>14}")
    for du, nl in sorted({(k[1], k[2]) for k in stats}, key=lambda t: (t[0], -t[1])):
        out(f"{du:>3} {nl:>3} {stats[(True, du, nl)]:>12} {stats[(False, du, nl)]:>14}")
    nofp = sum(v for k, v in stats.items() if k[0])
    out(f"total: no fixed point {nofp}, with fixed points {n - nofp} ({100 * (n - nofp) / n:.1f}% with)")
    best = sum(v for k, v in stats.items() if k[0] and k[1] <= 4 and k[2] >= 8)
    out(f"fixed-point-free with DU<=4 and NL>=8: {best}")
    out(f"any DU 2: {sum(v for k, v in stats.items() if k[1] == 2)}; any NL>=10: "
        f"{sum(v for k, v in stats.items() if k[2] >= 10)}")
