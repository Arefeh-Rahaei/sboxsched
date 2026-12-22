"""Extra statistics for Section 3.2: mirror symmetry f(x) = f(1-x), DU-4/NL-8 sources, and how close the
tent-logistic search is to random permutations (chi-square and total variation distance).
Output: step3_search_stats.txt
"""
import random
import re
from collections import Counter, defaultdict

from sbox_tools import generate_s_box, logistic_tent_map, fixed_points, ddt_max, walsh_max, SIZE

X0S = [round(0.001 * i, 3) for i in range(1, 1000)]
MUS = [round(0.05 * i, 2) for i in range(1, 180)]
out = open("step3_search_stats.txt", "w")


def p(line=""):
    print(line, flush=True)
    out.write(line + "\n")


# 1) symmetry of the map
rng = random.Random(1)
xs = [rng.random() for _ in range(100000)]
same = sum(logistic_tent_map(x, mu) == logistic_tent_map(1 - x, mu) for x in xs for mu in (1.45, 4.5))
p(f"f(x) == f(1-x) exactly in floating point for {same} of {2 * len(xs)} random (x, mu) pairs")

sources = defaultdict(list)
for mu in MUS:
    for x0 in X0S:
        s = generate_s_box(x0, mu)
        if s is not None:
            sources[tuple(s)].append((x0, mu))
runs = sum(len(v) for v in sources.values())
mirror_dup = sum(1 for s, v in sources.items() for (x0, mu) in v if x0 < 0.5 and (round(1 - x0, 3), mu) in v)
p(f"successful runs {runs}, distinct S-boxes {len(sources)}, duplicate runs {runs - len(sources)}; "
  f"runs whose mirror partner (1-x0, mu) gives the identical S-box: {mirror_dup} pairs")

# 2) the DU-4 / NL-8 S-boxes and where they come from
p("S-boxes with DU 4 and NL 8 (all (x0, mu) that generate them):")
for s, v in sources.items():
    if ddt_max(s) == 4 and (SIZE - walsh_max(s)) // 2 == 8:
        p(f"   fixed points {fixed_points(list(s))}  sources {v}")

# preprint S-box on the grid?
pre = tuple(generate_s_box(0.66, 4.5))
p(f"preprint S-box (0.66, 4.5) is among the searched S-boxes: {pre in sources}")

# 3) distributions over (DU, NL) classes, ignoring fixed points: chaos vs random
def load(fn):
    rows = {}
    for line in open(fn):
        m = re.match(r"\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)\s*$", line)
        if m:
            du, nl, a, b = map(int, m.groups())
            rows[(du, nl)] = a + b
    return rows


chaos, rand = load("step1_search_summary.txt"), load("step3_random_baseline.txt")
classes = [(4, 8), (6, 10), (6, 8), (6, 6), (6, 4), (8, 8), (8, 6), (8, 4)]
def grouped(d):
    g = [d.get(c, 0) for c in classes]
    g.append(sum(v for k, v in d.items() if k not in classes))
    return g
gc, gr = grouped(chaos), grouped(rand)
nc, nr = sum(gc), sum(gr)
tvd = 0.5 * sum(abs(a / nc - b / nr) for a, b in zip(gc, gr))
chi2 = 0.0
for a, b in zip(gc, gr):
    tot = a + b
    if tot == 0:
        continue
    ea, eb = tot * nc / (nc + nr), tot * nr / (nc + nr)
    chi2 += (a - ea) ** 2 / ea + (b - eb) ** 2 / eb
dof = sum(1 for a, b in zip(gc, gr) if a + b > 0) - 1
try:
    from scipy.stats import chi2 as chi2dist
    pval = chi2dist.sf(chi2, dof)
except Exception:
    pval = float("nan")
p("share of S-boxes per (DU, NL) class, search vs random:")
for c, a, b in zip(classes + ["other"], gc, gr):
    p(f"   {str(c):8s} {100 * a / nc:6.2f}%  {100 * b / nr:6.2f}%")
p(f"total variation distance {tvd:.4f}; chi-square {chi2:.1f} with {dof} degrees of freedom, p = {pval:.3g}")
fp_c = sum(v for k, v in load_fp().items()) if False else None
out.close()
