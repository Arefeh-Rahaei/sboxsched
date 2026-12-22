"""Step 1: run the TentLogiX generator for many (x0, mu) and rank the S-boxes by standard tests.

Method is unchanged from the thesis; only the starting value x0 and parameter mu vary.
Output: step1_search_summary.txt and step1_top_sboxes.csv in this folder.
"""
import csv
import time
from collections import Counter

from sbox_tools import generate_s_box, fixed_points, ddt_max, walsh_max, report, SIZE

X0S = [round(0.001 * i, 3) for i in range(1, 1000)]        # 0.001 .. 0.999
MUS = [round(0.05 * i, 2) for i in range(1, 180)]          # 0.05 .. 8.95

t0 = time.time()
seen = {}            # S-box tuple -> first (x0, mu)
stuck = 0
for mu in MUS:
    for x0 in X0S:
        s = generate_s_box(x0, mu)
        if s is None:
            stuck += 1
            continue
        seen.setdefault(tuple(s), (x0, mu))
t_gen = time.time() - t0

stats = Counter()
cands = []
for s, (x0, mu) in seen.items():
    fp = len(fixed_points(s))
    du = ddt_max(s)
    nl = (SIZE - walsh_max(s)) // 2
    stats[(fp == 0, du, nl)] += 1
    cands.append((fp, du, nl, s, x0, mu))
t_all = time.time() - t0

# keep the best: no fixed point, lowest DU, highest NL
good = sorted([c for c in cands if c[0] == 0], key=lambda c: (c[1], -c[2]))
top = good[:300]
rows = []
for fp, du, nl, s, x0, mu in top:
    r = report(list(s))
    rows.append({"x0": x0, "mu": mu, **{k: r[k] for k in
                 ("DU", "NL", "LP_bias", "BU", "degree", "SAC_avg", "SAC_min", "SAC_max", "BIC_SAC")},
                 "sbox": " ".join(map(str, s))})
# final order: DU, NL, BU, degree, SAC closeness to 0.5
rows.sort(key=lambda r: (r["DU"], -r["NL"], r["BU"], -r["degree"], abs(r["SAC_avg"] - 0.5)))

with open("step1_top_sboxes.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

with open("step1_search_summary.txt", "w") as f:
    def out(line=""):
        print(line)
        f.write(line + "\n")
    out(f"Grid: {len(X0S)} x0 values x {len(MUS)} mu values = {len(X0S) * len(MUS)} runs")
    out(f"Stuck runs (no S-box): {stuck}")
    out(f"Distinct S-boxes: {len(seen)}   (generation {t_gen:.0f}s, total {t_all:.0f}s)")
    out()
    out("How many distinct S-boxes reach each (DU, NL), with / without fixed points:")
    out(f"{'DU':>3} {'NL':>3} {'no fixed pt':>12} {'with fixed pt':>14}")
    for du, nl in sorted({(k[1], k[2]) for k in stats}, key=lambda t: (t[0], -t[1])):
        out(f"{du:>3} {nl:>3} {stats[(True, du, nl)]:>12} {stats[(False, du, nl)]:>14}")
    out()
    out("Best 10 (no fixed point), ranked by DU, NL, BU, degree, SAC:")
    for r in rows[:10]:
        out(f"x0={r['x0']:<6} mu={r['mu']:<5} DU={r['DU']} NL={r['NL']} LP={r['LP_bias']:.4f} "
            f"BU={r['BU']} deg={r['degree']} SAC={r['SAC_avg']:.3f} [{r['SAC_min']:.3f},{r['SAC_max']:.3f}] "
            f"BIC-SAC={r['BIC_SAC']:.3f}")
        out(f"   S = {r['sbox']}")
