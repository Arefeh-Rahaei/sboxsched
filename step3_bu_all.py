"""Boomerang uniformity of every distinct S-box of the search (Dec 21, 2026).

Checks the claim that TentLogiX (BU 12) has the lowest BU of the search. BU >= DU, so only S-boxes with
DU <= 10 can have BU below 12, but we compute BU for all of them. Same grid as sbox_search.py.
Output: step3_bu_all.txt
"""
from collections import Counter

import numpy as np

from sbox_tools import ddt_max, generate_s_box, walsh_max

X0S = [round(0.001 * i, 3) for i in range(1, 1000)]
MUS = [round(0.05 * i, 2) for i in range(1, 180)]
seen = {}
for mu in MUS:
    for x0 in X0S:
        s = generate_s_box(x0, mu)
        if s is not None:
            seen.setdefault(tuple(s), (x0, mu))
boxes = np.array(list(seen.keys()), dtype=np.int64)          # (n, 32)
n = len(boxes)
X = np.arange(32)
inv = np.empty_like(boxes)
inv[np.arange(n)[:, None], boxes] = X[None, :]


def bu_batch(S, I):
    """BU for a batch: max over a, b != 0 of #{x : I[S[x]^b] ^ I[S[x^a]^b] == a}."""
    m = len(S)
    rows = np.arange(m)[:, None]
    best = np.zeros(m, dtype=np.int64)
    for a in range(1, 32):
        sa = S[:, X ^ a]
        for b in range(1, 32):
            left = I[rows, S ^ b]
            right = I[rows, sa ^ b]
            best = np.maximum(best, ((left ^ right) == a).sum(axis=1))
    return best


bu = np.concatenate([bu_batch(boxes[i:i + 5000], inv[i:i + 5000]) for i in range(0, n, 5000)])
fp = (boxes == X[None, :]).any(axis=1)
with open("step3_bu_all.txt", "w") as f:
    def p(line=""):
        print(line, flush=True)
        f.write(line + "\n")
    p(f"distinct S-boxes: {n}")
    p("BU distribution: " + ", ".join(f"BU {k}: {v}" for k, v in sorted(Counter(bu.tolist()).items())))
    p("BU distribution, no fixed point: "
      + ", ".join(f"BU {k}: {v}" for k, v in sorted(Counter(bu[~fp].tolist()).items())))
    low = np.nonzero(bu <= 12)[0]
    p(f"S-boxes with BU <= 12: {len(low)}")
    for i in low:
        s = boxes[i].tolist()
        p(f"   BU {bu[i]}  DU {ddt_max(s)}  NL {16 - walsh_max(s) // 2}  fixed points "
          f"{[x for x in range(32) if s[x] == x]}  (x0, mu) = {seen[tuple(s)]}")
