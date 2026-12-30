"""Step 25 (Dec 30): cost in each key schedule of the two master-key differences of the 17-round related-key
rectangle attack on PRESENT-128 of Ozen et al. (ACISP 2009): dK12 = e_{118,119} (subcipher E0, rounds 0-8) and
dK13 = e_{117,121} (subcipher E1, rounds 8-16). They state that all their key differentials hold with
probability 1 in PRESENT-128. Same exact-pattern MILP as step8b, with the start difference fixed; the general
lower bounds of step8c are added as window cuts (valid because the update is a bijection).
Usage: python step25_ozen_keydiff.py "<scheme>" <limit seconds> <output file>
Output: one line per (key difference, r) with the minimum cost (-log2 probability) of a key-schedule
characteristic over r updates, or a proven lower bound ">= a (best b)" if the time limit is reached.
"""
import sys
import time

import numpy as np

from step8b_related_key_exact import SCHEMES, Model, update

DIFFS = {"dK12 = e118,119": (118, 119), "dK13 = e117,121": (117, 121)}
RS = (8, 12, 16)
KNOWN = {  # combined general lower bounds, step8c_combined.txt (r: bound)
    "PRESENT-128": {},
    "Imdad et al.": {4: 2, 5: 2, 6: 4, 7: 4, 8: 6, 9: 6, 10: 10, 11: 10, 12: 12, 13: 12, 14: 12, 15: 12, 16: 14},
    "medium": {6: 3, 7: 3, 8: 6, 9: 6, 10: 9, 11: 9, 12: 15, 13: 15, 14: 15, 15: 15, 16: 18},
    "medium, PRIMATEs S-box": {6: 4, 7: 4, 8: 8, 9: 8, 10: 12, 11: 12, 12: 20, 13: 20, 14: 20, 15: 20, 16: 24},
}


def fixed_bound(name, bits, r, limit):
    scheme, rev, blocks, kind = SCHEMES[name]
    M = Model()
    K = [M.var() for _ in range(128)]
    for i, v in enumerate(K):
        M.cons([(v, 1)], int(i in bits), int(i in bits))
    for _ in range(r):
        K = update(M, K, scheme, rev, blocks, kind)
    for k, w in KNOWN[name].items():
        if 0 < w and k < r:
            for s in range(r - k + 1):
                M.cons([(a, c) for u in range(s, s + k) for a, c in M.acts[u]], w, np.inf)
    t = time.time()
    res = M.solve(limit)
    best = res.fun if res.x is not None else None
    if res.status == 0:
        return f"{best:g}", time.time() - t
    lb = getattr(res, "mip_dual_bound", None)
    return f">= {lb:.2f} (best {best})", time.time() - t


if __name__ == "__main__":
    name, limit, fn = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    with open(fn, "w") as out:
        for dname, bits in DIFFS.items():
            for r in RS:
                val, sec = fixed_bound(name, bits, r, limit)
                line = f"{name:24s} {dname}  r={r:2d}: {val}  [{sec:.0f} s]"
                print(line, flush=True)
                out.write(line + "\n")
                out.flush()
