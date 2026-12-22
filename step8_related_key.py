"""Related-key differential bound for the key schedules alone (Dec 21, 2026).

Mixed-integer linear model in the style of Mouha et al. (Inscrypt 2011) and Sun et al. (Asiacrypt 2014):
* one binary variable per bit difference of the 128-bit key register; rotation, bit reversal R and the
  constant XORs (golden-ratio constant, round counter) only move or keep differences;
* XOR of two differences is modelled exactly at bit level;
* an S-box is active when its input difference is nonzero; then its output difference is nonzero, and
  input and output differences together have at least the differential branch number of the S-box in
  nonzero bits;
* objective: minimum of sum over active S-boxes of -log2(DP), DP = maximum differential probability
  (PRESENT S-box 2^-2, TentLogiX 2^-3), over r updates from a nonzero key difference.
The result is a lower bound W(r): every key-schedule differential characteristic over r updates has
probability at most 2^-W(r).  Output: step8_related_key.txt
"""
import math
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from ksa import NEW_SBOX, PRESENT_SBOX


def ddt_stats(sb, n):
    best, bn = 0, 99
    for a in range(1, 1 << n):
        cnt = [0] * (1 << n)
        for x in range(1 << n):
            cnt[sb[x] ^ sb[x ^ a]] += 1
        best = max(best, max(cnt))
        bn = min(bn, min(bin(a).count("1") + bin(b).count("1") for b in range(1 << n) if cnt[b]))
    return -math.log2(best / (1 << n)), bn


W_P, BN_P = ddt_stats(PRESENT_SBOX, 4)
W_T, BN_T = ddt_stats(NEW_SBOX, 5)

REV = {"full": lambda j: 31 - j,
       "byte-bits": lambda j: 8 * (j // 8) + 7 - j % 8,
       "byte-order": lambda j: 8 * (3 - j // 8) + j % 8,
       "nibble-bits": lambda j: 4 * (j // 4) + 3 - j % 4,
       "halves": lambda j: (j + 16) % 32,
       "nibble-order": lambda j: 4 * (7 - j // 4) + j % 4,
       "none": lambda j: j}


class Model:
    def __init__(self):
        self.nv, self.rows, self.cols, self.vals, self.lo, self.hi, self.obj = 0, [], [], [], [], [], []
        self.acts = []          # per update: list of (active variable, weight)

    def var(self, cost=0.0):
        self.obj.append(cost)
        self.nv += 1
        return self.nv - 1

    def cons(self, terms, lo, hi):
        r = len(self.lo)
        for v, c in terms:
            self.rows.append(r)
            self.cols.append(v)
            self.vals.append(c)
        self.lo.append(lo)
        self.hi.append(hi)

    def xor(self, a, b):
        c, d = self.var(), self.var()
        self.cons([(a, 1), (b, 1), (c, 1), (d, -2)], 0, np.inf)
        for v in (a, b, c):
            self.cons([(d, 1), (v, -1)], 0, np.inf)
        self.cons([(a, 1), (b, 1), (c, 1)], -np.inf, 2)
        return c

    def sbox(self, ins, weight, bn):
        act = self.var(weight)
        self.acts[-1].append((act, weight))
        outs = [self.var() for _ in ins]
        for v in ins + outs:
            self.cons([(act, 1), (v, -1)], 0, np.inf)
        self.cons([(v, 1) for v in ins] + [(act, -1)], 0, np.inf)
        self.cons([(v, 1) for v in outs] + [(act, -1)], 0, np.inf)
        self.cons([(v, 1) for v in ins + outs] + [(act, -bn)], 0, np.inf)
        return outs

    def solve(self, limit):
        A = coo_matrix((self.vals, (self.rows, self.cols)), shape=(len(self.lo), self.nv)).tocsr()
        return milp(np.array(self.obj), constraints=LinearConstraint(A, self.lo, self.hi),
                    integrality=np.ones(self.nv), bounds=Bounds(0, 1),
                    options={"time_limit": limit, "disp": False})


def word(K, m):                 # bits of w_m, index j = bit j of the word (K[i] = variable of k_i)
    return [K[32 * (4 - m) + j] for j in range(32)]


def layer(M, w, kind):          # S-box layer on a word: "P" eight PRESENT S-boxes, "T" six TentLogiX + 2 bits
    out = list(w)
    if kind == "P":
        for g in range(8):
            out[4 * g:4 * g + 4] = M.sbox(w[4 * g:4 * g + 4], W_P, BN_P)
    else:
        for g in range(6):
            out[5 * g:5 * g + 5] = M.sbox(w[5 * g:5 * g + 5], W_T, BN_T)
    return out


def update(M, K, scheme, rev, blocks):
    M.acts.append([])
    if scheme != "present":
        w1, w2, w3, w4 = (word(K, m) for m in (1, 2, 3, 4))
        if scheme == "imdad":
            w2 = layer(M, w2, "P")
            w3 = [M.xor(a, b) for a, b in zip(w3, w2)]
            w4 = [M.xor(a, b) for a, b in zip(w4, w1)]
        else:
            w2 = layer(M, w2, "T") if 2 in blocks else w2
            w3 = [M.xor(a, b) for a, b in zip(w3, w2)]
            w3 = layer(M, w3, "T") if 3 in blocks else w3
            w4 = [M.xor(a, b) for a, b in zip(w4, w1)]
            w4 = layer(M, w4, "T") if 4 in blocks else w4
        w3 = [w3[REV[rev](j)] for j in range(32)]
        w4 = [w4[REV[rev](j)] for j in range(32)]
        K = w4 + w3 + w2 + w1                    # K[i] = bit i: w4 holds bits 0..31
    K = [K[(i - 61) % 128] for i in range(128)]  # rotate left by 61
    if scheme == "present":
        K[124:128] = M.sbox(K[124:128], W_P, BN_P)
        K[120:124] = M.sbox(K[120:124], W_P, BN_P)
    elif scheme == "cs":
        K[123:128] = M.sbox(K[123:128], W_T, BN_T)
        K[118:123] = M.sbox(K[118:123], W_T, BN_T)
    return K


def bound(scheme, rev, blocks, r, limit, known=None):
    """known[k] = proven lower bound for k updates; every window of k consecutive updates inside the
    r-update trail is itself a k-update trail (its first register difference is nonzero, because the
    update is a bijection), so its weight is at least known[k] (window cuts)."""
    M = Model()
    K = [M.var() for _ in range(128)]
    M.cons([(v, 1) for v in K], 1, np.inf)
    for _ in range(r):
        K = update(M, K, scheme, rev, blocks)
    for k, w in (known or {}).items():
        if 0 < w and k < r:
            for s in range(r - k + 1):
                M.cons([(a, c) for u in range(s, s + k) for a, c in M.acts[u]], w, np.inf)
    t = time.time()
    res = M.solve(limit)
    proven = res.status == 0
    lb = getattr(res, "mip_dual_bound", None)
    return (res.fun if res.x is not None else None), (res.fun if proven else lb), proven, time.time() - t


SCHEMES = {"PRESENT-128": ("present", "full", ()),
           "Imdad et al.": ("imdad", "full", ()),
           "light": ("cs", "full", ()),
           "medium": ("cs", "full", (2,)),
           "heavy": ("cs", "full", (2, 3)),
           "full": ("cs", "full", (2, 3, 4)),
           "medium, no reversal": ("cs", "none", (2,)),
           "Imdad et al., byte-bit R": ("imdad", "byte-bits", ()),
           "medium, byte-bit R": ("cs", "byte-bits", (2,))}

if __name__ == "__main__":
    names = sys.argv[1].split("|") if len(sys.argv) > 1 else list(SCHEMES)
    rmax = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    limit = float(sys.argv[3]) if len(sys.argv) > 3 else 600
    out = open(sys.argv[4] if len(sys.argv) > 4 else "step8_related_key.txt", "a")
    head = (f"S-box weights -log2 DP: PRESENT {W_P:g} (branch number {BN_P}), TentLogiX {W_T:g} (branch number "
            f"{BN_T}). Time limit {limit:g} s per solve.")
    print(head, flush=True)
    out.write(head + "\n")
    for name in names:
        sch, rev, blocks = SCHEMES[name]
        cells, known = [], {}
        for r in range(1, rmax + 1):
            best, lb, proven, sec = bound(sch, rev, blocks, r, limit, known)
            split = max([known.get(r - 1, 0)] + [known.get(a, 0) + known.get(r - a, 0) for a in range(1, r)])
            known[r] = round(best) if proven else max(split, math.ceil(lb - 1e-6) if lb is not None else 0)
            cell = f"r={r}: {best:g}" if proven else f"r={r}: >={known[r]} (best {best})"
            cells.append(cell)
            print(f"  {name:26s} {cell}  [{sec:.0f} s]", flush=True)
        line = f"{name:26s} " + "; ".join(cells)
        out.write(line + "\n")
        out.flush()
    out.close()
