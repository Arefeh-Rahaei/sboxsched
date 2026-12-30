"""Related-key differential bound with exact S-box difference patterns (Dec 22, 2026; reviewer, Sec 5.5).

Same model as step8_related_key.py (Mouha et al. 2011; Sun et al. 2014), with one change: every S-box
also gets linear inequalities that allow exactly the (input difference, output difference) pairs with a
nonzero entry in its difference distribution table (DDT), as in Sun et al. The inequalities are clauses
that each exclude a cube of impossible patterns; they are built greedily and checked by enumerating all
patterns. An active S-box still costs -log2 of its largest differential probability, so the minimum is a
lower bound on -log2 of the probability of every key-schedule characteristic over r updates whose
S-box transitions are all possible.

Checks (run with argument "check"):
* the clause sets accept exactly the possible patterns;
* a concrete version of the same update code (same bit order at every S-box) reproduces the real key
  schedules (ksa.py) on random keys, so the patterns are attached to the right bits;
* cost-0 characteristics found for up to four updates hold for 200 random keys.
Usage: python step8b_related_key_exact.py "name1|name2" rmax limit outfile
"""
import math
import random
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

from ksa import NEW_SBOX, PRESENT_SBOX, PHI_GOLDEN, M128, final_update, imdad_update, present_round_keys
from step8_related_key import REV, ddt_stats
from step9_power_maps import power_map

INV7 = [v ^ 7 for v in power_map(30)]


# ------------------------------------------------------------------ exact S-box patterns as clauses
def possible_set(sb, n):
    N = 1 << n
    ok = set()
    for a in range(N):
        for x in range(N):
            ok.add((a, sb[x] ^ sb[x ^ a]))
    return ok                     # includes (0, 0)


def clauses(sb, n, seed=1, tries=40):
    """Cubes (dict var -> value over 2n variables: inputs 0..n-1, outputs n..2n-1) that contain only
    impossible patterns and together cover all impossible patterns."""
    ok = possible_set(sb, n)
    m = 2 * n
    pat = lambda p: (p & ((1 << n) - 1), p >> n)
    bad = {p for p in range(1 << m) if pat(p) not in ok}
    rng = random.Random(seed)

    def inside(cube):
        free = [v for v in range(m) if v not in cube]
        base = sum(val << v for v, val in cube.items())
        for t in range(1 << len(free)):
            p = base
            for k, v in enumerate(free):
                if t >> k & 1:
                    p |= 1 << v
            if p not in bad:
                return False
        return True

    def points(cube):
        free = [v for v in range(m) if v not in cube]
        base = sum(val << v for v, val in cube.items())
        res = set()
        for t in range(1 << len(free)):
            p = base
            for k, v in enumerate(free):
                if t >> k & 1:
                    p |= 1 << v
            res.add(p)
        return res

    uncovered, cubes = set(bad), []
    while uncovered:
        p0 = min(uncovered)
        best = None
        for _ in range(tries):
            cube = {v: (p0 >> v) & 1 for v in range(m)}
            order = list(range(m))
            rng.shuffle(order)
            for v in order:
                val = cube.pop(v)
                if not inside(cube):
                    cube[v] = val
            cov = len(points(cube) & uncovered)
            if best is None or cov > best[0]:
                best = (cov, dict(cube))
        cubes.append(best[1])
        uncovered -= points(best[1])
    # check: the clauses accept exactly the possible patterns
    for p in range(1 << m):
        acc = all(any(((p >> v) & 1) != val for v, val in c.items()) for c in cubes)
        assert acc == (pat(p) in ok), p
    return cubes


from step3_compare import SBOXES as _CMP
SBOXES = {"P": (PRESENT_SBOX, 4), "T": (NEW_SBOX, 5), "I": (INV7, 5), "A": (_CMP["PRIMATE"], 5)}
INFO = {k: ddt_stats(sb, n) for k, (sb, n) in SBOXES.items()}      # (weight, branch number)
CLAUSES = {}


# ------------------------------------------------------------------ model
class Model:
    def __init__(self):
        self.nv, self.rows, self.cols, self.vals, self.lo, self.hi, self.obj = 0, [], [], [], [], [], []
        self.acts = []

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

    def const(self, w, c):
        return w

    def xor(self, a, b):
        c, d = self.var(), self.var()
        self.cons([(a, 1), (b, 1), (c, 1), (d, -2)], 0, np.inf)
        for v in (a, b, c):
            self.cons([(d, 1), (v, -1)], 0, np.inf)
        self.cons([(a, 1), (b, 1), (c, 1)], -np.inf, 2)
        return c

    def sbox(self, ins, kind):
        w, bn = INFO[kind]
        act = self.var(w)
        self.acts[-1].append((act, w))
        outs = [self.var() for _ in ins]
        for v in ins + outs:
            self.cons([(act, 1), (v, -1)], 0, np.inf)
        self.cons([(v, 1) for v in ins] + [(act, -1)], 0, np.inf)
        self.cons([(v, 1) for v in outs] + [(act, -1)], 0, np.inf)
        self.cons([(v, 1) for v in ins + outs] + [(act, -bn)], 0, np.inf)
        xs = ins + outs                         # ins[k] = input bit k (k = 0 least significant)
        for cube in CLAUSES[kind]:
            terms, rhs = [], 1
            for v, val in cube.items():
                if val == 1:
                    terms.append((xs[v], -1))
                    rhs -= 1
                else:
                    terms.append((xs[v], 1))
            self.cons(terms, rhs, np.inf)
        return outs

    def solve(self, limit):
        A = coo_matrix((self.vals, (self.rows, self.cols)), shape=(len(self.lo), self.nv)).tocsr()
        return milp(np.array(self.obj), constraints=LinearConstraint(A, self.lo, self.hi),
                    integrality=np.ones(self.nv), bounds=Bounds(0, 1),
                    options={"time_limit": limit, "disp": False})


class Concrete:
    """Same interface on actual bit values, to check the bit order against ksa.py."""
    def __init__(self):
        self.acts = []
        self.ins = []

    def xor(self, a, b):
        return a ^ b

    def const(self, w, c):
        return [b ^ ((c >> j) & 1) for j, b in enumerate(w)]

    def sbox(self, ins, kind):
        sb, n = SBOXES[kind]
        x = sum(b << k for k, b in enumerate(ins))
        y = sb[x]
        self.ins.append(x)
        self.acts[-1].append(None)
        return [(y >> k) & 1 for k in range(n)]


def word(K, m):
    return [K[32 * (4 - m) + j] for j in range(32)]


def layer(M, w, kind):
    out = list(w)
    if kind == "P":
        for g in range(8):
            out[4 * g:4 * g + 4] = M.sbox(w[4 * g:4 * g + 4], "P")
    else:
        for g in range(6):
            out[5 * g:5 * g + 5] = M.sbox(w[5 * g:5 * g + 5], kind)
    return out


def update(M, K, scheme, rev, blocks, kind="T"):
    M.acts.append([])
    if scheme != "present":
        w1, w2, w3, w4 = (word(K, m) for m in (1, 2, 3, 4))
        w1 = M.const(w1, PHI_GOLDEN)              # no effect on differences; real value in Concrete
        if scheme == "imdad":
            w2 = layer(M, w2, "P")
            w3 = [M.xor(a, b) for a, b in zip(w3, w2)]
            w4 = [M.xor(a, b) for a, b in zip(w4, w1)]
        else:
            w2 = layer(M, w2, kind) if 2 in blocks else w2
            w3 = [M.xor(a, b) for a, b in zip(w3, w2)]
            w3 = layer(M, w3, kind) if 3 in blocks else w3
            w4 = [M.xor(a, b) for a, b in zip(w4, w1)]
            w4 = layer(M, w4, kind) if 4 in blocks else w4
        w3 = [w3[REV[rev](j)] for j in range(32)]
        w4 = [w4[REV[rev](j)] for j in range(32)]
        K = w4 + w3 + w2 + w1
    K = [K[(i - 61) % 128] for i in range(128)]
    if scheme == "present":
        K[124:128] = M.sbox(K[124:128], "P")
        K[120:124] = M.sbox(K[120:124], "P")
    elif scheme == "cs":
        K[123:128] = M.sbox(K[123:128], kind)
        K[118:123] = M.sbox(K[118:123], kind)
    return K


def bound(scheme, rev, blocks, kind, r, limit, known=None):
    M = Model()
    K = [M.var() for _ in range(128)]
    M.cons([(v, 1) for v in K], 1, np.inf)
    start = list(K)
    for _ in range(r):
        K = update(M, K, scheme, rev, blocks, kind)
    for k, w in (known or {}).items():
        if 0 < w and k < r:
            for s in range(r - k + 1):
                M.cons([(a, c) for u in range(s, s + k) for a, c in M.acts[u]], w, np.inf)
    t = time.time()
    res = M.solve(limit)
    proven = res.status == 0
    lb = getattr(res, "mip_dual_bound", None)
    diff = None if res.x is None else sum(int(round(res.x[v])) << i for i, v in enumerate(start))
    return (res.fun if res.x is not None else None), (res.fun if proven else lb), proven, time.time() - t, diff


SCHEMES = {"PRESENT-128": ("present", "full", (), "P"),
           "Imdad et al.": ("imdad", "full", (), "P"),
           "light": ("cs", "full", (), "T"),
           "medium": ("cs", "full", (2,), "T"),
           "heavy": ("cs", "full", (2, 3), "T"),
           "full": ("cs", "full", (2, 3, 4), "T"),
           "medium, no reversal": ("cs", "none", (2,), "T"),
           "Imdad et al., byte-bit R": ("imdad", "byte-bits", (), "P"),
           "medium, byte-bit R": ("cs", "byte-bits", (2,), "T"),
           "medium, inverse S-box": ("cs", "full", (2,), "I"),
           "full, inverse S-box": ("cs", "full", (2, 3, 4), "I"),
           "medium, PRIMATEs S-box": ("cs", "full", (2,), "A"),
           "full, PRIMATEs S-box": ("cs", "full", (2, 3, 4), "A")}


def real_update(scheme, rev, blocks, kind):
    sb = SBOXES[kind][0]
    if scheme == "present":
        return None
    if scheme == "imdad" and rev == "full":
        return lambda K, i: imdad_update(K, i) ^ ((i & 0x1F) << 62)   # model has no counter
    if scheme == "cs" and rev in ("full", "none"):
        return lambda K, i: final_update(K, i, blocks, rev == "full", sb) ^ ((i & 0x1F) << 62)
    return None


def concrete_update(K, scheme, rev, blocks, kind):
    bits = [(K >> i) & 1 for i in range(128)]
    C = Concrete()
    bits = update(C, bits, scheme, rev, blocks, kind)
    return sum(b << i for i, b in enumerate(bits)), C


for k, (sb, n) in SBOXES.items():
    CLAUSES[k] = clauses(sb, n)

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        for k in SBOXES:
            print(f"S-box {k}: weight {INFO[k][0]:g}, branch number {INFO[k][1]}, {len(CLAUSES[k])} clauses "
                  "(checked: accept exactly the possible patterns)")
        rng = random.Random(7)
        for name, (sch, rev, blocks, kind) in SCHEMES.items():
            f = real_update(sch, rev, blocks, kind)
            if f is None:
                continue
            ok = all(concrete_update(K, sch, rev, blocks, kind)[0] == f(K, 1)
                     for K in (rng.getrandbits(128) for _ in range(200)))
            print(f"  concrete model update == real update ({name}): {ok}")
        # PRESENT-128 key update without the counter
        def pres(K):
            K = ((K << 61) | (K >> 67)) & M128
            K = (K & ~(0xF << 124)) | (PRESENT_SBOX[K >> 124] << 124)
            return (K & ~(0xF << 120)) | (PRESENT_SBOX[(K >> 120) & 0xF] << 120)
        ok = all(concrete_update(K, "present", "full", (), "P")[0] == pres(K)
                 for K in (rng.getrandbits(128) for _ in range(200)))
        print(f"  concrete model update == real update (PRESENT-128): {ok}")
        # cost-0 characteristics for up to four updates hold for random keys: no S-box input differs
        for name in ("PRESENT-128", "light", "medium", "Imdad et al.", "medium, inverse S-box"):
            sch, rev, blocks, kind = SCHEMES[name]
            r = 4 if name != "Imdad et al." else 3
            best, lb, proven, sec, d = bound(sch, rev, blocks, kind, r, 120)
            if best is None or round(best) != 0:
                print(f"  {name}: minimum over {r} updates is {best} (no cost-0 characteristic)")
                continue
            hold = True
            for _ in range(200):
                a = rng.getrandbits(128)
                b = a ^ d
                for _ in range(r):
                    a, Ca = concrete_update(a, sch, rev, blocks, kind)
                    b, Cb = concrete_update(b, sch, rev, blocks, kind)
                    hold &= Ca.ins == Cb.ins
            print(f"  {name}: cost-0 characteristic over {r} updates holds for 200 random keys: {hold}")
        sys.exit()

    names = sys.argv[1].split("|")
    rmax = int(sys.argv[2])
    limit = float(sys.argv[3])
    out = open(sys.argv[4], "a")
    head = (f"Exact S-box patterns. Weights -log2 DP / branch numbers: PRESENT {INFO['P']}, TentLogiX "
            f"{INFO['T']}, inverse x^-1 XOR 7 {INFO['I']}. Time limit {limit:g} s per run.")
    print(head, flush=True)
    out.write(head + "\n")
    for name in names:
        sch, rev, blocks, kind = SCHEMES[name]
        cells, known, best_seen = [], {}, {}
        for r in range(1, rmax + 1):
            best, lb, proven, sec, _ = bound(sch, rev, blocks, kind, r, limit, known)
            split = max([known.get(r - 1, 0)] + [known.get(a, 0) + known.get(r - a, 0) for a in range(1, r)])
            known[r] = round(best) if proven else max(split, math.ceil(lb - 1e-6) if lb is not None else 0)
            cell = f"r={r}: {best:g}" if proven else f"r={r}: >={known[r]} (best {best})"
            cells.append(cell)
            print(f"  {name:26s} {cell}  [{sec:.0f} s]", flush=True)
        out.write(f"{name:26s} " + "; ".join(cells) + "\n")
        out.flush()
    out.close()
