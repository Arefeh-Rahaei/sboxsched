"""Step 16: further S-box metrics (Dec 23, 2026).

(1) Number of linearly independent quadratic equations in the input bits x and output bits y,
    r_Q = 56 - rank of the 32 x 56 matrix of all monomials of degree <= 2 in (x, y) (1 + 10 + 45 = 56),
    evaluated on the 32 pairs (x, S(x)). Every 5-bit S-box has at least 56 - 32 = 24; more equations help
    algebraic attacks (Courtois and Pieprzyk 2002).
(2) Differential branch number min over a != 0 of wt(a) + wt(b) with DDT[a][b] > 0, and linear branch
    number min over (a, b) != 0 with W(a, b) != 0 of wt(a) + wt(b).
(3) The same r_Q over the whole tent-logistic search and the random baseline would need the search
    tables; here: TentLogiX, the compared S-boxes, the inverse function and 10,000 random permutations.
Output: step16_algebraic.txt
"""
import random
from itertools import combinations

from step3_compare import SBOXES
from step9_power_maps import power_map

N = 5


def rank_gf2(rows):
    rows = list(rows)
    r = 0
    ncols = max(rows).bit_length() if rows else 0
    for c in range(ncols):
        piv = next((i for i in range(r, len(rows)) if rows[i] >> c & 1), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i] >> c & 1:
                rows[i] ^= rows[r]
        r += 1
    return r


def quad_eqs(s):
    # columns = monomials; build per monomial a 32-bit column vector, rank of the 56 columns
    pts = [[(x >> i) & 1 for i in range(N)] + [(s[x] >> i) & 1 for i in range(N)] for x in range(32)]
    cols = [(1 << 32) - 1]
    for i in range(2 * N):
        cols.append(sum(p[i] << k for k, p in enumerate(pts)))
    for i, j in combinations(range(2 * N), 2):
        cols.append(sum((p[i] & p[j]) << k for k, p in enumerate(pts)))
    return len(cols) - rank_gf2(cols)


def branch_numbers(s):
    wt = lambda v: bin(v).count("1")
    bd = min(wt(a) + wt(s[x] ^ s[x ^ a]) for a in range(1, 32) for x in range(32))
    bl = 99
    for a in range(32):
        for b in range(32):
            if a == 0 and b == 0:
                continue
            w = sum((-1) ** (wt(a & x) + wt(b & s[x]) & 1) for x in range(32))
            if w != 0:
                bl = min(bl, wt(a) + wt(b))
    return bd, bl


if __name__ == "__main__":
    out = open("step16_algebraic.txt", "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")

    boxes = dict(SBOXES)
    inv = power_map(30)
    boxes["inverse x^-1 XOR 3"] = [v ^ 3 for v in inv]
    boxes["inverse x^-1 XOR 7"] = [v ^ 7 for v in inv]
    say(f"{'S-box':40s} quadratic eqs  diff. BN  lin. BN")
    for name, s in boxes.items():
        q = quad_eqs(s)
        bd, bl = branch_numbers(s)
        say(f"{name:40s} {q:5d}        {bd:3d}      {bl:3d}")
    rng = random.Random(2026)
    hist = {}
    for _ in range(10000):
        p = list(range(32))
        rng.shuffle(p)
        q = quad_eqs(p)
        hist[q] = hist.get(q, 0) + 1
    say()
    say(f"10,000 random permutations (seed 2026): quadratic equations {dict(sorted(hist.items()))}")
    out.close()
