"""Same-reversal comparison: Imdad et al. and ChaoticSCHED versions under each plausible bit-reversal R.
Also: Table 11 count (31 updates, key not counted -> PRESENT gives the paper's 16). Dec 14, 2026.
Output: step7b_reversal_all.txt
"""
import random

from ksa import M128, NEW_SBOX, final_round_keys
from step7_imdad_sensitivity import REVERSALS, sbox32, rev_full

hw = lambda x: bin(x).count("1")


def rev_nibble_order(w):    # reverse the order of the eight nibbles (reversing a hex string)
    return int(f"{w:08x}"[::-1], 16)


REVS = dict(REVERSALS)
REVS["nibble-order reversal"] = rev_nibble_order
REVS["identity (no permutation)"] = lambda w: w   # added Dec 22 (reviewer, Table 5)
PHI = 0x9E3779B9


def T(w):
    r = w & 0xC0000000
    for g in range(6):
        r |= NEW_SBOX[(w >> (5 * g)) & 0x1F] << (5 * g)
    return r


def upd_imdad(K, i, rev):
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    j1 = x1 ^ PHI
    j2 = sbox32(x2)
    K = (j1 << 96) | (j2 << 64) | (rev(x3 ^ j2) << 32) | rev(x4 ^ j1)
    K = ((K << 61) | (K >> 67)) & M128
    return K ^ ((i & 0x1F) << 62)


def upd_cs(K, i, rev, blocks):
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    w1 = x1 ^ PHI
    w2 = T(x2) if 2 in blocks else x2
    w3 = x3 ^ w2
    w3 = T(w3) if 3 in blocks else w3
    w4 = x4 ^ w1
    w4 = T(w4) if 4 in blocks else w4
    K = (w1 << 96) | (w2 << 64) | (rev(w3) << 32) | rev(w4)
    K = ((K << 61) | (K >> 67)) & M128
    K = (K & ~(0x1F << 123)) | (NEW_SBOX[K >> 123] << 123)
    K = (K & ~(0x1F << 118)) | (NEW_SBOX[(K >> 118) & 0x1F] << 118)
    return K ^ ((i & 0x1F) << 62)


def rks(key, upd):
    K, out = key, [key >> 64]
    for i in range(1, 32):
        K = upd(K, i)
        out.append(K >> 64)
    return out


for b in [(), (2,), (2, 3), (2, 3, 4)]:          # same as the final code for the full reversal
    k = random.getrandbits(128)
    assert rks(k, lambda K, i: upd_cs(K, i, rev_full, b)) == final_round_keys(k, b, True)

random.seed(11)
KEYS = [random.getrandbits(128) for _ in range(100)]


def first45(upd):
    tot, n = [0] * 32, 0
    for k in KEYS:
        r0 = rks(k, upd)
        for bit in range(128):
            r1 = rks(k ^ (1 << bit), upd)
            for i in range(32):
                tot[i] += hw(r0[i] ^ r1[i])
            n += 1
    a = [100 * t / (64 * n) for t in tot]
    return next((i + 1 for i, v in enumerate(a) if v >= 45), None), a[8]


A, B = 0x2a1145cfce0db6e38eaff175d39c90dc, 0x2a1145cfcf0db6e38eaff175d39c90dc
out = open("step7b_reversal_all.txt", "w")
head = f"{'reversal R':34s} {'T11*':>5s} | first RK >= 45% (RK9 %):  Imdad   light   medium  14-S   full"
print(head, flush=True)
out.write("Same R in all designs. T11* = Imdad count for their Table 11 pair with 31 updates (paper 779).\n" + head + "\n")
SCH = [("Imdad", lambda r: (lambda K, i: upd_imdad(K, i, r)))]
SCH += [(n, (lambda bb: (lambda r: (lambda K, i: upd_cs(K, i, r, bb))))(b))
        for n, b in [("light", ()), ("medium", (2,)), ("14", (2, 3)), ("full", (2, 3, 4))]]
for rn, rv in REVS.items():
    t11 = sum(hw(a ^ b) for a, b in zip(rks(A, SCH[0][1](rv))[1:], rks(B, SCH[0][1](rv))[1:]))
    cells = []
    for _, mk in SCH:
        f, a9 = first45(mk(rv))
        cells.append(f"{str(f or '--'):>3} ({a9:4.1f})")
    line = f"{rn:34s} {t11:5d} | " + "  ".join(cells)
    print(line, flush=True)
    out.write(line + "\n")
out.close()
