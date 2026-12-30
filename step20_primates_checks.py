"""Step 20 (Dec 29): checks for the medium version of SboxSCHED with the PRIMATEs S-box (used unchanged:
it has no fixed point).
1. First round key with >= 45% key avalanche under the seven bit permutations of Table 5 (same 100 keys,
   seed 11, as step7b), for Imdad et al. and the medium version with TentLogiX and with PRIMATEs.
2. Table 6 row: ones in RK2..RK5 for the all-zero and all-one keys, frequency-test pass rate on the
   2,048 bits of all 32 round keys (same 1,000 keys, seed 2026, as step13; and 10,000 keys, seed 7).
3. Test vectors (RK1-4, RK16, RK32) for the three keys of Appendix A.
4. Number of DDT clauses of the MILP model for PRIMATEs, and the S-box as a table.
Output: step20_primates_checks.txt
"""
import math
import random

from ksa import M128, NEW_SBOX, final_round_keys
from step3_compare import SBOXES
from step7_imdad_sensitivity import REVERSALS, sbox32
from step10_inverse_ksa import round_keys

PRIM = list(SBOXES["PRIMATE"])
assert all(PRIM[x] != x for x in range(32))
hw = lambda x: bin(x).count("1")
PHI = 0x9E3779B9


def rev_nibble_order(w):
    return int(f"{w:08x}"[::-1], 16)


REVS = dict(REVERSALS)
REVS["nibble-order reversal"] = rev_nibble_order
REVS["identity (no permutation)"] = lambda w: w


def T(w, sb):
    r = w & 0xC0000000
    for g in range(6):
        r |= sb[(w >> (5 * g)) & 0x1F] << (5 * g)
    return r


def upd_imdad(K, i, rev):
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    j1 = x1 ^ PHI
    j2 = sbox32(x2)
    K = (j1 << 96) | (j2 << 64) | (rev(x3 ^ j2) << 32) | rev(x4 ^ j1)
    K = ((K << 61) | (K >> 67)) & M128
    return K ^ ((i & 0x1F) << 62)


def upd_medium(K, i, rev, sb):
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    w1 = x1 ^ PHI
    w2 = T(x2, sb)
    K = (w1 << 96) | (w2 << 64) | (rev(x3 ^ w2) << 32) | rev(x4 ^ w1)
    K = ((K << 61) | (K >> 67)) & M128
    K = (K & ~(0x1F << 123)) | (sb[K >> 123] << 123)
    K = (K & ~(0x1F << 118)) | (sb[(K >> 118) & 0x1F] << 118)
    return K ^ ((i & 0x1F) << 62)


def rks(key, upd):
    K, out = key, [key >> 64]
    for i in range(1, 32):
        K = upd(K, i)
        out.append(K >> 64)
    return out


# the local update equals the released code (full reversal) for both S-boxes
for _ in range(20):
    k = random.getrandbits(128)
    assert rks(k, lambda K, i: upd_medium(K, i, REVS["full 32-bit bit reversal (ours)"], NEW_SBOX)) == \
        final_round_keys(k, (2,), True)
    assert rks(k, lambda K, i: upd_medium(K, i, REVS["full 32-bit bit reversal (ours)"], PRIM)) == \
        round_keys(k, (2,), PRIM)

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


def passes(ones, n):
    return math.erfc(abs(2 * ones - n) / math.sqrt(n) / math.sqrt(2)) >= 0.01


if __name__ == "__main__":
    out = open("step20_primates_checks.txt", "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")

    say("1. First RK >= 45% (RK9 %), same R in all designs, 100 keys seed 11")
    say(f"{'bit permutation':34s} {'Imdad':>12s} {'medium TentLogiX':>18s} {'medium PRIMATEs':>18s}")
    for name, rev in REVS.items():
        res = [first45(lambda K, i: upd_imdad(K, i, rev)),
               first45(lambda K, i: upd_medium(K, i, rev, NEW_SBOX)),
               first45(lambda K, i: upd_medium(K, i, rev, PRIM))]
        say(f"{name:34s} " + " ".join(f"{str(f):>6s} ({a:4.1f}%)".rjust(w) for (f, a), w in zip(res, (12, 18, 18))))

    say()
    say("2. Table 6 row, medium with PRIMATEs")
    f = lambda k: round_keys(k, (2,), PRIM)
    z = [hw(x) for x in f(0)[1:5]]
    o = [hw(x) for x in f(M128)[1:5]]
    random.seed(2026)
    npass = 0
    for _ in range(1000):
        r = f(random.getrandbits(128))
        npass += passes(sum(hw(x) for x in r), 2048)
    say(f"zero key RK2-5 {z}; one key RK2-5 {o}; frequency test {100 * npass / 1000:.1f}%; S(0) = {PRIM[0]}")
    random.seed(7)          # larger sample for the paper (Section 5.4): 10,000 other keys
    npass = sum(passes(sum(hw(x) for x in f(random.getrandbits(128))), 2048) for _ in range(10000))
    say(f"frequency test on 10,000 other keys (seed 7): {npass / 100:.2f}%")

    say()
    say("3. Test vectors, medium with PRIMATEs")
    for key in (0, M128, 0x00112233445566778899AABBCCDDEEFF):
        r = f(key)
        say(f"key {key:032X}: " + " ".join(f"RK{i + 1}={r[i]:016X}" for i in (0, 1, 2, 3, 15, 31)))

    say()
    import step8b_related_key_exact as ex
    say(f"4. MILP clauses for PRIMATEs: {len(ex.CLAUSES['A'])}; weight/branch number {ex.INFO['A']}")
    say(f"PRIMATEs S-box: ({', '.join(map(str, PRIM))})")
    out.close()
