"""Checks of our re-implementation of Imdad et al. (Symmetry 2022), Dec 14, 2026.

1) Round-key counting conventions for their Table 11 one-bit key pair (PRESENT-128: paper 16, Imdad: 779).
2) Sensitivity of key avalanche to the unknown details: bit-reversal operation and golden-ratio constant.
Output: step7_imdad_sensitivity.txt
"""
import random

from ksa import M128, PRESENT_SBOX, present_round_keys

hw = lambda x: bin(x).count("1")


def p(line=""):
    print(line, flush=True)
    out.write(line + "\n")


def rev_full(w):            # bit j <-> bit 31-j (our choice)
    return int(f"{w:032b}"[::-1], 2)


def rev_bytes_bits(w):      # reverse the bits inside each byte
    return sum(int(f"{(w >> (8 * j)) & 0xFF:08b}"[::-1], 2) << (8 * j) for j in range(4))


def rev_byte_order(w):      # reverse the order of the four bytes
    return int.from_bytes(w.to_bytes(4, "big"), "little")


def rev_nibble_bits(w):     # reverse the bits inside each nibble
    return sum(int(f"{(w >> (4 * j)) & 0xF:04b}"[::-1], 2) << (4 * j) for j in range(8))


def rev_halves(w):          # swap the two 16-bit halves
    return ((w << 16) | (w >> 16)) & 0xFFFFFFFF


REVERSALS = {"full 32-bit bit reversal (ours)": rev_full, "bit reversal inside each byte": rev_bytes_bits,
             "byte-order reversal": rev_byte_order, "bit reversal inside each nibble": rev_nibble_bits,
             "swap of 16-bit halves": rev_halves}
CONSTANTS = {"0x9E3779B9 (ours)": 0x9E3779B9, "0x61C88647": 0x61C88647, "0x19E3779B": 0x19E3779B}


def sbox32(w):
    return sum(PRESENT_SBOX[(w >> (4 * j)) & 0xF] << (4 * j) for j in range(8))


def update(K, i, rev, phi):
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    j1 = x1 ^ phi
    j2 = sbox32(x2)
    j3 = rev(x3 ^ j2)
    j4 = rev(x4 ^ j1)
    K = (j1 << 96) | (j2 << 64) | (j3 << 32) | j4
    K = ((K << 61) | (K >> 67)) & M128
    return K ^ ((i & 0x1F) << 62)


def present_update(K, i):
    K = ((K << 61) | (K >> 67)) & M128
    K = (K & ~(0xF << 124)) | (PRESENT_SBOX[K >> 124] << 124)
    K = (K & ~(0xF << 120)) | (PRESENT_SBOX[(K >> 120) & 0xF] << 120)
    return K ^ ((i & 0x1F) << 62)


def keys(key, upd, first_i, n_updates, keep_first):
    """Round keys = left 64 bits; keep_first: include the key itself as RK1."""
    K, rks, i = key, [], first_i
    if keep_first:
        rks.append(K >> 64)
    for _ in range(n_updates):
        K = upd(K, i)
        rks.append(K >> 64)
        i += 1
    return rks


if __name__ == "__main__":
    out = open("step7_imdad_sensitivity.txt", "w")
    A, B = 0x2a1145cfce0db6e38eaff175d39c90dc, 0x2a1145cfcf0db6e38eaff175d39c90dc
    assert keys(A, present_update, 1, 31, True) == present_round_keys(A, 128)
    CONV = {"RK1..RK32: key + 31 updates, i = 1..31 (ours, PRESENT)": (1, 31, True),
            "RK2..RK32: 31 updates only, i = 1..31": (1, 31, False),
            "32 updates, i = 1..32, key not counted": (1, 32, False),
            "RK1..RK32 with i = 0..30": (0, 31, True),
            "32 updates, i = 0..31, key not counted": (0, 32, False)}
    p("1) Table 11 one-bit key pair: total round-key bit difference (paper: PRESENT-128 16, Imdad et al. 779)")
    p(f"   {'convention':58s} PRESENT  Imdad (ours)")
    for name, (fi, nu, kf) in CONV.items():
        dp = sum(hw(a ^ b) for a, b in zip(keys(A, present_update, fi, nu, kf), keys(B, present_update, fi, nu, kf)))
        up = lambda K, i: update(K, i, rev_full, 0x9E3779B9)
        di = sum(hw(a ^ b) for a, b in zip(keys(A, up, fi, nu, kf), keys(B, up, fi, nu, kf)))
        p(f"   {name:58s} {dp:5d}  {di:6d}")
    p()
    p("   Imdad variants, convention RK1..RK32 (ours) / 31 updates only:")
    for rn, rv in REVERSALS.items():
        for cn, c in CONSTANTS.items():
            up = (lambda r, cc: (lambda K, i: update(K, i, r, cc)))(rv, c)
            d1 = sum(hw(a ^ b) for a, b in zip(keys(A, up, 1, 31, True), keys(B, up, 1, 31, True)))
            d2 = sum(hw(a ^ b) for a, b in zip(keys(A, up, 1, 31, False), keys(B, up, 1, 31, False)))
            p(f"   {rn:34s} {cn:18s} {d1:5d} / {d2:5d}")
    p()

    random.seed(11)
    KEYS = [random.getrandbits(128) for _ in range(100)]


    def avalanche(upd):
        tot, n = [0] * 32, 0
        for k in KEYS:
            r0 = keys(k, upd, 1, 31, True)
            for b in range(128):
                r1 = keys(k ^ (1 << b), upd, 1, 31, True)
                for i in range(32):
                    tot[i] += hw(r0[i] ^ r1[i])
                n += 1
        a = [100 * t / (64 * n) for t in tot]
        first = next((i + 1 for i, v in enumerate(a) if v >= 45), None)
        return a, first


    p("2) key avalanche of Imdad et al. under other choices (100 random keys x 128 bits, seed 11, as step6)")
    runs = [(rn, rv, "0x9E3779B9 (ours)", 0x9E3779B9) for rn, rv in REVERSALS.items()]
    runs += [("full 32-bit bit reversal (ours)", rev_full, cn, c) for cn, c in CONSTANTS.items() if c != 0x9E3779B9]
    for rn, rv, cn, c in runs:
        a, first = avalanche((lambda r, cc: (lambda K, i: update(K, i, r, cc)))(rv, c))
        p(f"   {rn:34s} {cn:18s} RK9 {a[8]:5.1f}  RK17 {a[16]:5.1f}  RK32 {a[31]:5.1f}  first RK >= 45%: {first}")
    out.close()
