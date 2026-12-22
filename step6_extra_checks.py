"""Extra checks for Section 4/5 (Dec 14, 2026), design unchanged:
(1) ablation: which of the two differences from Imdad et al. gives the diffusion gain;
(2) no key bit enters the round keys only linearly;
(3) test vectors of the medium version.
Output: step6_extra_checks.txt, step6_test_vectors_medium.txt
"""
import random

from ksa import (M128, _rev32, _present_sbox32, _sbox32, NEW_SBOX, PHI_GOLDEN, PRESENT_SBOX,
                 final_round_keys, imdad_round_keys, present_round_keys)

out = open("step6_extra_checks.txt", "w")


def p(line=""):
    print(line, flush=True)
    out.write(line + "\n")


def make(sbox_w2, top):
    def upd(K, i):
        x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
        w1 = x1 ^ PHI_GOLDEN
        w2 = _present_sbox32(x2) if sbox_w2 == "present" else _sbox32(x2, NEW_SBOX, True)
        w3, w4 = _rev32(x3 ^ w2), _rev32(x4 ^ w1)
        K = (w1 << 96) | (w2 << 64) | (w3 << 32) | w4
        K = ((K << 61) | (K >> 67)) & M128
        if top == "present":
            K = (K & ~(0xF << 124)) | (PRESENT_SBOX[K >> 124] << 124)
            K = (K & ~(0xF << 120)) | (PRESENT_SBOX[(K >> 120) & 0xF] << 120)
        elif top == "tentlogix":
            K = (K & ~(0x1F << 123)) | (NEW_SBOX[K >> 123] << 123)
            K = (K & ~(0x1F << 118)) | (NEW_SBOX[(K >> 118) & 0x1F] << 118)
        return K ^ ((i & 0x1F) << 62)

    def rks(k):
        res, K = [], k
        for i in range(1, 33):
            res.append(K >> 64)
            K = upd(K, i)
        return res
    return rks


p("1) ablation (100 random keys x 128 key bits, seed 11)")
random.seed(11)
keys = [random.getrandbits(128) for _ in range(100)]
for name, (a, b) in {"Imdad et al. (PRESENT S-boxes on w2, no top S-boxes)": ("present", None),
                     "Imdad et al. + two PRESENT S-boxes after the rotation": ("present", "present"),
                     "TentLogiX layer on w2, no top S-boxes": ("tentlogix", None),
                     "ChaoticSCHED medium (TentLogiX on w2 + two top S-boxes)": ("tentlogix", "tentlogix")}.items():
    f = make(a, b)
    tot, n = [0] * 32, 0
    for k in keys:
        r0 = f(k)
        for bit in range(128):
            r1 = f(k ^ (1 << bit))
            for i in range(32):
                tot[i] += bin(r0[i] ^ r1[i]).count("1")
            n += 1
    av = [100 * t / (64 * n) for t in tot]
    first = next((i + 1 for i, v in enumerate(av) if v >= 45), None)
    p(f"   {name:58s} RK9 {av[8]:5.1f}  RK17 {av[16]:5.1f}  first RK >= 45%: {first}")

p()
p("2) key bits whose flip changes all 32 round keys by one fixed difference for 8 random keys (linear key bits)")
random.seed(5)
keys8 = [random.getrandbits(128) for _ in range(8)]
for name, f in {"PRESENT-128": lambda k: present_round_keys(k, 128), "Imdad et al.": imdad_round_keys,
                "ChaoticSCHED light": lambda k: final_round_keys(k, ()),
                "ChaoticSCHED medium": lambda k: final_round_keys(k, (2,)),
                "ChaoticSCHED full": lambda k: final_round_keys(k, (2, 3, 4)),
                "medium, no reversal": lambda k: final_round_keys(k, (2,), False)}.items():
    lin = []
    for b in range(128):
        diffs = {tuple(x ^ y for x, y in zip(f(k), f(k ^ (1 << b)))) for k in keys8}
        if len(diffs) == 1:
            lin.append(b)
    p(f"   {name:22s} {len(lin)}")

lines = []
for name, k in {"00000000000000000000000000000000": 0, "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF": (1 << 128) - 1,
                "00112233445566778899AABBCCDDEEFF": 0x00112233445566778899AABBCCDDEEFF}.items():
    rk = final_round_keys(k, (2,))
    lines.append(f"key {name}")
    lines += [f"  RK{i:<2d} {rk[i - 1]:016X}" for i in range(1, 33)]
open("step6_test_vectors_medium.txt", "w").write("\n".join(lines) + "\n")
p()
p("3) test vectors (medium version) written to step6_test_vectors_medium.txt")
out.close()
