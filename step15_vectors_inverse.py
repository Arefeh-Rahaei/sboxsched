"""Step 15: test vectors (Dec 22, 2026).
(1) Check the medium-version vectors of Table A.1 against ksa.py.
(2) Round keys of the medium version with x^-1 XOR 7 (GF(2^5), polynomial x^5+x^2+1) in place of TentLogiX.
(3) For the repository: the register after each step of the first update (medium version, key 0011..EEFF).
Output: step15_vectors_inverse.txt
"""
from ksa import final_update, NEW_SBOX, M128, PHI_GOLDEN, _sbox32, _rev32
from step9_power_maps import power_map

INV7 = [v ^ 7 for v in power_map(30)]
KEYS = [0, M128, 0x00112233445566778899AABBCCDDEEFF]
PICK = [1, 2, 3, 4, 16, 32]


def rks(key, sb):
    out, K = [], key
    for i in range(1, 33):
        out.append(K >> 64)
        K = final_update(K, i, (2,), True, sb)
    return out


if __name__ == "__main__":
    f = open("step15_vectors_inverse.txt", "w")

    def say(line=""):
        print(line)
        f.write(line + "\n")

    for name, sb in (("medium, TentLogiX", NEW_SBOX), ("medium, x^-1 XOR 7", INV7)):
        say(name)
        r = [rks(k, sb) for k in KEYS]
        for j in PICK:
            say(f"  RK{j:<3d} " + "  ".join(f"{x[j - 1]:016X}" for x in r))
    say()
    say("x^-1 XOR 7 table: " + str(INV7))
    say()
    K = KEYS[2]
    say(f"Steps of the first update, medium version (TentLogiX), key {K:032X}")
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    w1 = x1 ^ PHI_GOLDEN
    w2 = _sbox32(x2, NEW_SBOX, True)
    w3, w4 = _rev32(x3 ^ w2), _rev32(x4 ^ w1)
    S1 = (w1 << 96) | (w2 << 64) | (w3 << 32) | w4
    S2 = ((S1 << 61) | (S1 >> 67)) & M128
    S3 = (S2 & ~(0x1F << 123)) | (NEW_SBOX[S2 >> 123] << 123)
    S3 = (S3 & ~(0x1F << 118)) | (NEW_SBOX[(S3 >> 118) & 0x1F] << 118)
    S4 = S3 ^ (1 << 62)
    assert S4 == final_update(K, 1, (2,), True, NEW_SBOX)
    for n, v in (("after Step 1", S1), ("after Step 2", S2), ("after Step 3", S3), ("after Step 4", S4)):
        say(f"  {n}: {v:032X}")
    f.close()
