"""Step 12: special keys without the constant, and the frequency test on 2,048-bit sequences (Dec 22).

(1) Hamming weight of RK2..RK5 for the all-zero and all-one keys, with Phi = 0x9E3779B9 and with Phi = 0,
    to see how much of the balance comes from the constant.
(2) NIST SP 800-22 frequency (monobit) test on the concatenation of all 32 round keys (2,048 bits) of
    each of 1,000 random keys (seed 2026), since the test needs at least 100 bits; the 64-bit version
    of Table 6 is repeated as a check.
Output: step12_special_freq.txt
"""
import math
import random

from ksa import (M128, NEW_SBOX, PHI_GOLDEN, PRESENT_SBOX, final_update, imdad_update,
                 present_round_keys, imdad_round_keys, final_round_keys)

hw = lambda x: bin(x).count("1")


def rks(update, key):
    res, K = [], key & M128
    for i in range(1, 33):
        res.append(K >> 64)
        K = update(K, i)
    return res


def p_value(bits, n):
    return math.erfc(abs(2 * hw(bits) - n) / math.sqrt(n) / math.sqrt(2))


if __name__ == "__main__":
    out = open("step12_special_freq.txt", "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")

    say(f"TentLogiX S(0) = {NEW_SBOX[0]} ({hw(NEW_SBOX[0])} ones); PRESENT S(0) = {PRESENT_SBOX[0]}; "
        f"Phi has {hw(PHI_GOLDEN)} ones")
    say("1) ones in RK2..RK5")
    for phi in (PHI_GOLDEN, 0):
        for kname, k in (("all-zero", 0), ("all-one", M128)):
            imd = rks(lambda K, i: imdad_update(K, i, phi), k)
            med = rks(lambda K, i: final_update(K, i, (2,), True, NEW_SBOX, phi), k)
            ful = rks(lambda K, i: final_update(K, i, (2, 3, 4), True, NEW_SBOX, phi), k)
            say(f"   Phi={phi:#010x} {kname:9s} Imdad {[hw(x) for x in imd[1:5]]}  medium {[hw(x) for x in med[1:5]]}"
                f"  full {[hw(x) for x in ful[1:5]]}")
    say()
    schemes = {"PRESENT-128": lambda k: present_round_keys(k, 128), "Imdad et al.": imdad_round_keys,
               "Full": lambda k: final_round_keys(k, (2, 3, 4)), "Medium": lambda k: final_round_keys(k, (2,))}
    say("2) frequency test pass rate at significance 0.01 (1,000 random keys, seed 2026)")
    for name, f in schemes.items():
        random.seed(2026)
        p64 = p2048 = 0
        for _ in range(1000):
            r = f(random.getrandbits(128))
            p64 += sum(p_value(x, 64) >= 0.01 for x in r)
            cat = 0
            for x in r:
                cat = (cat << 64) | x
            p2048 += p_value(cat, 2048) >= 0.01
        say(f"   {name:14s} 64-bit round keys {100 * p64 / 32000:6.2f}%   2,048-bit sequences {100 * p2048 / 1000:6.1f}%")
    out.close()
