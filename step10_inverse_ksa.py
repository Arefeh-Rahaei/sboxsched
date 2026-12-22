"""Step 10: ChaoticSCHED with the inverse function x^-1 XOR c in place of TentLogiX (reviewer question, Sec 5.3).

Same structure as the final design (ksa.final_update), only the 5-bit S-box changes, in the word-mixing
layers and in the two S-boxes after the rotation. Key avalanche as in step6_final_ksa.py (seed 11,
100 keys x 128 key bits), area model as in step6 (S-boxes + 64 XOR + NOTs for Phi + 5 XOR), and the
differential weight and branch number that the related-key model of step8 uses.
Output: step10_inverse_ksa.txt
"""
import random
import re

from ksa import final_update, NEW_SBOX, M128, PHI_GOLDEN
from step8_related_key import ddt_stats
from step9_power_maps import power_map
from sbox_tools import report

INV = power_map(30)
SBOXES = {"TentLogiX": NEW_SBOX,
          "x^-1 XOR 7": [v ^ 7 for v in INV],
          "x^-1 XOR 3": [v ^ 3 for v in INV]}
AREA_SB = {"TentLogiX": float(re.search(r"TentLogiX \(new.*?\)\s+([\d.]+)", open("step3_gates.txt").read()).group(1)),
           "x^-1 XOR 7": 73.60, "x^-1 XOR 3": 77.94}  # step9_power_maps.txt
VERSIONS = {"light": (), "medium": (2,), "heavy": (2, 3), "full": (2, 3, 4)}
XOR, NOT = 2.67, 0.67
MIX = 64 * XOR + bin(PHI_GOLDEN).count("1") * NOT
hw = lambda x: bin(x).count("1")


def round_keys(key, blocks, sb, rounds=32):
    keys, K = [], key & M128
    for i in range(1, rounds + 1):
        keys.append(K >> 64)
        K = final_update(K, i, blocks, True, sb)
    return keys


if __name__ == "__main__":
    out = open("step10_inverse_ksa.txt", "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")

    for name, sb in SBOXES.items():
        r = report(sb)
        w, bn = ddt_stats(sb, 5)
        say(f"{name:12s} DU {r['DU']} NL {r['NL']} BU {r['BU']} deg {r['degree']} fixed {len(r['fixed_points'])} "
            f"opp {sum(sb[x] == x ^ 31 for x in range(32))} | weight -log2 DP {w:g}, branch number {bn}")
    say()
    random.seed(11)
    keys = [random.getrandbits(128) for _ in range(100)]
    say("Key avalanche (% of round-key bits changed; 100 keys x 128 bits) and key-schedule logic per update")
    say(f"{'S-box':12s} {'version':7s} {'KS GE':>7} {'cipher':>6} | RK9   RK17  RK32 | first RK >= 45%")
    for name, sb in SBOXES.items():
        for vname, blocks in VERSIONS.items():
            tot, n = [0] * 32, 0
            for k in keys:
                r0 = round_keys(k, blocks, sb)
                for b in range(128):
                    r1 = round_keys(k ^ (1 << b), blocks, sb)
                    for i in range(32):
                        tot[i] += hw(r0[i] ^ r1[i])
                    n += 1
            a = [100 * t / (64 * n) for t in tot]
            first = next((i + 1 for i, v in enumerate(a) if v >= 45), "--")
            ge = (2 + 6 * len(blocks)) * AREA_SB[name] + MIX + 5 * XOR
            ratio = (1886.0 - (2 * 30.65 + 5 * XOR) + ge) / 1886.0
            say(f"{name:12s} {vname:7s} {ge:7.1f} {ratio:5.2f}x | {a[8]:5.1f} {a[16]:5.1f} {a[31]:5.1f} | {first}")
    out.close()
