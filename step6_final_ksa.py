"""FINAL key-schedule evaluation (one run, design fixed Dec 14, 2026).

Schemes: PRESENT-128, Imdad et al. (Symmetry 2022, our implementation), ChaoticSCHED light/medium/14/full
(with bit reversal), and the medium version without bit reversal (ablation).
All use the PRESENT round-key convention: RK1 = left 64 bits of the key.
Outputs: step6_ksa_final.txt, step6_avalanche.csv
"""
import csv
import math
import random
import re

from ksa import present_round_keys, imdad_round_keys, final_round_keys, FINAL_VERSIONS, PHI_GOLDEN

SCHEMES = {"PRESENT-128": lambda k: present_round_keys(k, 128),
           "Imdad et al.": imdad_round_keys}
for name, b in FINAL_VERSIONS.items():
    SCHEMES["ChaoticSCHED " + name] = (lambda bb: (lambda k: final_round_keys(k, bb, True)))(b)
SCHEMES["medium, no reversal"] = lambda k: final_round_keys(k, (2,), False)

# area model (GE), Section 5.1: S-boxes + 64 XOR (word mixing) + NOTs for Phi + 5 XOR (counter); wires free
XOR, NOT = 2.67, 0.67
gates = open("step3_gates.txt").read()
SB_PRESENT = float(re.search(r"PRESENT \(4-bit, reference\)\s+([\d.]+)", gates).group(1))
SB_TL = float(re.search(r"TentLogiX \(new.*?\)\s+([\d.]+)", gates).group(1))
MIX = 64 * XOR + bin(PHI_GOLDEN).count("1") * NOT
AREA = {"PRESENT-128": 2 * SB_PRESENT + 5 * XOR,
        "Imdad et al.": 8 * SB_PRESENT + MIX + 5 * XOR}
for name, b in FINAL_VERSIONS.items():
    AREA["ChaoticSCHED " + name] = (2 + 6 * len(b)) * SB_TL + MIX + 5 * XOR
AREA["medium, no reversal"] = AREA["ChaoticSCHED medium"]
TOTAL_PRESENT = 1886.0

hw = lambda x: bin(x).count("1")
out = open("step6_ksa_final.txt", "w")


def p(line=""):
    print(line, flush=True)
    out.write(line + "\n")


# 0) check of our Imdad implementation against the one-bit key pair of their Table 11
A, B = 0x2a1145cfce0db6e38eaff175d39c90dc, 0x2a1145cfcf0db6e38eaff175d39c90dc
dsum = lambda f: sum(hw(a ^ b) for a, b in zip(f(A), f(B)))
p(f"Imdad Table 11 key pair, total round-key bit difference: PRESENT-128 {dsum(SCHEMES['PRESENT-128'])} "
  f"(paper 16), Imdad et al. {dsum(SCHEMES['Imdad et al.'])} (paper 779)")
p()

random.seed(2026)
p("1) key bits never affecting a round key (20 keys) / round-key bits always 0 or always 1 (2000 keys)")
for name, f in SCHEMES.items():
    unused = set()
    for _ in range(20):
        k = random.getrandbits(128)
        r0 = f(k)
        unused |= {b for b in range(128) if f(k ^ (1 << b)) == r0}
    z, o = (1 << 64) - 1, 0
    for _ in range(2000):
        for r in f(random.getrandbits(128)):
            z &= ~r
            o |= r
    p(f"   {name:24s} unused: {sorted(unused) or 'none'}; constant bits: {hw(z) + 64 - hw(o)}")
p()

random.seed(11)
keys = [random.getrandbits(128) for _ in range(100)]
aval = {}
for name, f in SCHEMES.items():
    tot, n = [0] * 32, 0
    for k in keys:
        r0 = f(k)
        for b in range(128):
            r1 = f(k ^ (1 << b))
            for i in range(32):
                tot[i] += hw(r0[i] ^ r1[i])
            n += 1
    aval[name] = [100 * t / (64 * n) for t in tot]
with open("step6_avalanche.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["round"] + list(aval))
    for i in range(32):
        w.writerow([i + 1] + [f"{aval[s][i]:.2f}" for s in aval])

p("2) area and key avalanche (% of round-key bits changed by a 1-bit key flip; 100 keys x 128 bits)")
p(f"   {'scheme':24s} {'KS GE':>7} {'cipher':>6} | RK5   RK9  RK17  RK32 | first RK >= 45%")
for name in SCHEMES:
    a = aval[name]
    first = next((i + 1 for i, v in enumerate(a) if v >= 45), "--")
    ratio = (TOTAL_PRESENT - AREA["PRESENT-128"] + AREA[name]) / TOTAL_PRESENT
    p(f"   {name:24s} {AREA[name]:7.1f} {ratio:5.2f}x | {a[4]:5.1f} {a[8]:5.1f} {a[16]:5.1f} {a[31]:5.1f} | {first}")
p()

p("3) special keys: Hamming weight of RK1..RK6")
for kname, k in (("all-zero key", 0), ("all-one key", (1 << 128) - 1)):
    for name, f in SCHEMES.items():
        p(f"   {kname:13s} {name:24s} " + " ".join(f"{hw(x):3d}" for x in f(k)[:6]))
p()

random.seed(2026)
p("4) 1000 random keys x 32 round keys: frequency test pass / average Hamming weight / bit difference")
for name, f in SCHEMES.items():
    passed, hws, diffs = 0, [], [0.0] * 31
    for _ in range(1000):
        r = f(random.getrandbits(128))
        for x in r:
            passed += math.erfc(abs(2 * hw(x) - 64) / 8 / math.sqrt(2)) >= 0.01
            hws.append(hw(x))
        for i in range(31):
            diffs[i] += hw(r[i] ^ r[i + 1]) / 64 / 1000
    p(f"   {name:24s} {100 * passed / 32000:6.2f}% | {100 * sum(hws) / (64 * len(hws)):5.2f}% | "
      f"{100 * min(diffs):4.1f}..{100 * max(diffs):4.1f}%")
out.close()
