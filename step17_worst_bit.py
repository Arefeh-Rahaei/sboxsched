"""Step 17 (Dec 29): key avalanche of the slowest key bit, and the threshold check.

Same keys as step6_final_ksa.py (seed 11, 100 keys). For every key bit, the average share of round-key
bits that change, per round key; first round key with >= 45% for the slowest key bit. Also the first round
key with >= 40%, 45% and 48% of the average over all key bits.
Output: step17_worst_bit.txt
"""
import random

from ksa import present_round_keys, imdad_round_keys, final_round_keys

SCHEMES = {"PRESENT-128": lambda k: present_round_keys(k, 128), "Imdad et al.": imdad_round_keys,
           "full": lambda k: final_round_keys(k, (2, 3, 4)), "heavy": lambda k: final_round_keys(k, (2, 3)),
           "medium": lambda k: final_round_keys(k, (2,)), "light": lambda k: final_round_keys(k, ()),
           "medium, no reversal": lambda k: final_round_keys(k, (2,), False)}
hw = lambda x: bin(x).count("1")
random.seed(11)
KEYS = [random.getrandbits(128) for _ in range(100)]
out = open("step17_worst_bit.txt", "w")
for name, f in SCHEMES.items():
    tot = [[0] * 32 for _ in range(128)]
    for k in KEYS:
        r0 = f(k)
        for b in range(128):
            r1 = f(k ^ (1 << b))
            row = tot[b]
            for i in range(32):
                row[i] += hw(r0[i] ^ r1[i])
    av = [[100 * t / (64 * len(KEYS)) for t in row] for row in tot]
    firsts = [next((i + 1 for i, v in enumerate(a) if v >= 45), None) for a in av]
    slow = None if None in firsts else max(firsts)
    worst_bit = None if slow is None else firsts.index(slow)
    mean = [sum(av[b][i] for b in range(128)) / 128 for i in range(32)]
    thr = {t: next((i + 1 for i, v in enumerate(mean) if v >= t), None) for t in (40, 45, 48)}
    line = (f"{name:22s} average: first RK >= 40/45/48%: {thr[40]}/{thr[45]}/{thr[48]} | slowest key bit "
            f"reaches 45% at RK {slow} (bit {worst_bit}); bits never reaching 45%: {firsts.count(None)}")
    print(line, flush=True)
    out.write(line + "\n")
out.close()
