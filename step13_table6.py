"""Step 13: Table 6 for all key schedules (PRESENT-128, Imdad et al., four ChaoticSCHED versions), Dec 22.

Same 1,000 random keys (seed 2026) for every key schedule:
- special keys: ones in RK2..RK5 for the all-zero and all-one keys;
- frequency (monobit) test of NIST SP 800-22 on the 2,048 bits of all 32 round keys, alpha = 0.01;
- average Hamming weight of the round keys (% of 64 bits);
- fraction of bits that differ between RK_i and RK_{i+1}, averaged over the keys; min and max over
  the 31 consecutive pairs.
Also the exact pass rate of the frequency test for uniformly random bits (64 and 2,048 bits), and the
mean and standard deviation of the number of ones in a random 64-bit word.
Output: step13_table6.txt
"""
import math
import random

from ksa import present_round_keys, imdad_round_keys, final_round_keys, M128

hw = lambda x: bin(x).count("1")
SCHEMES = {"PRESENT-128": lambda k: present_round_keys(k, 128), "Imdad et al.": imdad_round_keys,
           "Full": lambda k: final_round_keys(k, (2, 3, 4)), "Heavy": lambda k: final_round_keys(k, (2, 3)),
           "Medium": lambda k: final_round_keys(k, (2,)), "Light": lambda k: final_round_keys(k, ())}


def passes(ones, n):
    return math.erfc(abs(2 * ones - n) / math.sqrt(n) / math.sqrt(2)) >= 0.01


def expected_pass(n):
    return sum(math.comb(n, k) for k in range(n + 1) if passes(k, n)) / 2 ** n


if __name__ == "__main__":
    out = open("step13_table6.txt", "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")

    say(f"Random 64-bit word: ones = 32 +- {math.sqrt(64 * 0.25):.1f} (one standard deviation)")
    say(f"Exact pass rate of the frequency test for random bits: 64 bits {100 * expected_pass(64):.2f}%, "
        f"2,048 bits {100 * expected_pass(2048):.2f}%")
    say()
    say(f"{'Key schedule':14s} | {'zero key RK2-5':16s} | {'one key RK2-5':16s} | freq 2048 | HW avg | bit diff min-max")
    for name, f in SCHEMES.items():
        z = [hw(x) for x in f(0)[1:5]]
        o = [hw(x) for x in f(M128)[1:5]]
        random.seed(2026)
        npass, ones, diffs = 0, 0, [0.0] * 31
        for _ in range(1000):
            r = f(random.getrandbits(128))
            tot = sum(hw(x) for x in r)
            npass += passes(tot, 2048)
            ones += tot
            for i in range(31):
                diffs[i] += hw(r[i] ^ r[i + 1]) / 64 / 1000
        say(f"{name:14s} | {str(z):16s} | {str(o):16s} | {100 * npass / 1000:7.1f}% | {100 * ones / (2048 * 1000):5.2f}% | "
            f"{100 * min(diffs):.1f}-{100 * max(diffs):.1f}%")
    out.close()
