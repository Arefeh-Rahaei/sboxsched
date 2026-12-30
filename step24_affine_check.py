"""Step 24 (Dec 30): the affine key-bit check of step6_extra_checks.py (part 2) for the key schedules it did not
cover: heavy version, and the medium version with PRIMATEs and with x^-1 XOR 7. A key bit enters the round keys only
affinely if flipping it changes all 32 round keys by the same difference for every key; same 8 random keys (seed 5).
Output: step24_affine_check.txt
"""
import random

from ksa import final_round_keys
from step3_compare import SBOXES
from step10_inverse_ksa import round_keys
from step9_power_maps import power_map

PRIM = list(SBOXES["PRIMATE"])
INV7 = [v ^ 7 for v in power_map(30)]
random.seed(5)
keys8 = [random.getrandbits(128) for _ in range(8)]
with open("step24_affine_check.txt", "w") as out:
    out.write("Key bits that enter the round keys only affinely (same difference for 8 random keys, seed 5)\n")
    for name, f in {"heavy (TentLogiX)": lambda k: final_round_keys(k, (2, 3)),
                    "medium, PRIMATEs": lambda k: round_keys(k, (2,), PRIM),
                    "medium, x^-1 XOR 7": lambda k: round_keys(k, (2,), INV7)}.items():
        lin = [b for b in range(128)
               if len({tuple(x ^ y for x, y in zip(f(k), f(k ^ (1 << b)))) for k in keys8}) == 1]
        line = f"   {name:22s} {len(lin)}"
        print(line)
        out.write(line + "\n")
