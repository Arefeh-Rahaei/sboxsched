"""Step 18 (Dec 29): number of possible one-bit -> one-bit differential transitions (of 25) per S-box.
PRESENT's S-box criteria require zero such transitions for its 4-bit S-box. Output: step18_one_bit.txt"""
from step3_compare import SBOXES
from step9_power_maps import power_map

boxes = dict(SBOXES)
inv = power_map(30)
boxes["inverse x^-1 XOR 7"] = [v ^ 7 for v in inv]
boxes["inverse x^-1 XOR 3"] = [v ^ 3 for v in inv]
one = [1 << i for i in range(5)]
with open("step18_one_bit.txt", "w") as f:
    for n, s in boxes.items():
        c = sum(1 for a in one for b in one if any(s[x] ^ s[x ^ a] == b for x in range(32)))
        f.write(f"{n:40s} {c:2d} of 25\n")
        print(f"{n:40s} {c:2d} of 25")
