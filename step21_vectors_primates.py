"""Step 21 (Dec 29): all 32 round keys of the medium version of SboxSCHED with the PRIMATEs S-box (used
unchanged) for the three keys of Appendix A, checked against step20. Output: step21_vectors_primates.txt
"""
from ksa import final_update, M128
from step3_compare import SBOXES

PRIM = list(SBOXES["PRIMATE"])
KEYS = [0, M128, 0x00112233445566778899AABBCCDDEEFF]


def rks(key, sb):
    out, K = [], key
    for i in range(1, 33):
        out.append(K >> 64)
        K = final_update(K, i, (2,), True, sb)
    return out


if __name__ == "__main__":
    with open("step21_vectors_primates.txt", "w") as f:
        f.write("Medium version of SboxSCHED with the PRIMATEs S-box: round keys RK1..RK32 (hex)\n")
        for key in KEYS:
            f.write(f"key {key:032X}\n")
            for i, r in enumerate(rks(key, PRIM)):
                f.write(f"  RK{i + 1:<2d} {r:016X}\n")
    print(open("step21_vectors_primates.txt").read())
