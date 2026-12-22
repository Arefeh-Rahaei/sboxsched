"""Step 14: logic depth and area of one update of the medium version with x^-1 XOR 7 in place of
TentLogiX, and of the S-box x^-1 XOR 7 alone (same flow as step7c_depth.py). Dec 22, 2026.
Output: step14_depth_inverse.txt
"""
import step7c_depth as d
from step9_power_maps import power_map

INV7 = [v ^ 7 for v in power_map(30)]
d.COMMON = d.COMMON.replace(d.func("S", d.NEW_SBOX, 5), d.func("S", INV7, 5))

if __name__ == "__main__":
    rows = [("medium, x^-1 XOR 7", d.ks_module("cs", (2,))), ("full, x^-1 XOR 7", d.ks_module("cs", (2, 3, 4))),
            ("x^-1 XOR 7 S-box alone", "module top(input [4:0] x, output [4:0] y);\n" + d.COMMON
             + "\nassign y = S(x);\nendmodule")]
    with open("step14_depth_inverse.txt", "w") as f:
        for name, src in rows:
            ge, depth = d.synth(src)
            line = f"{name:30s} depth {depth:3d}   area {ge:8.2f} GE"
            print(line, flush=True)
            f.write(line + "\n")
