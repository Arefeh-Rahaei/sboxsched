"""Step 23 (Dec 29): logic depth and area x delay of all four SboxSCHED versions with the PRIMATEs S-box
(used unchanged), with the same synthesis flow as step7c_depth.py and the same area model as Table 8
(base 1,884 GE; PRESENT-128 key-schedule logic 74.6 GE; cipher area x max(depth, 6)/6).
Output: step23_depth_primates.txt
"""
import step7c_depth as d
from sbox_gates import synth as synth_sbox
from step3_compare import SBOXES
from step10_inverse_ksa import MIX, XOR

PRIM = list(SBOXES["PRIMATE"])
d.COMMON = d.COMMON.replace(d.func("S", d.NEW_SBOX, 5), d.func("S", PRIM, 5))
ge_s = synth_sbox(PRIM, 5)[0]

with open("step23_depth_primates.txt", "w") as out:
    def say(line):
        print(line, flush=True)
        out.write(line + "\n")

    say(f"PRIMATEs S-box {ge_s:.2f} GE. Version: S-boxes per update, KS logic (model), cipher area (rel.), "
        f"depth, area x delay (rel.), netlist area")
    for name, blocks in (("light", ()), ("medium", (2,)), ("heavy", (2, 3)), ("full", (2, 3, 4))):
        n = 2 + 6 * len(blocks)
        ks = n * ge_s + MIX + 5 * XOR
        ratio = (1884 - 74.6 + ks) / 1884
        net, depth = d.synth(d.ks_module("cs", blocks))
        say(f"{name:7s} {n:2d} S-boxes  KS {ks:7.1f} GE  cipher {ratio:.3f}x  depth {depth:2d}  "
            f"area x delay {ratio * max(depth, 6) / 6:.2f}  (netlist {net:.1f} GE)")
