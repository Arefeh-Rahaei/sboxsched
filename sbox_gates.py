"""Step 3B: hardware cost of each S-box with Yosys + ABC (same flow for all S-boxes).

Gate costs (UMC 180 nm, as used in the SKINNY paper, Beierle et al. CRYPTO 2016):
NAND/NOR = 1 GE, AND/OR = 1.33 GE, XOR/XNOR = 2.67 GE, NOT = 0.67 GE.
ABC is run 4 times in a row and the smallest circuit is kept (heuristic upper bound).
Output: step3_gates.txt
"""
import os
import re
import sys


sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "tools", "pylib"))
import yowasp_yosys  # noqa: E402

from step3_compare import SBOXES  # noqa: E402
from ksa import PRESENT_SBOX  # noqa: E402

GE = {"AND": 1.33, "OR": 1.33, "NAND": 1.0, "NOR": 1.0, "XOR": 2.67, "XNOR": 2.67, "NOT": 0.67}


def verilog(name, table, bits):
    lines = [f"module {name}(input [{bits - 1}:0] x, output reg [{bits - 1}:0] y);",
             "  always @* case (x)"]
    lines += [f"    {bits}'d{i}: y = {bits}'d{v};" for i, v in enumerate(table)]
    lines += [f"    default: y = {bits}'d0;", "  endcase", "endmodule"]
    return "\n".join(lines)


def synth(table, bits):
    """Yosys (WebAssembly) only sees the current folder, so work in tools/work with relative paths."""
    best = None
    d = "tools/work"
    os.makedirs(d, exist_ok=True)
    if True:
        v = f"{d}/s.v"
        open(v, "w").write(verilog("sbox", table, bits))
        for rounds in range(1, 5):
            log = f"{d}/log{rounds}.txt"
            script = (f"read_verilog {v}; synth -top sbox -flatten; "
                      + "abc -g AND,NAND,OR,NOR,XOR,XNOR; opt_clean; " * rounds + "stat")
            yowasp_yosys.run_yosys(["-q", "-l", log, "-p", script])
            txt = open(log).read().split("Printing statistics")[-1]
            counts = {g: int(n) for n, g in re.findall(r"(\d+)\s+\$_([A-Z]+)_", txt)}
            ge = sum(GE[g] * n for g, n in counts.items())
            if best is None or ge < best[0]:
                best = (ge, counts)
    return best


if __name__ == "__main__":
    rows = [("PRESENT (4-bit, reference)", PRESENT_SBOX, 4)] + [(n, s, 5) for n, s in SBOXES.items()]
    with open("step3_gates.txt", "w") as f:
        for name, table, bits in rows:
            ge, c = synth(table, bits)
            line = (f"{name:36s} {ge:7.2f} GE   gates={sum(c.values()):3d}  "
                    + " ".join(f"{g}={c[g]}" for g in sorted(c)))
            print(line, flush=True)
            f.write(line + "\n")
        f.write("\nGE: NAND/NOR 1, AND/OR 1.33, XOR/XNOR 2.67, NOT 0.67 (UMC 180nm values from the SKINNY paper).\n"
                "Same Yosys+ABC flow for every S-box; best of 1-4 ABC passes.\n")
