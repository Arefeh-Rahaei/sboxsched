"""Logic depth (critical path in gates) of one key-schedule update, and of one PRESENT round for reference.

Each update is written as one combinational Verilog module (register in -> next register out, round
counter as a 5-bit input) and synthesized with the same Yosys + ABC flow as the S-boxes (best area of
1-4 ABC passes). Depth = longest path in gates (Yosys ltp -noff). Area of the same netlist is printed as a
check of the additive area model of Section 5.5. Output: step7c_depth.txt
"""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "tools", "pylib"))
import yowasp_yosys  # noqa: E402

from ksa import NEW_SBOX, PRESENT_SBOX  # noqa: E402

GE = {"AND": 1.33, "OR": 1.33, "NAND": 1.0, "NOR": 1.0, "XOR": 2.67, "XNOR": 2.67, "NOT": 0.67}
PERM = [16 * j % 63 if j != 63 else 63 for j in range(64)]          # PRESENT bit permutation


def func(name, table, bits):
    s = [f"function [{bits - 1}:0] {name}; input [{bits - 1}:0] x; case (x)"]
    s += [f"  {bits}'d{i}: {name} = {bits}'d{v};" for i, v in enumerate(table)]
    s += [f"  default: {name} = {bits}'d0;", "endcase endfunction"]
    return "\n".join(s)


COMMON = "\n".join([
    func("S", NEW_SBOX, 5), func("P", PRESENT_SBOX, 4),
    "function [31:0] T; input [31:0] w; T = {w[31:30], S(w[29:25]), S(w[24:20]), S(w[19:15]), "
    "S(w[14:10]), S(w[9:5]), S(w[4:0])}; endfunction",
    "function [31:0] P8; input [31:0] w; P8 = {P(w[31:28]), P(w[27:24]), P(w[23:20]), P(w[19:16]), "
    "P(w[15:12]), P(w[11:8]), P(w[7:4]), P(w[3:0])}; endfunction",
    "function [31:0] R; input [31:0] w; integer j; begin for (j = 0; j < 32; j = j + 1) R[j] = w[31 - j]; "
    "end endfunction"])


def ks_module(kind, blocks=()):
    v = ["module top(input [127:0] k, input [4:0] i, output [127:0] y);", COMMON]
    if kind == "present":
        v += ["wire [127:0] r = {k[66:0], k[127:67]};",
              "assign y = {P(r[127:124]), P(r[123:120]), r[119:67], r[66:62] ^ i, r[61:0]};"]
    else:
        v += ["wire [31:0] x1 = k[127:96], x2 = k[95:64], x3 = k[63:32], x4 = k[31:0];",
              "wire [31:0] w1 = x1 ^ 32'h9E3779B9;"]
        if kind == "imdad":
            v += ["wire [31:0] w2 = P8(x2);", "wire [31:0] w3 = x3 ^ w2;", "wire [31:0] w4 = x4 ^ w1;"]
        else:
            v += [f"wire [31:0] w2 = {'T(x2)' if 2 in blocks else 'x2'};",
                  f"wire [31:0] w3 = {'T(x3 ^ w2)' if 3 in blocks else 'x3 ^ w2'};",
                  f"wire [31:0] w4 = {'T(x4 ^ w1)' if 4 in blocks else 'x4 ^ w1'};"]
        v += ["wire [127:0] c = {w1, w2, R(w3), R(w4)};", "wire [127:0] r = {c[66:0], c[127:67]};"]
        if kind == "imdad":
            v += ["assign y = {r[127:67], r[66:62] ^ i, r[61:0]};"]
        else:
            v += ["assign y = {S(r[127:123]), S(r[122:118]), r[117:67], r[66:62] ^ i, r[61:0]};"]
    v += ["endmodule"]
    return "\n".join(v)


def round_module():
    v = ["module top(input [63:0] s, input [63:0] rk, output [63:0] y);", COMMON,
         "wire [63:0] t = s ^ rk;", "wire [63:0] u = {P8(t[63:32]), P8(t[31:0])};"]
    v += [f"assign y[{PERM[j]}] = u[{j}];" for j in range(64)]
    v += ["endmodule"]
    return "\n".join(v)


def synth(src):
    d = "tools/work"
    os.makedirs(d, exist_ok=True)
    open(f"{d}/m.v", "w").write(src)
    best = None
    for rounds in range(1, 5):
        log = f"{d}/dlog{rounds}.txt"
        script = ("read_verilog tools/work/m.v; synth -top top -flatten; "
                  + "abc -g AND,NAND,OR,NOR,XOR,XNOR; opt_clean; " * rounds + "stat; ltp -noff")
        yowasp_yosys.run_yosys(["-q", "-l", log, "-p", script])
        txt = open(log).read()
        st = txt.split("Printing statistics")[-1]
        counts = {g: int(n) for n, g in re.findall(r"(\d+)\s+\$_([A-Z]+)_", st)}
        ge = sum(GE[g] * n for g, n in counts.items())
        depth = int(re.findall(r"length=(\d+)", txt)[-1])
        if best is None or ge < best[0]:
            best = (ge, depth)
    return best


if __name__ == "__main__":
    rows = [("PRESENT round (data path, reference)", round_module()),
            ("PRESENT-128 key update", ks_module("present")),
            ("Imdad et al. key update", ks_module("imdad")),
            ("ChaoticSCHED light", ks_module("cs", ())),
            ("ChaoticSCHED medium", ks_module("cs", (2,))),
            ("ChaoticSCHED 14 S-boxes", ks_module("cs", (2, 3))),
            ("ChaoticSCHED full", ks_module("cs", (2, 3, 4))),
            ("TentLogiX S-box alone", "module top(input [4:0] x, output [4:0] y);\n" + COMMON
             + "\nassign y = S(x);\nendmodule"),
            ("PRESENT S-box alone", "module top(input [3:0] x, output [3:0] y);\n" + COMMON
             + "\nassign y = P(x);\nendmodule")]
    with open("step7c_depth.txt", "w") as f:
        f.write("Logic depth = longest path in 2-input gates and inverters (Yosys ltp), smallest-area netlist of "
                "1-4 ABC passes. Area of the same netlist (GE) as a check.\n")
        for name, src in rows:
            ge, depth = synth(src)
            line = f"{name:40s} depth {depth:3d}   area {ge:8.2f} GE"
            print(line, flush=True)
            f.write(line + "\n")
