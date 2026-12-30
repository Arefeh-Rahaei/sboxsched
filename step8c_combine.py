"""Step 8c: combine the exact-pattern bounds (step8b) with the branch-number bounds (step8, cut runs).

The exact model adds constraints to the branch-number model, so a lower bound of the latter is also a
lower bound of the former. For the inverse and PRIMATEs S-boxes, the branch-number model is the TentLogiX model with
weight 4 instead of 3 (both have branch number 2 and all S-boxes in a version have the same weight), so
its bounds are 4/3 of the TentLogiX ones. Lower bounds: maximum of all valid bounds, made monotone and
closed under sums of shorter runs. Upper bounds: cost of the best solution found by the exact model for
r or more updates. Output: step8c_combined.txt
"""
import re

ROWS = [("PRESENT-128", None, "step8_parts/part1.txt", 1.0),
        ("Imdad et al.", "step8b_parts/ex1.txt", "step8_parts/cut1.txt", 1.0),
        ("Full", "step8b_parts/ex5.txt", "step8_parts/cut3.txt", 1.0),
        ("Heavy", "step8b_parts/ex4.txt", "step8_parts/cut7.txt", 1.0),
        ("Medium", "step8b_parts/ex3.txt", "step8_parts/cut2.txt", 1.0),
        ("Light", "step8b_parts/ex2.txt", "step8_parts/part3.txt", 1.0),
        ("Medium, no reversal", "step8b_parts/ex6.txt", "step8_parts/cut4.txt", 1.0),
        ("Imdad et al., byte R", "step8b_parts/ex7.txt", "step8_parts/cut5.txt", 1.0),
        ("Medium, byte R", "step8b_parts/ex8.txt", "step8_parts/cut6.txt", 1.0),
        ("Medium, inverse", "step8b_parts/ex9.txt", "step8_parts/cut2.txt", 4 / 3),
        ("Full, inverse", "step8b_parts/ex10.txt", "step8_parts/cut3.txt", 4 / 3),
        ("Medium, PRIMATEs", "step8b_parts/ex11.txt", "step8_parts/cut2.txt", 4 / 3),
        ("Full, PRIMATEs", "step8b_parts/ex12.txt", "step8_parts/cut3.txt", 4 / 3)]


def parse(fn):
    lb, best = {}, {}
    if fn is None:
        return lb, best
    for line in open(fn):
        for m in re.finditer(r"r=(\d+): (>=)?(\d+(?:\.\d+)?)(?: \(best ([\w.]+)\))?", line):
            r = int(m.group(1))
            v = float(m.group(3))
            lb[r] = v
            if m.group(2):
                best[r] = None if m.group(4) == "None" else float(m.group(4))
            else:
                best[r] = v
    return lb, best


out = open("step8c_combined.txt", "w")
for name, exact, relaxed, scale in ROWS:
    le, be = parse(exact)
    lr, br = parse(relaxed)
    if exact is None:                 # PRESENT-128: cost 0 everywhere, found in the branch-number model
        le, be = lr, br               # (no active S-box, so the trail is valid in the exact model too)
    LB, cells = {}, []
    for r in range(1, 17):
        v = max(le.get(r, 0), scale * lr.get(r, 0))
        v = max([v, LB.get(r - 1, 0)] + [LB[a] + LB[r - a] for a in range(1, r)])
        LB[r] = v
    for r in range(1, 17):
        ubs = [be[q] for q in be if q >= r and be[q] is not None]
        ub = min(ubs) if ubs else None
        lo = int(round(LB[r] + 1e-9)) if abs(LB[r] - round(LB[r])) < 1e-6 else int(LB[r]) + 1
        if ub is not None and round(ub) == lo:
            cells.append(str(lo))
        else:
            cells.append(f"{lo}-{int(round(ub)) if ub is not None else '?'}")
    line = f"{name:22s} " + " ".join(f"{c:>6s}" for c in cells)
    print(line)
    out.write(line + "\n")
out.close()
