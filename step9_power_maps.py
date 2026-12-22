"""Step 9: power maps x^d in GF(2^5) as reference S-boxes (reviewer check, Table 4).

Field: GF(2^5) with x^5 + x^2 + 1. For every exponent d (1..30; 31 is prime, so every x^d is a
permutation), compute DU, NL, BU, degree and fixed points. For the inverse x^-1 = x^30, XOR a
constant c onto the output to remove its fixed points (0 and 1); this keeps DU, NL, BU and degree.
Synthesize x^-1 (with c) and the degree-3 power maps with the same Yosys/ABC flow as Table 4.
Output: step9_power_maps.txt
"""
from sbox_tools import report
from sbox_gates import synth

POLY = 0b100101  # x^5 + x^2 + 1


def gf_mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a & 32:
            a ^= POLY
    return r


def gf_pow(x, d):
    r = 1
    for _ in range(d):
        r = gf_mul(r, x)
    return r if x else 0


def power_map(d):
    return [gf_pow(x, d) for x in range(32)]


if __name__ == "__main__":
    out = open("step9_power_maps.txt", "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")

    say("Power maps x^d in GF(2^5), polynomial x^5+x^2+1 (cyclotomic coset representatives d)")
    say(f"{'d':>3} {'coset':22s} {'DU':>3} {'NL':>3} {'BU':>3} {'deg':>3} {'fixed':>5}")
    seen = set()
    for d in range(1, 31):
        coset = sorted({(d << k) % 31 for k in range(5)})
        if min(coset) in seen:
            continue
        seen.add(min(coset))
        r = report(power_map(d))
        say(f"{d:>3} {str(coset):22s} {r['DU']:>3} {r['NL']:>3} {r['BU']:>3} {r['degree']:>3} "
            f"{len(r['fixed_points']):>5}")

    inv = power_map(30)
    assert all(gf_mul(x, inv[x]) == 1 for x in range(1, 32))
    good = []
    for c in range(32):
        s = [v ^ c for v in inv]
        fp = sum(s[x] == x for x in range(32))
        ofp = sum(s[x] == x ^ 31 for x in range(32))
        if fp == 0:
            good.append((c, ofp))
    say()
    say(f"x^-1 XOR c without fixed points: c in {[c for c, _ in good]}")
    say(f"  opposite fixed points for each such c: {good}")
    both = [c for c, ofp in good if ofp == 0]
    say(f"  constants with no fixed and no opposite fixed point: {both}")
    c = min(both)
    s_inv = [v ^ c for v in inv]
    r = report(s_inv)
    say(f"Chosen c = {c} (smallest such constant): table {s_inv}")
    dev = max(abs(r['SAC_min'] - 0.5), abs(r['SAC_max'] - 0.5))
    say(f"  DU {r['DU']} NL {r['NL']} eps {r['LP_bias']:.4f} BU {r['BU']} degree {r['degree']} "
        f"fixed {r['fixed_points']} SAC avg {r['SAC_avg']:.3f} SAC dev {dev:.3f} BIC-SAC {r['BIC_SAC']:.3f}")
    say(f"  opposite fixed points: {[x for x in range(32) if s_inv[x] == x ^ 31]}")
    say()
    say("Area of x^-1 XOR c for every constant c without fixed and opposite fixed points:")
    for cc in both:
        ge, cnt = synth([v ^ cc for v in inv], 5)
        say(f"  c = {cc:2d}: {ge:7.2f} GE")
    say()
    say("Area with the Table 4 flow (best of 1-4 ABC passes):")
    for name, table in [("x^-1 (plain)", inv),
                        ("x^7", power_map(7)), ("x^11", power_map(11)), ("x^13", power_map(13)),
                        ("x^3", power_map(3)), ("x^5", power_map(5))]:
        ge, cnt = synth(table, 5)
        say(f"  {name:14s} {ge:7.2f} GE  gates={sum(cnt.values())}  "
            + " ".join(f"{g}={cnt[g]}" for g in sorted(cnt)))
    out.close()
