"""Step 19 (Dec 29): ChaoticSCHED with quadratic almost bent S-boxes (Shamash, PRIMATEs) in place of
TentLogiX: key avalanche (seed 11, 100 keys), area model, logic depth of the medium update, weight/branch
number. Fixed points of Shamash are removed with the smallest output constant that leaves no fixed and
no opposite fixed point. Output: step19_ab_instance.txt"""
import random
from step3_compare import SBOXES
from step10_inverse_ksa import round_keys, XOR, MIX
from step8_related_key import ddt_stats
from sbox_tools import report
from sbox_gates import synth
import step7c_depth as d
ORIG = d.COMMON

def fp_free(sb):
    if all(sb[x] != x for x in range(32)):     # already meets the no-fixed-point rule: use as is
        return 0, list(sb)
    for c in range(32):
        t = [v ^ c for v in sb]
        if all(t[x] != x for x in range(32)):
            return c, t
    return None, sb

out = open("step19_ab_instance.txt", "w")
def say(l):
    print(l, flush=True); out.write(l + "\n")
random.seed(11)
KEYS = [random.getrandbits(128) for _ in range(100)]
hw = lambda x: bin(x).count("1")
for name in ("Shamash", "PRIMATE"):
    c, sb = fp_free(SBOXES[name])
    r = report(sb); w, bn = ddt_stats(sb, 5)
    ge = synth(sb, 5)[0]
    tot = [0] * 32
    for k in KEYS:
        r0 = round_keys(k, (2,), sb)
        for b in range(128):
            r1 = round_keys(k ^ (1 << b), (2,), sb)
            for i in range(32):
                tot[i] += hw(r0[i] ^ r1[i])
    av = [100 * t / (64 * 100 * 128) for t in tot]
    first = next((i + 1 for i, v in enumerate(av) if v >= 45), None)
    ks = 8 * ge + MIX + 5 * XOR
    d.COMMON = ORIG.replace(d.func("S", d.NEW_SBOX, 5), d.func("S", sb, 5))
    dge, depth = d.synth(d.ks_module("cs", (2,)))
    ratio = (1884 - 74.6 + ks) / 1884
    say(f"{name} XOR {c}: DU {r['DU']} NL {r['NL']} BU {r['BU']} deg {r['degree']} weight {w:g} BN {bn} | "
        f"S-box {ge:.2f} GE | medium: first RK>=45% {first}, KS {ks:.1f} GE, cipher {ratio:.3f}x, depth {depth}, "
        f"area x delay {ratio * max(depth, 6) / 6:.2f}")
out.close()
