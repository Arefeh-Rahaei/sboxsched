"""Step 22 (Dec 29): the key-avalanche ablation of Section 5.4 repeated with the PRIMATEs S-box (used
unchanged) in place of TentLogiX: first round key with >= 45% avalanche (100 random keys, seed 11, all
128 key bits) for
- the two changes to the design of Imdad et al. alone: the 5-bit layer T on w2 without S-boxes after the
  rotation, and two 5-bit S-boxes after the rotation with the PRESENT layer kept on w2;
- the four versions (light, medium, heavy, full) and the medium version without the bit reversal.
TentLogiX is run with the same code as a check against the paper (16, 18, 15; versions 22, 15, 14, 11).
Output: step22_ablation_primates.txt
"""
import random

from ksa import M128, NEW_SBOX, PHI_GOLDEN, _present_sbox32, _rev32, _sbox32
from step3_compare import SBOXES
from step10_inverse_ksa import round_keys

PRIM = list(SBOXES["PRIMATE"])
hw = lambda x: bin(x).count("1")


def make(layer, top):
    """layer: 'present' (eight PRESENT S-boxes on w2) or a 5-bit S-box (layer T on w2);
    top: None or a 5-bit S-box applied to the leftmost 10 bits after the rotation."""
    def upd(K, i):
        x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
        w1 = x1 ^ PHI_GOLDEN
        w2 = _present_sbox32(x2) if layer == "present" else _sbox32(x2, layer, True)
        K = (w1 << 96) | (w2 << 64) | (_rev32(x3 ^ w2) << 32) | _rev32(x4 ^ w1)
        K = ((K << 61) | (K >> 67)) & M128
        if top is not None:
            K = (K & ~(0x1F << 123)) | (top[K >> 123] << 123)
            K = (K & ~(0x1F << 118)) | (top[(K >> 118) & 0x1F] << 118)
        return K ^ ((i & 0x1F) << 62)

    def rks(k):
        res, K = [], k
        for i in range(1, 33):
            res.append(K >> 64)
            K = upd(K, i)
        return res
    return rks


random.seed(11)
KEYS = [random.getrandbits(128) for _ in range(100)]


def first45(f):
    tot = [0] * 32
    for k in KEYS:
        r0 = f(k)
        for bit in range(128):
            r1 = f(k ^ (1 << bit))
            for i in range(32):
                tot[i] += hw(r0[i] ^ r1[i])
    av = [100 * t / (64 * 100 * 128) for t in tot]
    return next((i + 1 for i, v in enumerate(av) if v >= 45), None), av[8]


if __name__ == "__main__":
    # the generic medium update equals the released code for both S-boxes
    for sb in (NEW_SBOX, PRIM):
        k = random.getrandbits(128)
        assert make(sb, sb)(k) == round_keys(k, (2,), sb)
    out = open("step22_ablation_primates.txt", "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")

    say("First round key with >= 45% key avalanche (RK9 %), 100 keys seed 11, all 128 key bits")
    say(f"{'configuration':58s} {'TentLogiX':>14s} {'PRIMATEs':>14s}")
    rows = [("Imdad et al. (PRESENT layer on w2, no S-boxes after rotation)",
             lambda sb: make("present", None)),
            ("5-bit layer T on w2, no S-boxes after rotation", lambda sb: make(sb, None)),
            ("PRESENT layer on w2 + two 5-bit S-boxes after rotation", lambda sb: make("present", sb)),
            ("medium (layer T on w2 + two 5-bit S-boxes after rotation)", lambda sb: make(sb, sb)),
            ("light", lambda sb: (lambda k: round_keys(k, (), sb))),
            ("heavy", lambda sb: (lambda k: round_keys(k, (2, 3), sb))),
            ("full", lambda sb: (lambda k: round_keys(k, (2, 3, 4), sb)))]
    for name, mk in rows:
        res = [first45(mk(sb)) for sb in (NEW_SBOX, PRIM)]
        say(f"{name:58s} " + " ".join(f"{str(f):>4s} ({a:4.1f}%)".rjust(14) for f, a in res))
    out.close()
