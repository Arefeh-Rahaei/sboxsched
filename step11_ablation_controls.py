"""Step 11: controls for the Section 5.4 ablation (reviewer points 2 and 3, Dec 22).

(a) Is the gain from TentLogiX or from any 5-bit layer on w2? Replace TentLogiX in the w2 layer by
    x^-1 XOR c and by 20 random fixed-point-free 5-bit permutations (without and with the two S-boxes
    after the rotation).
(b) Isolate the second difference correctly: Imdad et al. (PRESENT layer on w2) plus two TentLogiX
    S-boxes after the rotation, as in the medium version (the Dec 14 ablation used PRESENT S-boxes there).
Key avalanche as in step6 (seed 11, 100 keys x 128 key bits).
Output: step11_ablation_controls.txt
"""
import random
import statistics

from ksa import M128, _rev32, _present_sbox32, _sbox32, NEW_SBOX, PHI_GOLDEN, PRESENT_SBOX
from step9_power_maps import power_map

INV = power_map(30)


def make(layer, top):
    """layer: 'present' or a 5-bit S-box table; top: None, 'present' or a 5-bit S-box table."""
    def upd(K, i):
        x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
        w1 = x1 ^ PHI_GOLDEN
        w2 = _present_sbox32(x2) if layer == "present" else _sbox32(x2, layer, True)
        w3, w4 = _rev32(x3 ^ w2), _rev32(x4 ^ w1)
        K = (w1 << 96) | (w2 << 64) | (w3 << 32) | w4
        K = ((K << 61) | (K >> 67)) & M128
        if top == "present":
            K = (K & ~(0xF << 124)) | (PRESENT_SBOX[K >> 124] << 124)
            K = (K & ~(0xF << 120)) | (PRESENT_SBOX[(K >> 120) & 0xF] << 120)
        elif top is not None:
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
    tot, n = [0] * 32, 0
    for k in KEYS:
        r0 = f(k)
        for bit in range(128):
            r1 = f(k ^ (1 << bit))
            for i in range(32):
                tot[i] += bin(r0[i] ^ r1[i]).count("1")
            n += 1
    av = [100 * t / (64 * n) for t in tot]
    return next((i + 1 for i, v in enumerate(av) if v >= 45), None), av


if __name__ == "__main__":
    out = open("step11_ablation_controls.txt", "w")

    def say(line=""):
        print(line, flush=True)
        out.write(line + "\n")

    say("First round key with >= 45% key avalanche (100 keys x 128 bits, seed 11); RK9 / RK17 in %")
    named = {"Imdad et al. (PRESENT layer on w2, no S-boxes after rotation)": ("present", None),
             "Imdad et al. + two PRESENT S-boxes after rotation": ("present", "present"),
             "Imdad et al. + two TentLogiX S-boxes after rotation": ("present", NEW_SBOX),
             "TentLogiX layer on w2, no S-boxes after rotation": (NEW_SBOX, None),
             "x^-1 XOR 7 layer on w2, no S-boxes after rotation": ([v ^ 7 for v in INV], None),
             "x^-1 XOR 3 layer on w2, no S-boxes after rotation": ([v ^ 3 for v in INV], None),
             "medium (TentLogiX layer + two TentLogiX after rotation)": (NEW_SBOX, NEW_SBOX)}
    for name, (a, b) in named.items():
        r, av = first45(make(a, b))
        say(f"  {name:62s} {r}   ({av[8]:.1f} / {av[16]:.1f})")

    rng = random.Random(2412)
    perms = []
    while len(perms) < 20:
        p = list(range(32))
        rng.shuffle(p)
        if all(p[x] != x for x in range(32)):
            perms.append(p)
    say()
    for label, top in (("random 5-bit layer on w2, no S-boxes after rotation", False),
                       ("random 5-bit S-box in layer and after rotation (medium structure)", True)):
        res = [first45(make(p, p if top else None))[0] for p in perms]
        say(f"  {label}: 20 fixed-point-free random permutations (seed 2412)")
        say(f"     first RK >= 45%: {sorted(res)}; median {statistics.median(res)}, min {min(res)}, max {max(res)}")
    out.close()
