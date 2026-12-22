"""Key schedules: official PRESENT (80/128, checked with test vectors), the thesis ChaoticSCHED
(unchanged, for reference) and the fixed ChaoticSCHED.
"""
from sbox_tools import generate_s_box

M128 = (1 << 128) - 1
M80 = (1 << 80) - 1
PRESENT_SBOX = [0xC, 0x5, 0x6, 0xB, 0x9, 0x0, 0xA, 0xD, 0x3, 0xE, 0xF, 0x8, 0x4, 0x7, 0x1, 0x2]


# ------------------------------------------------------------- official PRESENT
def present_round_keys(key, keybits=128):
    """32 round keys K1..K32, as in the PRESENT paper (Bogdanov et al., CHES 2007)."""
    keys = []
    if keybits == 80:
        K = key & M80
        for i in range(1, 33):
            keys.append(K >> 16)
            K = ((K << 61) | (K >> 19)) & M80
            K = (K & ~(0xF << 76)) | (PRESENT_SBOX[K >> 76] << 76)
            K ^= (i & 0x1F) << 15
    else:
        K = key & M128
        for i in range(1, 33):
            keys.append(K >> 64)
            K = ((K << 61) | (K >> 67)) & M128
            K = (K & ~(0xF << 124)) | (PRESENT_SBOX[K >> 124] << 124)
            K = (K & ~(0xF << 120)) | (PRESENT_SBOX[(K >> 120) & 0xF] << 120)
            K ^= (i & 0x1F) << 62
    return keys


def present_encrypt(pt, key, keybits):
    rk = present_round_keys(key, keybits)
    s = pt
    for i in range(31):
        s ^= rk[i]
        s = sum(PRESENT_SBOX[(s >> (4 * j)) & 0xF] << (4 * j) for j in range(16))
        s = sum(((s >> b) & 1) << (63 if b == 63 else (16 * b) % 63) for b in range(64))
    return s ^ rk[31]


# ------------------------------------------------------------- ChaoticSCHED
OLD_SBOX = generate_s_box(0.66, 4.5)        # thesis Table 9
NEW_SBOX = generate_s_box(0.18, 1.45)       # Step 1 result
PHI_GOLDEN = 0x9E3779B9                     # golden-ratio constant (fractional part of phi * 2^32)


def _sbox32(x, sb, keep_top2):
    """S-box on the six 5-bit groups of bits 0..29; bits 30,31 kept (fixed) or dropped (thesis)."""
    r = (x & 0xC0000000) if keep_top2 else 0
    for i in range(6):
        r |= sb[(x >> (5 * i)) & 0x1F] << (5 * i)
    return r


def _sbox32_inv(y, inv_sb):
    r = y & 0xC0000000
    for i in range(6):
        r |= inv_sb[(y >> (5 * i)) & 0x1F] << (5 * i)
    return r


def chaotic_update(K, i, sb, phi, fixed=True):
    """One key-register update. fixed=False reproduces the thesis code exactly."""
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    J1 = x1 ^ phi
    J2 = _sbox32(x2, sb, fixed)
    J3 = _sbox32(x3 ^ J2, sb, fixed)
    J4 = _sbox32(x4 ^ J1, sb, fixed)
    K = (J1 << 96) | (J2 << 64) | (J3 << 32) | J4
    K = ((K << 61) | (K >> 67)) & M128
    K = (K & ~(0x1F << 123)) | (sb[K >> 123] << 123)
    K = (K & ~(0x1F << 118)) | (sb[(K >> 118) & 0x1F] << 118)
    if fixed:
        K ^= (i & 0x1F) << 62                 # full 5-bit round counter (as in PRESENT)
    else:
        K ^= ((i & 0x01) * 0x1F) << 62        # thesis: only the last bit of the counter
    return K


def chaotic_update_inverse(K, i, sb, phi):
    """Inverse of the fixed update: shows the update is a permutation (no key bits lost)."""
    inv = [0] * 32
    for x, y in enumerate(sb):
        inv[y] = x
    K ^= (i & 0x1F) << 62
    K = (K & ~(0x1F << 118)) | (inv[(K >> 118) & 0x1F] << 118)
    K = (K & ~(0x1F << 123)) | (inv[K >> 123] << 123)
    K = ((K >> 61) | (K << 67)) & M128
    J1, J2, J3, J4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    x1 = J1 ^ phi
    x2 = _sbox32_inv(J2, inv)
    x3 = _sbox32_inv(J3, inv) ^ J2
    x4 = _sbox32_inv(J4, inv) ^ J1
    return (x1 << 96) | (x2 << 64) | (x3 << 32) | x4


def chaotic_round_keys(key, fixed=True, sb=None, phi=None, rounds=32):
    """32 round keys, same order as the thesis: update with counter i, then take the left 64 bits."""
    if sb is None:
        sb = NEW_SBOX if fixed else OLD_SBOX
    if phi is None:
        phi = PHI_GOLDEN if fixed else 0xFFFFFFFF
    keys, K = [], key & M128
    for i in range(rounds):
        K = chaotic_update(K, i, sb, phi, fixed)
        keys.append(K >> 64)
    return keys


# ------------------------------------------------------------- lighter versions (cost / security trade-off)
# blocks = which of J2, J3, J4 get the S-box layer (6 S-boxes each); the 2 top S-boxes are always there.
VARIANTS = {"full (20 S-boxes)": (2, 3, 4), "14 S-boxes": (2, 3), "medium (8 S-boxes)": (2,), "light (2 S-boxes)": ()}


def variant_update(K, i, blocks, sb=NEW_SBOX, phi=PHI_GOLDEN):
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    J1 = x1 ^ phi
    J2 = _sbox32(x2, sb, True) if 2 in blocks else x2
    J3 = _sbox32(x3 ^ J2, sb, True) if 3 in blocks else x3 ^ J2
    J4 = _sbox32(x4 ^ J1, sb, True) if 4 in blocks else x4 ^ J1
    K = (J1 << 96) | (J2 << 64) | (J3 << 32) | J4
    K = ((K << 61) | (K >> 67)) & M128
    K = (K & ~(0x1F << 123)) | (sb[K >> 123] << 123)
    K = (K & ~(0x1F << 118)) | (sb[(K >> 118) & 0x1F] << 118)
    return K ^ ((i & 0x1F) << 62)


def variant_update_inverse(K, i, blocks, sb=NEW_SBOX, phi=PHI_GOLDEN):
    inv = [0] * 32
    for x, y in enumerate(sb):
        inv[y] = x
    K ^= (i & 0x1F) << 62
    K = (K & ~(0x1F << 118)) | (inv[(K >> 118) & 0x1F] << 118)
    K = (K & ~(0x1F << 123)) | (inv[K >> 123] << 123)
    K = ((K >> 61) | (K << 67)) & M128
    J1, J2, J3, J4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    x1 = J1 ^ phi
    x2 = _sbox32_inv(J2, inv) if 2 in blocks else J2
    x3 = (_sbox32_inv(J3, inv) if 3 in blocks else J3) ^ J2
    x4 = (_sbox32_inv(J4, inv) if 4 in blocks else J4) ^ J1
    return (x1 << 96) | (x2 << 64) | (x3 << 32) | x4


def variant_round_keys(key, blocks, rounds=32):
    keys, K = [], key & M128
    for i in range(rounds):
        K = variant_update(K, i, blocks)
        keys.append(K >> 64)
    return keys


# ------------------------------------------------------------- Imdad, Ramli and Mahdin (Symmetry 2022)
# "An Enhanced Key Schedule Algorithm of PRESENT-128", Sec. 3, Steps 1-5, as read in the paper:
#   J1 = x1 xor phi, J2 = S-box[x2], J3 = reverse(x3 xor J2), J4 = reverse(x4 xor J1); concatenate;
#   rotate left 61; XOR round counter i into k66..k62; round key = leftmost 64 bits.
# Not readable in the PDF text, so assumed here: phi = 0x9E3779B9 (32-bit golden-ratio constant),
# S-box = the 4-bit PRESENT S-box on the 8 nibbles of x2, reverse = bit-order reversal of a 32-bit word.
def _rev32(w):
    return int(f"{w:032b}"[::-1], 2)


def _present_sbox32(w):
    return sum(PRESENT_SBOX[(w >> (4 * j)) & 0xF] << (4 * j) for j in range(8))


def imdad_update(K, i, phi=PHI_GOLDEN):
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    J1 = x1 ^ phi
    J2 = _present_sbox32(x2)
    J3 = _rev32(x3 ^ J2)
    J4 = _rev32(x4 ^ J1)
    K = (J1 << 96) | (J2 << 64) | (J3 << 32) | J4
    K = ((K << 61) | (K >> 67)) & M128
    return K ^ ((i & 0x1F) << 62)


def imdad_round_keys(key, rounds=32):
    """K1 = left 64 bits of the key (as in PRESENT), then update with counter i = 1..31."""
    keys, K = [], key & M128
    for i in range(1, rounds + 1):
        keys.append(K >> 64)
        K = imdad_update(K, i)
    return keys


# ------------------------------------------------------------- FINAL ChaoticSCHED (fixed Dec 14, 2026)
# Word mixing of Imdad et al. (golden-ratio constant, bit reversal of w3', w4') with TentLogiX S-box
# layers T on the words in `blocks`; then rotate 61, TentLogiX on k127..k118, counter i into k66..k62.
# Round keys as in PRESENT-128: RK1 = left 64 bits of the key, then update with i = 1..31.
FINAL_VERSIONS = {"light": (), "medium": (2,), "14 S-boxes": (2, 3), "full": (2, 3, 4)}


def final_update(K, i, blocks, rev=True, sb=NEW_SBOX, phi=PHI_GOLDEN):
    x1, x2, x3, x4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    w1 = x1 ^ phi
    w2 = _sbox32(x2, sb, True) if 2 in blocks else x2
    w3 = x3 ^ w2
    w3 = _sbox32(w3, sb, True) if 3 in blocks else w3
    w4 = x4 ^ w1
    w4 = _sbox32(w4, sb, True) if 4 in blocks else w4
    if rev:
        w3, w4 = _rev32(w3), _rev32(w4)
    K = (w1 << 96) | (w2 << 64) | (w3 << 32) | w4
    K = ((K << 61) | (K >> 67)) & M128
    K = (K & ~(0x1F << 123)) | (sb[K >> 123] << 123)
    K = (K & ~(0x1F << 118)) | (sb[(K >> 118) & 0x1F] << 118)
    return K ^ ((i & 0x1F) << 62)


def final_update_inverse(K, i, blocks, rev=True, sb=NEW_SBOX, phi=PHI_GOLDEN):
    inv = [0] * 32
    for x, y in enumerate(sb):
        inv[y] = x
    K ^= (i & 0x1F) << 62
    K = (K & ~(0x1F << 118)) | (inv[(K >> 118) & 0x1F] << 118)
    K = (K & ~(0x1F << 123)) | (inv[K >> 123] << 123)
    K = ((K >> 61) | (K << 67)) & M128
    w1, w2, w3, w4 = (K >> 96) & 0xFFFFFFFF, (K >> 64) & 0xFFFFFFFF, (K >> 32) & 0xFFFFFFFF, K & 0xFFFFFFFF
    if rev:
        w3, w4 = _rev32(w3), _rev32(w4)
    if 4 in blocks:
        w4 = _sbox32_inv(w4, inv)
    if 3 in blocks:
        w3 = _sbox32_inv(w3, inv)
    x1 = w1 ^ phi
    x2 = _sbox32_inv(w2, inv) if 2 in blocks else w2
    x3 = w3 ^ w2
    x4 = w4 ^ w1
    return (x1 << 96) | (x2 << 64) | (x3 << 32) | x4


def final_round_keys(key, blocks, rev=True, rounds=32):
    keys, K = [], key & M128
    for i in range(1, rounds + 1):
        keys.append(K >> 64)
        K = final_update(K, i, blocks, rev)
    return keys


if __name__ == "__main__":
    import random
    vectors80 = [(0, 0, 0x5579C1387B228445), (0, M80, 0xE72C46C0F5945049),
                 ((1 << 64) - 1, 0, 0xA112FFC72F68417B), ((1 << 64) - 1, M80, 0x3333DCD3213210D2)]
    for pt, k, ct in vectors80:
        print(f"PRESENT-80  pt={pt:016X} key={k:020X} -> {present_encrypt(pt, k, 80):016X}  expected {ct:016X}"
              f"  {'OK' if present_encrypt(pt, k, 80) == ct else 'WRONG'}")
    for pt, k in [(0, 0), (0, M128), ((1 << 64) - 1, 0), ((1 << 64) - 1, M128)]:
        print(f"PRESENT-128 pt={pt:016X} key={k:032X} -> {present_encrypt(pt, k, 128):016X}")
    random.seed(3)
    ok = all(chaotic_update_inverse(chaotic_update(K, i, NEW_SBOX, PHI_GOLDEN), i, NEW_SBOX, PHI_GOLDEN) == K
             for K, i in ((random.getrandbits(128), random.randrange(32)) for _ in range(20000)))
    print("Fixed ChaoticSCHED update is invertible (20,000 random states):", ok)
