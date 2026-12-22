"""TentLogiX generator (same as thesis Appendix A) and standard 5-bit S-box tests."""
import numpy as np

N = 5
SIZE = 1 << N

# parity of (a & x) for all a, x  -> used for Walsh / linear tests
_PAR = np.array([[bin(a & x).count("1") & 1 for x in range(SIZE)] for a in range(SIZE)], dtype=np.int64)
_SIGN = 1 - 2 * _PAR                      # (-1)^(a.x)
_X = np.arange(SIZE)


# ---------------------------------------------------------------- generator
def logistic_tent_map(x, myu):
    """Same formula as the thesis code (Appendix A)."""
    if x < 0.5:
        return (4 * (9 - myu) / 9) * x * (1 - x) + (2 * myu / 9) * x
    return (4 * (9 - myu) / 9) * x * (1 - x) + (2 * myu / 9) * (1 - x)


def generate_s_box(x0, myu, max_steps=20000):
    """Same steps as the thesis code; returns None if the orbit gets stuck."""
    s_box, x, steps = [], x0, 0
    for _ in range(SIZE):
        x = logistic_tent_map(x, myu)
        steps += 1
        value = int(x * 32)
        while value in s_box or value > 31:
            x = logistic_tent_map(x, myu)
            steps += 1
            value = int(x * 32)
            if steps > max_steps:
                return None
        s_box.append(value)
    return s_box


# ---------------------------------------------------------------- tests
def fixed_points(s):
    return [x for x in range(SIZE) if s[x] == x]


def ddt_max(s):
    s = np.asarray(s)
    best = 0
    for a in range(1, SIZE):
        best = max(best, int(np.bincount(s ^ s[_X ^ a], minlength=SIZE).max()))
    return best


def walsh_max(s):
    """max |W(a,b)| over all a and b != 0."""
    s = np.asarray(s)
    out_sign = _SIGN[:, s]                # [b, x] = (-1)^(b.S(x))
    w = _SIGN @ out_sign.T                # [a, b]
    return int(np.abs(w[:, 1:]).max())


def algebraic_degree(s):
    deg = 0
    for b in range(1, SIZE):
        f = [bin(b & v).count("1") & 1 for v in s]
        for i in range(N):
            for x in range(SIZE):
                if x & (1 << i):
                    f[x] ^= f[x ^ (1 << i)]
        deg = max(deg, max((bin(x).count("1") for x in range(SIZE) if f[x]), default=0))
    return deg


def boomerang_uniformity(s):
    s = np.asarray(s)
    inv = np.empty(SIZE, dtype=np.int64)
    inv[s] = _X
    best = 0
    for a in range(1, SIZE):
        sa = s[_X ^ a]
        for b in range(1, SIZE):
            best = max(best, int(np.count_nonzero((inv[s ^ b] ^ inv[sa ^ b]) == a)))
    return best


def sac_matrix(s):
    """M[i][j] = Pr[output bit j flips | input bit i flips]."""
    s = np.asarray(s)
    m = np.zeros((N, N))
    for i in range(N):
        d = s ^ s[_X ^ (1 << i)]
        for j in range(N):
            m[i, j] = ((d >> j) & 1).mean()
    return m


def bic_sac(s):
    """Average SAC of (output bit j XOR output bit k), over input bits i and pairs j<k."""
    s = np.asarray(s)
    vals = []
    for i in range(N):
        d = s ^ s[_X ^ (1 << i)]
        for j in range(N):
            for k in range(j + 1, N):
                vals.append((((d >> j) ^ (d >> k)) & 1).mean())
    return float(np.mean(vals))


def report(s):
    """All tests for one S-box, as a dict."""
    w = walsh_max(s)
    du = ddt_max(s)
    sac = sac_matrix(s)
    return {
        "bijective": sorted(s) == list(range(SIZE)),
        "fixed_points": fixed_points(s),
        "DU": du, "DP": du / SIZE,
        "Wmax": w, "NL": (SIZE - w) // 2, "LP_bias": w / (2 * SIZE),
        "degree": algebraic_degree(s),
        "BU": boomerang_uniformity(s),
        "SAC_avg": float(sac.mean()), "SAC_min": float(sac.min()), "SAC_max": float(sac.max()),
        "BIC_SAC": bic_sac(s),
    }


if __name__ == "__main__":
    table9 = [25, 17, 30, 4, 12, 27, 28, 10, 3, 8, 21, 24, 19, 11, 26, 15,
              31, 2, 20, 7, 14, 5, 13, 9, 23, 16, 18, 29, 22, 0, 1, 6]
    g = generate_s_box(0.66, 4.5)
    print("generator(x0=0.66, mu=4.5) == Table 9 ?", g == table9)
    for k, v in report(table9).items():
        print(f"  {k:12s} {v}")
