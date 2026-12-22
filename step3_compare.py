"""Step 3: one comparison table, every S-box taken from its original source and tested with the same code.

Sources (the original specifications and papers):
  Ascon     - asconv11.pdf, Table 3
  PRIMATE   - papers/primatesv102.pdf, Table 3 ("almost bent permutation")
  Shamash   - ShamashAndShamashash-spec.pdf, Sec. 2 ("The Sbox is: S = {16; 14; ...}")
  ICEPOLE   - ICEPOLE v2.pdf, step kappa: Z_k = M_k ^ (~M_{k+1} M_{k+2}) ^ (M0..M4) ^ (~M0..~M4)
  Bakr      - Bakr and Korany, IJT 4(1) 2024, Table 1/Table 2 (rebuilt from the binary pairs of Table 2;
              average input/output Hamming distance 3.0 = their reported 'NL')
  Thakor    - S-box table of Thakor et al. (JISA 2023); its average input/output Hamming
              distance 2.625 equals the value reported in Thakor et al. (JISA 2023), Table 15
Output: step3_comparison.txt
"""
from sbox_tools import report, generate_s_box


def icepole_sbox():
    out = []
    for x in range(32):
        m = [(x >> k) & 1 for k in range(5)]
        all1 = int(all(m))
        all0 = int(not any(m))
        z = [m[k] ^ ((1 - m[(k + 1) % 5]) & m[(k + 2) % 5]) ^ all1 ^ all0 for k in range(5)]
        out.append(sum(b << k for k, b in enumerate(z)))
    return out


SBOXES = {
    "TentLogiX (new, x0=0.18, mu=1.45)": generate_s_box(0.18, 1.45),
    "TentLogiX (ePrint, x0=0.66, mu=4.5)": generate_s_box(0.66, 4.5),
    "Thakor et al. (chaos, JISA 2023)": [10, 3, 11, 22, 17, 4, 1, 8, 12, 28, 23, 18, 26, 6, 31, 20,
                                         15, 24, 29, 13, 14, 19, 30, 5, 25, 27, 7, 0, 16, 21, 2, 9],
    "Bakr and Korany (chaos, IJT 2024)": [31, 22, 16, 6, 20, 29, 19, 1, 23, 17, 26, 21, 7, 30, 5, 0,
                                          10, 15, 27, 4, 25, 12, 28, 8, 13, 14, 3, 18, 9, 11, 24, 2],
    "Ascon": [4, 11, 31, 20, 26, 21, 9, 2, 27, 5, 8, 18, 29, 3, 6, 28,
              30, 19, 7, 14, 0, 13, 17, 24, 16, 12, 1, 25, 22, 10, 15, 23],
    "ICEPOLE": icepole_sbox(),
    "PRIMATE": [1, 0, 25, 26, 17, 29, 21, 27, 20, 5, 4, 23, 14, 18, 2, 28,
                15, 8, 6, 3, 13, 7, 24, 16, 30, 9, 31, 10, 22, 12, 11, 19],
    "Shamash": [16, 14, 13, 2, 11, 17, 21, 30, 7, 24, 18, 28, 26, 1, 12, 6,
                31, 25, 0, 23, 20, 22, 8, 27, 4, 3, 19, 5, 9, 10, 29, 15],
}

if __name__ == "__main__":
    with open("step3_comparison.txt", "w") as f:
        head = (f"{'S-box':36s} {'bij':>4} {'fixed':>5} {'DU':>3} {'DP':>6} {'NL':>3} {'LP':>6} "
                f"{'BU':>3} {'deg':>3} {'SAC':>6} {'BIC-SAC':>7}")
        print(head)
        f.write(head + "\n")
        for name, s in SBOXES.items():
            r = report(s)
            line = (f"{name:36s} {str(r['bijective'])[0]:>4} {len(r['fixed_points']):>5} {r['DU']:>3} "
                    f"{r['DP']:>6.4f} {r['NL']:>3} {r['LP_bias']:>6.4f} {r['BU']:>3} {r['degree']:>3} "
                    f"{r['SAC_avg']:>6.3f} {r['BIC_SAC']:>7.3f}")
            print(line)
            f.write(line + "\n")
        f.write("\nDP = DU/32, LP = max|Walsh|/64 (bias), NL = 16 - max|Walsh|/2, BU = boomerang uniformity.\n")
