# SboxSCHED: S-box layers for diffusion and related-key strength in the PRESENT-128 key schedule

Code and results for the paper by Arefeh Rahaei and Maha Allouzi (Kent State University), which also
presents the TentLogiX S-box. The key schedule SboxSCHED was called ChaoticSCHED in earlier versions;
the code keeps the old function names (for example `chaotic_update`).
Every table and figure of the paper can be reproduced with the scripts below. Each script writes
its results to the text or CSV file named in its header; the files in this repository are the
outputs used in the paper.

## Requirements

- Python 3.12 with `numpy` (2.2), `scipy` (1.13 or later, for the HiGHS MILP solver) and `matplotlib` (3.9)
- `yowasp-yosys` (Yosys 0.71 compiled to WebAssembly) for the hardware-area and logic-depth results

```
pip install -r requirements.txt
```

Run every script from this folder, for example `python step3_compare.py`.

## Shared modules

| File | Content |
|---|---|
| `sbox_tools.py` | tent-logistic S-box generator and all S-box criteria (DU, NL, BU, degree, SAC, BIC-SAC) |
| `ksa.py` | PRESENT-80/128, the design of Imdad et al. (2022) and all versions of SboxSCHED, with inverses |
| `sbox_gates.py` | Yosys/ABC synthesis of an S-box into two-input gates and its area in gate equivalents |

## Tables and figures

| Paper item | Script | Output |
|---|---|---|
| Table 1 (parameter search vs random permutations) | `sbox_search.py`, `step3_random_baseline.py`, `step3_search_stats.py` | `step1_*`, `step3_random_baseline.txt`, `step3_search_stats.txt` |
| Boomerang uniformity over the whole search (Section 3) | `step3_bu_all.py` | `step3_bu_all.txt` |
| Table 2 (TentLogiX) | `sbox_tools.py` (`generate_s_box(0.18, 1.45)`) | |
| Table 4 (S-box criteria and area) | `step3_compare.py`, `sbox_gates.py`, `step9_power_maps.py` | `step3_comparison.txt`, `step3_gates.txt`, `step9_power_maps.txt` |
| Quadratic equations and branch numbers (Section 5.2) | `step16_algebraic.py` | `step16_algebraic.txt` |
| Figure 1 (one update) | `fig_ksa_round.py` | `paper/fig_ksa_round.pdf` |
| Section 5.4: key bits, avalanche, ablation | `step6_final_ksa.py`, `step6_extra_checks.py`, `step11_ablation_controls.py`, `step17_worst_bit.py`, `step24_affine_check.py` | `step6_ksa_final.txt`, `step6_extra_checks.txt`, `step11_ablation_controls.txt`, `step17_worst_bit.txt`, `step24_affine_check.txt` |
| Section 5.4: PRIMATEs instance (bit permutations, special keys, frequency test, ablation) | `step20_primates_checks.py`, `step22_ablation_primates.py` | `step20_primates_checks.txt`, `step22_ablation_primates.txt` |
| Figure 2 (key avalanche) | `step6_final_ksa.py`, then `step5_plot.py` | `step6_avalanche.csv`, `paper/fig_avalanche.pdf` |
| Table 5 (bit permutations) and the key pair of Imdad et al. | `step7_imdad_sensitivity.py`, `step7b_reversal_all.py` | `step7_imdad_sensitivity.txt`, `step7b_reversal_all.txt` |
| Table 6 (special keys and statistical tests) | `step13_table6.py`, `step12_special_freq.py` | `step13_table6.txt`, `step12_special_freq.txt` |
| Table 7 (related-key bounds) | `step8b_related_key_exact.py`, `step8_related_key.py`, then `step8c_combine.py` | `step8b_parts/`, `step8_parts/`, `step8c_combined.txt` |
| Key differences of Ozen et al. (Section 5.5) | `step25_ozen_keydiff.py` | `step25_parts/` |
| Table 8 (area, depth, area x delay, avalanche) | `step6_final_ksa.py`, `step7c_depth.py`, `step10_inverse_ksa.py`, `step14_depth_inverse.py`, `step19_ab_instance.py`, `step23_depth_primates.py` | `step6_ksa_final.txt`, `step7c_depth.txt`, `step10_inverse_ksa.txt`, `step14_depth_inverse.txt`, `step19_ab_instance.txt`, `step23_depth_primates.txt` |
| One-bit to one-bit transitions (Section 5.5) | `step18_one_bit.py` | `step18_one_bit.txt` |
| Tables A.1 and A.2 (test vectors: TentLogiX, PRIMATEs), register after each step, vectors with x^-1 XOR 7 | `step6_extra_checks.py`, `step21_vectors_primates.py`, `step15_vectors_inverse.py` | `step6_test_vectors_medium.txt`, `step21_vectors_primates.txt`, `step15_vectors_inverse.txt` |

`step8_related_key.py` is the earlier related-key model with branch-number constraints only;
`step8b_related_key_exact.py` imports from it and adds the exact S-box difference patterns.
Run `python step8b_related_key_exact.py check` for its self-checks, and, for example,
`python step8b_related_key_exact.py "medium, PRIMATEs S-box" 16 900 out.txt` for the bounds of one key
schedule (16 updates, 900 s per MILP run).

## Random seeds

All random choices use fixed seeds: 11 for the key-avalanche keys, 2026 for the statistical tests
and the random-permutation baseline, 5 and 3 for the key-bit checks, 1 for the search statistics,
2412 for the random S-boxes of the ablation, and 7 for the model checks of the related-key script and
the 10,000-key frequency test of the PRIMATEs instance.

## Notes

- The tent-logistic map is computed in IEEE 754 double precision, evaluated as written in the paper;
  another evaluation order can give other S-boxes. Table 2 of the paper gives the final S-box as a table.
- The synthesis results come from a heuristic mapping (best of one to four ABC passes); other tool
  versions can give slightly different areas.
- The inverse function in Table 4 and in the key schedule is x^-1 XOR 7 (area on the line `c =  7` of
  `step9_power_maps.txt`, the smallest of the eight constants without fixed or opposite fixed points).
- The design of Imdad et al. is implemented from the description in their paper, with two assumed
  details (the golden-ratio constant and the exact bit reversal); see Section 5.1 of the paper.

## License

MIT; see `LICENSE`.
