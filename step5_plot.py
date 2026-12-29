"""Draw paper/fig_avalanche.pdf from step6_avalanche.csv (final evaluation, Dec 14, 2026)."""
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

rows = list(csv.reader(open("step6_avalanche.csv")))
names = rows[0][1:]
data = {n: [float(r[j + 1]) for r in rows[1:]] for j, n in enumerate(names)}
style = {  # color, marker, linestyle, width, label
    "PRESENT-128": ("k", "o", "-", 1.0, "PRESENT-128"),
    "Imdad et al.": ("tab:purple", "x", "-", 1.3, "Imdad et al."),
    "ChaoticSCHED full": ("tab:red", "s", "-", 1.0, "ChaoticSCHED, full"),
    "ChaoticSCHED 14 S-boxes": ("tab:orange", "^", "-", 1.0, "ChaoticSCHED, heavy"),
    "ChaoticSCHED medium": ("tab:blue", "D", "-", 2.4, "ChaoticSCHED, medium (main design)"),
    "ChaoticSCHED light": ("tab:green", "v", "-", 1.0, "ChaoticSCHED, light"),
    "medium, no reversal": ("tab:blue", None, "--", 1.0, "ChaoticSCHED, medium, no reversal"),
}
plt.figure(figsize=(6.4, 4.4))
for name in ["PRESENT-128", "Imdad et al.", "ChaoticSCHED full", "ChaoticSCHED 14 S-boxes", "ChaoticSCHED medium",
             "ChaoticSCHED light", "medium, no reversal"]:
    c, m, ls, lw, label = style[name]
    plt.plot(range(1, 33), data[name], color=c, marker=m, markersize=3.5, linestyle=ls, linewidth=lw, label=label)
plt.axhline(50, color="gray", linestyle=":", linewidth=0.8)
plt.text(2.0, 51.3, "ideal 50%", color="gray", fontsize=8)
plt.axhline(45, color="gray", linestyle="--", linewidth=0.8)
plt.text(2.0, 46.3, "45% threshold", color="gray", fontsize=8)
plt.xlabel("Round key")
plt.ylabel("Round-key bits changed (%)")
plt.xlim(1, 32)
plt.ylim(0, 56)
plt.xticks([1, 4, 8, 12, 16, 20, 24, 28, 32])
plt.grid(alpha=0.3)
plt.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, frameon=False)
plt.tight_layout()
plt.savefig("paper/fig_avalanche.pdf", bbox_inches="tight")
plt.savefig("paper/fig_avalanche_preview.png", dpi=150, bbox_inches="tight")
print("saved")
