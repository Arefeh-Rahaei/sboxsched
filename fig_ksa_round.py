"""Figure 1: one update of ChaoticSCHED (medium version). Output: paper/fig_ksa_round.pdf (+ preview png)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Rectangle  # noqa: E402

plt.rcParams.update({"font.family": "serif", "font.serif": ["DejaVu Serif"], "mathtext.fontset": "cm",
                     "font.size": 10})
FS_STEP, FS_NOTE, FS_BIT = 10, 9, 8.5

fig, ax = plt.subplots(figsize=(6.6, 7.6))
ax.set_xlim(-1.6, 10.2)
ax.set_ylim(-0.6, 12.4)
ax.axis("off")

X0, W = 0.4, 7.6                       # register: x from 0.4 to 8.0 (128 bits, k127 on the left)
WORD = W / 4
CX = [X0 + WORD * (j + 0.5) for j in range(4)]
GRAY, SBOX, REV = "#d9d9d9", "#8fb8de", "white"


def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-|>", lw=1.0, color="k", shrinkA=0, shrinkB=0))


def line(xs, ys, **kw):
    ax.plot(xs, ys, color="k", lw=1.0, **kw)


def xor(x, y, r=0.17):
    ax.add_patch(Circle((x, y), r, fill=False, lw=1.0))
    line([x - r, x + r], [y, y])
    line([x, x], [y - r, y + r])


def box(x, y, w, h, text, fc="white", ls="-", hatch=None, fs=10):
    ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, fc=fc, ec="k", lw=1.0, ls=ls, hatch=hatch))
    if text:
        ax.text(x, y, text, ha="center", va="center", fontsize=fs)


def register(y, labels, fc=GRAY, bits=False):
    for j in range(4):
        box(CX[j], y, WORD, 0.55, labels[j], fc=fc)
    if bits:
        ax.text(X0, y + 0.33, r"$k_{127}$", ha="left", va="bottom", fontsize=FS_BIT)
        ax.text(X0 + W, y + 0.33, r"$k_{0}$", ha="right", va="bottom", fontsize=FS_BIT)


def step(y, text):
    ax.text(-1.55, y, text, ha="left", va="center", fontsize=FS_STEP)


# ---------------- register at the start of the update
Y_TOP = 11.5
register(Y_TOP, [r"$w_1$", r"$w_2$", r"$w_3$", r"$w_4$"], bits=True)
ax.text(X0 + W / 2, Y_TOP + 0.75, r"Key register $K$ (128 bits)", ha="center", va="bottom", fontsize=FS_NOTE)

# ---------------- step 1: word mixing
Y_A, Y_B, Y_C, Y_R, Y_D = 10.4, 9.8, 9.25, 8.6, 7.8
step(9.6, "1. Word\n    mixing")
line([CX[0], CX[0]], [Y_TOP - 0.275, Y_A + 0.17])
xor(CX[0], Y_A)
arrow(CX[0] - 0.7, Y_A, CX[0] - 0.17, Y_A)
ax.text(CX[0] - 0.75, Y_A, r"$\Phi$", ha="right", va="center")
arrow(CX[0], Y_A - 0.17, CX[0], Y_D + 0.275)
box(CX[1], Y_A, 0.9, 0.5, r"$T$", fc=SBOX)
line([CX[1], CX[1]], [Y_TOP - 0.275, Y_A + 0.25])
arrow(CX[1], Y_A - 0.25, CX[1], Y_D + 0.275)
line([CX[2], CX[2]], [Y_TOP - 0.275, Y_B + 0.17])
xor(CX[2], Y_B)
line([CX[1], CX[2] - 0.17], [Y_B, Y_B])
ax.plot(CX[1], Y_B, "ko", ms=3)
line([CX[2], CX[2]], [Y_B - 0.17, Y_R + 0.22])
box(CX[2], Y_R, 0.7, 0.44, r"$R$", fc=REV, ls="--")
arrow(CX[2], Y_R - 0.22, CX[2], Y_D + 0.275)
line([CX[3], CX[3]], [Y_TOP - 0.275, Y_C + 0.17])
xor(CX[3], Y_C)
line([CX[0], CX[3] - 0.17], [Y_C, Y_C])
ax.plot(CX[0], Y_C, "ko", ms=3)
line([CX[3], CX[3]], [Y_C - 0.17, Y_R + 0.22])
box(CX[3], Y_R, 0.7, 0.44, r"$R$", fc=REV, ls="--")
arrow(CX[3], Y_R - 0.22, CX[3], Y_D + 0.275)
register(Y_D, [r"$w_1'$", r"$w_2'$", r"$w_3'$", r"$w_4'$"], fc="white")

# ---------------- step 2: rotation
Y_ROT, Y_K1 = 6.85, 5.85
step(Y_ROT, "2. Rotation")
for j in range(4):
    line([CX[j], CX[j]], [Y_D - 0.275, Y_ROT + 0.25])
box(X0 + W / 2, Y_ROT, W, 0.5, r"Rotate left by 61 bits ($\lll 61$)")
arrow(X0 + W / 2, Y_ROT - 0.25, X0 + W / 2, Y_K1 + 0.275)
ax.add_patch(Rectangle((X0, Y_K1 - 0.275), W, 0.55, fc=GRAY, ec="k", lw=1.0))
ax.text(X0 + W * 0.62, Y_K1, "rotated register", ha="center", va="center", fontsize=FS_NOTE)

# ---------------- steps 3 and 4 between the rotated and the updated register (segments not to scale)
Y_S, Y_K2 = 4.75, 3.65
SEG = 0.6
CNT_X = X0 + W * (127 - 64) / 128
step(Y_S + 0.15, "3. S-boxes")
for k in range(2):
    x = X0 + SEG * (k + 0.5)
    arrow(x, Y_K1 - 0.275, x, Y_S + 0.22)
    box(x, Y_S, SEG - 0.08, 0.44, "$S$", fc=SBOX)
    arrow(x, Y_S - 0.22, x, Y_K2 + 0.275)
ax.text(X0 + 2 * SEG + 0.12, Y_S + 0.15, "on $k_{127}\\dots k_{123}$\nand $k_{122}\\dots k_{118}$", ha="left",
        va="center", fontsize=FS_NOTE)
step(Y_S - 0.55, "4. Round\n    counter")
arrow(CNT_X, Y_K1 - 0.275, CNT_X, Y_S - 0.38)
xor(CNT_X, Y_S - 0.55)
arrow(CNT_X, Y_S - 0.72, CNT_X, Y_K2 + 0.275)
arrow(CNT_X + 0.65, Y_S - 0.55, CNT_X + 0.17, Y_S - 0.55)
ax.text(CNT_X + 0.72, Y_S - 0.55, r"$i$ into $k_{66}\dots k_{62}$", ha="left", va="center", fontsize=FS_NOTE)
for x in (CNT_X - 1.1, X0 + W - 0.6):     # bits that pass unchanged
    arrow(x, Y_K1 - 0.275, x, Y_K2 + 0.275)
ax.add_patch(Rectangle((X0, Y_K2 - 0.275), W, 0.55, fc=GRAY, ec="k", lw=1.0))
for k in range(2):
    ax.add_patch(Rectangle((X0 + SEG * k, Y_K2 - 0.275), SEG, 0.55, fc=SBOX, ec="k", lw=1.0))
ax.add_patch(Rectangle((CNT_X - 0.25, Y_K2 - 0.275), 0.5, 0.55, fc="white", ec="k", lw=1.0, hatch="////"))
ax.text(X0 + W * 0.78, Y_K2, "updated register", ha="center", va="center", fontsize=FS_NOTE)

# ---------------- round key (leftmost 64 bits) and feedback
Y_BR = Y_K2 - 0.42
line([X0, X0, X0 + W / 2, X0 + W / 2], [Y_BR + 0.1, Y_BR, Y_BR, Y_BR + 0.1])
line([X0 + W / 4, X0 + W / 4], [Y_BR, Y_BR - 0.12])
ax.text(X0 + W / 4 + 0.1, Y_BR - 0.32, r"leftmost 64 bits, $k_{127}\dots k_{64}$", ha="left", va="center",
        fontsize=FS_BIT + 0.5)
arrow(X0 + W / 4, Y_BR - 0.12, X0 + W / 4, 2.05)
box(X0 + W / 4, 1.75, W / 2, 0.6, r"Round key $RK_{i+1}$")
line([X0 + W, X0 + W + 0.6], [Y_K2, Y_K2])
line([X0 + W + 0.6, X0 + W + 0.6], [Y_K2, Y_TOP])
arrow(X0 + W + 0.6, Y_TOP, X0 + W, Y_TOP)
ax.text(X0 + W + 0.7, (Y_K2 + Y_TOP) / 2, "next\nupdate", ha="left", va="center", fontsize=FS_NOTE)

# ---------------- legend
lx, ly = X0 + W / 2 + 0.25, 1.05
box(lx + 0.2, ly + 0.6, 0.4, 0.28, "", fc=SBOX)
ax.text(lx + 0.55, ly + 0.6, r"$S$: TentLogiX S-box;  $T$: six of them on bits 0–29", ha="left",
        va="center", fontsize=FS_NOTE - 0.5)
box(lx + 0.2, ly + 0.15, 0.4, 0.28, "", fc=REV, ls="--")
ax.text(lx + 0.55, ly + 0.15, r"$R$: bit reversal of a 32-bit word", ha="left", va="center",
        fontsize=FS_NOTE - 0.5)
box(lx + 0.2, ly - 0.3, 0.4, 0.28, "", fc="white", hatch="////")
ax.text(lx + 0.55, ly - 0.3, "bits that receive the round counter", ha="left", va="center",
        fontsize=FS_NOTE - 0.5)

plt.tight_layout()
plt.savefig("paper/fig_ksa_round.pdf", bbox_inches="tight")
plt.savefig("paper/fig_ksa_round_preview.png", dpi=150, bbox_inches="tight")
print("saved")
