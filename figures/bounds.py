import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

plt.rcParams.update({"font.family": "serif", "font.serif": ["CMU Serif", "Computer Modern Roman", "DejaVu Serif"],
                     "mathtext.fontset": "cm", "axes.unicode_minus": False})
out = sys.argv[1]
W, H = 16, 9
fig = plt.figure(figsize=(W, H), dpi=100)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
fig.patch.set_facecolor("white")

ink = "#111111"
grey = dict(face="#efece6", edge="#8c847a", band="#d8d3cb")
blue = dict(face="#e8f0f8", edge="#6f8aa3", band="#c9d7e6")
blue2 = dict(face="#e8f0f8", edge="#3d5a78", band="#a9bfd6")
green = dict(face="#eaf4ea", edge="#5c8f5c", band="#bfdcbf")

ax.text(W / 2, 8.45, r"Explicit Collatz density bounds", ha="center", va="center", fontsize=34, color=ink)

axis_y = 3.0
ax.annotate("", xy=(15.2, axis_y), xytext=(0.8, axis_y),
            arrowprops=dict(arrowstyle="-|>", lw=2, color=ink, mutation_scale=22))
xs = [2.93, 5.44, 8.0, 10.51, 13.02]
labels = ["163", "156", "116", "87", "72"]
cols = [grey, blue, blue, blue2, green]
boxes = [
    (2.93, 3.95, 3.1, 1.45, "Previous bound", ["Lau 2026, one-step seed"], 1.4),
    (5.44, 5.95, 3.7, 1.75, "Lean 4", ["+ multi-step backward seed", "(Lau's conductor)"], 1.4),
    (8.0, 3.95, 3.3, 1.75, "Lean 4", ["+ fixed binary time", "(smaller conductor)"], 1.4),
    (10.51, 5.95, 3.3, 1.75, "Best in Lean 4", ["+ explicit Vinogradov", "mean-value windows"], 2.6),
    (13.02, 3.95, 3.7, 1.75, "Our best", ["+ hybrid descent and exact", "level-26 GPU Fourier tables"], 1.4),
]
for x, lab, c in zip(xs, labels, cols):
    ax.add_patch(Rectangle((x - 0.82, axis_y - 0.14), 1.64, 0.28, facecolor=c["band"], edgecolor="none", zorder=1))
    ax.plot([x, x], [axis_y - 0.15, axis_y + 0.15], color=ink, lw=2, zorder=3)
    ax.text(x, axis_y - 0.48, lab, ha="center", va="center", fontsize=24, fontweight="bold", color=ink)
for (x, y, w, h, t1, subs, lw), c in zip(boxes, cols):
    ax.plot([x, x], [axis_y + 0.15, y], color="#8a8a8a", lw=1.4, zorder=0)
    ax.add_patch(FancyBboxPatch((x - w / 2, y), w, h, boxstyle="square,pad=0", facecolor=c["face"],
                                edgecolor=c["edge"], lw=lw, zorder=2))
    ax.text(x, y + h - 0.38, t1, ha="center", va="center", fontsize=23, fontweight="bold", color=ink, zorder=4)
    for i, s in enumerate(subs):
        ax.text(x, y + h - 0.86 - 0.42 * i, s, ha="center", va="center", fontsize=16.5, color="#555555", zorder=4)

ax.text(W / 2, 1.85, r"$K$ in 1/2^2^2^$K$  (smaller is better)", ha="center", va="center", fontsize=24, color=ink)
ax.text(W / 2, 0.85, r"At least 1 in 2^2^2^$K$ odd $n$ reach 1 within $10.46\,\log n$ steps. All bounds unconditional.",
        ha="center", va="center", fontsize=20, color=ink)
fig.savefig(out, dpi=100, facecolor="white")
print("ok", out)
