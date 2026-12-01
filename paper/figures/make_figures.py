from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

OUT = Path(__file__).resolve().parent
BLUE = "#0072B2"
ORANGE = "#E69F00"
GREEN = "#009E73"
PURPLE = "#7A5195"
INK = "#202A33"
MUTED = "#56616B"
PALE = "#F4F7F9"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.labelsize": 11,
    "legend.fontsize": 9,
    "text.color": INK,
    "axes.labelcolor": INK,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.edgecolor": MUTED,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})


def save_argument_map():
    fig, ax = plt.subplots(figsize=(10, 4.2))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4.4)
    ax.axis("off")

    boxes = [
        (0.18, 0.65, 3.0, 3.1),
        (3.55, 0.65, 2.75, 3.1),
        (6.68, 0.65, 3.1, 3.1),
    ]
    for x, y, width, height in boxes:
        ax.add_patch(FancyBboxPatch(
            (x, y), width, height,
            boxstyle="round,pad=0.12,rounding_size=0.12",
            linewidth=1.0, edgecolor="#C6D0D8", facecolor=PALE,
        ))

    ax.text(1.68, 3.38, "Two support sets", ha="center", va="center", weight="bold", color=INK)
    sites = [(0.83 + 0.43 * i, 2.45) for i in range(5)]
    for i, (x, y) in enumerate(sites):
        if i in (1, 2):
            color = PURPLE
        elif i == 0:
            color = BLUE
        else:
            color = ORANGE
        ax.scatter([x], [y], s=280, marker="s", color=color, edgecolor="white", linewidth=1.2, zorder=3)
    ax.text(1.68, 1.9, r"$B$: static defect event $E_B$", ha="center", color=BLUE)
    ax.text(1.68, 1.48, r"$B'$: centered history weight $W^c_{B'}$", ha="center", color="#9A6500")
    ax.text(1.68, 0.98, r"$B'$ need not contain $B$", ha="center", color=MUTED, fontsize=9)

    ax.text(4.925, 3.38, "Restricted insertion", ha="center", va="center", weight="bold", color=INK)
    ax.text(4.925, 2.52, r"$A_{B,B'}(O)$", ha="center", va="center", fontsize=18, color=GREEN)
    ax.text(4.925, 1.82, "normalized by the unrestricted", ha="center", color=MUTED)
    ax.text(4.925, 1.52, "partition function", ha="center", color=MUTED)
    ax.text(4.925, 0.98, "bounded electronic insertions allowed", ha="center", color=MUTED, fontsize=9)

    ax.text(8.23, 3.38, "Proved control", ha="center", va="center", weight="bold", color=INK)
    ax.text(8.23, 2.52, r"$|A_{B,B'}(O)| \leq K_O e^{-\lambda |B|/48}$", ha="center", va="center", fontsize=14, color=BLUE)
    ax.text(8.23, 1.82, r"when $B \neq \varnothing$ and", ha="center", color=MUTED)
    ax.text(8.23, 1.52, r"$|B \cup B'| \leq 7|B|$", ha="center", color=MUTED)
    ax.text(8.23, 0.98, "not a connected coefficient", ha="center", color=MUTED, fontsize=9)

    ax.annotate("", xy=(3.48, 2.2), xytext=(3.22, 2.2), arrowprops={"arrowstyle": "-|>", "lw": 1.5, "color": MUTED})
    ax.annotate("", xy=(6.6, 2.2), xytext=(6.34, 2.2), arrowprops={"arrowstyle": "-|>", "lw": 1.5, "color": MUTED})
    ax.text(0.25, 0.18, "The bound controls a restricted insertion; it does not by itself imply clustering or a pairing-temperature ceiling.", color=MUTED, fontsize=9)

    fig.savefig(OUT / "argument_map.pdf")
    fig.savefig(OUT / "argument_map.png", dpi=140)
    plt.close(fig)


def save_quantitative_bound():
    defect_sites = np.arange(1, 21)
    lambdas = (64, 128, 256)
    colors = (BLUE, ORANGE, GREEN)

    fig, ax = plt.subplots(figsize=(10, 4.6))
    for lam, color in zip(lambdas, colors):
        bound = np.exp(-lam * defect_sites / 48.0)
        ax.plot(defect_sites, bound, color=color, linewidth=2.2, label=rf"$\lambda={lam}$")

    ax.set_yscale("log")
    ax.set_xlim(1, 20)
    ax.set_ylim(1e-48, 1)
    ax.set_xticks((1, 4, 8, 12, 16, 20))
    ax.set_xlabel(r"Number of defect sites, $|B|$")
    ax.set_ylabel("Theorem upper-bound factor")
    fig.suptitle(r"Centered-insertion bound: $e^{-\lambda |B|/48}$", x=0.08, y=0.98, ha="left", weight="bold")
    fig.text(0.08, 0.92, r"Illustration with $K_O=1$ and $B'=\varnothing$; plotted values are bounds, not measurements.", color=MUTED, fontsize=9)
    ax.grid(True, which="major", color="#D9E0E5", linewidth=0.7)
    ax.grid(True, which="minor", color="#E9EEF1", linewidth=0.45, alpha=0.75)
    ax.legend(frameon=False, ncol=3, loc="lower left")
    fig.tight_layout(rect=(0, 0, 1, 0.86))
    fig.savefig(OUT / "quantitative_bound.pdf")
    fig.savefig(OUT / "quantitative_bound.png", dpi=140)
    plt.close(fig)


if __name__ == "__main__":
    save_argument_map()
    save_quantitative_bound()
