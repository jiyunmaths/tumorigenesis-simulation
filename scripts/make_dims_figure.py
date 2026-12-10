"""2D vs 3D seeded driver controls, for the README.

    python -m scripts.make_dims_figure     # → docs/figures/results_3d_vs_2d.png

Reads the control runs listed by scripts.compare_dims. Sizes are per crypt epithelium
(92 slots in 2D, 624 in 3D), so the two geometries share an axis.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from scripts.compare_dims import CRYPT_SLOTS, DIM, STROMA_SITES, runs  # noqa: E402

OUT = Path("docs/figures")
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
# colour = geometry; dashed = immunity off (same seeds); aqua = 3D with the 2D immune caps
ARM_STYLE = {"2": ("2D section", "#2a78d6", "-"), "2n": ("2D, immune off", "#2a78d6", "--"),
             "3": ("3D patch", "#eb6834", "-"), "3n": ("3D, immune off", "#eb6834", "--"),
             "3f": ("3D, caps left at 2D values", "#1baf7a", "-")}
FOUR = "APC+KRAS+TP53+SMAD4"


def series(a, key):
    v = a[key]
    return v.reshape(len(v), -1).sum(axis=1).astype(float)


def style(ax, title, ylabel):
    ax.set_title(title, fontsize=10, color=INK, loc="left")
    ax.set_xlabel("day", color=MUTED)
    ax.set_ylabel(ylabel, color=MUTED)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=8)


def main() -> None:
    groups = runs()
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), constrained_layout=True)
    panels = [
        (axes[0], "APC⁻/⁻ + KRAS*: adenoma in the crypt lumen", "APC+KRAS",
         lambda a, arm: series(a, "free_lumen") / CRYPT_SLOTS[DIM[arm]],
         "off-layer cells per crypt-epithelium slot", False),
        (axes[1], "Four drivers: stroma occupancy (3D box fills by ~day 25)", FOUR,
         lambda a, arm: 100 * series(a, "free_stroma") / STROMA_SITES[DIM[arm]],
         "tumour cells in stroma, % of stroma sites", False),
        (axes[2], "Four drivers: immune cells per 100 tumour cells", FOUR,
         lambda a, arm: 100 * (series(a, "t_cells") + series(a, "nk_cells"))
         / np.maximum(series(a, "dysplastic_cells"), 1),
         "CD8 T + NK per 100 tumour cells", False),
    ]
    for ax, title, geno, value, ylabel, _ in panels:
        for arm, (label, colour, dash) in ARM_STYLE.items():
            if ax is axes[2] and arm.endswith("n"):
                continue                                     # no immune cells to plot
            rs = groups.get((geno, arm), [])
            for k, d in enumerate(rs):
                a = np.load(d / "timeseries.npz")
                ax.plot(a["t"] / 24, value(a, arm), color=colour, ls=dash,
                        lw=2 if k == 0 else 1.2,
                        alpha=1 if k == 0 else 0.55,
                        label=f"{label} ({len(rs)} seeds)" if k == 0 else None)
        style(ax, title, ylabel)
        ax.set_xlim(0, 40)
    handles, labels = axes[1].get_legend_handles_labels()       # the panel with all arms
    fig.legend(handles, labels, loc="outside upper center", ncol=5, fontsize=9, frameon=False)
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / "results_3d_vs_2d.png", dpi=140)
    plt.close(fig)
    shutil.copy(f"outputs/evolution/control_{FOUR}_seed1_3d/genotype_t0010d.png",
                OUT / "example_3d_four_driver_day10.png")
    print("wrote", OUT / "results_3d_vs_2d.png", "and", OUT / "example_3d_four_driver_day10.png")


if __name__ == "__main__":
    main()
