"""Preliminary-results figures for the README, built from outputs/evolution/.

    python -m scripts.make_results_figures
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

RUNS = Path("outputs/evolution")
OUT = Path("docs/figures")
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
MARK = "#2a78d6"
SCENARIOS = (("sporadic", "Sporadic"), ("fap", "FAP (germline APC hit)"),
             ("lynch", "Lynch (germline MLH1 hit)"))


def milestone_strip(horizon: float = 120.0) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.4), sharey=True, constrained_layout=True)
    for ax, milestone in zip(axes, ("adenoma", "carcinoma")):
        for row, (scenario, label) in enumerate(SCENARIOS):
            runs = sorted(RUNS.glob(f"{scenario}_seed*"))
            runs = [r for r in runs if re.fullmatch(rf"{scenario}_seed\d+", r.name)]
            days = [json.loads((r / "milestones.json").read_text()).get(milestone) for r in runs]
            # a run without the milestone is censored at its own last day (runs stop early
            # once they reach carcinoma), not at the nominal horizon
            ends = [np.load(r / "timeseries.npz")["t"][-1] / 24 for r in runs]
            hit = np.array([d for d in days if d is not None])
            censored = np.array([e for d, e in zip(days, ends) if d is None])
            y = len(SCENARIOS) - 1 - row
            offsets = np.linspace(-0.12, 0.12, len(runs))
            ax.scatter(hit, y + offsets[: len(hit)], s=46, color=MARK, edgecolor="white",
                       lw=1.2, zorder=3)
            if len(censored):
                ax.scatter(censored, y + offsets[len(hit):], s=46, facecolor="white",
                           edgecolor=MUTED, lw=1.4, zorder=3)
            if len(hit):
                ax.plot([np.median(hit)] * 2, [y - 0.28, y + 0.28], color=INK, lw=2, zorder=2)
            ax.text(horizon + 4, y, f"{len(hit)}/{len(days)}", va="center", fontsize=9,
                    color=MUTED)
        ax.set_title(f"{milestone.capitalize()} (sustained 48 h)", fontsize=11, color=INK,
                     loc="left")
        ax.set_xlim(0, horizon + 14)
        ax.set_xlabel("simulated day (time compressed by raised μ)", fontsize=9, color=MUTED)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.tick_params(colors=MUTED, labelsize=9, length=0)
    axes[0].set_yticks(range(len(SCENARIOS)), [label for _, label in SCENARIOS][::-1])
    axes[0].set_ylim(-0.6, len(SCENARIOS) - 0.4)
    fig.text(0.5, -0.04, "● reached (one dot per seed)   ○ not reached: placed at the run's last "
             "day (runs stop at carcinoma or day 120)   | median of reached   "
             "k/n = runs reaching it", ha="center", fontsize=8.5, color=MUTED)
    fig.savefig(OUT / "results_milestones.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def seeded_panel() -> None:
    cases = (("APC", "APC$^{-/-}$ → dysplastic crypt, no tumour (day 40)"),
             ("APC+KRAS", "APC$^{-/-}$ + KRAS* → adenoma (day 40)"),
             ("APC+KRAS+TP53+SMAD4", "+ TP53$^{-/-}$ + SMAD4$^{-/-}$ → carcinoma (day 40)"))
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2), constrained_layout=True)
    for ax, (genes, title) in zip(axes, cases):
        img = mpimg.imread(RUNS / f"control_{genes}_seed1" / "genotype_final.png")
        h, w = img.shape[:2]
        # genotype panel of the snapshot around crypt 3, clear of its legend
        ax.imshow(img[int(0.25 * h): int(0.86 * h), int(0.19 * w): int(0.40 * w)])
        ax.set_title(title, fontsize=11, color=INK, loc="left")
        ax.axis("off")
    fig.savefig(OUT / "results_seeded_genotypes.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def angiogenesis_comparison() -> None:
    """Four-driver tumour (no new mutations), new vessels allowed vs not."""
    runs = {"vessels on": RUNS / "angio60_on", "vessels off": RUNS / "angio60_off"}
    if not all((r / "timeseries.npz").exists() for r in runs.values()):
        return
    colours = {"vessels on": MARK, "vessels off": "#eb6834"}
    fig, axes = plt.subplots(1, 3, figsize=(15, 3.6), constrained_layout=True)
    panels = (("free_lumen", "Tumour cells in the lumen (polyp)"),
              ("free_stroma", "Tumour cells in the stroma"),
              ("o2_off_layer_mean", "Mean O$_2$ of off-layer tumour cells (mmHg)"))
    for ax, (key, title) in zip(axes, panels):
        ends = {}
        for label, run in runs.items():
            a = np.load(run / "timeseries.npz")
            days = a["t"] / 24
            ax.plot(days, a[key], color=colours[label], lw=2, label=label)
            ends[label] = (days[-1], a[key][-1])
        lo, hi = ax.get_ylim()
        (_, y_on), (_, y_off) = ends.values()
        if abs(y_on - y_off) > 0.06 * (hi - lo):          # direct-label only when legible
            for label, (x, y) in ends.items():
                ax.text(x + 0.8, y, label, color=MUTED, fontsize=8.5, va="center")
        ax.set_title(title, fontsize=10.5, color=INK, loc="left")
        ax.set_xlabel("day", fontsize=9, color=MUTED)
        ax.set_xlim(0, 72)
        ax.grid(axis="y", color=GRID, lw=0.8)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(GRID)
        ax.tick_params(colors=MUTED, labelsize=9)
    a = np.load(runs["vessels on"] / "timeseries.npz")
    first = np.argmax(a["perfused_new_sites"] > 0)
    for ax in axes:
        ax.axvline(a["t"][first] / 24, color=MUTED, ls=":", lw=1)
    axes[0].text(a["t"][first] / 24 + 0.8, axes[0].get_ylim()[1] * 0.95, "first perfused\nnew vessel",
                 fontsize=8, color=MUTED, va="top")
    axes[0].legend(fontsize=8.5, frameon=False, loc="upper left")
    fig.savefig(OUT / "results_angiogenesis.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def immune_comparison() -> None:
    """Replicated immune factorial: tumour size per arm, and growth versus turnover.

    Built from outputs/immune_factorial/ (4 seeds per cell), not from single runs.
    """
    fact = Path("outputs/immune_factorial")
    msi = "APC+KRAS+TP53+SMAD4+MLH1"
    genos = [("APC+KRAS+TP53+SMAD4", "MSS (4 drivers)"), (msi, "MSI (+MLH1)"),
             (f"{msi}+B2M", "MSI + B2M loss"), (f"{msi}+CD274", "MSI + PD-L1 gain")]
    arms = [("off", "immune off", "#8b929c"), ("cd8", "CD8 only", "#2a78d6"),
            ("nk", "NK only", "#eb6834"), ("both", "CD8 + NK", "#1baf7a")]

    def series(geno, arm, key):
        vals = []
        for run in sorted(fact.glob(f"{geno}__{arm}__seed*")):
            if (run / "timeseries.npz").exists():
                a = np.load(run / "timeseries.npz")
                v = a[key][-1]
                vals.append(float(np.sum(v)) if np.ndim(v) else float(v))
        return vals

    if not series(genos[0][0], "off", "dysplastic_cells"):
        return
    fig, axes = plt.subplots(1, 2, figsize=(14, 4.4), constrained_layout=True)

    ax = axes[0]
    y = np.arange(len(genos))[::-1]
    h = 0.2
    for n, (arm, label, colour) in enumerate(arms):
        offs = (1.5 - n) * h
        meds, lo, hi = [], [], []
        for geno, _ in genos:
            v = series(geno, arm, "dysplastic_cells")
            meds.append(np.median(v) if v else np.nan)
            lo.append(np.median(v) - min(v) if v else 0)
            hi.append(max(v) - np.median(v) if v else 0)
        ax.barh(y + offs, meds, height=h * 0.92, color=colour, label=label,
                xerr=[lo, hi], error_kw=dict(ecolor=MUTED, lw=0.9, capsize=2))
    ax.set_yticks(y, [label for _, label in genos])
    ax.set_title("Tumour cells at day 30 (median, range over 4 seeds)", fontsize=10.5,
                 color=INK, loc="left", pad=22)
    ax.legend(fontsize=8.5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4,
              borderaxespad=0.2)

    ax = axes[1]
    for geno, label in genos[:2]:
        for arm, arm_label, colour in (("off", "immune off", "#8b929c"), ("cd8", "CD8 only", "#2a78d6")):
            births = series(geno, arm, "tumour_births")
            tumour = series(geno, arm, "dysplastic_cells")
            if not births:
                continue
            marker = "o" if label.startswith("MSS") else "s"
            ax.scatter(births, tumour, s=54, marker=marker, facecolor=colour,
                       edgecolor="white", lw=1.1, zorder=3,
                       label=f"{label.split(' ')[0]}, {arm_label}")
    ax.set_xlabel("tumour-cell births over 30 days", fontsize=9, color=MUTED)
    ax.set_ylabel("tumour cells at day 30", fontsize=9, color=MUTED)
    ax.set_title("Growth control vs turnover (tumour-only events)", fontsize=10.5,
                 color=INK, loc="left")
    ax.legend(fontsize=8, frameon=False)
    for a in axes:
        for side in ("top", "right"):
            a.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            a.spines[side].set_color(GRID)
        a.tick_params(colors=MUTED, labelsize=9)
    fig.savefig(OUT / "results_immune.png", dpi=150, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    milestone_strip()
    seeded_panel()
    angiogenesis_comparison()
    immune_comparison()
    print(f"wrote figures to {OUT}/")


if __name__ == "__main__":
    main()
