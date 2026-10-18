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
    """Tumour size with and without immunity for MSS / MSI tumours and the escape genotypes."""
    runs = [("MSS (APC+KRAS+TP53+SMAD4)", "immune_MSS_off", "control_APC+KRAS+TP53+SMAD4_seed1"),
            ("MSI (+MLH1)", "immune_MSI_off", "immune_MSI_on"),
            ("MSI + B2M loss", None, "immune_MSI_B2M_on"),
            ("MSI + PD-L1 gain", None, "immune_MSI_CD274_on")]
    if not all((RUNS / r / "timeseries.npz").exists() for _, off, on in runs for r in (off, on) if r):
        return
    fig, axes = plt.subplots(1, 2, figsize=(13, 3.8), constrained_layout=True)
    ax = axes[0]
    labels, on_vals, off_vals = [], [], []
    for label, off, on in runs:
        labels.append(label)
        on_vals.append(np.load(RUNS / on / "timeseries.npz")["mutant_cells"][-1])
        off_vals.append(np.load(RUNS / off / "timeseries.npz")["mutant_cells"][-1] if off else np.nan)
    y = np.arange(len(labels))[::-1]
    ax.barh(y + 0.2, off_vals, height=0.36, color="#eb6834", label="immune off")
    ax.barh(y - 0.2, on_vals, height=0.36, color=MARK, label="immune on")
    for yy, v_on, v_off in zip(y, on_vals, off_vals):
        ax.text(v_on + 30, yy - 0.2, f"{v_on:,}", va="center", fontsize=8.5, color=MUTED)
        if not np.isnan(v_off):
            ax.text(v_off + 30, yy + 0.2, f"{int(v_off):,}", va="center", fontsize=8.5, color=MUTED)
    ax.set_yticks(y, labels)
    ax.set_title("Tumour cells at day 40", fontsize=10.5, color=INK, loc="left", pad=22)
    ax.legend(fontsize=8.5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2,
              borderaxespad=0.2)
    ax = axes[1]
    # categorical slots validated with the dataviz palette checker (contrast WARN → labels)
    colours = ("#1baf7a", "#6250d6", "#e87ba4", "#eda100")
    ends = []
    for (label, _, on), colour in zip(runs, colours):
        a = np.load(RUNS / on / "timeseries.npz")
        kills = a["killed_by_T"].sum(axis=1) + a["killed_by_NK"].sum(axis=1)
        ax.plot(a["t"] / 24, kills, lw=2, color=colour, label=label)
        ends.append((a["t"][-1] / 24, kills[-1], label.split(" (")[0]))
    ends.sort(key=lambda e: e[1])
    last_y = -np.inf
    span = max(e[1] for e in ends) or 1
    for x, yv, text in ends:                      # direct labels, nudged apart
        yv = max(yv, last_y + 0.06 * span)
        ax.text(x + 0.6, yv, text, fontsize=8, color=MUTED, va="center")
        last_y = yv
    ax.set_xlim(0, 52)
    ax.set_title("Cumulative immune kills (immune on)", fontsize=10.5, color=INK, loc="left")
    ax.set_xlabel("day", fontsize=9, color=MUTED)
    ax.legend(fontsize=8.5, frameon=False)
    for ax in axes:
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color(GRID)
        ax.tick_params(colors=MUTED, labelsize=9)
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
