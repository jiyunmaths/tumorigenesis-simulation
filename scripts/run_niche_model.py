"""Long-time-scale checks of the per-crypt niche model (tumorsim/niche_model.py).

    python -m scripts.run_niche_model [--crypts 2000000]

1. Neutral monoclonal conversion on a ring (the model λ was inferred with) and on a line
   (the 2D agent model's niche), against Nicholson et al. 2018 (median 6.3 y, 90 % by 13 y).
2. Crypts carrying a fixed hit in a driver gene (APC, KRAS, TP53, SMAD4) by age, against
   Lee-Six et al. 2019 (≈ 1 % of crypts with a probable driver in middle age, all genes).
3. APC-null crypts per colon by age (scaled to 10^7 crypts).

Writes outputs/niche_model/results.json and docs/figures/niche_model.png.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from tumorsim.niche_model import NicheModelParams, NichePopulation, bit  # noqa: E402

OUT = Path("outputs/niche_model")
FIG = Path("docs/figures/niche_model.png")
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
RING, LINE = "#2a78d6", "#eb6834"
COLON_CRYPTS = 1e7                       # order of magnitude for the human colon
AGES = (10, 20, 30, 40, 50, 60, 70, 80)


def conversion(topology: str, crypts: int = 20_000, seed: int = 1) -> dict:
    pop = NichePopulation(crypts, NicheModelParams(topology=topology, fission_per_year=0.0),
                          seed=seed)
    years = np.arange(0.25, 40.01, 0.25)
    frac, converted = [], np.full(crypts, np.nan)
    for y in years:
        pop.run(0.25, mutation=False)
        mono = pop.monoclonal()
        converted[np.isnan(converted) & mono] = y
        frac.append(float(mono.mean()))
    return dict(years=years.tolist(), monoclonal=frac, median=float(np.nanmedian(converted)),
                q90=float(np.nanquantile(converted, 0.9)))


def ageing(crypts: int, seed: int = 2) -> dict:
    pop = NichePopulation(crypts, NicheModelParams(), seed=seed)
    rows = []
    for age in AGES:
        pop.run(age - pop.t)
        apc_null = int(pop.fixed(bit("APC", 0) | bit("APC", 1)).sum())
        rows.append(dict(age=age, driver_fraction=float(pop.driver_crypts().mean()),
                         apc_null=apc_null, apc_null_per_colon=apc_null / crypts * COLON_CRYPTS))
    return dict(crypts=crypts, rows=rows)


def style(ax, title, xlabel, ylabel):
    ax.set_title(title, fontsize=10, color=INK, loc="left")
    ax.set_xlabel(xlabel, color=MUTED)
    ax.set_ylabel(ylabel, color=MUTED)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=8)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--crypts", type=int, default=2_000_000)
    ap.add_argument("--replot", action="store_true", help="redraw from the saved results")
    args = ap.parse_args()
    if args.replot:
        res = json.loads((OUT / "results.json").read_text())
    else:
        res = dict(ring=conversion("ring"), line=conversion("line"), ageing=ageing(args.crypts))
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / "results.json").write_text(json.dumps(res, indent=1))

    print(f"neutral conversion, ring: median {res['ring']['median']:.1f} y, 90 % by "
          f"{res['ring']['q90']:.1f} y; line: median {res['line']['median']:.1f} y, 90 % by "
          f"{res['line']['q90']:.1f} y  (Nicholson 2018: 6.3 y, 13 y)")
    print(f"\n{'age':>4}{'crypts with a fixed driver':>30}{'APC-null crypts':>18}{'per colon':>12}")
    for r in res["ageing"]["rows"]:
        print(f"{r['age']:>4}{100 * r['driver_fraction']:>28.3f} %{r['apc_null']:>18}"
              f"{r['apc_null_per_colon']:>12.0f}")
    print(f"({res['ageing']['crypts']:,} crypts simulated; Lee-Six 2019: ≈ 1 % with a probable "
          "driver in middle age, all genes)")

    fig, axes = plt.subplots(1, 3, figsize=(14, 4), constrained_layout=True)
    ax = axes[0]
    for key, colour, label in (("ring", RING, "ring (as λ was inferred)"),
                               ("line", LINE, "line (2D agent-model niche)")):
        ax.plot(res[key]["years"], res[key]["monoclonal"], color=colour, lw=2, label=label)
    ax.errorbar([6.3], [0.5], fmt="o", color=INK, ms=6, label="Nicholson 2018: median, 90 %")
    ax.plot([13], [0.9], "o", color=INK, ms=6)
    style(ax, "Neutral monoclonal conversion (N = 7, λ = 1.3/yr)", "years", "crypts monoclonal")
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    ax.set_xlim(0, 40)

    rows = res["ageing"]["rows"]
    ages = [r["age"] for r in rows]
    ax = axes[1]
    ax.plot(ages, [100 * r["driver_fraction"] for r in rows], "o-", color=RING, lw=2,
            label="model: APC, KRAS, TP53, SMAD4")
    ax.axhline(1.0, color=MUTED, ls="--", lw=1.2, label="Lee-Six 2019: ≈ 1 %, all driver genes")
    style(ax, "Crypts carrying a fixed driver hit", "age (years)", "% of crypts")
    ax.legend(fontsize=8, frameon=False, loc="center left")

    ax = axes[2]
    from scipy.stats import chi2
    k = np.array([r["apc_null"] for r in rows])
    scale = COLON_CRYPTS / res["ageing"]["crypts"]
    lo = np.where(k > 0, chi2.ppf(0.025, 2 * k) / 2, 0.0) * scale      # exact Poisson 95 %
    hi = chi2.ppf(0.975, 2 * (k + 1)) / 2 * scale
    mid = k * scale
    ax.errorbar(ages, mid, yerr=[mid - lo, hi - mid], fmt="o-", color=RING, lw=2, capsize=3,
                label="model, exact Poisson 95 % interval")
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    style(ax, f"APC-null crypts per colon (10⁷ crypts; {res['ageing']['crypts']:,} simulated)",
          "age (years)", "APC-null crypts")
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG, dpi=140)
    print(f"\nwrote {OUT / 'results.json'} and {FIG}")


if __name__ == "__main__":
    main()
