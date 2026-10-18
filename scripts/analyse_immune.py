"""Analysis for the immune experiments.

    python -m scripts.analyse_immune

Design rules this script follows, because earlier versions got them wrong:

* **The seed is the unit of replication.** Cells within one tumour are descendants, not
  independent observations, so nothing is counted per cell across seeds.
* **Tumour events, not tissue events.** Births and deaths are taken from the tumour-only
  ledger (`tumour_*`), since seven unaffected crypts contribute most of the tissue flux.
* **Matched observation times.** Arms are compared at prespecified days, never at
  whatever day each run happened to stop.
* **Interval estimates.** Incidence gets an exact (Clopper–Pearson) interval; with 4–5
  seeds these are wide, and that is the point.
* **Censoring.** Runs that never reach carcinoma are censored at the end of follow-up, not
  dropped: timing is summarised by the Kaplan–Meier median and the restricted mean
  carcinoma-free time, never by a median over progressing runs alone.
* **Formal comparisons.** Two arms are compared with an exact test (Fisher, Mann–Whitney,
  or a permutation test over all relabellings), not by whether separate intervals overlap.
"""
from __future__ import annotations

import json
from pathlib import Path

import itertools

import numpy as np
from scipy.stats import beta, fisher_exact, mannwhitneyu

FACT, MATCHED, SENS, EDIT = (Path("outputs") / d for d in
                             ("immune_factorial", "matched", "sensitivity", "editing"))
ARMS = ("off", "cd8", "nk", "both")
ARM_LABEL = {"off": "immune off", "cd8": "CD8 only", "nk": "NK only", "both": "CD8 + NK",
             "cd8_matched": "CD8 only (matched)", "nk_matched": "NK only (matched)"}
MSI = "APC+KRAS+TP53+SMAD4+MLH1"
GENOTYPES = {"APC+KRAS+TP53+SMAD4": "MSS (4 drivers)", MSI: "MSI (+MLH1)",
             f"{MSI}+B2M": "MSI + B2M loss", f"{MSI}+CD274": "MSI + PD-L1 gain"}
COMMON_DAYS = (30, 60, 90, 120)          # prespecified observation times for the editing test
FOLLOW_UP = 120.0                        # days; runs without carcinoma are censored here


def runs(root: Path, pattern: str) -> list[Path]:
    return sorted(r for r in root.glob(pattern) if (r / "timeseries.npz").exists())


def at_day(a, key: str, day: float):
    """Value of a recorded series at a given day. None if the run ended earlier or the
    series is absent (runs made before a series existed)."""
    if key not in a:
        return None
    t = a["t"] / 24
    if t[-1] + 1e-6 < day:
        return None
    i = int(np.argmin(np.abs(t - day)))
    v = a[key][i]
    return float(np.sum(v)) if np.ndim(v) else float(v)


def spread(values, digits=0, pct=False) -> str:
    v = np.asarray([x for x in values if x is not None], dtype=float)
    v = v[np.isfinite(v)]
    if not len(v):
        return "–"
    unit = " %" if pct else ""
    if len(v) == 1:
        return f"{v[0]:,.{digits}f}{unit}"
    return f"{np.median(v):,.{digits}f} [{v.min():,.{digits}f}–{v.max():,.{digits}f}]{unit}"


def clopper_pearson(k: int, n: int, level: float = 0.95) -> tuple[float, float]:
    lo = beta.ppf((1 - level) / 2, k, n - k + 1) if k else 0.0
    hi = beta.ppf(1 - (1 - level) / 2, k + 1, n - k) if k < n else 1.0
    return lo, hi


def summary(run: Path, day: float) -> dict | None:
    a = np.load(run / "timeseries.npz")
    if at_day(a, "t", day) is None:
        return None
    g = lambda k: at_day(a, k, day)                                    # noqa: E731
    return dict(
        tumour=g("dysplastic_cells"),
        births=g("tumour_births"),                                     # tumour only
        kills=None if g("tumour_killed_by_T") is None else
              g("tumour_killed_by_T") + (g("tumour_killed_by_NK") or 0),
        kills_tissue=(g("killed_by_T") or 0) + (g("killed_by_NK") or 0),
        births_tissue=g("births"), tmb=g("tumour_tmb_mean"))


def kaplan_meier(times, events):
    """Survival curve as (event times, S just after each). `events` is 1 for carcinoma,
    0 for a run censored at `times`."""
    t, e = np.asarray(times, float), np.asarray(events, int)
    steps, s = [], 1.0
    for u in np.unique(t[e == 1]):
        at_risk, d = (t >= u).sum(), ((t == u) & (e == 1)).sum()
        s *= 1 - d / at_risk
        steps.append((u, s))
    return steps


def km_median(times, events):
    """First time S(t) ≤ 0.5; None if the curve never gets there (median not reached)."""
    return next((u for u, s in kaplan_meier(times, events) if s <= 0.5 + 1e-12), None)


def rmst(times, events, horizon=FOLLOW_UP):
    """Restricted mean carcinoma-free time: area under the Kaplan–Meier curve to `horizon`."""
    area, last, s = 0.0, 0.0, 1.0
    for u, s_next in kaplan_meier(times, events):
        if u > horizon:
            break
        area += s * (u - last)
        last, s = u, s_next
    return area + s * (horizon - last)


def permutation_p(a, b, stat):
    """Exact two-sided permutation p-value of stat(a) − stat(b) over every relabelling of
    the pooled runs (252 for 5 + 5)."""
    pooled, n = a + b, len(a)
    obs = abs(stat(a) - stat(b))
    diffs = [abs(stat([pooled[i] for i in idx]) -
                 stat([pooled[i] for i in range(len(pooled)) if i not in idx]))
             for idx in itertools.combinations(range(len(pooled)), n)]
    return float(np.mean([d >= obs - 1e-9 for d in diffs]))


# ---------------------------------------------------------------- factorial
def factorial(day: float = 30) -> None:
    print("=" * 104)
    print(f"IMMUNE FACTORIAL — tumour cells at day {day:.0f}, median [min–max] over seeds")
    print("=" * 104)
    sample = next(iter(runs(FACT, "*")), None)
    if sample and (sample / "run.json").exists():
        meta = json.loads((sample / "run.json").read_text())
        info = meta.get("run", meta)          # older runs stored a flat metadata block
        print(f"(seeded burden = one per altered allele: {info['initial_tmb']} for "
              f"{info['initial_genotype']}; no new driver mutations)")
        if "run" not in meta:
            print("NOTE: these runs predate full provenance capture; their run.json records\n"
                  "      selected parameters only. The burden fix was already in place.")
        print()
    print(f"{'genotype':<22}" + "".join(f"{ARM_LABEL[a]:>20}" for a in ARMS))
    for geno, label in GENOTYPES.items():
        by_arm = {a: [summary(r, day) for r in runs(FACT, f"{geno}__{a}__seed*")] for a in ARMS}
        by_arm = {a: [x for x in v if x] for a, v in by_arm.items()}
        print(f"{label:<22}" + "".join(
            spread([x["tumour"] for x in by_arm[a]]).rjust(20) for a in ARMS))
        off = [x["tumour"] for x in by_arm["off"]]
        for arm in ("cd8", "nk", "both"):
            on = [x["tumour"] for x in by_arm[arm]]
            if off and on:
                print(f"{'':<22}{ARM_LABEL[arm]:>14}: "
                      f"{100 * (np.median(on) / np.median(off) - 1):+6.0f}% vs off, "
                      f"tumour kills {spread([x['kills'] for x in by_arm[arm]])}")
        print()

    print("-" * 104)
    print(f"GROWTH vs TURNOVER at day {day:.0f} — tumour-only births, so the seven unaffected")
    print("crypts (most of the tissue's births) do not enter the comparison.")
    print(f"{'genotype':<22}{'arm':>12}{'tumour':>20}{'tumour births':>20}{'tumour kills':>20}")
    for geno, label in GENOTYPES.items():
        for arm in ARMS:
            fs = [x for x in (summary(r, day) for r in runs(FACT, f"{geno}__{arm}__seed*")) if x]
            if fs:
                print(f"{label:<22}{ARM_LABEL[arm]:>12}"
                      f"{spread([x['tumour'] for x in fs]):>20}"
                      f"{spread([x['births'] for x in fs]):>20}"
                      f"{spread([x['kills'] for x in fs]):>20}")
    print()


def matched(day: float = 30) -> None:
    if not runs(MATCHED, "*"):
        return
    print("=" * 104)
    print("MATCHED-RECRUITMENT CONTROLS — single-effector arms at the same absolute")
    print("recruitment and cap that effector has in the both-effector arm, so removing one")
    print("effector does not hand its share to the other.")
    print("=" * 104)
    print(f"{'genotype':<22}{'immune off':>20}{'CD8 matched':>20}{'NK matched':>20}{'CD8 + NK':>20}")
    for geno in (MSI, f"{MSI}+B2M", f"{MSI}+CD274"):
        cells = [spread([x["tumour"] for x in
                         (summary(r, day) for r in runs(root, f"{geno}__{arm}__seed*")) if x])
                 for root, arm in ((FACT, "off"), (MATCHED, "cd8_matched"),
                                   (MATCHED, "nk_matched"), (FACT, "both"))]
        print(f"{GENOTYPES[geno]:<22}" + "".join(c.rjust(20) for c in cells))
    print()


def sensitivity(day: float = 30) -> None:
    if not runs(SENS, "*"):
        return
    print("=" * 104)
    print("SENSITIVITY — do the escape-route conclusions survive other parameter choices?")
    print("Exploratory: two seeds per condition. Per-seed values are listed with the seed label;")
    print("a seed label does not pair runs across conditions (their random streams diverge).")
    print("=" * 104)
    for geno in (f"{MSI}+B2M", f"{MSI}+CD274"):
        print(f"{GENOTYPES[geno]} (both effectors, n = {len(runs(FACT, f'{geno}__both__seed*'))} "
              f"seeds at default):")
        base = [x["tumour"] for x in
                (summary(r, day) for r in runs(FACT, f"{geno}__both__seed*")) if x]
        off = [x["tumour"] for x in
               (summary(r, day) for r in runs(FACT, f"{geno}__off__seed*")) if x]
        print(f"    {'immune off':<28}{spread(off):>20}")
        print(f"    {'NK 1.0 /h (default)':<28}{spread(base):>20}"
              f"   {100 * (np.median(base) / np.median(off) - 1):+6.0f}% vs off")
        for tag, label in (("nk0.25", "NK 0.25 /h"), ("nk0.5", "NK 0.5 /h"), ("nk2.0", "NK 2.0 /h"),
                           ("exh0.0", "no PD-L1 exhaustion"), ("exh0.2", "PD-L1 exhaustion 0.2 /h")):
            rs = runs(SENS, f"{geno}__{tag}__seed*")
            vals = [x["tumour"] for x in (summary(r, day) for r in rs) if x]
            if vals:
                per_seed = ", ".join(f"{r.name.rsplit('__', 1)[1]} {x['tumour']:,.0f}"
                                     for r in rs if (x := summary(r, day)))
                print(f"    {label:<28}{spread(vals):>20}"
                      f"   {100 * (np.median(vals) / np.median(off) - 1):+6.0f}% vs off   ({per_seed})")
        print()


# ---------------------------------------------------------------- editing
def editing() -> None:
    print("=" * 104)
    print("IMMUNOEDITING COUNTERFACTUAL — Lynch, immunity on vs off, no early stopping")
    print("=" * 104)
    print("Escape-route frequencies among dysplastic cells, at prespecified common days.")
    print("The two routes are reported separately because the recorded series are per route.\n")
    header = f"{'arm':<14}{'route':<14}" + "".join(f"{'day ' + str(d):>20}" for d in COMMON_DAYS)
    print(header)
    arms = {}
    for arm in ("on", "off"):
        rs = runs(EDIT, f"lynch_immune_{arm}_seed*")
        arms[arm] = rs
        if not rs:
            continue
        for key, route in (("mhc_loss_fraction", "MHC-I loss"), ("pdl1_fraction", "PD-L1 gain")):
            cells = []
            for day in COMMON_DAYS:
                vals = [at_day(np.load(r / "timeseries.npz"), key, day) for r in rs]
                vals = [100 * v for v in vals if v is not None]
                cells.append(spread(vals, 1))
            print(f"{'immunity ' + arm:<14}{route:<14}" + "".join(c.rjust(20) for c in cells))
    print()

    print(f"Carcinoma timing: runs without carcinoma are censored at day {FOLLOW_UP:.0f}.")
    print(f"{'arm':<14}{'tumour cells':>22}{'carcinoma':>12}{'95% CI (exact)':>17}"
          f"{'KM median':>12}{'RMST':>8}{'median, progressing only':>27}")
    data = {}
    for arm, rs in arms.items():
        if not rs:
            continue
        n = len(rs)
        times = [json.loads((r / "milestones.json").read_text()).get("carcinoma") for r in rs]
        ends = [float(np.load(r / "timeseries.npz")["t"][-1] / 24) for r in rs]
        t_obs = [t if t is not None else min(e, FOLLOW_UP) for t, e in zip(times, ends)]
        event = [int(t is not None) for t in times]
        hit = [t for t in times if t is not None]
        lo, hi = clopper_pearson(len(hit), n)
        size = [at_day(np.load(r / "timeseries.npz"), "dysplastic_cells", 120) for r in rs]
        km = km_median(t_obs, event)
        data[arm] = dict(names=[r.name.rsplit("_", 1)[1] for r in rs], size=size,
                         pairs=list(zip(t_obs, event)), hit=len(hit), n=n)
        print(f"{'immunity ' + arm:<14}{spread(size):>22}{f'{len(hit)}/{n}':>12}"
              f"{f'{lo:.0%}–{hi:.0%}':>17}{(f'{km:.1f}' if km else 'not reached'):>12}"
              f"{rmst(t_obs, event):>8.1f}"
              f"{(f'{np.median(hit):.1f} (n = {len(hit)})' if hit else '–'):>27}")
    if {"on", "off"} <= set(data):
        on, off = data["on"], data["off"]
        print("\nComparisons, immunity on vs off (exact tests, two-sided):")
        _, p_size = mannwhitneyu(on["size"], off["size"], alternative="two-sided", method="exact")
        ratios = [o / x for o, x in zip(off["size"], on["size"]) if x]
        print(f"  tumour cells at day 120: ratio of medians {np.median(off['size']) / np.median(on['size']):.1f}x; "
              f"per seed label {min(ratios):.1f}x–{max(ratios):.1f}x "
              f"({', '.join(f'{s} {r:.1f}x' for s, r in zip(on['names'], ratios))}); "
              f"Mann–Whitney p = {p_size:.3f}")
        _, p_inc = fisher_exact([[on["hit"], on["n"] - on["hit"]], [off["hit"], off["n"] - off["hit"]]])
        print(f"  carcinoma by day {FOLLOW_UP:.0f}: {on['hit']}/{on['n']} vs {off['hit']}/{off['n']}, "
              f"Fisher exact p = {p_inc:.2f}")
        rm = lambda pairs: rmst(*zip(*pairs))                                   # noqa: E731
        p_rmst = permutation_p(on["pairs"], off["pairs"], rm)
        print(f"  restricted mean carcinoma-free time: {rm(on['pairs']):.1f} vs {rm(off['pairs']):.1f} d, "
              f"difference {rm(on['pairs']) - rm(off['pairs']):+.1f} d, permutation p = {p_rmst:.2f}")
        print("\nSeed labels do not pair runs across arms (their random streams diverge), so the")
        print("per-seed ratios show spread, not matched effects. With 5 runs per arm only large")
        print("differences can reach significance; a non-significant result is not evidence of no effect.")


def main() -> None:
    factorial()
    matched()
    sensitivity()
    editing()


if __name__ == "__main__":
    main()
