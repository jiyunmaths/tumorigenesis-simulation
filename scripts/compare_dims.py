"""Seeded driver controls in 2D and 3D, side by side.

    python -m scripts.compare_dims

Reads outputs/evolution/control_<genotype>_seed<n>[_3d][_noimmune|_fixedcap]/ (no new
driver mutations, angiogenesis on, immunity on unless _noimmune; 40 days, 3D immune-off
runs 25 days).

Size. A 2D crypt is a section with 92 epithelial slots, a 3D crypt a tube with 624, so
sizes are also given per crypt-epithelium slot. The 3D patch has 18 times as much stroma
(56,925 sites against 3,152), and an invasive tumour fills it within about three weeks;
after that, counts measure the box. So immune effects are compared at days 15, 20 and 25,
before the box fills, and stroma occupancy is given as a size-independent measure.

Milestones. "APC-null crypt" means the whole epithelium of a crypt (surface included) and
"base and walls" the slots below the surface; both use the same criterion in 2D and 3D.
Adenoma and carcinoma use fixed counts (30 off-layer cells in the lumen, 10 in the stroma,
held for 48 h), which a larger crypt reaches sooner; the "scaled" rows raise them by crypt
size (×6.8 in 3D), read from the recorded series.

Caps. Immune-cell and sprout caps scale with domain size (GeometryParams.
cap_reference_sites); _fixedcap runs kept the 2D caps.

Seeds. Values are median [min–max] over seeds. Within a geometry, runs with the same seed
start from the same tissue and share early random history, so immune on/off pairs are
matched by seed. Across geometries the tissues differ, so nothing is paired. With 3 seeds
everything here is descriptive; no tests are made.
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path("outputs/evolution")
GENOTYPES = ("APC", "APC+KRAS", "APC+KRAS+TP53+SMAD4")
FOUR = "APC+KRAS+TP53+SMAD4"
LABEL = {"APC": "APC⁻/⁻", "APC+KRAS": "APC⁻/⁻ + KRAS*",
         FOUR: "APC⁻/⁻ + KRAS* + TP53⁻/⁻ + SMAD4⁻/⁻"}
ARMS = {"2": "2D", "2n": "2D, immune off", "3": "3D", "3n": "3D, immune off",
        "3f": "3D, 2D caps"}
DIM = {"2": 2, "2n": 2, "3": 3, "3n": 3, "3f": 3}
CRYPT_SLOTS = {2: 92, 3: 624}
STROMA_SITES = {2: 3152, 3: 56925}
W = 30
EARLY_DAYS = (15, 20, 25)
DAY = 40.0
MILESTONES = (("APC-null crypt", "APC-null crypt, whole (day)"),
              ("APC-null crypt base and walls", "  base and walls only (day)"),
              ("adenoma", "adenoma (day)"), ("carcinoma", "carcinoma (day)"),
              ("angiogenesis", "angiogenesis (day)"))


# Runs made before both conversion endpoints were recorded. In 3D the single
# "APC-null crypt" milestone meant the whole epithelium until about 11:00 on 2026-10-18,
# then base and walls until commit c31a714 restored the whole-epithelium meaning and added
# a separate base-and-walls endpoint. Which rule a run used follows from when it started
# (run.json "written" minus the run time in its log); run.json's revision cannot tell,
# because older runs recorded it when they finished. The other endpoint was not recorded.
LEGACY_CONVERSION = {
    "control_APC+KRAS+TP53+SMAD4_seed1_3d_fixedcap": "whole",           # started 09:58
    "control_APC+KRAS+TP53+SMAD4_seed2_3d_fixedcap": "whole",           # started 10:24
    "control_APC+KRAS+TP53+SMAD4_seed3_3d_fixedcap": "base and walls",  # started 11:17
}
WHOLE, BASE = "APC-null crypt", "APC-null crypt base and walls"
NOT_RECORDED = "not recorded"


def conversion(name: str, ms: dict, dim: int) -> dict:
    """Both conversion endpoints of a run, each a day, None (not reached) or NOT_RECORDED."""
    if BASE in ms:                                                  # current runs
        return {WHOLE: ms.get(WHOLE), BASE: ms.get(BASE)}
    if dim == 2:                                                    # whole meaning throughout
        return {WHOLE: ms.get(WHOLE), BASE: NOT_RECORDED}
    rule = LEGACY_CONVERSION.get(name)
    if rule == "whole":
        return {WHOLE: ms.get(WHOLE), BASE: NOT_RECORDED}
    if rule == "base and walls":
        return {WHOLE: NOT_RECORDED, BASE: ms.get(WHOLE)}
    return {WHOLE: NOT_RECORDED, BASE: NOT_RECORDED}               # unknown 3D rule


def runs() -> dict:
    out = defaultdict(list)
    for d in sorted(ROOT.glob("control_*_seed*")):
        m = re.fullmatch(r"control_(.+)_seed(\d+)(_3d)?(_noimmune|_fixedcap)?", d.name)
        if m and (d / "timeseries.npz").exists() and (d / "milestones.json").exists():
            arm = ("3" if m.group(3) else "2") + {"_noimmune": "n", "_fixedcap": "f"}.get(
                m.group(4), "")
            out[(m.group(1), arm)].append(d)
    return out


def at(a, key, day=DAY):
    """Value of a series at `day`; None if the run ended before it."""
    t = a["t"] / 24
    if t[-1] + 1e-6 < day:
        return None
    v = a[key][int(np.argmin(np.abs(t - day)))]
    return float(np.sum(v)) if np.ndim(v) else float(v)


def first_sustained(a, key: str, threshold: float, hold_h: float = 48.0):
    """First day `key` reaches `threshold` and stays there for `hold_h` (on the recorded
    samples), like the model's sustained milestones; None if never."""
    t, v = a["t"], a[key]
    for i in np.flatnonzero(v >= threshold):
        later = (t >= t[i]) & (t <= t[i] + hold_h)
        if t[-1] >= t[i] + hold_h and (v[later] >= threshold).all():
            return float(t[i] / 24)
    return None


def measure(d: Path, dim: int) -> dict:
    a = np.load(d / "timeseries.npz")
    ms = json.loads((d / "milestones.json").read_text())
    slots, stroma = CRYPT_SLOTS[dim], STROMA_SITES[dim]
    out = dict(seed=d.name.split("_seed")[1].split("_")[0], end=float(a["t"][-1] / 24),
               **{**{m: ms.get(m) for m, _ in MILESTONES}, **conversion(d.name, ms, dim)},
               adenoma_scaled=first_sustained(a, "free_lumen", 30 * slots / 92),
               carcinoma_scaled=first_sustained(a, "free_stroma", 10 * slots / 92))
    for day in sorted(set(EARLY_DAYS) | {30, int(DAY)}):
        n, s = at(a, "dysplastic_cells", day), at(a, "free_stroma", day)
        imm = at(a, "t_cells", day)
        out[f"rel{day}"] = None if n is None else n / slots
        out[f"occ{day}"] = None if s is None else 100 * s / stroma
        out[f"imm{day}"] = None if imm is None or not n else \
            100 * (imm + at(a, "nk_cells", day)) / n
        out[f"tumour{day}"] = n
    out["lumen_rel"] = None if at(a, "free_lumen") is None else at(a, "free_lumen") / slots
    births, kills = at(a, "tumour_births"), at(a, "tumour_killed_by_T")
    out["kill_share"] = None if births is None else \
        100 * (kills + at(a, "tumour_killed_by_NK")) / births
    return out


def spread(v, digits=0) -> str:
    v = [x for x in v if x is not None and np.isfinite(x)]
    if not v:
        return "–"
    if len(v) == 1:
        return f"{v[0]:,.{digits}f}"
    return f"{np.median(v):,.{digits}f} [{min(v):,.{digits}f}–{max(v):,.{digits}f}]"


def milestone(v, n) -> str:
    recorded = [x for x in v if x != NOT_RECORDED]
    if not recorded:
        return NOT_RECORDED
    hit = [x for x in recorded if x is not None]
    note = "" if len(recorded) == n else f", {n - len(recorded)} n.r."
    return (f"{spread(hit, 1)} ({len(hit)}/{len(recorded)}{note})" if hit
            else f"– (0/{len(recorded)}{note})")


def table(g: str, groups: dict) -> dict:
    arms = [a for a in ARMS if groups.get((g, a))]
    data = {a: [measure(d, DIM[a]) for d in groups[(g, a)]] for a in arms}
    print(f"\n{LABEL[g]}")
    print(f"{'':<34}" + "".join(f"{ARMS[a]:>{W}}" for a in arms))
    print(f"{'seeds':<34}" + "".join(f"{len(data[a]):>{W}}" for a in arms))
    for key, label in MILESTONES:
        print(f"{label:<34}" + "".join(milestone([x[key] for x in data[a]], len(data[a])).rjust(W)
                                       for a in arms))
        if key in ("adenoma", "carcinoma"):
            print(f"{'  scaled threshold (day)':<34}" + "".join(
                milestone([x[key + '_scaled'] for x in data[a]], len(data[a])).rjust(W)
                for a in arms))
    rows = [(f"tumour per crypt slot, day {d}", f"rel{d}", 2) for d in EARLY_DAYS + (40,)]
    rows += [(f"stroma occupancy %, day {d}", f"occ{d}", 1) for d in EARLY_DAYS + (40,)]
    rows += [(f"immune per 100 tumour, day {d}", f"imm{d}", 1) for d in (15, 20, 30)]
    rows += [("lumen cells per crypt slot, d40", "lumen_rel", 2),
             ("immune kills / births %, d40", "kill_share", 0)]
    for label, key, digits in rows:
        print(f"{label:<34}" + "".join(spread([x.get(key) for x in data[a]], digits).rjust(W)
                                       for a in arms))
    return data


def immune_effect(data: dict) -> None:
    """Tumour size with immunity relative to the same seed without it, per geometry."""
    print("\nImmune effect within each geometry, four drivers: tumour cells with immunity on /"
          "\nsame seed with immunity off (1 = no effect; < 1 = smaller with immunity).")
    for on, off, label in (("2", "2n", "2D"), ("3", "3n", "3D")):
        if on not in data or off not in data:
            continue
        a = {x["seed"]: x for x in data[on]}
        b = {x["seed"]: x for x in data[off]}
        seeds = sorted(set(a) & set(b))
        cells = []
        for day in EARLY_DAYS:
            r = [a[s][f"tumour{day}"] / b[s][f"tumour{day}"] for s in seeds
                 if a[s][f"tumour{day}"] and b[s][f"tumour{day}"]]
            cells.append(f"day {day}: " + (", ".join(f"{x:.2f}" for x in r) if r else "–"))
        print(f"  {label} ({len(seeds)} pairs)   " + "   ".join(cells))


def main() -> None:
    groups = runs()
    print(__doc__.split("\n\n", 2)[2])
    data = {g: table(g, groups) for g in GENOTYPES}
    immune_effect(data[FOUR])


if __name__ == "__main__":
    main()
