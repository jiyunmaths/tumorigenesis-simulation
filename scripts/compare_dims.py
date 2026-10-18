"""Seeded driver controls in 2D and 3D, side by side.

    python -m scripts.compare_dims

Reads outputs/evolution/control_<genotype>_seed<n>[_3d]/ (no new driver mutations,
angiogenesis and immunity on, 40 days). The two geometries differ in size: a 2D crypt is a
section with 92 epithelial slots, a 3D crypt a tube with 624, so tumour sizes are also given
per crypt epithelium. The 3D patch also has 18 times as much stroma (56,925 sites against
3,152), so a tumour that fills the stroma is capped by the box, not by biology: stroma
occupancy and the early doubling time (before 10 % occupancy) are the size-independent
measures. The adenoma and carcinoma milestones use fixed cell counts (30 off-layer cells
in the lumen, 10 in the stroma, held for 48 h), which a larger crypt reaches sooner; the
"scaled" rows raise them in proportion to crypt size (×6.8 in 3D), read from the recorded
series. The immune-cell and sprout caps scale with domain size (GeometryParams.
cap_reference_sites); runs made with the caps left at their 2D values are shown as a third
column ("3D, 2D caps") where they exist. Values are median [min–max] over seeds; a seed label does not pair runs across
geometries.
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path("outputs/evolution")
GENOTYPES = ("APC", "APC+KRAS", "APC+KRAS+TP53+SMAD4")
LABEL = {"APC": "APC⁻/⁻", "APC+KRAS": "APC⁻/⁻ + KRAS*",
         "APC+KRAS+TP53+SMAD4": "APC⁻/⁻ + KRAS* + TP53⁻/⁻ + SMAD4⁻/⁻"}
CRYPT_SLOTS = {2: 92, 3: 624, "3f": 624}
STROMA_SITES = {2: 3152, 3: 56925, "3f": 56925}
ARMS = {2: "2D (8 crypts)", 3: "3D (3 x 3 crypts)", "3f": "3D, 2D caps"}
W = 30
MILESTONES = ("APC-null crypt", "adenoma", "carcinoma", "angiogenesis")
DAY = 40.0


def runs() -> dict:
    out = defaultdict(list)
    for d in sorted(ROOT.glob("control_*_seed*")):
        m = re.fullmatch(r"control_(.+)_seed(\d+)(_3d)?(_fixedcap)?", d.name)
        if m and (d / "timeseries.npz").exists() and (d / "milestones.json").exists():
            arm = "3f" if m.group(4) else 3 if m.group(3) else 2
            out[(m.group(1), arm)].append(d)
    return out


def at(a, key, day=DAY):
    i = int(np.argmin(np.abs(a["t"] / 24 - day)))
    v = a[key][i]
    return float(np.sum(v)) if np.ndim(v) else float(v)


def doubling_days(a, dim: int) -> float:
    """Doubling time of transformed cells from day 2 until stroma occupancy reaches 10 %
    (or the end), by a log-linear fit; NaN if the tumour does not grow."""
    t, n = a["t"] / 24, a["dysplastic_cells"].astype(float)
    occ = a["free_stroma"] / STROMA_SITES[dim]
    stop = np.argmax(occ >= 0.10) if (occ >= 0.10).any() else len(t)
    keep = (t >= 2) & (np.arange(len(t)) < stop) & (n > 0)
    if keep.sum() < 3:
        return float("nan")
    slope = np.polyfit(t[keep], np.log(n[keep]), 1)[0]
    return float(np.log(2) / slope) if slope > 1e-3 else float("nan")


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
    occ = a["free_stroma"] / STROMA_SITES[dim]
    half = np.argmax(occ >= 0.5) if (occ >= 0.5).any() else None
    ms = json.loads((d / "milestones.json").read_text())
    return dict(
        seed=d.name.split("_seed")[1].split("_")[0], finished=float(a["t"][-1] / 24),
        **{m: ms.get(m) for m in MILESTONES},
        tumour=at(a, "dysplastic_cells"), lumen=at(a, "free_lumen"),
        stroma=at(a, "free_stroma"), vessels=at(a, "new_vessel_sites"),
        births=at(a, "tumour_births"),                          # cumulative series
        kills=at(a, "tumour_killed_by_T") + at(a, "tumour_killed_by_NK"),
        o2_off=at(a, "o2_off_layer_mean"),
        occupancy=100 * at(a, "free_stroma") / STROMA_SITES[dim],
        doubling=doubling_days(a, dim) if ms.get("carcinoma") is not None else None,
        half_full=None if half is None else float(a["t"][half] / 24),
        adenoma_scaled=first_sustained(a, "free_lumen", 30 * CRYPT_SLOTS[dim] / 92),
        carcinoma_scaled=first_sustained(a, "free_stroma", 10 * CRYPT_SLOTS[dim] / 92))


def spread(v, digits=0) -> str:
    v = [x for x in v if x is not None and np.isfinite(x)]
    if not v:
        return "–"
    if len(v) == 1:
        return f"{v[0]:,.{digits}f}"
    return f"{np.median(v):,.{digits}f} [{min(v):,.{digits}f}–{max(v):,.{digits}f}]"


def milestone(v, n) -> str:
    hit = [x for x in v if x is not None]
    return f"{spread(hit, 1)} ({len(hit)}/{n})" if hit else f"– (0/{n})"


def main() -> None:
    groups = runs()
    print(__doc__.split("\n\n", 2)[2])
    rows = [("tumour cells", "tumour", 0), ("  per crypt epithelium", "tumour_rel", 2),
            ("off layer, lumen", "lumen", 0), ("off layer, stroma", "stroma", 0),
            ("  stroma per crypt epithelium", "stroma_rel", 2),
            ("  stroma occupancy, %", "occupancy", 1),
            ("stroma half full (day)", "half_full", 1),
            ("early doubling time, days", "doubling", 1),
            ("tumour births to day 40", "births", 0), ("tumour kills to day 40", "kills", 0),
            ("new vessel sites", "vessels", 0), ("mean O2 off layer, mmHg", "o2_off", 1)]
    for g in GENOTYPES:
        print(f"\n{LABEL[g]}")
        arms = [a for a in ARMS if groups.get((g, a))]
        print(f"{'at day 40 unless stated':<30}" + "".join(f"{ARMS[a]:>{W}}" for a in arms))
        data = {}
        for dim in arms:
            ms = [measure(d, dim) for d in groups.get((g, dim), [])]
            for m in ms:
                m["tumour_rel"] = m["tumour"] / CRYPT_SLOTS[dim]
                m["stroma_rel"] = m["stroma"] / CRYPT_SLOTS[dim]
                if m["finished"] + 1e-6 < DAY:
                    print(f"  warning: {g} {dim}D seed {m['seed']} ended at day {m['finished']:.1f}")
            data[dim] = ms
        n = {dim: len(data[dim]) for dim in arms}
        print(f"{'seeds':<30}" + "".join(f"{n[a]:>{W}}" for a in arms))
        for m in MILESTONES:
            print(f"{m + ' (day)':<30}" + "".join(
                milestone([x[m] for x in data[dim]], n[dim]).rjust(W) for dim in arms))
            if m in ("adenoma", "carcinoma"):
                print(f"{'  scaled threshold (day)':<30}" + "".join(
                    milestone([x[m + '_scaled'] for x in data[dim]], n[dim]).rjust(W)
                    for dim in arms))
        for label, key, digits in rows:
            print(f"{label:<30}" + "".join(spread([x[key] for x in data[dim]], digits).rjust(W)
                                           for dim in arms))


if __name__ == "__main__":
    main()
