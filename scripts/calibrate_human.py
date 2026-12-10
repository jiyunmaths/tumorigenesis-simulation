"""Measurements for the human calibration (docs/human_calibration.md).

    python -m scripts.calibrate_human profile [--config configs/human_2d.yaml] [--days 12]
                                              [--set intracellular.w_erk=2 ...]

profile: S-phase index by cell position along the crypt, from the base, in the units of
Potten et al. 1992 (BrdU: cells in S phase, crypt cells only, position 1 = base), sampled
every hour after a burn-in.

niche: the stem-cell replacement rate λ, counted directly: every cell that leaves a niche
(pushed out by a neighbour's daughter, or dead and then replaced) is one replacement.
λ = exits / (niche cells × days), reported per stem cell per year against Nicholson et
al. 2018 (1.3, 95 % CI 0.65–2.7). Deaths are reported separately.
"""
from __future__ import annotations

import argparse

import numpy as np

from tumorsim.cells import S
from tumorsim.config import Config
from tumorsim.simulation import Simulation

# Potten et al. 1992 (Gut 33:71), human colon: S-phase index ≈ 14 % at the base, peak
# ≈ 30 % at cell position 15, median labelled position 20, whole crypt ≈ 10 %
TARGET = dict(base=0.14, peak=0.30, peak_position=15, median_position=20, overall=0.10)
LAMBDA_PER_YEAR = (1.3, 0.65, 2.7)       # Nicholson et al. 2018, per stem cell per year


def s_profile(sim: Simulation, days: float, burn_in: float = 3.0) -> dict:
    sim.run(burn_in * 24)
    n_pos = max(int(c.height.max()) for c in sim.tissue.crypts) + 1
    s_count, total = np.zeros(n_pos), np.zeros(n_pos)
    surface = sim.tissue.surface_row
    for _ in range(int(days * 24)):
        sim.run(1.0)
        for k, crypt in enumerate(sim.tissue.crypts):
            occ = sim.chains[k]
            in_crypt = (occ >= 0) & (crypt.slots[:, 0] > surface)     # crypt cells, not surface
            h = crypt.height[in_crypt]
            total += np.bincount(h, minlength=n_pos)
            s_count += np.bincount(h, weights=(sim.pop.phase[occ[in_crypt]] == S), minlength=n_pos)
    frac = np.divide(s_count, total, out=np.zeros(n_pos), where=total > 0)
    pos = np.arange(1, n_pos + 1)                                    # position 1 = base
    labelled = s_count / s_count.sum()
    return dict(fraction=frac, total=total, overall=s_count.sum() / total.sum(),
                base=frac[0], peak=frac.max(), peak_position=int(pos[np.argmax(frac)]),
                median_position=int(pos[np.searchsorted(np.cumsum(labelled), 0.5)]))


def niche_turnover(sim: Simulation, days: float, burn_in: float = 3.0) -> dict:
    """Cells are tracked by uid: population rows are reused after compaction."""
    sim.run(burn_in * 24)
    niches = [c.base_slots for c in sim.tissue.crypts]
    in_niche = {}
    for k, s in enumerate(niches):
        for i in sim.chains[k][s][sim.chains[k][s] >= 0]:
            in_niche[int(sim.pop.uid[i])] = k
    causes = {}
    remove = sim._remove

    def tracked_remove(i, cause):
        uid = int(sim.pop.uid[i])
        if uid in in_niche:
            causes[cause] = causes.get(cause, 0) + 1
        remove(i, cause)

    sim._remove = tracked_remove
    exits = 0
    for _ in range(int(days * 24 / sim.cfg.simulation.dt)):
        sim.step()
        now = {}
        for k, s in enumerate(niches):
            for i in sim.chains[k][s][sim.chains[k][s] >= 0]:
                now[int(sim.pop.uid[i])] = k
        exits += len(set(in_niche) - set(now))
        in_niche = now
    sim._remove = remove
    n = sum(len(s) for s in niches)
    deaths = sum(causes.values())
    return dict(exits=exits, deaths=deaths, causes=causes, cells=n, days=days,
                lam_per_year=exits / (n * days) * 365)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=("profile", "niche"))
    ap.add_argument("--config", default="configs/human_2d.yaml")
    ap.add_argument("--days", type=float, default=12.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--set", nargs="*", default=[], metavar="SECTION.KEY=VALUE",
                    help="override config values, e.g. intracellular.w_erk=2")
    args = ap.parse_args()
    cfg = Config.from_yaml(args.config)
    for item in args.set:
        path, _, value = item.partition("=")
        section, key = path.split(".")
        old = getattr(getattr(cfg, section), key)
        setattr(getattr(cfg, section), key, type(old)(value))
    cfg.mutation.mu = 0.0
    if args.what == "niche":
        r = niche_turnover(Simulation(cfg, seed=args.seed), args.days)
        lo, hi = LAMBDA_PER_YEAR[1:]
        print(f"niche_replacement = {cfg.geometry.niche_replacement}: {r['exits']} niche exits "
              f"({r['deaths']} by death: {r['causes']}) over {r['days']:.0f} days, "
              f"{r['cells']} niche cells")
        print(f"λ = {r['lam_per_year']:.2f} per stem cell per year "
              f"(Nicholson 2018: {LAMBDA_PER_YEAR[0]}, 95 % CI {lo}–{hi})")
        return
    r = s_profile(Simulation(cfg, seed=args.seed), args.days)
    print(f"{'':22}{'model':>8}{'Potten 1992':>13}")
    for k in ("base", "peak", "peak_position", "median_position", "overall"):
        v, t = r[k], TARGET[k]
        print(f"{k:<22}{v:>8.2f}{t:>13.2f}" if isinstance(v, float) else f"{k:<22}{v:>8d}{t:>13d}")
    print("S fraction by position (1 = base):", " ".join(f"{x:.2f}" for x in r["fraction"][:40]))


if __name__ == "__main__":
    main()
