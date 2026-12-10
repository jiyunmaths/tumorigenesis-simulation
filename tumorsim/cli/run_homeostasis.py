"""Phase 1 validation: wild-type crypts (mutation switched off) should stay in homeostasis.

    tumorsim-homeostasis --days 28 --burn-in 7     (or: python -m scripts.run_homeostasis)
"""
from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np

from tumorsim.config import Config
from tumorsim.simulation import Simulation
from tumorsim import viz

from ._output import prepare_output

PRODUCTS = ("timeseries.npz", "timeseries.png", "labelling_index.png", "tissue_t*.png",
            "crypts_unrolled.png")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--days", type=float, default=28.0, help="measured period after burn-in")
    ap.add_argument("--burn-in", type=float, default=7.0, help="days discarded from profiles")
    ap.add_argument("--seed", type=int, default=None, help="overrides simulation.seed")
    ap.add_argument("--config", type=str, default=None, help="YAML file with overrides")
    ap.add_argument("--out", type=str, default=None,
                    help="default outputs/homeostasis, or outputs/homeostasis_3d in 3D")
    ap.add_argument("--overwrite", action="store_true",
                    help="replace the results of an earlier run in the output directory")
    args = ap.parse_args()

    cfg = Config.from_yaml(args.config) if args.config else Config()
    cfg.mutation.mu = 0.0                       # wild-type validation: no mutations
    out = Path(args.out or ("outputs/homeostasis_3d" if cfg.geometry.dim == 3
                            else "outputs/homeostasis"))
    prepare_output(out, PRODUCTS, args.overwrite)

    sim = Simulation(cfg, seed=args.seed)
    t0 = time.time()
    print(f"burn-in {args.burn_in} d ...")
    sim.run(args.burn_in * 24)
    sim.recorder.reset_profiles()
    sim.recorder.record_now()                   # sample both ends of the measured window
    start = {"t": sim.t, "step": sim.n_steps, **{k: v.copy() for k, v in sim.counts.items()}}
    print(f"measuring {args.days} d ...")
    sim.run(args.days * 24, progress=True)
    sim.recorder.record_now()
    print(f"done in {time.time() - t0:.0f} s")

    rec = sim.recorder
    a = rec.arrays()
    np.savez_compressed(out / "timeseries.npz", **a, labelling_index=rec.labelling_index())
    viz.plot_timeseries(rec, str(out / "timeseries.png"), burn_in_h=args.burn_in * 24)
    viz.plot_profile(rec, cfg.geometry.dx_um, str(out / "labelling_index.png"))
    if sim.tissue.ndim == 3:                    # the 2D maps have no 3D counterpart
        viz.plot_unrolled_crypts(sim, str(out / "crypts_unrolled.png"))
    else:
        for snap in (rec.snapshot_at(24.0), rec.snapshot()):
            if snap is not None:
                viz.plot_snapshot(sim, snap, str(out / f"tissue_t{snap['t'] / 24:05.1f}d.png"))

    print_summary(sim, start, out)


def print_summary(sim: Simulation, start: dict, out: Path) -> None:
    """Per-crypt rates over the measured window, from event counters at its two ends."""
    rec, n_crypts = sim.recorder, len(sim.tissue.crypts)
    span_steps = sim.n_steps - start["step"]
    span_days = span_steps * sim.cfg.simulation.dt / 24
    print("\n--- homeostasis summary (per crypt, after burn-in) ---")
    if span_steps < round(24 / sim.cfg.simulation.dt):
        print(f"measured window is {span_days * 24:.1f} h; need at least 1 day for rates")
        print(f"figures in {out}/")
        return

    a = rec.arrays()
    measured = a["t"] >= start["t"] - 1e-9    # includes the forced boundary samples
    cells = a["cells"][measured]
    per_day = {k: (sim.counts[k] - start[k]).sum() / span_days / n_crypts
               for k in ("births", "shed", "apoptosis", "necrosis")}
    print(f"cells: mean {cells.mean():.1f}, min {cells.min()}, max {cells.max()}")
    print("events/day: " + ", ".join(f"{k} {v:.1f}" for k, v in per_day.items()))
    if per_day["births"] > 0:
        print(f"turnover time: {cells.mean() / per_day['births']:.1f} days")
    print(f"clones per crypt at end: {a['clones'][-1]}")
    print(f"epithelial O2: mean {a['o2_epi_mean'][measured].mean():.1f}, "
          f"min {a['o2_epi_min'][measured].min():.1f} mmHg")
    li = rec.labelling_index()
    below = np.flatnonzero(li < 0.05)
    edge = f"{below[0] * sim.tissue.dx:.0f} µm" if len(below) else "never"
    print(f"labelling index: base {np.nanmean(li[:3]):.2f}, falls below 0.05 at {edge}")
    print(f"figures in {out}/")


if __name__ == "__main__":
    main()
