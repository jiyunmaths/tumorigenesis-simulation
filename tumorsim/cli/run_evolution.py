"""Phase 2: stochastic mutation and escape from the crypt monolayer.

    tumorsim-evolution --scenario fap --days 60     (or: python -m scripts.run_evolution)
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from datetime import datetime
import time
from pathlib import Path

import numpy as np

from tumorsim import viz
from tumorsim.config import Config
from tumorsim.genotype import key_label
from tumorsim.simulation import Simulation

from ._output import prepare_output

PRODUCTS = ("genotype_t*.png", "genotype_final.png", "crypts_unrolled.png", "evolution.png",
            "timeseries.npz", "mutations.csv", "milestones.json", "cells_final.npz", "run.json")


def plot_snapshot(sim, snap: dict, path: str) -> None:
    if sim.tissue.ndim == 3:
        viz.plot_genotype_snapshot_3d(sim, snap, path)
    else:
        viz.plot_genotype_snapshot(sim, snap, path)


def code_state() -> dict:
    """The code a run uses: git revision, whether the tree is dirty, and a hash of the
    model sources. Taken when the run starts, since the tree can change while it runs
    (runs made before this recorded the revision at the end, which could be wrong)."""
    import hashlib
    import subprocess

    root = Path(__file__).resolve().parents[2]

    def git(*cmd):
        try:
            r = subprocess.run(["git", *cmd], capture_output=True, text=True, timeout=10,
                               cwd=root)
            return r.stdout.strip() or None if r.returncode == 0 else None
        except Exception:
            return None

    revision = git("rev-parse", "HEAD")
    if revision is not None and not re.fullmatch(r"[0-9a-f]{40}", revision):
        revision = None                            # e.g. "HEAD" echoed outside a repository
    package = Path(__file__).resolve().parents[1]  # the tumorsim package actually imported
    digest = hashlib.sha256()
    for f in sorted(package.rglob("*.py")):
        digest.update(f.relative_to(package).as_posix().encode() + b"\0" + f.read_bytes())
    return dict(revision=revision, dirty=bool(git("status", "--porcelain")),
                source_sha256=digest.hexdigest(),
                captured=datetime.now().astimezone().isoformat(timespec="seconds"),
                note=None if revision else
                "no git revision: results cannot be tied to a code version")


def provenance(sim, cfg, args, seed: int, code: dict) -> dict:
    """Everything needed to reproduce a run: the fully resolved config (not a path to a
    mutable YAML file), the command line, the code state at the start of the run and the
    environment."""
    import platform
    import sys

    from tumorsim.config import as_dict

    end = code_state()
    return dict(
        run=dict(dim=cfg.geometry.dim, seed=seed, days=args.days, scenario=cfg.mutation.scenario,
                 initial_genotype=args.initial_genotype, initial_crypt=args.initial_crypt,
                 initial_tmb=sim.initial_tmb, stop_at=args.stop_at,
                 finished_day=round(sim.t / 24, 4)),
        config=as_dict(cfg),                       # fully resolved, not a YAML path
        effective=dict(immune_max_cells=sim.immune.max_cells,   # caps after domain scaling
                       max_tips=sim.vasc.max_tips, cap_scale=round(sim.cap_scale, 4)),
        command=" ".join(sys.argv),
        code=code,                                 # as the run started
        code_changed_during_run=(end["revision"], end["source_sha256"])
        != (code["revision"], code["source_sha256"]),
        environment=dict(python=sys.version.split()[0], platform=platform.platform(),
                         numpy=__import__("numpy").__version__,
                         numba=getattr(__import__("tumorsim.intracellular",
                                                  fromlist=["_kernel"])._kernel, "__name__", None)),
        written=datetime.now().astimezone().isoformat(timespec="seconds"))


def final_cell_table(sim) -> dict:
    """Per-cell table at the end of the run, for lineage and enrichment analysis."""
    from tumorsim import genotype
    from tumorsim.geometry import LUMEN, STROMA
    pop = sim.pop
    idx = pop.live()
    alleles = pop.alleles[idx]
    site = sim.tissue.types[pop.coords(idx)]
    free = pop.slot[idx] < 0
    return dict(
        uid=pop.uid[idx], clone=pop.clone[idx], tmb=pop.tmb[idx],
        genotype_key=genotype.genotype_key(alleles),
        dysplastic=genotype.dysplastic(alleles), invasive=genotype.invasive(alleles),
        mhc_lost=genotype.mhc_class_i(alleles) == 0, pd_l1=genotype.pd_l1(alleles) > 0,
        escape_time=pop.escape_time[idx], invasive_time=pop.invasive_time[idx],
        in_stroma=free & (site == STROMA), in_lumen=free & (site == LUMEN),
        row=pop.row[idx], col=pop.col[idx], pos=pop.pos[idx])


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scenario", choices=("sporadic", "fap", "lynch"), default=None,
                    help="overrides mutation.scenario")
    ap.add_argument("--days", type=float, default=60.0)
    ap.add_argument("--seed", type=int, default=None, help="overrides simulation.seed")
    ap.add_argument("--config", type=str, default=None, help="YAML file with overrides")
    ap.add_argument("--snapshot-every", type=float, default=10.0, help="days between figures")
    ap.add_argument("--stop-at", type=str, default=None,
                    help="stop once this milestone is reached (e.g. carcinoma)")
    ap.add_argument("--initial-genotype", type=str, default=None,
                    help="e.g. APC+KRAS: give the stem cells at one crypt base these driver "
                         "losses (both alleles of tumour suppressors) at t = 0")
    ap.add_argument("--initial-crypt", type=int, default=0, help="crypt for --initial-genotype")
    ap.add_argument("--initial-tmb", type=int, default=None,
                    help="mutation burden of the seeded cells (default: one per altered allele)")
    ap.add_argument("--out", type=str, default=None,
                    help="default outputs/evolution/<scenario>[_<genotype>]_seed<seed>, "
                         "with a _3d suffix for the 3D patch")
    ap.add_argument("--overwrite", action="store_true",
                    help="replace the results of an earlier run in the output directory")
    args = ap.parse_args()

    cfg = Config.from_yaml(args.config) if args.config else Config()
    if args.scenario:
        cfg.mutation.scenario = args.scenario
    seed = cfg.simulation.seed if args.seed is None else args.seed
    tag = f"_{args.initial_genotype}" if args.initial_genotype else ""
    dim = "_3d" if cfg.geometry.dim == 3 else ""     # 2D keeps the names of earlier results
    out = Path(args.out or f"outputs/evolution/{cfg.mutation.scenario}{tag}_seed{seed}{dim}")
    prepare_output(out, PRODUCTS, args.overwrite)    # before the run, not after hours of it

    initial = ({args.initial_crypt: args.initial_genotype.split("+")}
               if args.initial_genotype else None)
    code = code_state()                              # before any simulation time passes
    sim = Simulation(cfg, seed=seed, initial_genotypes=initial, initial_tmb=args.initial_tmb)
    if initial:
        print(f"crypt {args.initial_crypt} base cells start as {args.initial_genotype} "
              f"with mutation burden {sim.initial_tmb}")
    t0 = time.time()
    print(f"scenario {cfg.mutation.scenario}, seed {seed}, {args.days} days")
    day, next_fig = 0, 0.0
    while day < args.days:
        sim.run(24)
        day += 1
        a = sim.recorder.series
        print(f"  day {day:4d}: {len(sim.pop.live()):5d} cells, "
              f"{a['mutant_cells'][-1]:5d} with driver loss, "
              f"{a['free_lumen'][-1]:4d} off layer, {a['free_stroma'][-1]:4d} in stroma "
              f"[{time.time() - t0:.0f} s]", flush=True)
        if day >= next_fig:
            plot_snapshot(sim, sim.recorder.snapshot(), str(out / f"genotype_t{day:04d}d.png"))
            next_fig += args.snapshot_every
        if args.stop_at and args.stop_at in sim.milestones:
            print(f"reached '{args.stop_at}', stopping")
            break
    sim.recorder.record_now()

    plot_snapshot(sim, sim.recorder.snapshot(), str(out / "genotype_final.png"))
    if sim.tissue.ndim == 3:
        viz.plot_unrolled_crypts(sim, str(out / "crypts_unrolled.png"))
    viz.plot_evolution(sim.recorder, sim.milestones, str(out / "evolution.png"))
    np.savez_compressed(out / "timeseries.npz", **sim.recorder.arrays())
    with open(out / "mutations.csv", "w", newline="") as fh:
        fields = ["t", "uid", "clone", "crypt", "free", "gene", "allele"]
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(sim.mutation_log)
    (out / "milestones.json").write_text(json.dumps(
        {k: round(v / 24, 2) for k, v in {**sim.milestones, **sim.recorder.endpoints}.items()},
        indent=2))
    np.savez_compressed(out / "cells_final.npz", **final_cell_table(sim))
    (out / "run.json").write_text(json.dumps(provenance(sim, cfg, args, seed, code), indent=2))

    print("\nmilestones (day):")
    for name, t in sim.milestones.items():
        print(f"  {name:16s} {t / 24:7.1f}")
    final = sim.recorder.arrays()["genotypes"][-1]
    print("final genotypes:", ", ".join(f"{key_label(k)} {n}" for k, n in
                                        sorted(enumerate(final), key=lambda kv: -kv[1]) if n))
    print(f"outputs in {out}/ ({time.time() - t0:.0f} s)")


if __name__ == "__main__":
    main()
