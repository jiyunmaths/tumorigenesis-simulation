"""A full hybrid run: decades in the niche model, then the spatial phase in the agent model.

    python -m scripts.run_hybrid colon [--crypts 10000000] [--age 60]
    python -m scripts.run_hybrid spatial --index 3 [--days 90]      # one APC-null crypt
    python -m scripts.run_hybrid summary

colon: one colon (10^7 crypts, simulated in independent batches of 2 × 10^6 so memory
stays small) followed from birth to `age` in the per-crypt niche model at human rates.
Every crypt whose whole niche is APC-null at that age is saved with its 7 stem-cell
genotypes and the age its niche became APC-null.

spatial: hands one of those crypts to the calibrated human 2D agent model (seed_abm) as
the middle of three crypts, with the same human mutation rates, and follows the spatial
phase for `days`: conversion of the crypt, cells leaving the layer, adenoma and carcinoma
milestones, immune kills.

summary: the colon numbers and every spatial outcome in one table.

Outputs in outputs/hybrid/.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from tumorsim import genotype
from tumorsim.config import Config
from tumorsim.niche_model import NicheModelParams, NichePopulation, bit, human_mutation, seed_abm
from tumorsim.simulation import Simulation

OUT = Path("outputs/hybrid")
APC_NULL = bit("APC", 0) | bit("APC", 1)
BATCH = 2_000_000


def describe(code: int) -> str:
    hits = []
    for g in genotype.GENES:
        a = [(int(code) >> (2 * genotype.GENE_INDEX[g] + k)) & 1 for k in (0, 1)]
        if g in genotype.ONCOGENES and any(a):
            hits.append(f"{g}*")
        elif sum(a) == 2:
            hits.append(f"{g}-/-")
        elif sum(a) == 1:
            hits.append(f"{g}+/-")
    return " ".join(hits) or "wild type"


# ---------------------------------------------------------------- colon
def colon(args) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    found, totals = [], dict(crypts=0, driver=0, apc_one_hit=0)
    n_batches = int(np.ceil(args.crypts / BATCH))
    for b in range(n_batches):
        n = min(BATCH, args.crypts - b * BATCH)
        pop = NichePopulation(n, NicheModelParams(), seed=1000 + b)
        became = np.full(n, np.nan)
        for year in range(1, args.age + 1):
            pop.run(1.0)
            now = pop.fixed(APC_NULL)
            became[now & np.isnan(became)] = year
            became[~now] = np.nan                     # lost again (fission overwrite)
        fixed = np.flatnonzero(pop.fixed(APC_NULL))
        for c in fixed:
            found.append(dict(batch=b, crypt=int(c), arose_by_age=float(became[c]),
                              niche=[int(x) for x in pop.geno[c]],
                              niche_genotypes=[describe(x) for x in pop.geno[c]]))
        totals["crypts"] += n
        totals["driver"] += int(pop.driver_crypts().sum())
        totals["apc_one_hit"] += int((pop.fixed(bit("APC", 0)) | pop.fixed(bit("APC", 1))).sum())
        print(f"batch {b + 1}/{n_batches}: {len(fixed)} APC-null crypts", flush=True)
    for i, f in enumerate(found):
        f["index"] = i
    res = dict(age=args.age, **totals, apc_null=len(found), lesions=found,
               params=dict(niche="NicheModelParams() defaults", mutation=str(human_mutation())))
    (OUT / "colon.json").write_text(json.dumps(res, indent=1))
    print(f"{totals['crypts']:,} crypts to age {args.age}: {len(found)} APC-null crypts, "
          f"{100 * totals['driver'] / totals['crypts']:.3f} % with a fixed driver hit")


# ---------------------------------------------------------------- spatial
def spatial(args) -> None:
    lesion = json.loads((OUT / "colon.json").read_text())["lesions"][args.index]
    cfg = Config.from_yaml("configs/human_2d.yaml")
    cfg.geometry.n_crypts = 3
    cfg.mutation = human_mutation()                   # the same rates as the niche model
    sim = Simulation(cfg, seed=args.index + 1)
    seed_abm(sim, 1, lesion["niche"])
    rec = []
    for day in range(1, args.days + 1):
        sim.run(24)
        a = sim.recorder.series
        rec.append(dict(day=day, dysplastic=int(a["dysplastic_cells"][-1]),
                        lumen=int(a["free_lumen"][-1]), stroma=int(a["free_stroma"][-1])))
    crypt = sim.tissue.crypts[1]
    occ = sim.chains[1][sim.chains[1] >= 0]
    apc_null = 1 - genotype.tsg_function(sim.pop.alleles[occ], "APC")
    res = dict(index=args.index, lesion=lesion, days=args.days,
               milestones={k: round(v / 24, 2) for k, v in
                           {**sim.milestones, **sim.recorder.endpoints}.items()},
               crypt_apc_null_fraction=float(apc_null.mean()),
               anoikis=int(sim.counts["anoikis"][1]), births=int(sim.counts["births"][1]),
               immune_kills=int(sim.counts["killed_by_T"].sum() + sim.counts["killed_by_NK"].sum()),
               new_mutations=len(sim.mutation_log), final=rec[-1], daily=rec)
    out = OUT / "spatial"
    out.mkdir(parents=True, exist_ok=True)
    (out / f"lesion{args.index:03d}.json").write_text(json.dumps(res))
    print(f"lesion {args.index}: crypt {100 * res['crypt_apc_null_fraction']:.0f} % APC-null, "
          f"{res['final']['lumen']} off the layer, milestones {sorted(res['milestones'])}")


# ---------------------------------------------------------------- summary
def summary(args) -> None:
    col = json.loads((OUT / "colon.json").read_text())
    print(f"Colon: {col['crypts']:,} crypts to age {col['age']}")
    print(f"  crypts with a fixed driver hit: {100 * col['driver'] / col['crypts']:.3f} %")
    print(f"  crypts with one APC allele hit in every stem cell: {col['apc_one_hit']:,}")
    print(f"  APC-null crypts: {col['apc_null']}")
    print(f"\n{'#':>3}{'arose by':>9}  {'niche genotypes':<34}{'crypt APC-null':>15}"
          f"{'off layer':>10}{'anoikis':>9}  milestones in the spatial phase")
    for f in sorted((OUT / "spatial").glob("lesion*.json")):
        r = json.loads(f.read_text())
        kinds = sorted(set(r["lesion"]["niche_genotypes"]))
        ms = {k: v for k, v in r["milestones"].items()
              if k in ("APC-null crypt", "APC-null crypt base and walls", "adenoma", "carcinoma")}
        print(f"{r['index']:>3}{r['lesion']['arose_by_age']:>9.0f}  {'; '.join(kinds):<34}"
              f"{100 * r['crypt_apc_null_fraction']:>14.0f}%{r['final']['lumen']:>10}"
              f"{r['anoikis']:>9}  {ms}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("colon")
    c.add_argument("--crypts", type=int, default=10_000_000)
    c.add_argument("--age", type=int, default=60)
    s = sub.add_parser("spatial")
    s.add_argument("--index", type=int, required=True)
    s.add_argument("--days", type=int, default=90)
    sub.add_parser("summary")
    args = ap.parse_args()
    {"colon": colon, "spatial": spatial, "summary": summary}[args.cmd](args)


if __name__ == "__main__":
    main()
