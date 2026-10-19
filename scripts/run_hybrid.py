"""A full hybrid run: decades in the niche model, then the spatial phase in the agent model.

    python -m scripts.run_hybrid colon [--crypts 10000000] [--age 60] [--apc-fission 10]
    python -m scripts.run_hybrid spatial --index 3 [--days 90] [--apc-fission 10]
    python -m scripts.run_hybrid lesions [--colons 100] [--apc-fission 20]
    python -m scripts.run_hybrid advanced --index 0 [--days 90]     # spatial, advanced crypt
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
SIZES = (1, 10, 100, 1000, 4000)          # lesion size thresholds, in crypts
# Rough crypt counts: crypts sit about 70 µm apart (≈ 2 × 10^4 per cm²), so a 2 mm
# adenoma covers ≈ 600 crypts, a 5 mm one ≈ 4,000 and a 1 cm one ≈ 16,000.


def drivers(code: int) -> int:
    """Number of disrupted driver genes in one stem cell."""
    n = 0
    for g in ("APC", "KRAS", "TP53", "SMAD4"):
        a = [(int(code) >> (2 * genotype.GENE_INDEX[g] + k)) & 1 for k in (0, 1)]
        n += any(a) if g in genotype.ONCOGENES else all(a)
    return n


def out_dir(apc_fission: float, seed: int = 0) -> Path:
    return OUT / (f"apc_fission_{apc_fission:g}" + (f"_seed{seed}" if seed else ""))


def colon(args) -> None:
    out = out_dir(args.apc_fission, args.seed)
    out.mkdir(parents=True, exist_ok=True)
    lesions, totals = [], dict(crypts=0, driver=0, apc_null_crypts=0)
    n_batches = int(np.ceil(args.crypts / BATCH))
    p = NicheModelParams(apc_fission_factor=args.apc_fission)
    for b in range(n_batches):
        n = min(BATCH, args.crypts - b * BATCH)
        pop = NichePopulation(n, p, seed=1000 + 100 * args.seed + b)
        first_seen: dict[int, int] = {}
        for year in range(1, args.age + 1):
            pop.run(1.0)
            for lin in pop.lesions():
                first_seen.setdefault(lin, year)
        for lin, crypts in pop.lesions().items():
            n_drv = np.array([max(drivers(x) for x in pop.geno[c]) for c in crypts])
            lead = int(crypts[np.argmax(n_drv)])
            kras = int(sum(pop.fixed(bit("KRAS", 0))[crypts]))
            lesions.append(dict(batch=b, lineage=lin, crypts=len(crypts),
                                arose_by_age=first_seen.get(lin), max_drivers=int(n_drv.max()),
                                kras_fixed_crypts=kras,
                                lead_niche=[int(x) for x in pop.geno[lead]],
                                lead_genotypes=[describe(x) for x in pop.geno[lead]]))
        totals["crypts"] += n
        totals["driver"] += int(pop.driver_crypts().sum())
        totals["apc_null_crypts"] += int(pop.fixed(APC_NULL).sum())
        print(f"batch {b + 1}/{n_batches}: {len(pop.lesions())} lesions", flush=True)
    lesions.sort(key=lambda x: -x["crypts"])
    for i, l in enumerate(lesions):
        l["index"] = i
    res = dict(age=args.age, apc_fission=args.apc_fission, seed=args.seed, **totals, lesions=lesions,
               mutation=str(human_mutation()))
    (out / "colon.json").write_text(json.dumps(res, indent=1))
    sizes = np.array([l["crypts"] for l in lesions])
    print(f"{totals['crypts']:,} crypts to age {args.age}, APC fission x{args.apc_fission:g}: "
          f"{len(lesions)} lesions, {totals['apc_null_crypts']} APC-null crypts; lesions with "
          + ", ".join(f">= {s}: {(sizes >= s).sum()}" for s in SIZES))


# ---------------------------------------------------------------- lesions
def initiation_ages() -> np.ndarray:
    """Ages at which APC-null crypts arose in one colon without APC-driven fission (the
    first hybrid run): crypts then hardly ever disappear, so these are close to the true
    initiation times. 28 per colon by age 60."""
    col = json.loads((OUT / "first_run_no_apc_fission" / "colon.json").read_text())
    return np.array([l["arose_by_age"] for l in col["lesions"]], float)


def lesions_cmd(args) -> None:
    """Many colons' worth of lesions, each grown crypt by crypt from one APC-null crypt."""
    from tumorsim.niche_model import LesionPopulation
    ages = initiation_ages()
    rng = np.random.default_rng(args.seed)
    per_colon = len(ages)
    start = rng.choice(ages, size=per_colon * args.colons) - rng.random(per_colon * args.colons)
    colon_of = np.repeat(np.arange(args.colons), per_colon)
    les = LesionPopulation(start, NicheModelParams(apc_fission_factor=args.apc_fission),
                           seed=args.seed)
    rows = []
    for age in (40, 50, 60, 70, 80):
        les.run(age)
        sizes = les.sizes()
        ev = lambda name: np.array([les.first.get((i, name), np.inf) <= age        # noqa: E731
                                    for i in range(len(start))])
        per_colon_any = lambda m: float(np.mean([m[colon_of == c].any()             # noqa: E731
                                                 for c in range(args.colons)]))
        rows.append(dict(age=age, crypts=int(sizes.sum()),
                         adenoma_600=per_colon_any(sizes >= 600) * 1.0,
                         mean_adenomas_600=float((sizes >= 600).sum() / args.colons),
                         advanced_16000=per_colon_any(sizes >= 16000),
                         kras=per_colon_any(ev("KRAS")), tp53=per_colon_any(ev("TP53-/-")),
                         smad4=per_colon_any(ev("SMAD4-/-"))))
        print(f"age {age}: " + ", ".join(f"{k} {v:.3g}" for k, v in rows[-1].items() if k != "age"),
              flush=True)
    # crypts with APC + a second driver, for the spatial phase
    kras_bits = bit("KRAS", 0)
    adv = []
    for i in np.flatnonzero((les.geno & kras_bits).any(axis=1) & ((les.geno & APC_NULL) == APC_NULL).all(axis=1)):
        adv.append(dict(lesion=int(les.lesion[i]), niche=[int(x) for x in les.geno[i]],
                        genotypes=[describe(x) for x in les.geno[i]]))
    out = out_dir(args.apc_fission) / "lesions.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(dict(colons=args.colons, lesions_per_colon=per_colon,
                                   apc_fission=args.apc_fission, by_age=rows,
                                   advanced_crypts=adv[:200]), indent=1))
    print(f"{len(adv)} crypts hold APC loss plus KRAS at age 80; saved up to 200 to {out}")


def advanced(args) -> None:
    """Spatial phase for a crypt carrying APC loss and KRAS, from the lesion simulation."""
    out = out_dir(args.apc_fission)
    crypt = json.loads((out / "lesions.json").read_text())["advanced_crypts"][args.index]
    cfg = Config.from_yaml("configs/human_2d.yaml")
    cfg.geometry.n_crypts = 3
    cfg.mutation = human_mutation()
    sim = Simulation(cfg, seed=args.index + 101)
    seed_abm(sim, 1, crypt["niche"])
    for k in (0, 2):                                    # inside an APC-null lesion
        seed_abm(sim, k, [APC_NULL] * len(crypt["niche"]))
    for day in range(1, args.days + 1):
        sim.run(24)
    a = sim.recorder.series
    res = dict(index=args.index, crypt=crypt, days=args.days,
               milestones={k: round(v / 24, 2) for k, v in
                           {**sim.milestones, **sim.recorder.endpoints}.items()},
               lumen=int(a["free_lumen"][-1]), stroma=int(a["free_stroma"][-1]),
               dysplastic=int(a["dysplastic_cells"][-1]),
               immune_kills=int(sim.counts["killed_by_T"].sum() + sim.counts["killed_by_NK"].sum()))
    (out / "advanced").mkdir(parents=True, exist_ok=True)
    (out / "advanced" / f"crypt{args.index:03d}.json").write_text(json.dumps(res))
    print(f"advanced crypt {args.index} ({sorted(set(crypt['genotypes']))}): {res['lumen']} cells "
          f"in the lumen, {res['stroma']} in the stroma, milestones {sorted(res['milestones'])}")


# ---------------------------------------------------------------- spatial
def spatial(args) -> None:
    out = out_dir(args.apc_fission, args.seed)
    lesion = json.loads((out / "colon.json").read_text())["lesions"][args.index]
    cfg = Config.from_yaml("configs/human_2d.yaml")
    cfg.geometry.n_crypts = 3
    cfg.mutation = human_mutation()                   # the same rates as the niche model
    sim = Simulation(cfg, seed=args.index + 1)
    seed_abm(sim, 1, lesion["lead_niche"])            # the most advanced crypt, in the middle
    if lesion["crypts"] >= 3:                         # flanked by the lesion's APC-null crypts
        for k in (0, 2):
            seed_abm(sim, k, [APC_NULL] * len(lesion["lead_niche"]))
    rec = []
    for day in range(1, args.days + 1):
        sim.run(24)
        a = sim.recorder.series
        rec.append(dict(day=day, dysplastic=int(a["dysplastic_cells"][-1]),
                        lumen=int(a["free_lumen"][-1]), stroma=int(a["free_stroma"][-1])))
    occ = sim.chains[1][sim.chains[1] >= 0]
    apc_null = 1 - genotype.tsg_function(sim.pop.alleles[occ], "APC")
    res = dict(index=args.index, lesion=lesion, days=args.days,
               milestones={k: round(v / 24, 2) for k, v in
                           {**sim.milestones, **sim.recorder.endpoints}.items()},
               crypt_apc_null_fraction=float(apc_null.mean()),
               anoikis=int(sim.counts["anoikis"].sum()), births=int(sim.counts["births"].sum()),
               immune_kills=int(sim.counts["killed_by_T"].sum() + sim.counts["killed_by_NK"].sum()),
               new_mutations=len(sim.mutation_log), final=rec[-1], daily=rec)
    (out / "spatial").mkdir(parents=True, exist_ok=True)
    (out / "spatial" / f"lesion{args.index:03d}.json").write_text(json.dumps(res))
    print(f"lesion {args.index}: {res['final']['lumen']} off the layer, "
          f"milestones {sorted(res['milestones'])}")


# ---------------------------------------------------------------- summary
def summary(args) -> None:
    for d in sorted(OUT.glob("apc_fission_*")):
        if not (d / "colon.json").exists():
            continue
        col = json.loads((d / "colon.json").read_text())
        sizes = np.array([l["crypts"] for l in col["lesions"]])
        print(f"\nAPC-null crypt fission x{col['apc_fission']:g}: {col['crypts']:,} crypts to age "
              f"{col['age']}; {len(sizes)} lesions, {col['apc_null_crypts']} APC-null crypts; "
              f"{100 * col['driver'] / col['crypts']:.3f} % of crypts with a fixed driver hit")
        print("  lesions with at least " + ", ".join(
            f"{s} crypts: {(sizes >= s).sum()}" for s in SIZES))
        adv = [l for l in col["lesions"] if l["max_drivers"] >= 2]
        print(f"  lesions with a second driver in some crypt: {len(adv)} "
              + "; ".join(f"{l['crypts']} crypts, lead {sorted(set(l['lead_genotypes']))}"
                          for l in adv[:5]))
        spat = sorted((d / "spatial").glob("lesion*.json")) if (d / "spatial").exists() else []
        for f in spat:
            r = json.loads(f.read_text())
            ms = {k: v for k, v in r["milestones"].items() if k in ("adenoma", "carcinoma")}
            print(f"  spatial #{r['index']:<3} {r['lesion']['crypts']:>6} crypts, lead "
                  f"{'; '.join(sorted(set(r['lesion']['lead_genotypes'])))}: "
                  f"{r['final']['lumen']} cells off the layer at day {r['days']}, {ms or 'no adenoma'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("colon")
    c.add_argument("--crypts", type=int, default=10_000_000)
    c.add_argument("--age", type=int, default=60)
    c.add_argument("--apc-fission", type=float, default=10.0)
    c.add_argument("--seed", type=int, default=0, help="colon (each seed is a new colon)")
    s = sub.add_parser("spatial")
    s.add_argument("--index", type=int, required=True)
    s.add_argument("--days", type=int, default=90)
    s.add_argument("--apc-fission", type=float, default=10.0)
    s.add_argument("--seed", type=int, default=0)
    le = sub.add_parser("lesions")
    le.add_argument("--colons", type=int, default=100)
    le.add_argument("--apc-fission", type=float, default=20.0)
    le.add_argument("--seed", type=int, default=0)
    ad = sub.add_parser("advanced")
    ad.add_argument("--index", type=int, required=True)
    ad.add_argument("--days", type=int, default=90)
    ad.add_argument("--apc-fission", type=float, default=20.0)
    sub.add_parser("summary")
    args = ap.parse_args()
    {"colon": colon, "spatial": spatial, "lesions": lesions_cmd, "advanced": advanced,
     "summary": summary}[args.cmd](args)


if __name__ == "__main__":
    main()
