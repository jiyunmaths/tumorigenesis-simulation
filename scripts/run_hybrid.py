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
CRYPTS_PER_CM2 = 1.5e4    # crypt density; uncertain within about 2x (crypts 70–90 µm apart)


def crypts(diameter_mm: float) -> int:
    """Crypts in an adenoma of this diameter (its footprint at CRYPTS_PER_CM2). Volume then
    scales as crypts^(3/2). Ratios between sizes do not depend on the density."""
    return int(round(CRYPTS_PER_CM2 * np.pi * (diameter_mm / 20) ** 2))


ADENOMA, SMALL, ADVANCED = crypts(2), crypts(6), crypts(10)    # ≈ 470, 4,240, 11,800
SIZES = (1, 10, 100, ADENOMA, ADVANCED)


def drivers(code: int) -> int:
    """Number of disrupted driver genes in one stem cell."""
    n = 0
    for g in ("APC", "KRAS", "TP53", "SMAD4"):
        a = [(int(code) >> (2 * genotype.GENE_INDEX[g] + k)) & 1 for k in (0, 1)]
        n += any(a) if g in genotype.ONCOGENES else all(a)
    return n


def out_dir(apc_fission: float, seed: int = 0, tag: str = "") -> Path:
    if tag:
        return OUT / tag / f"seed{seed}"
    return OUT / (f"apc_fission_{apc_fission:g}" + (f"_seed{seed}" if seed else ""))


def colon(args) -> None:
    out = out_dir(args.apc_fission, args.seed, args.tag)
    out.mkdir(parents=True, exist_ok=True)
    lesions, totals = [], dict(crypts=0, driver=0, apc_null_crypts=0)
    initiations = []                                  # age of every lineage's first APC-null crypt
    n_batches = int(np.ceil(args.crypts / BATCH))
    p = NicheModelParams(apc_fission_factor=args.apc_fission, apc_fission_sigma=args.apc_sigma,
                         lesion_saturation_crypts=args.saturation)
    for b in range(n_batches):
        n = min(BATCH, args.crypts - b * BATCH)
        pop = NichePopulation(n, p, seed=1000 + 100 * args.seed + b)
        first_seen: dict[int, int] = {}
        for year in range(1, args.age + 1):
            pop.run(1.0)
            for lin in pop.lesions():
                first_seen.setdefault(lin, year)
        initiations += [float(a) for a in first_seen.values()]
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
    res = dict(age=args.age, apc_fission=args.apc_fission, apc_sigma=args.apc_sigma,
               saturation=args.saturation, seed=args.seed, **totals,
               initiations=sorted(initiations), lesions=lesions,
               mutation=str(human_mutation()))
    (out / "colon.json").write_text(json.dumps(res, indent=1))
    sizes = np.array([l["crypts"] for l in lesions])
    print(f"{totals['crypts']:,} crypts to age {args.age}, APC fission x{args.apc_fission:g}: "
          f"{len(lesions)} lesions, {totals['apc_null_crypts']} APC-null crypts; lesions with "
          + ", ".join(f">= {s}: {(sizes >= s).sum()}" for s in SIZES))


# ---------------------------------------------------------------- lesions
def initiation_ages() -> tuple[np.ndarray, float]:
    """Pooled initiation ages (the age each lineage's first crypt became APC-null) and the
    mean number per colon, from colons run without APC-driven fission
    (`colon --tag initiations`). Falls back to the first hybrid run (one colon, to 60)."""
    runs = sorted((OUT / "initiations").glob("seed*/colon.json"))
    if runs:
        cols = [json.loads(f.read_text()) for f in runs]
        ages = np.concatenate([c["initiations"] for c in cols])
        return ages, len(ages) / len(cols)
    col = json.loads((OUT / "first_run_no_apc_fission" / "colon.json").read_text())
    ages = np.array([l["arose_by_age"] for l in col["lesions"]], float)
    return ages, float(len(ages))


def draw_lesions(colons: int, multiplier: float, rng) -> tuple[np.ndarray, np.ndarray]:
    """Start ages and colon labels: a Poisson number of lesions per colon (mean scaled by
    the initiation multiplier), each with an age drawn from the pooled initiations."""
    ages, per_colon = initiation_ages()
    counts = rng.poisson(multiplier * per_colon, colons)
    start = rng.choice(ages, counts.sum()) - rng.random(counts.sum())    # within the year
    return start, np.repeat(np.arange(colons), counts)


def growth_fit() -> dict:
    """Fitted growth and initiation multiplier (fitgrowth), or the defaults."""
    f = OUT / "growth_fit.json"
    if f.exists():
        return json.loads(f.read_text())["best"]
    p = NicheModelParams()
    return dict(factor=p.apc_fission_factor, sigma=p.apc_fission_sigma,
                saturation=p.lesion_saturation_crypts, multiplier=1.0,
                arrest=p.lesion_arrest_per_year)


def size_and_growth(S: dict, colon_of, colons: int) -> dict:
    """Read-outs compared with data, from lesion sizes S[age] (fast model or full run)."""
    out = {}
    prev = lambda m: np.bincount(colon_of[m], minlength=colons).astype(bool).mean()  # noqa: E731
    for a in DATA_ADV:
        out[f"advanced_{a}"] = prev(S[a] >= ADVANCED)
    for a in DATA_ANY:
        out[f"any_{a}"] = prev(S[a] >= ADENOMA)
    n = S[SCREEN_AGE]                                 # size mix of detected adenomas
    det = n >= ADENOMA
    for k, (lo, hi) in SIZE_CLASSES.items():
        out[f"size_{k}"] = float(((n >= lo) & (n < hi)).sum() / max(det.sum(), 1))
    n0, n1 = S[SCREEN_AGE], S[SCREEN_AGE + FOLLOW_UP_Y]   # 6–9 mm lesions followed up
    small = (n0 >= SMALL) & (n0 < ADVANCED)
    ratio = n1[small] / n0[small] if small.any() else np.array([1.0])
    out["grew"] = float((ratio >= GROW_RATIO).mean())
    out["shrank"] = float((ratio <= SHRINK_RATIO).mean())
    out["small_followed"] = int(small.sum())
    return out


def fitgrowth(args) -> None:
    """Grid fit of growth (factor, spread, saturation) and the initiation multiplier to
    screening prevalence by decade, the size mix of detected adenomas and the growth of
    6–9 mm adenomas on repeat CT colonography, with the fast size model."""
    import itertools
    from tumorsim.niche_model import lesion_sizes
    ages = tuple(sorted(set(DATA_ADV) | set(DATA_ANY) | {SCREEN_AGE, SCREEN_AGE + FOLLOW_UP_Y}))
    grid = json.loads(args.grid) if args.grid else dict(
        factor=(3, 4, 6, 8, 12), sigma=(0.6, 1.0, 1.4), saturation=(800, 1500, 3000),
        multiplier=(0.5, 0.75, 1.0, 1.5, 2.0, 3.0))
    res = []
    grid.setdefault("arrest", (0.0,))
    for factor, sigma, sat, mult, arrest in itertools.product(
            *(grid[k] for k in ("factor", "sigma", "saturation", "multiplier", "arrest"))):
        p = NicheModelParams(apc_fission_factor=factor, apc_fission_sigma=sigma,
                             lesion_saturation_crypts=sat, lesion_arrest_per_year=arrest)
        reads = []
        for rep_ in range(2):
            rng = np.random.default_rng(10 + rep_)
            start, colon_of = draw_lesions(args.colons, mult, rng)
            S = dict(zip(ages, lesion_sizes(start, ages, p, seed=20 + rep_)))
            reads.append(size_and_growth(S, colon_of, args.colons))
        r = {k: float(np.mean([x[k] for x in reads])) for k in reads[0]}
        loss = sum(((r[f"advanced_{a}"] - t) / (0.3 * t + 0.005)) ** 2 for a, t in DATA_ADV.items())
        loss += sum(((r[f"any_{a}"] - t) / (0.3 * t + 0.005)) ** 2 for a, t in DATA_ANY.items())
        in_band = GROWTH_BAND[0] <= r["grew"] <= GROWTH_BAND[1]
        res.append(dict(loss=float(loss), growth_in_band=bool(in_band), factor=factor,
                        sigma=sigma, saturation=sat, multiplier=mult, arrest=arrest, **r))
    res.sort(key=lambda r: r["loss"])
    ages0, per_colon = initiation_ages()
    # settings that fit prevalence within sampling noise (loss within 3 of the minimum),
    # and among them those consistent with the growth band
    near = [r for r in res if r["loss"] <= res[0]["loss"] + 3.0]
    ok = [r for r in near if r["growth_in_band"]]
    span = lambda rows, k: (min(r[k] for r in rows), max(r[k] for r in rows)) if rows else None  # noqa: E731
    best = ok[0] if ok else res[0]
    (OUT / args.out).write_text(json.dumps(dict(
        best=best, best_prevalence_only=res[0], near_optimal=len(near),
        near_optimal_in_growth_band=len(ok),
        spans_in_band={k: span(ok, k) for k in ("factor", "sigma", "saturation", "multiplier", "arrest")},
        spans_near={k: span(near, k) for k in ("factor", "sigma", "saturation", "multiplier", "arrest")},
        top=res[:10], top_in_band=ok[:10], grid=grid, initiations_per_colon=per_colon,
        initiations=len(ages0), targets=dict(advanced=DATA_ADV, any=DATA_ANY)), indent=1))
    print(f"{len(ages0)} pooled initiations, {per_colon:.1f} per colon by 80")
    print(f"{len(near)} settings fit prevalence within noise (loss <= {res[0]['loss'] + 3:.1f}); "
          f"{len(ok)} of them have 6-9 mm growth in the band {GROWTH_BAND}")
    for k in ("factor", "sigma", "saturation", "multiplier", "arrest"):
        print(f"  {k:11s} near-optimal {span(near, k)}   and in growth band {span(ok, k)}")
    print("best in band:" if ok else "best (none in band):")
    for r in (ok or res)[:8]:
        print(f"{r['loss']:6.2f} {'band' if r['growth_in_band'] else '    '}  factor {r['factor']:3g} sigma "
              f"{r['sigma']:.1f} K {r['saturation']:5g} initiation x{r['multiplier']:g} arrest "
              f"{r['arrest']:g}/y | advanced "
              + " ".join(f"{r[f'advanced_{a}']:.3f}" for a in DATA_ADV) + " | any "
              + " ".join(f"{r[f'any_{a}']:.2f}" for a in DATA_ANY) + " | size mix "
              + " ".join(f"{r[f'size_{k}']:.2f}" for k in SIZE_CLASSES)
              + f" | 6-9 mm grew {r['grew']:.2f} shrank {r['shrank']:.2f}")
    print("targets: advanced " + " ".join(f"{v:.3f}" for v in DATA_ADV.values())
          + " | any " + " ".join(f"{v:.2f}" for v in DATA_ANY.values())
          + f" | growth band {GROWTH_BAND} (filter) | size mix reported only")


def lesions_cmd(args) -> None:
    """Many colons' worth of lesions, each grown crypt by crypt from one APC-null crypt."""
    from tumorsim.niche_model import LesionPopulation
    fit = dict(growth_fit())
    for k in ("factor", "sigma", "saturation", "multiplier", "arrest"):
        if getattr(args, k) is not None:
            fit[k] = getattr(args, k)
    rng = np.random.default_rng(args.seed)
    start, colon_of = draw_lesions(args.colons, fit["multiplier"], rng)
    per_colon = len(start) / args.colons
    les = LesionPopulation(start, NicheModelParams(apc_fission_factor=fit["factor"],
                                                   apc_fission_sigma=fit["sigma"],
                                                   lesion_saturation_crypts=fit["saturation"],
                                                   lesion_arrest_per_year=fit.get("arrest", 0.0)),
                           seed=args.seed)
    rows, S = [], {}
    for age in sorted({45, 55, 65, 75, 80, SCREEN_AGE, SCREEN_AGE + FOLLOW_UP_Y}):
        les.run(age)
        sizes = les.sizes()
        S[age] = sizes.copy()
        if age not in (45, 55, 65, 75, 80):
            continue
        ev = lambda name: np.array([les.first.get((i, name), np.inf) <= age        # noqa: E731
                                    for i in range(len(start))])
        per_colon_any = lambda m: float(np.mean([m[colon_of == c].any()             # noqa: E731
                                                 for c in range(args.colons)]))
        rows.append(dict(age=age, crypts=int(sizes.sum()),
                         adenoma=per_colon_any(sizes >= ADENOMA),
                         adenomas_per_person=float((sizes >= ADENOMA).sum() / args.colons),
                         advanced=per_colon_any(sizes >= ADVANCED),
                         kras=per_colon_any(ev("KRAS")), tp53=per_colon_any(ev("TP53-/-")),
                         smad4=per_colon_any(ev("SMAD4-/-"))))
        print(f"age {age}: " + ", ".join(f"{k} {v:.3g}" for k, v in rows[-1].items() if k != "age"),
              flush=True)
    checks = size_and_growth(S, colon_of, args.colons)
    print("size mix ≤5 / 6–9 / ≥10 mm: " + " / ".join(f"{checks[f'size_{k}']:.2f}" for k in SIZE_CLASSES)
          + f"; 6–9 mm adenomas over {FOLLOW_UP_Y} y: grew {checks['grew']:.2f}, shrank "
          f"{checks['shrank']:.2f} (of {checks['small_followed']})")
    # crypts with APC + a second driver, for the spatial phase
    kras_bits = bit("KRAS", 0)
    adv, per_lesion = [], {}
    for i in np.flatnonzero((les.geno & kras_bits).any(axis=1) & ((les.geno & APC_NULL) == APC_NULL).all(axis=1)):
        lesion = int(les.lesion[i])
        per_lesion[lesion] = per_lesion.get(lesion, 0) + 1
        if per_lesion[lesion] <= 10:                  # a few crypts from every lesion
            adv.append(dict(lesion=lesion, niche=[int(x) for x in les.geno[i]],
                            genotypes=[describe(x) for x in les.geno[i]]))
    out = OUT / "lesions" / (f"{args.tag}.json" if args.tag else "lesions.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(dict(colons=args.colons, lesions_per_colon=per_colon,
                                   growth=fit, by_age=rows, size_and_growth=checks,
                                   advanced_crypts=adv[:200]), indent=1))
    print(f"{sum(per_lesion.values())} crypts in {len(per_lesion)} lesions hold APC loss plus KRAS "
          f"at age 80; saved up to 10 per lesion to {out}")


def advanced(args) -> None:
    """Spatial phase for a crypt carrying APC loss and KRAS, from the lesion simulation."""
    out = OUT / "lesions"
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


# ---------------------------------------------------------------- age curve
# Screening colonoscopy, sex-averaged prevalence by age decade (docs/human_calibration.md):
# advanced adenoma 40s ≈ 2 % (Korean, Israeli, US cohorts), 50s ≈ 4.5 % (Ferlitsch et al.
# 2011; Bavarian screening 55–59), 60s ≈ 7.8 %, 70s ≈ 9.5 % (Bavarian screening, PLoS ONE
# 2011, 180,904 screening colonoscopies); any adenoma 40s ≈ 12 %, 50s ≈ 18 %.
DATA_ADV = {45: 0.02, 55: 0.045, 65: 0.078, 75: 0.095}
DATA_ANY = {45: 0.12, 55: 0.18}
# Size mix of detected adenomas at screening age: reported, NOT fitted. The available
# figures (Tsai & Strum 2011: 75 / 18 / 7 % of 1,361 polyps ≤ 5, 6–9, ≥ 10 mm) include
# non-adenomatous polyps and count per patient, unlike the model's every-adenoma count; no
# adenoma-only distribution with a matching sampling rule was found.
SCREEN_AGE = 57
SIZE_CLASSES = {"le5mm": (ADENOMA, crypts(5)), "6to9mm": (crypts(5), ADVANCED),
                "ge10mm": (ADVANCED, np.inf)}
# Growth of 6–9 mm adenomas on repeat CT colonography (Pickhardt et al. 2013, Lancet
# Oncol; mean age 57, mean interval 2.3 years; progression = volume +20 % per year or
# more): a consistency band, NOT a target. 52 of the 107 proven adenomas grew, but removal
# was prompted by growth, so proven adenomas are enriched for growers; 174 of 306 polyps
# had no histology. Of the 68 growers among all 306, 52 were proven adenomas and at most
# 15 lie among the 198 lesions without adenoma histology. If 40–60 % of 6–9 mm polyps are
# adenomas (≈ 120–185), the growth fraction among all such adenomas is ≈ 0.28–0.54.
# Volume scales as crypts^(3/2), so +20 %/yr over 2.3 y is crypts × 1.2^(2·2.3/3) ≈ 1.32.
FOLLOW_UP_Y = 2.3
GROW_RATIO, SHRINK_RATIO = 1.2 ** (2 * FOLLOW_UP_Y / 3), 0.8 ** (2 * FOLLOW_UP_Y / 3)
GROWTH_BAND = (0.28, 0.54)


def agecurve(args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from tumorsim.niche_model import lesion_sizes

    ages = np.arange(40, 81, 2.5)
    fitfile = json.loads((OUT / "growth_fit.json").read_text())
    band = fitfile.get("top_in_band") or [fitfile["best"]]
    fits = {"one growth rate (20×)": (NicheModelParams(apc_fission_factor=20.0, apc_fission_sigma=0.0,
                                                        lesion_saturation_crypts=float("inf"),
                                                        lesion_arrest_per_year=0.0), 1.0)}
    for letter, f in zip("ABC", band[:3]):
        fits[f"fit {letter}: factor {f['factor']:g}, initiation ×{f['multiplier']:g}, "
             f"arrest {f['arrest']:g}/y"] = (NicheModelParams(
                apc_fission_factor=f["factor"], apc_fission_sigma=f["sigma"],
                lesion_saturation_crypts=f["saturation"],
                lesion_arrest_per_year=f["arrest"]), f["multiplier"])
    curves = {}
    for name, (p, mult) in fits.items():
        any_c, adv_c = [], []
        for rep_ in range(4):                         # 4 × 300 colons
            rng = np.random.default_rng(100 + rep_)
            C = 300
            start, colon = draw_lesions(C, mult, rng)
            S = lesion_sizes(start, ages, p, seed=200 + rep_)
            prev = lambda m: np.bincount(colon[m], minlength=C).astype(bool).mean()   # noqa: E731
            any_c.append([prev(s >= ADENOMA) for s in S])
            adv_c.append([prev(s >= ADVANCED) for s in S])
        curves[name] = (np.mean(any_c, 0), np.mean(adv_c, 0))
    full = {letter: json.loads((OUT / "lesions" / f"fit_{letter}.json").read_text())["by_age"]
            for letter in "ABC" if (OUT / "lesions" / f"fit_{letter}.json").exists()}

    ink, muted, grid = "#0b0b0b", "#52514e", "#e4e3df"
    blues = iter(("#2a78d6", "#0d3a73", "#7fb1ec"))
    colours = {name: ("#eb6834" if name.startswith("one") else next(blues)) for name in fits}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for ax, k, data, title in ((axes[0], 0, DATA_ANY, f"Any adenoma (≥ 2 mm, ≈ {ADENOMA} crypts)"),
                                (axes[1], 1, DATA_ADV, f"Advanced adenoma (≥ 1 cm, ≈ {ADVANCED:,} crypts)")):
        for name, c in curves.items():
            ax.plot(ages, 100 * c[k], color=colours[name], lw=2, label=f"model, {name}")
        key = "adenoma" if k == 0 else "advanced"
        for (letter, rows), name in zip(full.items(), [n for n in fits if n.startswith("fit")]):
            ax.plot([r["age"] for r in rows], [100 * r[key] for r in rows], "s", color=colours[name],
                    mfc="white", ms=5, label=f"full simulation, fit {letter}")
        ax.plot(list(data), [100 * v for v in data.values()], "o", color=ink, ms=7,
                label="screening colonoscopy")
        ax.set_title(title, fontsize=10, color=ink, loc="left")
        ax.set_xlabel("age (years)", color=muted)
        ax.set_ylabel("people with at least one, %", color=muted)
        ax.grid(True, color=grid, lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=muted, labelsize=8)
    axes[0].legend(fontsize=8, frameon=False, loc="upper left")
    fig_path = Path("docs/figures/adenoma_age_curve.png")
    fig.savefig(fig_path, dpi=140)
    print(f"wrote {fig_path}")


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
    c.add_argument("--apc-sigma", type=float, default=NicheModelParams().apc_fission_sigma)
    c.add_argument("--saturation", type=float, default=NicheModelParams().lesion_saturation_crypts)
    c.add_argument("--tag", default="", help="output folder outputs/hybrid/<tag>/seed<n>")
    s = sub.add_parser("spatial")
    s.add_argument("--index", type=int, required=True)
    s.add_argument("--days", type=int, default=90)
    s.add_argument("--apc-fission", type=float, default=10.0)
    s.add_argument("--seed", type=int, default=0)
    le = sub.add_parser("lesions")
    le.add_argument("--colons", type=int, default=100)
    le.add_argument("--apc-fission", type=float, default=6.0)
    le.add_argument("--seed", type=int, default=0)
    for k in ("factor", "sigma", "saturation", "multiplier", "arrest"):
        le.add_argument(f"--{k}", type=float, default=None, help="override the fitted value")
    le.add_argument("--tag", default="", help="write outputs/hybrid/lesions/<tag>.json")
    ad = sub.add_parser("advanced")
    ad.add_argument("--index", type=int, required=True)
    ad.add_argument("--days", type=int, default=90)
    ad.add_argument("--apc-fission", type=float, default=6.0)
    sub.add_parser("summary")
    sub.add_parser("agecurve")
    fg = sub.add_parser("fitgrowth")
    fg.add_argument("--colons", type=int, default=300)
    fg.add_argument("--grid", default="", help='JSON, e.g. {"factor": [2, 3], "sigma": [1.4], ...}')
    fg.add_argument("--with-size", action="store_true", help=argparse.SUPPRESS)  # retired
    fg.add_argument("--out", default="growth_fit.json")
    args = ap.parse_args()
    {"colon": colon, "spatial": spatial, "lesions": lesions_cmd, "advanced": advanced,
     "summary": summary, "agecurve": agecurve, "fitgrowth": fitgrowth}[args.cmd](args)


if __name__ == "__main__":
    main()
