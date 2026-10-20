"""A full hybrid run: decades in the niche model, then the spatial phase in the agent model.

    python -m scripts.run_hybrid colon [--crypts 10000000] [--age 60] [--apc-fission 10]
    python -m scripts.run_hybrid spatial --index 3 [--days 90] [--apc-fission 10]
    python -m scripts.run_hybrid lesions [--colons 100] [--apc-fission 20]
    python -m scripts.run_hybrid advanced --index 0 [--days 90]     # spatial, advanced crypt
    python -m scripts.run_hybrid summary
    python -m scripts.run_hybrid pool-initiations      # -> configs/lesion_initiations.json
    python -m scripts.run_hybrid fitgrowth [--save]    # -> configs/lesion_fits.json
    python -m scripts.run_hybrid lesions --fit E01 --tag fit_E01
    python -m scripts.run_hybrid agecurve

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
INITIATIONS = Path("configs/lesion_initiations.json")
FITS = Path("configs/lesion_fits.json")


def initiation_ages() -> tuple[np.ndarray, float]:
    """Pooled initiation ages (the age each lineage's first crypt became APC-null) and the
    mean number per colon, from colons run without APC-driven fission. Read from the tracked
    INITIATIONS file, which `pool-initiations` writes from `colon --tag initiations` runs."""
    d = json.loads(INITIATIONS.read_text())
    return np.array(d["ages"], float), len(d["ages"]) / d["colons"]


def pool_initiations(args) -> None:
    runs = sorted((OUT / "initiations").glob("seed*/colon.json"))
    if not runs:
        raise SystemExit("no outputs/hybrid/initiations/seed*/colon.json; run colon --tag initiations")
    cols = [json.loads(f.read_text()) for f in runs]
    ages = sorted(float(a) for c in cols for a in c["initiations"])
    INITIATIONS.write_text(json.dumps(dict(
        colons=len(cols), crypts_per_colon=cols[0]["crypts"], age=cols[0]["age"],
        source=[str(f) for f in runs], ages=ages), indent=0))
    print(f"wrote {INITIATIONS}: {len(ages)} initiations from {len(cols)} colons")


def draw_lesions(colons: int, multiplier: float, rng) -> tuple[np.ndarray, np.ndarray]:
    """Start ages and colon labels: a Poisson number of lesions per colon (mean scaled by
    the initiation multiplier), each with an age drawn from the pooled initiations."""
    ages, per_colon = initiation_ages()
    counts = rng.poisson(multiplier * per_colon, colons)
    start = rng.choice(ages, counts.sum()) - rng.random(counts.sum())    # within the year
    return start, np.repeat(np.arange(colons), counts)


FIT_KEYS = ("factor", "sigma", "saturation", "multiplier", "arrest")


def growth_fit(name: str = "") -> dict:
    """A complete fitted parameter set (growth, arrest and initiation multiplier) from the
    tracked FITS file that `fitgrowth --save` writes: the default fit, or a named one."""
    d = json.loads(FITS.read_text())
    return dict(d["fits"][name or d["default"]])


def fit_params(fit: dict) -> NicheModelParams:
    return NicheModelParams(apc_fission_factor=fit["factor"], apc_fission_sigma=fit["sigma"],
                            lesion_saturation_crypts=fit["saturation"],
                            lesion_arrest_per_year=fit["arrest"])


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
    grew, shrank, n = growth_counts(S)
    out["grew"], out["shrank"] = grew / max(n, 1), shrank / max(n, 1)
    out["small_followed"] = n
    return out


def growth_counts(S: dict) -> tuple[int, int, int]:
    """6–9 mm lesions at SCREEN_AGE that grew or shrank by the study's thresholds over the
    follow-up, and how many there were."""
    n0, n1 = S[SCREEN_AGE], S[SCREEN_AGE + FOLLOW_UP_Y]
    small = (n0 >= SMALL) & (n0 < ADVANCED)
    ratio = n1[small] / n0[small]
    return int((ratio >= GROW_RATIO).sum()), int((ratio <= SHRINK_RATIO).sum()), int(small.sum())


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """95 % Wilson interval for a binomial proportion."""
    if n == 0:
        return 0.0, 1.0
    p, d = k / n, 1 + z * z / n
    c, h = (p + z * z / (2 * n)) / d, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return float(c - h), float(c + h)


BLOCKS_PER_REP = 10     # colon blocks per replicate, the units of the bootstrap


def targets(share: float = 1.0) -> np.ndarray:
    """Model-scale targets in TARGET_KEYS order: the model's advanced read-out is size
    ≥ 10 mm alone, so it is compared with `share` × the clinical advanced prevalence
    (SIZE_SHARES); any-adenoma targets are unchanged."""
    return TARGETS * np.array([share] * len(DATA_ADV) + [1.0] * len(DATA_ANY))


def prevalence_loss(r, share: float = 1.0) -> float | np.ndarray:
    """Squared misfit to screening prevalence, each target with an assumed tolerance
    0.3·t + 0.005 (cohort spread and the crypt-count conversion). Takes a read-out dict or
    an array of prevalence vectors (last axis in TARGET_KEYS order)."""
    p = np.array([r[k] for k in TARGET_KEYS]) if isinstance(r, dict) else np.asarray(r)
    t = targets(share)
    loss = (((p - t) / (0.3 * t + 0.005)) ** 2).sum(-1)
    return float(loss) if np.ndim(loss) == 0 else loss


def block_prevalence(S: dict, colon_of, colons: int) -> np.ndarray:
    """Prevalence of each target in BLOCKS_PER_REP equal blocks of colons; their mean is the
    prevalence over all colons. Shape (blocks, targets)."""
    hits = []
    for k in TARGET_KEYS:
        kind, age = k.split("_")
        m = S[int(age)] >= (ADVANCED if kind == "advanced" else ADENOMA)
        hits.append(np.bincount(colon_of[m], minlength=colons).astype(bool))
    return np.array(hits, float).T.reshape(BLOCKS_PER_REP, -1, len(TARGET_KEYS)).mean(1)


def _fit_setting(job) -> list[dict]:
    """One growth setting: prevalence read-outs for every initiation multiplier and the
    pooled growth of 6–9 mm lesions. Lesions are drawn at the largest multiplier and
    thinned for the others (thinning a Poisson count by m / m_max gives Poisson at m), so
    all multipliers share lesions; growth is per lesion and does not depend on the
    multiplier, so it pools every lesion of every replicate."""
    from tumorsim.niche_model import lesion_sizes
    (factor, sigma, sat, arrest), mults, colons, seeds = job
    p = NicheModelParams(apc_fission_factor=factor, apc_fission_sigma=sigma,
                         lesion_saturation_crypts=sat, lesion_arrest_per_year=arrest)
    ages = tuple(sorted(set(DATA_ADV) | set(DATA_ANY) | {SCREEN_AGE, SCREEN_AGE + FOLLOW_UP_Y}))
    mmax, growth = max(mults), np.zeros(3, int)
    reads, blocks = {m: [] for m in mults}, {m: [] for m in mults}
    for seed in seeds:
        rng = np.random.default_rng(seed)
        start, colon_of = draw_lesions(colons, mmax, rng)
        u = rng.random(len(start))
        S = dict(zip(ages, lesion_sizes(start, ages, p, seed=seed + 10_000)))
        growth += growth_counts(S)
        for m in mults:
            k = u < m / mmax
            Sk = {a: v[k] for a, v in S.items()}
            reads[m].append(size_and_growth(Sk, colon_of[k], colons))
            blocks[m].append(block_prevalence(Sk, colon_of[k], colons))
    grew, shrank, n = (int(x) for x in growth)
    rows = []
    for m in mults:
        r = {k: float(np.mean([x[k] for x in reads[m]])) for k in reads[m][0]
             if k not in ("grew", "shrank", "small_followed")}
        rows.append(dict(factor=factor, sigma=sigma, saturation=sat, multiplier=m, arrest=arrest,
                         blocks=np.concatenate(blocks[m]),
                         grew=grew / max(n, 1), grew_ci=wilson(grew, n), shrank=shrank / max(n, 1),
                         small_followed=n, **r))
    return rows


# Heuristic loss cutoff: about one target off by two tolerances more than the best setting.
# The tolerances are assumed, not measured, and settings are whole five-parameter points, so
# this is not a confidence region; results are shown at other cutoffs too.
DELTA = 4.0
BOOTSTRAP = 1000


def bootstrap_delta(blocks: np.ndarray, delta: float, draws: int = BOOTSTRAP, seed: int = 0,
                    share: float = 1.0) -> dict:
    """Simulation uncertainty of each setting's loss and Δloss. `blocks` is (settings,
    blocks, targets) of block prevalences; all settings share seeds, so each draw resamples
    the same blocks for every setting, recomputes the loss of the averaged prevalence and
    subtracts that draw's minimum over settings."""
    rng = np.random.default_rng(seed)
    nb = blocks.shape[1]
    w = np.array([np.bincount(rng.integers(nb, size=nb), minlength=nb) for _ in range(draws)]) / nb
    loss = prevalence_loss(np.einsum("dk,skt->dst", w, blocks), share)  # (draws, settings)
    d = loss - loss.min(axis=1, keepdims=True)
    return dict(loss_sd=loss.std(0), delta_sd=d.std(0), p_within=(d <= delta).mean(0))


def fitgrowth(args) -> None:
    """Grid fit of growth (factor, spread, saturation), lesion arrest and the initiation
    multiplier to screening prevalence by decade, with the fast size model, then the growth
    of 6–9 mm adenomas on repeat CT colonography as a consistency filter.

    The model's advanced read-out (≥ 10 mm) is fitted to each share in SIZE_SHARES of the
    clinical advanced prevalence in turn. Stage 1 scores the whole grid; stage 2 re-scores,
    on fresh seeds, every setting within 3·DELTA of the stage-1 minimum at any share, so
    selection does not reuse the noise it selected on. At each share a setting fits
    prevalence if its loss is within the heuristic DELTA of the stage-2 minimum; it is
    consistent with growth if the 95 % interval of its pooled growth fraction overlaps
    GROWTH_BAND. Simulation noise in loss and Δloss comes from a block bootstrap
    (bootstrap_delta), and the ensemble is shown at other cutoffs too."""
    import itertools
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor
    out = OUT / args.out                     # fail now, not after hours of computing
    out.parent.mkdir(parents=True, exist_ok=True)
    out.touch()
    if args.save:
        FITS.parent.mkdir(parents=True, exist_ok=True)
        FITS.touch()
    shares = tuple(args.size_share)
    grid = json.loads(args.grid) if args.grid else dict(
        factor=(3, 6, 12, 20, 30, 50), sigma=(0.25, 0.5, 1.0, 1.4), saturation=(800, 3000, 30000),
        multiplier=(0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0), arrest=(0.0, 0.025, 0.05, 0.1, 0.2, 0.4))
    settings = list(itertools.product(*(grid[k] for k in ("factor", "sigma", "saturation", "arrest"))))
    mults = tuple(grid["multiplier"])
    key = lambda r: (r["factor"], r["sigma"], r["saturation"], r["arrest"])  # noqa: E731

    def run(sets, seeds):
        jobs = [(g, mults, args.colons, seeds) for g in sets]
        # spawn, not fork: the parent has numba threads, and forking those can deadlock
        with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("spawn")) as ex:
            return [r for rows in ex.map(_fit_setting, jobs) for r in rows]

    seeds1 = tuple(11 + k for k in range(args.reps))
    seeds2 = tuple(111 + k for k in range(args.reps))
    stage1 = run(settings, seeds1)
    cand = set()
    for sh in shares:
        loss1 = np.array([prevalence_loss(r, sh) for r in stage1])
        cand |= {key(r) for r, l in zip(stage1, loss1) if l <= loss1.min() + 3 * DELTA}
    res = run(sorted(cand), seeds2)
    blocks = np.array([r.pop("blocks") for r in res])
    consistent = lambda r: r["grew_ci"][1] >= GROWTH_BAND[0] and r["grew_ci"][0] <= GROWTH_BAND[1]  # noqa: E731
    for r in res:
        r["growth_consistent"] = consistent(r)
    span = lambda rows, k: (min(r[k] for r in rows), max(r[k] for r in rows)) if rows else None  # noqa: E731
    by_share = {}
    for sh in shares:
        loss = np.array([prevalence_loss(r, sh) for r in res])
        boot = bootstrap_delta(blocks, DELTA, share=sh)
        rows = sorted((dict(r, size_share=sh, loss=float(loss[i]), delta=float(loss[i] - loss.min()),
                            delta_sd=float(boot["delta_sd"][i]), p_within=float(boot["p_within"][i]))
                       for i, r in enumerate(res)), key=lambda r: r["loss"])
        sens = {}
        for d in (2.0, DELTA, 8.0):
            near = [r for r in rows if r["delta"] <= d]
            ok = [r for r in near if r["growth_consistent"]]
            sens[str(d)] = dict(near=len(near), consistent=len(ok), spans={k: span(ok, k) for k in FIT_KEYS})
        # does the growth check require arrest? best Δ among growth-consistent settings at
        # each arrest rate
        profile = {str(a): min((r["delta"] for r in rows if r["arrest"] == a and r["growth_consistent"]),
                               default=None) for a in grid["arrest"]}
        near = [r for r in rows if r["delta"] <= DELTA]
        by_share[str(sh)] = dict(
            targets=dict(zip(TARGET_KEYS, targets(sh).tolist())), sensitivity=sens, arrest_profile=profile,
            delta_sd_near=dict(median=float(np.median([r["delta_sd"] for r in near])),
                               max=float(max(r["delta_sd"] for r in near))),
            ensemble=[r for r in near if r["growth_consistent"]], top=rows[:30])
    out.write_text(json.dumps(dict(
        grid=grid, colons=args.colons, reps=args.reps, seeds=dict(stage1=seeds1, stage2=seeds2),
        delta=DELTA, size_shares=shares, stage1_settings=len(stage1), stage2_settings=len(res),
        growth_band=GROWTH_BAND, grow_ratio=GROW_RATIO, shrink_ratio=SHRINK_RATIO,
        clinical_targets=dict(advanced=DATA_ADV, any=DATA_ANY), by_share=by_share, rows=res), indent=1))
    ages0, per_colon = initiation_ages()
    print(f"{len(ages0)} pooled initiations, {per_colon:.1f} per colon by 80; "
          f"{len(stage1)} settings, {len(res)} re-scored on fresh seeds")
    for sh, b in by_share.items():
        print(f"== advanced (≥ 10 mm) = {sh} × clinical: targets "
              + " ".join(f"{v:.3f}" for v in b["targets"].values())
              + f"; bootstrap SD of Δloss near the best: median {b['delta_sd_near']['median']:.2f}, "
              f"max {b['delta_sd_near']['max']:.2f}")
        for d, v in b["sensitivity"].items():
            print(f"  delta {float(d):4.2f}: {v['near']:3d} fit prevalence, {v['consistent']:3d} also "
                  "growth-consistent; " + ", ".join(f"{k} {v['spans'][k]}" for k in FIT_KEYS))
        print("  best Δ among growth-consistent settings by arrest rate: "
              + ", ".join(f"{a}/y {'-' if v is None else f'{v:.2f}'}" for a, v in b["arrest_profile"].items()))
        for r in b["ensemble"][:6]:
            print(f"  {r['delta']:5.2f}±{r['delta_sd']:.2f} P{r['p_within']:.2f} factor {r['factor']:3g} "
                  f"sigma {r['sigma']:.2f} K {r['saturation']:5g} init x{r['multiplier']:g} arrest "
                  f"{r['arrest']:g} | ≥10mm " + " ".join(f"{r[f'advanced_{a}']:.3f}" for a in DATA_ADV)
                  + " | any " + " ".join(f"{r[f'any_{a}']:.2f}" for a in DATA_ANY)
                  + f" | grew {r['grew']:.2f} [{r['grew_ci'][0]:.2f}, {r['grew_ci'][1]:.2f}] of {r['small_followed']}")
    if args.save:
        save_fits(by_share, args.primary_share, args.out)


def save_fits(by_share: dict, primary: float, source: str) -> None:
    """Write the ensemble to the tracked FITS file: every setting that fits at one or more
    size shares, with its Δloss at each; the best at the primary share as the default; and
    representatives: the best at every share and the fits with the lowest and highest
    initiation, the lowest growth factor and the lowest arrest."""
    members: dict = {}
    order = [str(primary)] + [sh for sh in by_share if sh != str(primary)]
    for sh in order:
        for r in by_share[sh]["ensemble"]:
            k = tuple(r[x] for x in FIT_KEYS)
            m = members.setdefault(k, {x: r[x] for x in FIT_KEYS} | dict(
                grew=round(r["grew"], 3), grew_ci=[round(x, 3) for x in r["grew_ci"]],
                growth_lesions=r["small_followed"], size_shares={}))
            m["size_shares"][sh] = dict(delta=round(r["delta"], 3), delta_sd=round(r["delta_sd"], 3),
                                        p_within=round(r["p_within"], 3))
    best = lambda m: min(v["delta"] for v in m["size_shares"].values())  # noqa: E731
    ranked = sorted(members.values(), key=lambda m: (str(primary) not in m["size_shares"],
                                                      m["size_shares"].get(str(primary), {}).get("delta", best(m))))
    fits = {f"E{i + 1:02d}": m for i, m in enumerate(ranked)}
    ids = list(fits)
    pick = lambda key, sign: min(ids, key=lambda i: (sign * fits[i][key], best(fits[i])))  # noqa: E731
    best_at = lambda sh: min((i for i in ids if sh in fits[i]["size_shares"]),  # noqa: E731
                             key=lambda i: fits[i]["size_shares"][sh]["delta"])
    reps = dict.fromkeys([ids[0]] + [best_at(sh) for sh in order[1:] if by_share[sh]["ensemble"]]
                         + [pick("multiplier", 1), pick("multiplier", -1), pick("factor", 1), pick("arrest", 1)])
    FITS.write_text(json.dumps(dict(
        source=f"outputs/hybrid/{source} (scripts/run_hybrid.py fitgrowth)", primary_size_share=primary,
        default=ids[0], representatives=list(reps), fits=fits), indent=1))
    print(f"wrote {FITS}: {len(fits)} fits, default {ids[0]}, representatives {list(reps)}")


def lesions_cmd(args) -> None:
    """Many colons' worth of lesions, each grown crypt by crypt from one APC-null crypt."""
    from tumorsim.niche_model import LesionPopulation
    fit = growth_fit(args.fit)
    for k in FIT_KEYS:
        if getattr(args, k) is not None:
            fit[k] = getattr(args, k)
    rng = np.random.default_rng(args.seed)
    start, colon_of = draw_lesions(args.colons, fit["multiplier"], rng)
    per_colon = len(start) / args.colons
    les = LesionPopulation(start, fit_params(fit), seed=args.seed)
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
TARGET_KEYS = [f"advanced_{a}" for a in DATA_ADV] + [f"any_{a}" for a in DATA_ANY]
TARGETS = np.array(list(DATA_ADV.values()) + list(DATA_ANY.values()))
# The clinical advanced adenoma (Kolligs et al. 2011) is ≥ 10 mm OR high-grade dysplasia OR
# villous / tubulovillous histology; the model has only size, so its ≥ 10 mm prevalence is
# compared with a share of the clinical one. That share is uncertain: 76 of 248 polyps with
# advanced histology were ≥ 10 mm in a screening cohort with measured sizes (Tsai & Strum
# 2011; 31 %, per polyp, not per person), but 116 of 123 advanced adenomas were ≥ 10 mm at
# CT colonography screening (Kim, Pickhardt & Taylor 2007, AJR; 94 %, lesions ≥ 6 mm only).
# The fit runs at both ends and the midpoint; the share is assumed constant with age.
SIZE_SHARES = (0.31, 0.6, 0.94)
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
# The study annualizes change linearly against baseline (203 % over 16 months is reported as
# 153 % a year), so ±20 %/yr over T years is volume × (1 ± 0.2·T); volume scales as
# crypts^(3/2), so growth is crypts × 1.46^(2/3) ≈ 1.29 and regression crypts × 0.54^(2/3)
# ≈ 0.66 over 2.3 years.
FOLLOW_UP_Y = 2.3
GROW_RATIO = (1 + 0.2 * FOLLOW_UP_Y) ** (2 / 3)
SHRINK_RATIO = (1 - 0.2 * FOLLOW_UP_Y) ** (2 / 3)
GROWTH_BAND = (0.28, 0.54)


def agecurve(args) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from tumorsim.niche_model import lesion_sizes

    ages = np.arange(40, 81, 2.5)
    reps = json.loads(FITS.read_text())["representatives"]
    fits = {"one growth rate (20×)": (NicheModelParams(apc_fission_factor=20.0, apc_fission_sigma=0.0,
                                                        lesion_saturation_crypts=float("inf"),
                                                        lesion_arrest_per_year=0.0), 1.0)}
    ids = {}
    for fid in reps:
        f = growth_fit(fid)
        name = (f"fit {fid}: factor {f['factor']:g}, initiation ×{f['multiplier']:g}, "
                f"arrest {f['arrest']:g}/y")
        fits[name], ids[name] = (fit_params(f), f["multiplier"]), fid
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
    full = {name: json.loads((OUT / "lesions" / f"fit_{fid}.json").read_text())["by_age"]
            for name, fid in ids.items() if (OUT / "lesions" / f"fit_{fid}.json").exists()}

    ink, muted, grid = "#0b0b0b", "#52514e", "#e4e3df"
    blues = iter(("#2a78d6", "#0d3a73", "#7fb1ec", "#4a5fc1", "#1baf7a", "#b0479a"))
    colours = {name: ("#eb6834" if name.startswith("one") else next(blues)) for name in fits}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for ax, k, data, title in ((axes[0], 0, DATA_ANY, f"Any adenoma (≥ 2 mm, ≈ {ADENOMA} crypts)"),
                                (axes[1], 1, DATA_ADV, f"Adenoma ≥ 1 cm (≈ {ADVANCED:,} crypts) vs clinical advanced")):
        for name, c in curves.items():
            ax.plot(ages, 100 * c[k], color=colours[name], lw=2, label=f"model, {name}")
        key = "adenoma" if k == 0 else "advanced"
        for name, rows in full.items():
            ax.plot([r["age"] for r in rows], [100 * r[key] for r in rows], "s", color=colours[name],
                    mfc="white", ms=5, label=f"full simulation, fit {ids[name]}")
        if k == 1:      # the ≥ 10 mm share of clinical advanced adenoma (SIZE_SHARES)
            x, y = list(data), np.array(list(data.values()))
            ax.fill_between(x, 100 * SIZE_SHARES[0] * y, 100 * SIZE_SHARES[-1] * y, color=grid, lw=0,
                            label=f"≥ 1 cm share of clinical ({SIZE_SHARES[0]:g}–{SIZE_SHARES[-1]:g}×)")
            ax.plot(x, 100 * SIZE_SHARES[1] * y, ":", color=muted, lw=1.2,
                    label=f"{SIZE_SHARES[1]:g}× clinical (primary)")
        ax.plot(list(data), [100 * v for v in data.values()], "o", color=ink, ms=7,
                label="screening colonoscopy" if k == 0 else "clinical advanced adenoma")
        ax.set_title(title, fontsize=10, color=ink, loc="left")
        ax.set_xlabel("age (years)", color=muted)
        ax.set_ylabel("people with at least one, %", color=muted)
        ax.grid(True, color=grid, lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=muted, labelsize=8)
    axes[0].legend(fontsize=8, frameon=False, loc="upper left")
    axes[1].set_ylim(0, 20)      # the one-growth-rate curve runs off this scale after 72
    axes[1].legend(*[a[-3:] for a in axes[1].get_legend_handles_labels()], fontsize=8, frameon=False,
                   loc="upper left")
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
    le.add_argument("--fit", default="", help=f"fit id in {FITS} (default: its default fit)")
    le.add_argument("--tag", default="", help="write outputs/hybrid/lesions/<tag>.json")
    ad = sub.add_parser("advanced")
    ad.add_argument("--index", type=int, required=True)
    ad.add_argument("--days", type=int, default=90)
    ad.add_argument("--apc-fission", type=float, default=6.0)
    sub.add_parser("summary")
    sub.add_parser("agecurve")
    fg = sub.add_parser("fitgrowth")
    fg.add_argument("--colons", type=int, default=1000, help="colons per replicate")
    fg.add_argument("--reps", type=int, default=4, help="replicates per stage")
    fg.add_argument("--workers", type=int, default=10)
    fg.add_argument("--grid", default="", help='JSON, e.g. {"factor": [2, 3], "sigma": [1.4], ...}')
    fg.add_argument("--out", default="growth_fit.json")
    fg.add_argument("--save", action="store_true", help=f"write the ensemble to {FITS}")
    fg.add_argument("--size-share", type=float, nargs="+", default=list(SIZE_SHARES),
                    help="shares of clinical advanced adenoma carried by size ≥ 10 mm")
    fg.add_argument("--primary-share", type=float, default=SIZE_SHARES[1],
                    help="share whose best fit is the default")
    sub.add_parser("pool-initiations")
    args = ap.parse_args()
    {"colon": colon, "spatial": spatial, "lesions": lesions_cmd, "advanced": advanced,
     "summary": summary, "agecurve": agecurve, "fitgrowth": fitgrowth,
     "pool-initiations": pool_initiations}[args.cmd](args)


if __name__ == "__main__":
    main()
