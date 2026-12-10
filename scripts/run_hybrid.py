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
GENETICS = Path("configs/adenoma_genetics.json")     # inside-adenoma factors per fit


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


FIT_KEYS = ("factor", "sigma", "saturation", "multiplier", "arrest", "hist_rate", "hist_beta")


def growth_fit(name: str = "") -> dict:
    """A complete fitted parameter set (growth, arrest, histology and initiation multiplier)
    from the tracked FITS file that `fitgrowth --save` writes: the default fit, or a named
    one."""
    d = json.loads(FITS.read_text())
    return dict(d["fits"][name or d["default"]])


def fit_params(fit: dict) -> NicheModelParams:
    return NicheModelParams(apc_fission_factor=fit["factor"], apc_fission_sigma=fit["sigma"],
                            lesion_saturation_crypts=fit["saturation"],
                            lesion_arrest_per_year=fit["arrest"],
                            histology_rate_per_year=fit["hist_rate"],
                            histology_size_exponent=fit["hist_beta"])


def size_and_growth(S: dict, colon_of, colons: int) -> dict:
    """Read-outs compared with data, from lesion sizes S[age] (fast model or full run)."""
    out = {}
    prev = lambda m: np.bincount(colon_of[m], minlength=colons).astype(bool).mean()  # noqa: E731
    for a in DATA_ADV:
        out[f"ge10mm_{a}"] = prev(S[a] >= ADVANCED)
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
N_PREV = 6              # prevalence read-outs: clinical advanced at 4 ages, any adenoma at 2


def targets(scale: float = 1.0) -> np.ndarray:
    """Targets in TARGET_KEYS order, with the histology targets scaled by `scale`
    (HIST_SCALES: pathologists differ in how often they call villous change)."""
    return TARGETS * np.array([1.0] * N_PREV + [scale] * len(HIST_DATA))


def calibration_loss(r, scale: float = 1.0) -> float | np.ndarray:
    """Squared misfit to the targets (clinical advanced and any-adenoma prevalence by age,
    advanced histology by largest adenoma), each with an assumed tolerance 0.3·t + 0.005.
    Takes a read-out dict or an array of read-out vectors (last axis in TARGET_KEYS order)."""
    p = np.array([r[k] for k in TARGET_KEYS]) if isinstance(r, dict) else np.asarray(r)
    t = targets(scale)
    loss = (((p - t) / (0.3 * t + 0.005)) ** 2).sum(-1)
    return float(loss) if np.ndim(loss) == 0 else loss


def readout(v) -> np.ndarray:
    """Read-outs in TARGET_KEYS order from (averaged) block values: the prevalences as they
    are, then advanced histology per class as age-weighted numerator over denominator."""
    v = np.asarray(v)
    nh = len(HIST_DATA)
    num, den = v[..., N_PREV:N_PREV + nh], v[..., N_PREV + nh:]
    return np.concatenate([v[..., :N_PREV], num / np.maximum(den, 1e-12)], axis=-1)


def block_values(S: dict, E: dict, colon_of, colons: int, rates) -> np.ndarray:
    """Per block of colons and histology rate, shape (BLOCKS_PER_REP, rates, 12): clinical
    advanced prevalence (a lesion ≥ 10 mm, or any adenoma with advanced histology) at
    DATA_ADV ages, any adenoma at DATA_ANY ages, then the numerator and denominator of
    advanced histology by largest adenoma, weighted by HIST_AGE_WEIGHTS. E[age] holds each
    lesion's histology exposure for one β; histology is averaged exactly, not drawn: a
    person whose adenomas have total exposure x has advanced histology with probability
    1 − exp(−rate · x)."""
    H = np.asarray(rates, float)[None, :]
    blocks = lambda x: x.reshape(BLOCKS_PER_REP, -1, *x.shape[1:]).mean(1)  # noqa: E731
    cols, nh = [], len(HIST_DATA)
    num, den = np.zeros((BLOCKS_PER_REP, H.size, nh)), np.zeros((BLOCKS_PER_REP, H.size, nh))
    for a in sorted(set(DATA_ADV) | set(HIST_AGE_WEIGHTS)):
        n = S[a]
        ad = n >= ADENOMA
        hist = -np.expm1(-np.bincount(colon_of[ad], weights=E[a][ad], minlength=colons)[:, None] * H)
        big = np.bincount(colon_of[n >= ADVANCED], minlength=colons) > 0
        if a in DATA_ADV:
            cols.append(blocks(np.where(big[:, None], 1.0, hist)))
        if a in HIST_AGE_WEIGHTS:
            largest = np.zeros(colons)
            np.maximum.at(largest, colon_of[ad], n[ad])
            for j, (lo, hi) in enumerate(HIST_CLASSES.values()):
                inside = (largest >= lo) & (largest < hi)
                num[:, :, j] += HIST_AGE_WEIGHTS[a] * blocks(hist * inside[:, None])
                den[:, :, j] += HIST_AGE_WEIGHTS[a] * blocks(np.repeat(inside[:, None], H.size, 1).astype(float))
    for a in DATA_ANY:
        anyad = np.bincount(colon_of[S[a] >= ADENOMA], minlength=colons) > 0
        cols.append(np.repeat(blocks(anyad.astype(float))[:, None], H.size, 1))
    return np.concatenate([np.stack(cols, -1), num, den], -1)


def _fit_setting(job) -> list[dict]:
    """One growth setting: read-outs for every initiation multiplier, histology exponent
    and histology rate, and the pooled growth of 6–9 mm lesions. Lesions are drawn at the
    largest multiplier and thinned for the others (thinning a Poisson count by m / m_max
    gives Poisson at m), so all multipliers share lesions; growth is per lesion and does
    not depend on the multiplier, so it pools every lesion of every replicate. Histology
    does not change sizes, so every (β, rate) reuses the same lesions."""
    from tumorsim.niche_model import lesion_sizes
    (factor, sigma, sat, arrest), mults, betas, rates, colons, seeds, keep_blocks = job
    p = NicheModelParams(apc_fission_factor=factor, apc_fission_sigma=sigma,
                         lesion_saturation_crypts=sat, lesion_arrest_per_year=arrest)
    ages = tuple(sorted(set(DATA_ADV) | set(DATA_ANY) | set(HIST_AGE_WEIGHTS)
                        | {SCREEN_AGE, SCREEN_AGE + FOLLOW_UP_Y}))
    mmax, growth = max(mults), np.zeros(3, int)
    reads = {m: [] for m in mults}
    vals = {(m, b): [] for m in mults for b in range(len(betas))}
    for seed in seeds:
        rng = np.random.default_rng(seed)
        start, colon_of = draw_lesions(colons, mmax, rng)
        u = rng.random(len(start))
        S_all, E_all = lesion_sizes(start, ages, p, seed=seed + 10_000, exposure_exponents=betas)
        S = dict(zip(ages, S_all))
        growth += growth_counts(S)
        for m in mults:
            k = u < m / mmax
            Sk = {a: v[k] for a, v in S.items()}
            reads[m].append(size_and_growth(Sk, colon_of[k], colons))
            for b in range(len(betas)):
                Ek = {a: E_all[i, b, k] for i, a in enumerate(ages)}
                vals[(m, b)].append(block_values(Sk, Ek, colon_of[k], colons, rates))
    grew, shrank, n = (int(x) for x in growth)
    rows = []
    for m in mults:
        r0 = {k: float(np.mean([x[k] for x in reads[m]])) for k in reads[m][0]
              if k not in ("grew", "shrank", "small_followed")}
        for b, beta in enumerate(betas):
            V = np.concatenate(vals[(m, b)])                     # (blocks, rates, 12)
            R = readout(V.mean(0))
            for h, rate in enumerate(rates):
                row = dict(factor=factor, sigma=sigma, saturation=sat, multiplier=m, arrest=arrest,
                           hist_rate=rate, hist_beta=beta, grew=grew / max(n, 1), grew_ci=wilson(grew, n),
                           shrank=shrank / max(n, 1), small_followed=n, **r0,
                           **dict(zip(TARGET_KEYS, R[h].tolist())))
                if keep_blocks:
                    row["blocks"] = V[:, h, :].astype(np.float32)
                rows.append(row)
    return rows


# Heuristic loss cutoff: about one target off by two tolerances more than the best setting.
# The tolerances are assumed, not measured, and settings are whole parameter points, so
# this is not a confidence region; results are shown at other cutoffs too.
DELTA = 4.0
BOOTSTRAP = 1000
GRID = dict(factor=(3, 6, 12, 20, 30, 50), sigma=(0.25, 0.5, 1.0, 1.4), saturation=(800, 3000, 30000),
            multiplier=(0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0), arrest=(0.0, 0.025, 0.05, 0.1, 0.2, 0.4),
            hist_rate=tuple(0.001 * 2 ** k for k in range(10)), hist_beta=(0.0, 0.5, 1.0, 1.5, 2.0))
STAGE_SEEDS = (11, 111)      # first seed of each fitgrowth stage (one per replicate from it)


def bootstrap_delta(blocks: np.ndarray, delta: float, draws: int = BOOTSTRAP, seed: int = 0,
                    scale: float = 1.0, chunk: int = 50) -> dict:
    """Simulation uncertainty of each setting's loss and Δloss. `blocks` is (settings,
    blocks, values) of block values (block_values); all settings share seeds, so each draw
    resamples the same blocks for every setting, recomputes the loss of the averaged
    read-outs and subtracts that draw's minimum over settings. Draws run in chunks to bound
    memory."""
    rng = np.random.default_rng(seed)
    nb = blocks.shape[1]
    w = np.array([np.bincount(rng.integers(nb, size=nb), minlength=nb) for _ in range(draws)]) / nb
    loss = np.concatenate([calibration_loss(readout(np.einsum("dk,skt->dst", w[i:i + chunk], blocks)), scale)
                           for i in range(0, draws, chunk)])               # (draws, settings)
    d = loss - loss.min(axis=1, keepdims=True)
    return dict(loss_sd=loss.std(0), delta_sd=d.std(0), p_within=(d <= delta).mean(0))


def fitgrowth(args) -> None:
    """Grid fit of growth (factor, spread, saturation), lesion arrest, the advanced-histology
    hazard (rate and size exponent) and the initiation multiplier, with the fast size
    model, to clinical advanced and any-adenoma prevalence by decade and to advanced
    histology by largest adenoma; the growth of 6–9 mm adenomas on repeat CT colonography
    is a consistency filter.

    The histology targets are fitted at each scale in HIST_SCALES in turn. Stage 1 scores
    the whole grid; stage 2 re-scores, on fresh seeds, every growth setting with a row
    within 3·DELTA of the stage-1 minimum at any scale, so selection does not reuse the
    noise it selected on. At each scale a setting fits if its loss is within the heuristic
    DELTA of the stage-2 minimum; it is consistent with growth if the 95 % interval of its
    pooled growth fraction overlaps GROWTH_BAND. Simulation noise in loss and Δloss comes
    from a block bootstrap (bootstrap_delta), and the ensemble is shown at other cutoffs."""
    import itertools
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor
    out = OUT / args.out                     # fail now, not after hours of computing
    out.parent.mkdir(parents=True, exist_ok=True)
    out.touch()
    if args.save:
        FITS.parent.mkdir(parents=True, exist_ok=True)
        FITS.touch()
    scales = tuple(args.hist_scale)
    grid = json.loads(args.grid) if args.grid else GRID
    settings = list(itertools.product(*(grid[k] for k in ("factor", "sigma", "saturation", "arrest"))))
    key = lambda r: (r["factor"], r["sigma"], r["saturation"], r["arrest"])  # noqa: E731

    def run(sets, seeds, keep_blocks):
        jobs = [(g, tuple(grid["multiplier"]), tuple(grid["hist_beta"]), tuple(grid["hist_rate"]),
                 args.colons, seeds, keep_blocks) for g in sets]
        # spawn, not fork: the parent has numba threads, and forking those can deadlock
        with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("spawn")) as ex:
            return [r for rows in ex.map(_fit_setting, jobs) for r in rows]

    seeds1 = tuple(STAGE_SEEDS[0] + k for k in range(args.reps))
    seeds2 = tuple(STAGE_SEEDS[1] + k for k in range(args.reps))
    stage1 = run(settings, seeds1, False)
    cand = set()
    for sc in scales:
        loss1 = calibration_loss(np.array([[r[k] for k in TARGET_KEYS] for r in stage1]), sc)
        cand |= {key(r) for r, l in zip(stage1, loss1) if l <= loss1.min() + 3 * DELTA}
    n_stage1 = len(stage1)
    del stage1
    res = run(sorted(cand), seeds2, True)
    consistent = lambda r: r["grew_ci"][1] >= GROWTH_BAND[0] and r["grew_ci"][0] <= GROWTH_BAND[1]  # noqa: E731
    for r in res:
        r["growth_consistent"] = consistent(r)
    vec = np.array([[r[k] for k in TARGET_KEYS] for r in res])
    span = lambda rows, k: (min(r[k] for r in rows), max(r[k] for r in rows)) if rows else None  # noqa: E731
    by_scale, keep = {}, set()
    for sc in scales:
        loss = calibration_loss(vec, sc)
        idx = np.flatnonzero(loss <= loss.min() + 3 * DELTA)   # the bootstrap's minimum lies here
        keep |= set(idx.tolist())
        boot = bootstrap_delta(np.array([res[i]["blocks"] for i in idx]), DELTA, scale=sc)
        rows = sorted((dict({k: v for k, v in res[i].items() if k != "blocks"}, hist_scale=sc,
                            loss=float(loss[i]), delta=float(loss[i] - loss.min()),
                            delta_sd=float(boot["delta_sd"][j]), p_within=float(boot["p_within"][j]))
                       for j, i in enumerate(idx)), key=lambda r: r["loss"])
        sens = {}
        for d in (2.0, DELTA, 8.0):
            near = [r for r in rows if r["delta"] <= d]
            ok = [r for r in near if r["growth_consistent"]]
            sens[str(d)] = dict(near=len(near), consistent=len(ok), spans={k: span(ok, k) for k in FIT_KEYS})
        profile = {str(a): min((r["delta"] for r in rows if r["arrest"] == a and r["growth_consistent"]),
                               default=None) for a in grid["arrest"]}
        near = [r for r in rows if r["delta"] <= DELTA]
        by_scale[str(sc)] = dict(
            targets=dict(zip(TARGET_KEYS, targets(sc).tolist())), sensitivity=sens, arrest_profile=profile,
            delta_sd_near=dict(median=float(np.median([r["delta_sd"] for r in near])),
                               max=float(max(r["delta_sd"] for r in near))),
            ensemble=[r for r in near if r["growth_consistent"]], top=rows[:30])
    out.write_text(json.dumps(dict(
        grid=grid, colons=args.colons, reps=args.reps, seeds=dict(stage1=seeds1, stage2=seeds2),
        delta=DELTA, hist_scales=scales, stage1_rows=n_stage1, stage2_rows=len(res),
        stage2_settings=len(cand), growth_band=GROWTH_BAND, grow_ratio=GROW_RATIO,
        shrink_ratio=SHRINK_RATIO, data=dict(advanced=DATA_ADV, any=DATA_ANY, histology=HIST_DATA),
        by_scale=by_scale,
        rows_near=[{k: v for k, v in res[i].items() if k != "blocks"} for i in sorted(keep)]), indent=1))
    ages0, per_colon = initiation_ages()
    print(f"{len(ages0)} pooled initiations, {per_colon:.1f} per colon by 80; {n_stage1} rows, "
          f"{len(cand)} growth settings ({len(res)} rows) re-scored on fresh seeds")
    for sc, b in by_scale.items():
        print(f"== histology targets × {sc}: " + " ".join(f"{v:.3f}" for v in b["targets"].values())
              + f"; bootstrap SD of Δloss near the best: median {b['delta_sd_near']['median']:.2f}, "
              f"max {b['delta_sd_near']['max']:.2f}")
        for d, v in b["sensitivity"].items():
            print(f"  delta {float(d):4.2f}: {v['near']:4d} fit, {v['consistent']:4d} also "
                  "growth-consistent; " + ", ".join(f"{k} {v['spans'][k]}" for k in FIT_KEYS))
        print("  best Δ among growth-consistent settings by arrest rate: "
              + ", ".join(f"{a}/y {'-' if v is None else f'{v:.2f}'}" for a, v in b["arrest_profile"].items()))
        for r in b["ensemble"][:6]:
            print(f"  {r['delta']:5.2f}±{r['delta_sd']:.2f} P{r['p_within']:.2f} factor {r['factor']:3g} "
                  f"sigma {r['sigma']:.2f} K {r['saturation']:5g} init x{r['multiplier']:g} arrest "
                  f"{r['arrest']:g} hist {r['hist_rate']:.3g}·(n/6mm)^{r['hist_beta']:g} | adv "
                  + " ".join(f"{r[f'advanced_{a}']:.3f}" for a in DATA_ADV)
                  + " | any " + " ".join(f"{r[f'any_{a}']:.2f}" for a in DATA_ANY)
                  + " | hist " + " ".join(f"{r[f'hist_{k}']:.3f}" for k in HIST_DATA)
                  + f" | ≥10mm " + " ".join(f"{r[f'ge10mm_{a}']:.3f}" for a in DATA_ADV)
                  + f" | grew {r['grew']:.2f} [{r['grew_ci'][0]:.2f}, {r['grew_ci'][1]:.2f}] of {r['small_followed']}")
    if args.save:
        save_fits(by_scale, args.primary_scale, args.out)


def save_fits(by_scale: dict, primary: float, source: str) -> None:
    """Write the ensemble to the tracked FITS file: every setting that fits at one or more
    histology scales, with its Δloss at each; the best at the primary scale as the default;
    and representatives: the best at every scale and the fits with the lowest and highest
    initiation, the lowest growth factor and the lowest arrest."""
    members: dict = {}
    order = [str(primary)] + [sc for sc in by_scale if sc != str(primary)]
    for sc in order:
        for r in by_scale[sc]["ensemble"]:
            k = tuple(r[x] for x in FIT_KEYS)
            m = members.setdefault(k, {x: r[x] for x in FIT_KEYS} | dict(
                grew=round(r["grew"], 3), grew_ci=[round(x, 3) for x in r["grew_ci"]],
                growth_lesions=r["small_followed"], hist_scales={}))
            m["hist_scales"][sc] = dict(delta=round(r["delta"], 3), delta_sd=round(r["delta_sd"], 3),
                                        p_within=round(r["p_within"], 3))
    best = lambda m: min(v["delta"] for v in m["hist_scales"].values())  # noqa: E731
    ranked = sorted(members.values(), key=lambda m: (str(primary) not in m["hist_scales"],
                                                      m["hist_scales"].get(str(primary), {}).get("delta", best(m))))
    fits = {f"E{i + 1:02d}": m for i, m in enumerate(ranked)}
    ids = list(fits)
    pick = lambda key, sign: min(ids, key=lambda i: (sign * fits[i][key], best(fits[i])))  # noqa: E731
    best_at = lambda sc: min((i for i in ids if sc in fits[i]["hist_scales"]),  # noqa: E731
                             key=lambda i: fits[i]["hist_scales"][sc]["delta"])
    reps = dict.fromkeys([ids[0]] + [best_at(sc) for sc in order[1:] if by_scale[sc]["ensemble"]]
                         + [pick("multiplier", 1), pick("multiplier", -1), pick("factor", 1), pick("arrest", 1)])
    FITS.write_text(json.dumps(dict(
        source=f"outputs/hybrid/{source} (scripts/run_hybrid.py fitgrowth)", primary_hist_scale=primary,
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
        ad = sizes >= ADENOMA                 # expected clinical advanced, as in block_values
        expo = np.bincount(colon_of[ad], weights=les.exposure[ad], minlength=args.colons)
        big = np.bincount(colon_of[sizes >= ADVANCED], minlength=args.colons) > 0
        clinical = np.where(big, 1.0, -np.expm1(-fit["hist_rate"] * expo))
        rows.append(dict(age=age, crypts=int(sizes.sum()),
                         adenoma=per_colon_any(sizes >= ADENOMA),
                         adenomas_per_person=float((sizes >= ADENOMA).sum() / args.colons),
                         advanced=float(clinical.mean()), ge10mm=float(big.mean()),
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


# Drivers detected in bulk adenoma DNA by size, the targets for the adenoma mutation
# factors (inside lesions only): ras mutations in 9 % of adenomas < 1 cm and 58 % > 1 cm
# (Vogelstein et al. 1988, NEJM 319:525; 40 sporadic adenomas, half with carcinoma foci),
# KRAS in 31 % of non-advanced and 57.5 % of advanced adenomas (Pathol Oncol Res 2012, 164
# polypoid adenomas; doi 10.1007/s12253-012-9547-3), so ≈ 0.2 and 0.55; and
# allelic loss of chromosome 18q (SMAD4) in 11–13 % of early and 47 % of advanced adenomas
# (Vogelstein et al. 1988). 17p (TP53) loss is "usually only in carcinomas" (75 %), a check.
DATA_GENETICS = {"kras_lt10mm": 0.2, "kras_ge10mm": 0.55, "smad4_lt10mm": 0.12, "smad4_ge10mm": 0.47}
DETECT = 0.1            # a driver is detected in bulk DNA if ≥ 10 % of the lesion's cells carry it


def lesion_genetics(les, n) -> dict:
    """Per adenoma (≥ 2 mm): the fraction of its stem cells carrying KRAS, any SMAD4 hit and
    any TP53 hit (one or both alleles)."""
    ad = np.flatnonzero(n >= ADENOMA)
    out = dict(crypts=n[ad])
    for g, m in (("kras", bit("KRAS", 0)), ("smad4", bit("SMAD4", 0) | bit("SMAD4", 1)),
                 ("tp53", bit("TP53", 0) | bit("TP53", 1))):
        cells = ((les.geno & m) != 0).sum(axis=1)
        out[g] = np.bincount(les.lesion, weights=cells, minlength=len(n))[ad] / (n[ad] * les.p.n_stem)
    return out


def run_genetics(fit_id: str, mutation_factor: float, loh_factor: float, colons: int, seed: int,
                 ages=(55, 65, 75, 80)) -> dict:
    """Drivers inside adenomas by size in the crypt-level lesion simulation, pooled over
    ages 55, 65 and 75, against DATA_GENETICS; also when the first crypt in each lesion
    lost both TP53 and SMAD4 (invasion in the agent model). Returns the record `genetics`
    writes."""
    import time
    from tumorsim.niche_model import LesionPopulation
    fit = growth_fit(fit_id)
    p = lesion_params(fit, mutation_factor, loh_factor)
    rng = np.random.default_rng(seed)
    start, colon_of = draw_lesions(colons, fit["multiplier"], rng)
    les = LesionPopulation(start, p, seed=seed)
    t0, pooled = time.time(), []
    for age in ages:
        les.run(age)
        if age in (55, 65, 75):
            pooled.append(lesion_genetics(les, les.sizes()))
    pool = {k: np.concatenate([x[k] for x in pooled]) for k in pooled[0]}
    big = pool["crypts"] >= ADVANCED
    res = {}
    for g in ("kras", "smad4", "tp53"):
        hit = pool[g] >= DETECT
        res[f"{g}_lt10mm"], res[f"{g}_ge10mm"] = float(hit[~big].mean()), float(hit[big].mean())
    invasive = [les.first[(i, "invasive")] for i in range(len(start)) if (i, "invasive") in les.first]
    people = len({int(colon_of[i]) for i in range(len(start)) if (i, "invasive") in les.first})
    res.update(adenomas_lt10mm=int((~big).sum()), adenomas_ge10mm=int(big.sum()),
               invasive_lesions_by_80=len(invasive), people_invasive_by_80=people / colons,
               colons=colons, seconds=time.time() - t0,
               mutation_factor=mutation_factor, loh_factor=loh_factor, config=run_config(fit, p))
    return dict(fit=fit, seed=seed, ages=list(ages), invasive_ages=invasive, **res)


def genetics(args) -> None:
    rec = run_genetics(args.fit, args.mutation_factor, args.loh_factor, args.colons, args.seed, args.ages)
    print(" ".join(f"{k} {v:.3g}" if isinstance(v, float) else f"{k} {v}" for k, v in rec.items()
                   if k not in ("fit", "seed", "ages", "invasive_ages")))
    dest = OUT / "genetics" / f"{args.tag or 'fit_' + (args.fit or 'default')}.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(rec))


# ---------------------------------------------------------------- KRAS mechanisms
# Two ways KRAS could reach the adenoma data: lesions that start in KRAS-mutant crypts
# (q, kras_first_fraction) and a stronger fission advantage for KRAS-mutant crypts inside
# lesions (k_L, lesion_kras_factor; the current model carries Nicholson's normal-mucosa 10
# over). Scanned jointly: q = 0, k_L > 10 is the growth advantage alone; q > 0 is
# KRAS-first lesions, which at k_L = 10 grow ten times faster than the fitted growth.
KRAS_FIRST = (0.0, 0.05, 0.1, 0.2, 0.3)
KRAS_LESION_FACTOR = (1.0, 3.0, 10.0, 20.0, 40.0)
KRAS_MAX_CRYPTS = 40_000_000     # stop a run whose lesions outgrow this (about 0.6 GB)
KRAS = OUT / "kras"


def pooled_gap(rec: dict, gene: str) -> float:
    """A driver's pooled share in adenomas minus the data's two size classes, both
    weighted by the run's own size mix."""
    nl, ng = rec["adenomas_lt10mm"], rec["adenomas_ge10mm"]
    model = (rec[f"{gene}_lt10mm"] * nl + rec[f"{gene}_ge10mm"] * ng) / (nl + ng)
    return model - (DATA_GENETICS[f"{gene}_lt10mm"] * nl + DATA_GENETICS[f"{gene}_ge10mm"] * ng) / (nl + ng)


def run_kras(fit_id: str, mutation_factor: float, loh_factor: float, colons: int, seed: int,
             kras_first: float, lesion_kras: float) -> dict:
    """Drivers by size in the crypt-level lesions with q KRAS-first lesions and lesion KRAS
    factor k_L, as in run_genetics (pooled at 55, 65, 75), and, since both change growth,
    the read-outs the growth fit was fitted to (prevalence, advanced histology by largest
    adenoma, size mix, 6–9 mm growth). Saves their numerators, denominators and counts, so
    runs pool as fitgrowth pools blocks (pooled_readouts). Stops early, marked exploded,
    once the lesions hold KRAS_MAX_CRYPTS crypts. colons must be a multiple of
    BLOCKS_PER_REP."""
    import time
    from tumorsim.niche_model import LesionPopulation
    fit = growth_fit(fit_id)
    p = lesion_params(fit, mutation_factor, loh_factor, kras_first, lesion_kras)
    rng = np.random.default_rng(seed)
    start, colon_of = draw_lesions(colons, fit["multiplier"], rng)
    les = LesionPopulation(start, p, seed=seed)
    ages = sorted(set(DATA_ADV) | set(DATA_ANY) | set(HIST_AGE_WEIGHTS) | {SCREEN_AGE, SCREEN_AGE + FOLLOW_UP_Y})
    base = dict(fit=fit, seed=seed, colons=colons, kras_first=kras_first, lesion_kras=lesion_kras,
                mutation_factor=mutation_factor, loh_factor=loh_factor, config=run_config(fit, p),
                kras_first_lesions=int(les.kras_first.sum()), lesions=len(start))
    t0, S, E, pooled = time.time(), {}, {}, []
    for age in ages:
        while les.t < age - 1e-9:                     # whole years, so the step grid is unchanged
            try:
                les.run(min(np.floor(les.t + 1e-9) + 1, age))
            except (MemoryError, ValueError):         # one step's fissions outgrew memory
                return dict(base, exploded=True, exploded_at=les.t, seconds=time.time() - t0)
            if len(les.geno) > KRAS_MAX_CRYPTS:
                return dict(base, exploded=True, exploded_at=les.t, seconds=time.time() - t0)
        S[age], E[age] = les.sizes(), les.exposure.copy()
        if age in (55, 65, 75):
            pooled.append(lesion_genetics(les, S[age]))
    pool = {k: np.concatenate([x[k] for x in pooled]) for k in pooled[0]}
    big = pool["crypts"] >= ADVANCED
    res = {}
    for g in ("kras", "smad4", "tp53"):
        hit = pool[g] >= DETECT
        res[f"{g}_lt10mm"], res[f"{g}_ge10mm"] = float(hit[~big].mean()), float(hit[big].mean())
    res.update(adenomas_lt10mm=int((~big).sum()), adenomas_ge10mm=int(big.sum()))
    values = block_values(S, E, colon_of, colons, [fit["hist_rate"]]).mean(0)[0]
    n = S[SCREEN_AGE]
    grew, shrank, followed = growth_counts(S)
    counts = dict(values=values.tolist(), grew=grew, shrank=shrank, followed=followed,
                  detected=int((n >= ADENOMA).sum()),
                  size_counts={k: int(((n >= lo) & (n < hi)).sum()) for k, (lo, hi) in SIZE_CLASSES.items()},
                  ge10mm={str(a): float(np.bincount(colon_of[S[a] >= ADVANCED], minlength=colons).astype(bool).mean())
                          for a in DATA_ADV})
    return dict(base, exploded=False, **res, counts=counts, readouts=pooled_readouts([dict(colons=colons, counts=counts)]),
                largest=int(S[75].max()), seconds=time.time() - t0)


def lesion_params(fit: dict, mutation_factor: float, loh_factor: float, kras_first: float = 0.0,
                  lesion_kras: float | None = None) -> NicheModelParams:
    """A fit's parameters for the crypt-level lesions, with the inside-adenoma factors and
    a KRAS mechanism."""
    p = fit_params(fit)
    p.adenoma_mutation_factor, p.adenoma_loh_factor = mutation_factor, loh_factor
    p.kras_first_fraction, p.lesion_kras_factor = kras_first, lesion_kras
    return p


def run_config(fit: dict, p: NicheModelParams) -> str:
    """Fingerprint of everything a crypt-level run depends on besides seed and colons: the
    fit, every model parameter and the lesion rule's version. A cached run is reused only
    when it matches."""
    import dataclasses
    import hashlib
    from tumorsim.niche_model import LESION_RULE
    blob = json.dumps(dict(rule=LESION_RULE, fit=fit, params=dataclasses.asdict(p)), sort_keys=True, default=str)
    return hashlib.sha1(blob.encode()).hexdigest()[:16]


def cached(path: Path, config: str) -> dict | None:
    """A saved run at path if it was made with this config, else None (to be rerun)."""
    if not path.exists():
        return None
    rec = json.loads(path.read_text())
    return rec if rec.get("config") == config else None


def pooled_readouts(runs: list[dict]) -> dict:
    """The fitted read-outs of several runs, pooled as fitgrowth pools blocks: prevalences
    and the histology numerators and denominators averaged over colons before the ratio is
    taken, growth and the size mix from summed counts."""
    w = np.array([r["colons"] for r in runs], float)
    values = (w[:, None] * np.array([r["counts"]["values"] for r in runs])).sum(0) / w.sum()
    out = dict(zip(TARGET_KEYS, readout(values).tolist()))
    c = {k: sum(r["counts"][k] for r in runs) for k in ("grew", "shrank", "followed", "detected")}
    for a in DATA_ADV:
        out[f"ge10mm_{a}"] = float(sum(wi * r["counts"]["ge10mm"][str(a)] for wi, r in zip(w, runs)) / w.sum())
    for k in SIZE_CLASSES:
        out[f"size_{k}"] = sum(r["counts"]["size_counts"][k] for r in runs) / max(c["detected"], 1)
    out["grew"], out["shrank"] = c["grew"] / max(c["followed"], 1), c["shrank"] / max(c["followed"], 1)
    out["small_followed"] = c["followed"]
    return out


def _kras_job(job: tuple) -> tuple:
    fit_id, M, C, colons, seed, q, k, path = job
    rec = run_kras(fit_id, M, C, colons, seed, q, k)
    _write_atomic(Path(path), rec)
    return job, rec


def kras_path(fit_id: str, M: float, C: float, q: float, k: float, seed: int, colons: int) -> Path:
    return KRAS / fit_id / f"M{M:g}_C{C:g}" / f"q{q:g}_k{k:g}_n{colons}_s{seed}.json"


def kras_rows(recs_by_point: dict) -> list[dict]:
    """Pool each (q, k_L) point's runs: drivers weighted by adenoma counts, read-outs
    averaged, the KRAS and SMAD4 gaps and the misfit at the fit's histology scale."""
    rows = []
    for (q, k), rs in recs_by_point.items():
        if any(r["exploded"] for r in rs):
            rows.append(dict(q=q, k=k, exploded=True,
                             exploded_at=next((r["exploded_at"] for r in rs if r.get("exploded_at")), None)))
            continue
        nl, ng = (sum(r[c] for r in rs) for c in ("adenomas_lt10mm", "adenomas_ge10mm"))
        row = dict(q=q, k=k, exploded=False, adenomas_lt10mm=nl, adenomas_ge10mm=ng,
                   **{f"{g}_{c}": sum(r[f"{g}_{c}"] * r[f"adenomas_{c}"] for r in rs) / max(n, 1)
                      for g in ("kras", "smad4", "tp53") for c, n in (("lt10mm", nl), ("ge10mm", ng))},
                   readouts=pooled_readouts(rs),
                   largest=max(r["largest"] for r in rs))
        fit = rs[0]["fit"]
        scale = 1.0 if "1.0" in fit["hist_scales"] else min(float(x) for x in fit["hist_scales"])
        row.update(kras_gap=pooled_gap(row, "kras"), smad4_gap=pooled_gap(row, "smad4"),
                   misfit=calibration_loss(row["readouts"], scale), misfit_x1=calibration_loss(row["readouts"], 1.0))
        rows.append(row)
    return rows


def kras_cmd(args) -> None:
    """Scan KRAS-first fraction q × lesion KRAS factor k_L for one fit at its tracked M and
    C (or --M, --C): drivers by size and the fitted read-outs per point, pooled over seeds,
    with the misfit at the fit's histology scale. Resumable: finished runs are read back
    if they were made with the same fit, parameters and lesion rule (else rerun).
    A point at least as heavy in q and k_L as one that exploded is skipped as exploded."""
    import multiprocessing
    from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
    fid = args.fit or json.loads(FITS.read_text())["default"]
    cal = json.loads(GENETICS.read_text())["fits"].get(fid, {})
    M = args.M if args.M is not None else cal["adenoma_mutation_factor"]
    C = args.C if args.C is not None else cal["adenoma_loh_factor"]
    points = [(q, k) for q in args.q for k in args.k]
    jobs = [(fid, M, C, args.colons, seed, q, k, str(kras_path(fid, M, C, q, k, seed, args.colons)))
            for q, k in points for seed in args.seeds]
    fit = growth_fit(fid)
    config = {(q, k): run_config(fit, lesion_params(fit, M, C, q, k)) for q, k in points}
    recs = {j: r for j in jobs if (r := cached(Path(j[7]), config[j[5], j[6]])) is not None}
    todo = sorted((j for j in jobs if j not in recs), key=lambda j: (j[5] * j[6], j[6]))  # light first
    exploded = {(j[5], j[6]) for j, r in recs.items() if r["exploded"]}
    if todo:
        print(f"{len(todo)} runs ({len(recs)} done already)", flush=True)
        with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("spawn")) as ex:
            inflight = {}
            while todo or inflight:
                while todo and len(inflight) < args.workers:
                    j = todo.pop(0)
                    if any(j[5] >= q and j[6] >= k for q, k in exploded):
                        recs[j] = dict(exploded=True, exploded_at=None, skipped=True)
                        continue
                    inflight[ex.submit(_kras_job, j)] = j
                if not inflight:
                    break
                done, _ = wait(inflight, return_when=FIRST_COMPLETED)
                for fut in done:
                    j = inflight.pop(fut)
                    _, recs[j] = fut.result()
                    if recs[j]["exploded"]:
                        exploded.add((j[5], j[6]))
                    print(f"  q {j[5]:g} k_L {j[6]:g} seed {j[4]}: "
                          + ("exploded" if recs[j]["exploded"] else "done")
                          + f" in {recs[j]['seconds'] / 60:.0f} min", flush=True)
    rows = kras_rows({pt: [recs[j] for j in jobs if (j[5], j[6]) == pt] for pt in points})
    for row in rows:
        if row["exploded"]:
            print(f"q {row['q']:<4g} k_L {row['k']:<3g} exploded (lesions past {KRAS_MAX_CRYPTS:,} crypts"
                  + (f" at {row['exploded_at']:.0f})" if row["exploded_at"] else ")"))
            continue
        r = row["readouts"]
        print(f"q {row['q']:<4g} k_L {row['k']:<3g} KRAS {row['kras_lt10mm']:.2f} / {row['kras_ge10mm']:.2f} "
              f"(gap {row['kras_gap']:+.2f})  SMAD4 gap {row['smad4_gap']:+.2f}  "
              f"TP53 {row['tp53_lt10mm']:.2f}/{row['tp53_ge10mm']:.2f}  adv "
              + " ".join(f"{100 * r[f'advanced_{a}']:.1f}" for a in DATA_ADV)
              + f"  any {100 * r['any_45']:.0f} {100 * r['any_55']:.0f}  hist "
              + " ".join(f"{100 * r[key]:.0f}" for key in TARGET_KEYS if key.startswith("hist_"))
              + f"  grew {r['grew']:.2f}  misfit {row['misfit']:.1f}  largest {row['largest']:,}"
              f"  [{row['adenomas_lt10mm']}+{row['adenomas_ge10mm']}]")
    earlier, dropped = kras_earlier_points(fid, M, C, args.colons, args.seeds, set(points))
    rows = sorted(rows + kras_rows(earlier), key=lambda r: (r["q"], r["k"]))
    out = KRAS / fid / f"M{M:g}_C{C:g}" / f"summary_n{args.colons}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and json.loads(out.read_text())["seeds"] != args.seeds:
        out = out.with_name(f"summary_n{args.colons}_s{'_'.join(map(str, args.seeds))}.json")
    from tumorsim.niche_model import LESION_RULE
    out.write_text(json.dumps(dict(fit=fid, M=M, C=C, colons=args.colons, seeds=args.seeds, rule=LESION_RULE,
                                   rows=rows), indent=1))
    print(f"wrote {out} ({len(earlier)} points from earlier scans"
          + (f"; left out {dropped} with stale or missing runs)" if dropped else ")"))


def kras_earlier_points(fid: str, M: float, C: float, colons: int, seeds: list[int], skip: set) -> tuple[dict, int]:
    """Points other than skip scanned before for this fit, M, C and colons, rebuilt from
    their saved runs: kept if every seed's run matches the current configuration (or one
    that does exploded), else counted as dropped. Returns ({(q, k): runs}, dropped)."""
    fit, found = growth_fit(fid), {}
    for path in (KRAS / fid / f"M{M:g}_C{C:g}").glob(f"q*_k*_n{colons}_s*.json"):
        rec = json.loads(path.read_text())
        pt = (rec["kras_first"], rec["lesion_kras"])
        if pt not in skip and rec["seed"] in seeds:
            found.setdefault(pt, {})[rec["seed"]] = rec
    keep, dropped = {}, 0
    for pt, by_seed in sorted(found.items()):
        config = run_config(fit, lesion_params(fit, M, C, *pt))
        ok = {s: r for s, r in by_seed.items() if r.get("config") == config}
        if len(ok) == len(seeds) or any(r["exploded"] for r in ok.values()):
            keep[pt] = [ok[s] for s in seeds if s in ok]
        else:
            dropped += 1
    return keep, dropped


def _kras_incidence_job(job: tuple) -> tuple:
    fid, M, C, colons, seed, q, k, path = job
    rec = run_incidence(fid, M, C, colons, seed, q, k)
    _write_atomic(Path(path), rec)
    return job, rec["seconds"]


def kras_incidence_path(fid: str, M: float, C: float, q: float, k: float | None, seed: int, colons: int) -> Path:
    return KRAS / fid / f"M{M:g}_C{C:g}" / "incidence" / f"q{q:g}_k{'default' if k is None else f'{k:g}'}" / f"n{colons}_s{seed}.json"


def kras_incidence_cmd(args) -> None:
    """Incidence predicted at one KRAS point (q, k_L) chosen from the genetics, against the
    same fit at the same M and C without the mechanism (q 0, the default k_L), both run
    here on the same seeds and colons under the current lesion rule. Resumable: a saved
    run is reused only with the same colons, fit, parameters and lesion rule."""
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor
    fid = args.fit or json.loads(FITS.read_text())["default"]
    cal = json.loads(GENETICS.read_text())["fits"].get(fid, {})
    M = args.M if args.M is not None else cal["adenoma_mutation_factor"]
    C = args.C if args.C is not None else cal["adenoma_loh_factor"]
    fit = growth_fit(fid)
    points = [(0.0, None), (args.q, args.k)]
    jobs = [(fid, M, C, args.colons, s, q, k, str(kras_incidence_path(fid, M, C, q, k, s, args.colons)))
            for q, k in points for s in args.seeds]
    config = {(q, k): run_config(fit, lesion_params(fit, M, C, q, k)) for q, k in points}
    todo = [j for j in jobs if cached(Path(j[7]), config[j[5], j[6]]) is None]
    if todo:
        with ProcessPoolExecutor(min(args.workers, len(todo)), mp_context=multiprocessing.get_context("spawn")) as ex:
            for j, sec in ex.map(_kras_incidence_job, todo):
                print(f"  q {j[5]:g} k_L {j[6]} seed {j[4]} done in {sec / 60:.0f} min", flush=True)
    for q, k in points:
        runs = [json.loads(Path(j[7]).read_text()) for j in jobs if (j[5], j[6]) == (q, k)]
        first = np.array([np.inf if x is None else x for r in runs for x in r["first_invasion"]])
        label = f"q {q:g} k_L {'default' if k is None else f'{k:g}'}"
        for m in SOJOURN_MEANS:
            r = incidence_rates(first, len(first), m, np.random.default_rng(1))
            print(f"{label:<20} sojourn {m:g} y: " + "  ".join(
                f"{b} {v['model']:.0f} [{v['cases']}]" for b, v in r.items() if b != "cumulative_by_80")
                  + f"  ({len(first)} people)")
    print("SEER: " + "  ".join(f"{lo}-{hi - 1} {v[0]:.0f}" for (lo, hi), v in SEER_BANDS.items()))


# Colorectal cancer incidence before screening: SEER 1975–1979, first invasive colon or
# rectal cancer, per 100,000 per year (Rutter et al. 2018, arXiv:1804.02090, Table 2), here
# colon + rectum averaged over the sexes; (low, high) from their tolerance intervals.
SEER_BANDS = {(20, 50): (6.75, 3.4, 10.1), (50, 60): (69.8, 48.2, 91.4),
              (60, 70): (168.0, 128.8, 207.1), (70, 85): (343.5, 290.8, 403.2)}
# Preclinical sojourn from invasion to diagnosis: Weibull with shape 5 (as in CRC-SPIN), mean
# 2 years (CRC-SPIN posterior means 1.75 colon, 2.13 rectum; TAMACS 2.85, 95 % CI 2.15–4.3).
SOJOURN_SHAPE, SOJOURN_MEANS = 5.0, (2.0, 3.0)


def incidence_rates(invasion, colons: int, sojourn_mean: float, rng) -> dict:
    """Age-specific incidence per 100,000 per year from each person's first invasion age
    (np.inf if none): diagnosis follows after a Weibull sojourn; person-years count only
    time alive and undiagnosed (no deaths from other causes)."""
    from math import gamma
    tau = sojourn_mean / gamma(1 + 1 / SOJOURN_SHAPE)
    dx = invasion + tau * rng.weibull(SOJOURN_SHAPE, colons)
    out = {}
    for (lo, hi), (rate, low, high) in SEER_BANDS.items():
        py = np.clip(np.minimum(dx, hi) - lo, 0, None).sum()
        cases = int(((dx >= lo) & (dx < hi)).sum())
        out[f"{lo}-{hi - 1}"] = dict(model=1e5 * cases / py, cases=cases, seer=rate, seer_low=low, seer_high=high)
    out["cumulative_by_80"] = float((dx < 80).mean())
    return out


def run_incidence(fit_id: str, mutation_factor: float, loh_factor: float, colons: int, seed: int,
                  kras_first: float = 0.0, lesion_kras: float | None = None) -> dict:
    """Predicted colorectal cancer incidence: lesions grown crypt by crypt to 85, invasion
    when a crypt loses both TP53 and SMAD4 on top of APC (genotype.invasive), diagnosis after
    the preclinical sojourn; compared with SEER 1975–1979. Nothing here is fitted to it.
    kras_first and lesion_kras set a KRAS mechanism (see run_kras). Returns the record
    `incidence` writes."""
    import time
    from tumorsim.niche_model import LesionPopulation
    fit = growth_fit(fit_id)
    p = lesion_params(fit, mutation_factor, loh_factor, kras_first, lesion_kras)
    rng = np.random.default_rng(seed)
    start, colon_of = draw_lesions(colons, fit["multiplier"], rng)
    t0 = time.time()
    les = LesionPopulation(start, p, seed=seed)
    les.run(85)
    first = np.full(colons, np.inf)
    for (i, ev), age in les.first.items():
        if ev == "invasive":
            first[colon_of[i]] = min(first[colon_of[i]], age)
    return dict(first_invasion=[None if np.isinf(x) else float(x) for x in first],
                fit=fit, adenoma_mutation_factor=p.adenoma_mutation_factor,
                adenoma_loh_factor=p.adenoma_loh_factor, colons=colons, seed=seed,
                kras_first=kras_first, lesion_kras=lesion_kras, config=run_config(fit, p),
                people_with_invasion_by_85=int(np.isfinite(first).sum()), seconds=time.time() - t0,
                by_sojourn={str(m): incidence_rates(first, colons, m, np.random.default_rng(seed + 1))
                            for m in SOJOURN_MEANS})


def incidence(args) -> None:
    fid = args.fit or json.loads(FITS.read_text())["default"]
    cal = json.loads(GENETICS.read_text())["fits"].get(fid, {})
    p0 = NicheModelParams()
    M = (args.mutation_factor if args.mutation_factor is not None
         else cal.get("adenoma_mutation_factor", p0.adenoma_mutation_factor))
    C = args.loh_factor if args.loh_factor is not None else cal.get("adenoma_loh_factor", p0.adenoma_loh_factor)
    res = run_incidence(args.fit, M, C, args.colons, args.seed)
    for m, r in res["by_sojourn"].items():
        print(f"sojourn {m} y: " + "; ".join(f"{k} {v['model']:.1f} (SEER {v['seer']:.1f}, {v['cases']} cases)"
                                             for k, v in r.items() if k != "cumulative_by_80")
              + f"; cumulative by 80 {r['cumulative_by_80']:.3%}")
    dest = OUT / "incidence" / f"{args.tag or 'fit_' + (args.fit or 'default')}.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(res, indent=1))
    print(f"wrote {dest} ({res['seconds']:.0f} s)")


INK, MUTED, GRID_COLOR = "#0b0b0b", "#52514e", "#e4e3df"
BAND_MID = np.array([(lo + hi) / 2 for lo, hi in SEER_BANDS])


def _plot_seer(ax) -> None:
    seer = np.array([v[0] for v in SEER_BANDS.values()])
    err = np.array([[v[0] - v[1] for v in SEER_BANDS.values()], [v[2] - v[0] for v in SEER_BANDS.values()]])
    ax.errorbar(BAND_MID, seer, yerr=err, fmt="o", color=INK, ms=7, capsize=3, label="SEER 1975–79 (before screening)")


def _plot_model(ax, r: dict, offset: float, color: str, label: str, ms: float = 6, capsize: float = 3) -> None:
    """One sojourn's predicted rates by band (an incidence_rates result), Poisson errors."""
    vals = [r[f"{lo}-{hi - 1}"] for lo, hi in SEER_BANDS]
    y = np.array([v["model"] for v in vals])
    se = np.array([v["model"] / np.sqrt(max(v["cases"], 1)) for v in vals])   # Poisson
    ax.errorbar(BAND_MID + offset, y, yerr=se, fmt="s", mfc="white", color=color, ms=ms, capsize=capsize,
                label=label)


def _style_incidence_axes(ax, title: str, ylabel: bool = True) -> None:
    ax.set_yscale("log")
    ax.set_xticks(BAND_MID, [f"{lo}–{hi - 1}" for lo, hi in SEER_BANDS])
    ax.set_xlabel("age (years)", color=MUTED)
    if ylabel:
        ax.set_ylabel("colorectal cancer per 100,000 per year", color=MUTED)
    ax.set_title(title, fontsize=10, color=INK, loc="left")
    ax.grid(True, color=GRID_COLOR, lw=0.8, which="both")
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(colors=MUTED, labelsize=8)


def incidence_summary(args) -> None:
    """Pool incidence runs (outputs/hybrid/incidence/<tag>/*.json), print the comparison
    with SEER, write outputs/hybrid/incidence/<tag>.json and draw the figure (by default
    docs/figures/crc_incidence.png, the default fit's)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    runs = [json.loads(f.read_text()) for f in sorted((OUT / "incidence" / args.tag).glob("*.json"))]
    configs = {r.get("config") for r in runs}         # None: made before runs were fingerprinted
    if len(configs) > 1:
        raise SystemExit(f"{args.tag}: runs made with {len(configs)} different configurations; "
                         "rerun the stale ones before pooling")
    first = np.array([np.inf if x is None else x for r in runs for x in r["first_invasion"]])
    n = len(first)
    res = {str(m): incidence_rates(first, n, m, np.random.default_rng(1)) for m in SOJOURN_MEANS}
    print(f"{n} people from {len(runs)} runs; invasion by 80 {np.mean(first < 80):.3%}")
    for m, r in res.items():
        print(f"sojourn {m} y: " + "; ".join(f"{k} {v['model']:.1f} [{v['cases']}] (SEER {v['seer']:.1f})"
                                             for k, v in r.items() if k != "cumulative_by_80"))
    (OUT / "incidence" / f"{args.tag}.json").write_text(json.dumps(dict(people=n, runs=len(runs), config=configs.pop(),
                                                                        by_sojourn=res), indent=1))
    if args.figure == "none":
        return
    fig, ax = plt.subplots(figsize=(6.4, 4), constrained_layout=True)
    _plot_seer(ax)
    for (m, r), c, off in zip(res.items(), ("#2a78d6", "#0d3a73"), (-0.8, 0.8)):
        _plot_model(ax, r, off, c, f"model, predicted (sojourn {float(m):g} y)")
    _style_incidence_axes(ax, "Predicted incidence (not fitted) vs SEER")
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    fig.savefig(args.figure, dpi=140)
    print(f"wrote {args.figure}")


# Fit parameters that set lesion growth and initiation, and so drivers and incidence; the
# histology hazard (hist_rate, hist_beta) does not enter the lesion simulation or its
# random numbers, so fits that differ only in it share their incidence.
GROWTH_KEYS = ("factor", "sigma", "saturation", "multiplier", "arrest")
ENSEMBLE_COLORS = ("#2a78d6", "#d6862a", "#2aa876", "#b23a8f", "#6b5bd6", "#8a8a2a")


def growth_groups(fits: dict, ids) -> dict[str, list[str]]:
    """Fits grouped by growth (GROWTH_KEYS), in order: first fit of each group -> every fit
    in it. Drivers and incidence are run once per group, under its first fit's id
    (outputs/hybrid/genetics/sweep_<id>, outputs/hybrid/incidence/ensemble/<id>)."""
    groups: dict[str, list[str]] = {}
    for f in ids:
        key = tuple(fits[f][k] for k in GROWTH_KEYS)
        head = next((h for h in groups if tuple(fits[h][k] for k in GROWTH_KEYS) == key), f)
        groups.setdefault(head, []).append(f)
    return groups


def incidence_ensemble(args) -> None:
    """Predicted incidence of each representative fit against SEER, one panel per sojourn,
    from the pooled summaries that incidence-summary writes (outputs/hybrid/incidence/
    ensemble/<fit>.json unless --summary names another tag); fits sharing their growth
    are shown once. Draws docs/figures/crc_incidence_ensemble.png."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = json.loads(FITS.read_text())
    tags = dict(s.split("=", 1) for s in args.summary)
    series = []                                       # (label, by_sojourn)
    for f, same in growth_groups(d["fits"], d["representatives"]).items():
        label = f if len(same) == 1 else f"{f} (= {', '.join(same[1:])})"
        path = OUT / "incidence" / f"{tags.get(f, f'ensemble/{f}')}.json"
        series.append((label, json.loads(path.read_text())["by_sojourn"]))
    fig, axes = plt.subplots(1, len(SOJOURN_MEANS), figsize=(9.6, 4), constrained_layout=True, sharey=True)
    for i, (ax, m) in enumerate(zip(axes, SOJOURN_MEANS)):
        _plot_seer(ax)
        for k, ((label, res), c) in enumerate(zip(series, ENSEMBLE_COLORS)):
            _plot_model(ax, res[str(m)], 1.2 + (k - (len(series) - 1) / 2) * 0.9, c, label, ms=5, capsize=2)
        _style_incidence_axes(ax, f"sojourn {m:g} y", ylabel=i == 0)
    axes[0].legend(fontsize=8, frameon=False, loc="upper left")
    fig.suptitle("Predicted incidence across representative fits (not fitted) vs SEER", fontsize=10,
                 color=INK, x=0.01, ha="left")
    fig.savefig(args.figure, dpi=140)
    print(f"wrote {args.figure}")


# ---------------------------------------------------------------- the whole ensemble
# Every growth setting of the ensemble at several inside-adenoma mutation factors M: C is
# found along a fixed ladder until pooled 18q (SMAD4) loss crosses its size-weighted target
# (the rule of "A cancer endpoint, predicted"), with common random numbers (one seed, 300
# colons, as the representative sweeps), then incidence is pooled over fresh seeds. An M is
# admissible if TP53 loss stays rare in adenomas (17p loss is "usually only in carcinomas").
LOH_LADDER = (0.1, 0.15, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 4.0, 5.0)
ENSEMBLE_M = (15.0, 30.0, 60.0)
CAL_SEED, CAL_COLONS, INCIDENCE_SEED = 7, 300, 101
TP53_RARE = 0.10                 # pooled TP53 hits in adenomas above this rule an M out
ENS = OUT / "incidence" / "ensemble_m"


def ensemble_groups(d: dict) -> dict[str, list[str]]:
    """All fits by growth, each group headed by a representative where it has one."""
    reps = d["representatives"]
    return growth_groups(d["fits"], list(reps) + [f for f in d["fits"] if f not in reps])


def smad4_gap(rec: dict) -> float:
    """Pooled SMAD4 loss in adenomas minus the data's two size classes weighted by the run's
    own size mix."""
    return pooled_gap(rec, "smad4")


def tp53_pooled(rec: dict) -> float:
    nl, ng = rec["adenomas_lt10mm"], rec["adenomas_ge10mm"]
    return (rec["tp53_lt10mm"] * nl + rec["tp53_ge10mm"] * ng) / (nl + ng)


def next_loh(gaps: dict[float, float], M: float) -> float | None:
    """Next C on the ladder for one (growth, M), from the SMAD4 gaps found so far; None once
    two neighbouring rungs bracket the target (or the ladder ends). Starts at 18 / M, since
    18q loss grows with M·C (0.6 at M = 30)."""
    if not gaps:
        return min(LOH_LADDER, key=lambda c: abs(np.log(c * M / 18)))
    i = {c: LOH_LADDER.index(c) for c in gaps}
    below, above = [c for c, g in gaps.items() if g < 0], [c for c, g in gaps.items() if g >= 0]
    if below and above:
        lo, hi = i[max(below)], i[min(above)]
        if hi <= lo + 1:                              # bracketed (or noise reversed the order)
            return None
        step = LOH_LADDER[(lo + hi) // 2]
    else:
        k = min(i.values()) - 1 if above else max(i.values()) + 1
        step = LOH_LADDER[k] if 0 <= k < len(LOH_LADDER) else None
    return step if step not in gaps else None


def chosen_loh(gaps: dict[float, float]) -> float:
    return min(gaps, key=lambda c: abs(gaps[c]))


def _cal_path(head: str, M: float, C: float) -> Path:
    return OUT / "genetics" / f"sweep_{head}" / f"M{M:g}_C{C:g}.json"


def _inc_dir(head: str, M: float, C: float) -> Path:
    return ENS / head / f"M{M:g}_C{C:g}"


def _write_atomic(path: Path, rec: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(rec))
    tmp.replace(path)


def _ensemble_job(job: tuple) -> tuple:
    kind, head, M, C, seed, colons, path = job
    rec = (run_genetics(head, M, C, colons, seed) if kind == "genetics"
           else run_incidence(head, M, C, colons, seed))
    _write_atomic(Path(path), rec)
    return job, rec["seconds"]


def ensemble_state(heads, Ms, people: int) -> dict:
    """Where every (growth, M) chain stands, from the files on disk. Only runs made with
    the current fit, parameters and lesion rule count (run_config); older ones are counted
    as stale and overwritten when their run comes up again."""
    state = {}
    for h in heads:
        fit = growth_fit(h)
        for M in Ms:
            gaps, recs, stale = {}, {}, dict(genetics=0, incidence=0)
            for C in LOH_LADDER:
                rec = cached(_cal_path(h, M, C), run_config(fit, lesion_params(fit, M, C)))
                if rec is not None:
                    recs[C], gaps[C] = rec, smad4_gap(rec)
                else:
                    stale["genetics"] += _cal_path(h, M, C).exists()
            nxt = next_loh(gaps, M)
            C = chosen_loh(gaps) if gaps and nxt is None else None
            runs, n = [], 0
            if C is not None:
                config = run_config(fit, lesion_params(fit, M, C))
                for p in sorted(_inc_dir(h, M, C).glob("*.json")):
                    if (rec := cached(p, config)) is not None:
                        runs.append(p)
                        n += len(rec["first_invasion"])
                    else:
                        stale["incidence"] += 1
            state[(h, M)] = dict(gaps=gaps, next=nxt, C=C, records=recs, incidence_runs=runs, people=n,
                                 stale=stale)
    return state


def ensemble(args) -> None:
    """Calibrate C at each M for every growth setting and pool incidence for each admissible
    one (TP53 loss rare in adenomas), as many
    runs at once as --workers, heaviest first, holding new runs while free memory is low.
    Resumable: every run writes its own file, and finished runs are never repeated. Launch
    detached (setsid nohup), since a session ending kills its background jobs."""
    import multiprocessing
    import time
    from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
    d = json.loads(FITS.read_text())
    groups = ensemble_groups(d)
    heads = args.fits or list(groups)
    cost = lambda h, M: d["fits"][h]["multiplier"] * d["fits"][h]["saturation"] ** 0.5 * M  # noqa: E731

    def runnable(state, inflight) -> list[tuple]:
        busy = {(j[0], j[1], j[2]) for j in inflight.values()}
        seeds_busy = {(j[1], j[2], j[3], j[4]) for j in inflight.values() if j[0] == "incidence"}
        jobs = []
        for (h, M), s in state.items():
            if s["next"] is not None and ("genetics", h, M) not in busy:
                jobs.append(("genetics", h, M, s["next"], CAL_SEED, CAL_COLONS, str(_cal_path(h, M, s["next"]))))
            elif s["C"] is not None and tp53_pooled(s["records"][s["C"]]) <= TP53_RARE:
                have = s["people"] + args.colons * sum(1 for x in seeds_busy if x[:3] == (h, M, s["C"]))
                used = {int(p.stem[1:]) for p in s["incidence_runs"]} | {x[3] for x in seeds_busy if x[:3] == (h, M, s["C"])}
                seed = INCIDENCE_SEED
                while have < args.people:
                    while seed in used:
                        seed += 1
                    used.add(seed)
                    jobs.append(("incidence", h, M, s["C"], seed, args.colons,
                                 str(_inc_dir(h, M, s["C"]) / f"s{seed}.json")))
                    have += args.colons
        return sorted(jobs, key=lambda j: -cost(j[1], j[2]))

    def free_gb() -> float:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable"):
                return int(line.split()[1]) / 2 ** 20
        return float("inf")

    state = ensemble_state(heads, args.M, args.people)
    todo = runnable(state, {})
    stale = {k: sum(s["stale"][k] for s in state.values()) for k in ("genetics", "incidence")}
    print(f"{len(heads)} growth settings × M {list(args.M)}: {len(todo)} runs can start now "
          f"(more follow as C searches step on); ignoring {stale['genetics']} calibration and "
          f"{stale['incidence']} incidence runs made with another configuration", flush=True)
    if args.dry_run:
        for j in todo:
            print("  ", j[:6])
        return
    inflight, t0 = {}, time.time()
    with ProcessPoolExecutor(args.workers, mp_context=multiprocessing.get_context("spawn")) as ex:
        while True:
            todo = runnable(state, inflight)
            while todo and len(inflight) < args.workers and (free_gb() >= args.min_free_gb or not inflight):
                job = todo.pop(0)
                inflight[ex.submit(_ensemble_job, job)] = job
                print(f"[{(time.time() - t0) / 3600:5.2f} h] start {job[0]} {job[1]} M{job[2]:g} C{job[3]:g} "
                      f"seed {job[4]} ({len(inflight)} running, {free_gb():.0f} GB free)", flush=True)
            if not inflight:
                break
            done, _ = wait(inflight, timeout=300, return_when=FIRST_COMPLETED)
            for fut in done:
                job = inflight.pop(fut)
                try:
                    _, seconds = fut.result()
                    print(f"[{(time.time() - t0) / 3600:5.2f} h] done  {job[0]} {job[1]} M{job[2]:g} "
                          f"C{job[3]:g} seed {job[4]} in {seconds / 60:.0f} min", flush=True)
                except Exception as e:                  # noqa: BLE001 - log and carry on
                    print(f"FAILED {job[:5]}: {e!r}", flush=True)
            state = ensemble_state(heads, args.M, args.people)
    print("all runs done; next: run_hybrid ensemble-summary", flush=True)


def ensemble_summary(args) -> None:
    """Per growth setting and M: the chosen C, adenoma drivers, whether TP53 stays rare, and
    incidence pooled over its runs, from runs made under the current configuration only;
    written to outputs/hybrid/incidence/ensemble_m/summary.json with the lesion rule."""
    from tumorsim.niche_model import LESION_RULE
    d = json.loads(FITS.read_text())
    groups = ensemble_groups(d)
    state = ensemble_state(list(groups), args.M, 0)
    out = []
    for (h, M), s in state.items():
        row = dict(head=h, fits=groups[h], M=M, C=s["C"], searching=s["next"], stale=s["stale"],
                   gaps={str(c): g for c, g in s["gaps"].items()})
        if s["C"] is not None:
            rec = s["records"][s["C"]]
            row.update({k: rec[k] for k in ("kras_lt10mm", "kras_ge10mm", "smad4_lt10mm", "smad4_ge10mm",
                                             "tp53_lt10mm", "tp53_ge10mm", "adenomas_lt10mm", "adenomas_ge10mm")})
            row["tp53_pooled"] = tp53_pooled(rec)
            row["admissible"] = row["tp53_pooled"] <= TP53_RARE
            if s["people"]:
                first = np.array([np.inf if x is None else x for p in s["incidence_runs"]
                                  for x in json.loads(p.read_text())["first_invasion"]])
                row["people"] = len(first)
                row["by_sojourn"] = {str(m): incidence_rates(first, len(first), m, np.random.default_rng(1))
                                     for m in SOJOURN_MEANS}
        out.append(row)
        inc = row.get("by_sojourn", {}).get("2.0")
        print(f"{h:>4} M{M:<3g} C {row['C'] if row['C'] is not None else '…':<5} "
              + (f"KRAS ≥1cm {row['kras_ge10mm']:.2f} TP53 {row['tp53_pooled']:.2f}"
                 f"{'' if row['admissible'] else ' (not rare)'} " if row["C"] is not None else "")
              + (" ".join(f"{k} {v['model']:.0f}" for k, v in inc.items() if k != "cumulative_by_80")
                 + f" [{row['people']} people]" if inc else ""))
    ENS.mkdir(parents=True, exist_ok=True)
    (ENS / "summary.json").write_text(json.dumps(dict(rule=LESION_RULE, rows=out), indent=1))
    print(f"wrote {ENS / 'summary.json'}")


# ---------------------------------------------------------------- validation
NICHE_RESULTS = Path("outputs/niche_model/results.json")              # scripts/run_niche_model.py
NICHE_COMPETITION = Path("outputs/niche_competition/human_2d_final")   # scripts/niche_competition.py
VALIDATION_DOC = Path("docs/validation.md")
FIT_COLONS, FIT_REPS = 1000, 4                                         # fitgrowth's defaults


def fast_readouts(fit: dict) -> dict:
    """A fit's fitted read-outs (TARGET_KEYS), size mix and growth, recomputed exactly as
    fitgrowth's second stage scored them: fast size model, the same seeds and colons, and
    lesions drawn at the grid's largest initiation multiplier, then thinned."""
    mults = tuple(sorted({fit["multiplier"], max(GRID["multiplier"])}))
    job = ((fit["factor"], fit["sigma"], fit["saturation"], fit["arrest"]), mults, (fit["hist_beta"],),
           (fit["hist_rate"],), FIT_COLONS, tuple(STAGE_SEEDS[1] + k for k in range(FIT_REPS)), False)
    return next(r for r in _fit_setting(job) if r["multiplier"] == fit["multiplier"])


def validate(args) -> None:
    """One table: whether the representative fits explain normal crypt dynamics, adenoma
    prevalence, histology and growth, adenoma genetics, and the cancer incidence predicted
    without fitting. Every row says what the number was used for. Assembled from tracked
    configs and the outputs of run_niche_model.py, niche_competition.py, genetics and
    incidence-summary; the fitted read-outs are recomputed (fast_readouts, cached in
    outputs/hybrid/validation). Writes docs/validation.md and outputs/hybrid/validation.json."""
    from scripts.niche_competition import PUBLISHED_PR, bootstrap_pr
    d = json.loads(FITS.read_text())
    fits, reps = d["fits"], d["representatives"]
    groups = growth_groups(fits, reps)
    head = {f: h for h, fs in groups.items() for f in fs}
    cal = json.loads(GENETICS.read_text())["fits"]
    cache = OUT / "validation"
    cache.mkdir(parents=True, exist_ok=True)
    cached = {f: json.loads((cache / f"fast_{f}.json").read_text())
              for f in reps if (cache / f"fast_{f}.json").exists() and not args.refresh}
    todo = [f for f in reps if f not in cached or cached[f]["fit"] != fits[f]]
    if todo:
        import multiprocessing
        from concurrent.futures import ProcessPoolExecutor
        print(f"fast model for {', '.join(todo)} ...", flush=True)
        # spawn, not fork: the parent has numba threads, and forking those can deadlock
        with ProcessPoolExecutor(len(todo), mp_context=multiprocessing.get_context("spawn")) as ex:
            for f, r in zip(todo, ex.map(fast_readouts, [fits[f] for f in todo])):
                cached[f] = dict(fit=fits[f], readouts=r)
                (cache / f"fast_{f}.json").write_text(json.dumps(cached[f], indent=1))
    fast = {f: cached[f]["readouts"] for f in reps}
    gen, inc, legacy = {}, {}, dict(genetics=[], incidence=[])
    for f in reps:
        M, C = cal[f]["adenoma_mutation_factor"], cal[f]["adenoma_loh_factor"]
        gen[f] = json.loads((OUT / "genetics" / f"sweep_{head[f]}" / f"M{M:g}_C{C:g}.json").read_text())
        inc[f] = json.loads((OUT / "incidence" / "ensemble" / f"{head[f]}.json").read_text())
        hfit = growth_fit(head[f])
        config = run_config(hfit, lesion_params(hfit, M, C))
        for k, rec in (("genetics", gen[f]), ("incidence", inc[f])):
            if rec.get("config") != config:
                legacy[k].append(f)
    niche = json.loads(NICHE_RESULTS.read_text())
    pr = {g: bootstrap_pr([t for p in sorted((NICHE_COMPETITION / g).glob("seed*.json"))
                           for t in json.loads(p.read_text())["trials"]]) for g in ("APC", "KRAS", "TP53", "WT")}
    per_colon = initiation_ages()[1]

    pct = lambda x: f"{100 * x:.1f} %"                                      # noqa: E731
    out_of = lambda x, lo, hi: not lo <= x <= hi                             # noqa: E731
    mark = lambda bad: " †" if bad else ""                                   # noqa: E731
    rows, outside = [], {f: {} for f in reps}

    def add(block, name, data, role, cells, values=None, shared=False):
        if shared:
            cells = {f: (cells if f == reps[0] else "″") for f in reps}
        rows.append(dict(block=block, name=name, data=data, role=role, cells=cells, values=values))

    def count(f, role, bad):
        n, k = outside[f].get(role, (0, 0))
        outside[f][role] = (n + 1, k + int(bad))

    P = "Fit parameters"
    add(P, "Growth factor, spread, saturation (crypts)", "", "fitted",
        {f: f"{fits[f]['factor']:g}, {fits[f]['sigma']:g}, {fits[f]['saturation']:,.0f}" for f in reps})
    add(P, "Initiation multiplier, arrest per year", "", "fitted",
        {f: f"×{fits[f]['multiplier']:g}, {fits[f]['arrest']:g}" for f in reps})
    add(P, "Histology rate at 6 mm per year, size exponent β", "", "fitted",
        {f: f"{fits[f]['hist_rate']:g}, {fits[f]['hist_beta']:g}" for f in reps})
    add(P, "Accepted at histology scale (Δloss)", "×1 primary; ×0.5, ×2 bracket pathologist variation", "fitted",
        {f: ", ".join(f"×{float(s):g} ({v['delta']:.1f})" for s, v in fits[f]["hist_scales"].items()) for f in reps})
    add(P, "Inside-adenoma mutation factor M, 18q LOH factor C", "", "calibrated",
        {f: f"{cal[f]['adenoma_mutation_factor']:g}, {cal[f]['adenoma_loh_factor']:g}" for f in reps})

    N = "Normal crypts (shared by every fit)"
    p0 = NicheModelParams()
    add(N, "Functional stem cells per crypt", "7 (5–10), Nicholson 2018", "input", f"{p0.n_stem}", shared=True)
    add(N, "Stem-cell replacement λ per year", "1.3 (0.65–2.7), Nicholson 2018", "input",
        f"{p0.replacement_per_year:g}", shared=True)
    ring = niche["ring"]
    add(N, "Neutral monoclonal conversion: median, 90 % (years)", "6.3, 13, Nicholson 2018",
        "check", f"{ring['median']:.1f}, {ring['q90']:.1f}", shared=True,
        values=dict(median=ring["median"], q90=ring["q90"]))
    for g, label in (("APC", "APC⁻/⁻"), ("KRAS", "KRAS*"), ("TP53", "TP53⁻/⁻")):
        pub = PUBLISHED_PR[g]
        data = f"{pub[0]:.2f}" + (f" ({pub[1]:.2f}–{pub[2]:.2f})" if pub[1] else "") + \
            (", mouse, Vermeulen 2013" if g != "TP53" else ", p53 R172H (not a loss), Vermeulen 2013")
        add(N, f"Replacement bias P_R, {label} (agent model; wild type {pr['WT'][0]:.2f})", data,
            "calibrated" if g != "TP53" else "check",
            f"{pr[g][0]:.2f} [{pr[g][1]:.2f}–{pr[g][2]:.2f}]", shared=True, values=dict(zip(("pr", "lo", "hi"), pr[g])))
    add(N, "Crypt fission per year (KRAS crypts)", "0.7 % (≈ 10×), Nicholson 2018; Baker 2014",
        "input", f"{100 * p0.fission_per_year:.1f} % ({p0.kras_fission_factor:g}×)", shared=True)
    at50 = next(r for r in niche["ageing"]["rows"] if r["age"] == 50)
    add(N, "Crypts with a fixed driver hit at 50 (APC, KRAS, TP53, SMAD4)",
        "≈ 1 % with any probable driver, Lee-Six 2019 (upper bound)", "check",
        f"{100 * at50['driver_fraction']:.2f} %{mark(at50['driver_fraction'] > 0.01)}", shared=True,
        values=dict(fraction=at50["driver_fraction"]))

    A = "Adenomas (fast model, fitgrowth stage-2 seeds)"
    add(A, "Lesions initiated per colon by 80", "—", "reported",
        {f: f"{fits[f]['multiplier'] * per_colon:.0f}" for f in reps})
    tol = lambda t: 0.3 * t + 0.005                                          # noqa: E731
    labels = {**{f"advanced_{a}": f"Clinical advanced adenoma at {a}" for a in DATA_ADV},
              **{f"any_{a}": f"Any adenoma (≥ 2 mm) at {a}" for a in DATA_ANY},
              "hist_le5mm": "Advanced histology, largest adenoma ≤ 5 mm",
              "hist_6to9mm": "Advanced histology, largest adenoma 6–9 mm",
              "hist_ge10mm": "Advanced histology, largest adenoma ≥ 10 mm"}
    sources = {"advanced_45": "Korean, Israeli, US cohorts", "advanced_55": "Ferlitsch 2011; Bavaria 2011",
               "advanced_65": "Bavaria 2011", "advanced_75": "Bavaria 2011", "any_45": "screening cohorts",
               "any_55": "screening cohorts"}
    scale = {f: min(float(s) for s in fits[f]["hist_scales"]) if "1.0" not in fits[f]["hist_scales"] else 1.0
             for f in reps}                     # the histology targets the fit was accepted at
    for k, t1 in zip(TARGET_KEYS, TARGETS):
        hist = k.startswith("hist_")
        cells = {}
        for f in reps:
            t = t1 * scale[f] if hist else t1
            bad = out_of(fast[f][k], t - tol(t), t + tol(t))
            count(f, "fitted", bad)
            cells[f] = pct(fast[f][k]) + mark(bad)
        data = f"{pct(t1)} ± {pct(tol(t1))}, " + ("Lieberman 2008 (×1; † against the fit's scale)" if hist
                                                   else sources[k])
        add(A, labels[k], data, "fitted", cells, values={f: fast[f][k] for f in reps})
    add(A, "Misfit (sum of squared tolerances, 9 targets): at the fit's scale; at ×1",
        "fits: within Δ 4 of the best at that scale", "fitted",
        {f: f"{calibration_loss(fast[f], scale[f]):.1f}; {calibration_loss(fast[f], 1.0):.1f}" for f in reps},
        values={f: dict(own=calibration_loss(fast[f], scale[f]), primary=calibration_loss(fast[f], 1.0))
                for f in reps})
    add(A, "Size mix at 57: ≤ 5 / 6–9 / ≥ 10 mm", "polyps 75 / 18 / 7 %, Tsai 2011 (not adenoma-only)",
        "reported", {f: " / ".join(f"{100 * fast[f][f'size_{c}']:.0f}" for c in SIZE_CLASSES) + " %" for f in reps})
    cells = {}
    for f in reps:
        lo, hi = fast[f]["grew_ci"]
        bad = hi < GROWTH_BAND[0] or lo > GROWTH_BAND[1]
        count(f, "filter", bad)
        cells[f] = f"{pct(fast[f]['grew'])} [{100 * lo:.0f}–{100 * hi:.0f}]{mark(bad)}"
    add(A, "6–9 mm adenomas growing over 2.3 years (95 % CI)",
        f"{100 * GROWTH_BAND[0]:.0f}–{100 * GROWTH_BAND[1]:.0f} %, Pickhardt 2013 (band)", "filter", cells,
        values={f: fast[f]["grew"] for f in reps})

    stale = lambda k: (f" — LEGACY for {', '.join(legacy[k])}: made under an earlier lesion rule or "  # noqa: E731
                       "configuration, regenerate before use") if legacy[k] else ""
    G = "Adenoma genetics (crypt-level lesions, 300 colons; adenomas pooled at 55, 65, 75)" + stale("genetics")
    same = lambda f, s: "= " + head[f] if head[f] != f else s                 # noqa: E731
    add(G, "KRAS in ≥ 10 % of cells: < 1 cm / ≥ 1 cm", "≈ 0.2 / 0.55, Vogelstein 1988; 2012 series",
        "calibrated", {f: same(f, f"{gen[f]['kras_lt10mm']:.2f} / {gen[f]['kras_ge10mm']:.2f}") for f in reps})
    cells = {}
    for f in reps:
        g = gen[f]
        nl, ng = g["adenomas_lt10mm"], g["adenomas_ge10mm"]
        pooled = (g["smad4_lt10mm"] * nl + g["smad4_ge10mm"] * ng) / (nl + ng)
        target = (DATA_GENETICS["smad4_lt10mm"] * nl + DATA_GENETICS["smad4_ge10mm"] * ng) / (nl + ng)
        cells[f] = same(f, f"{g['smad4_lt10mm']:.2f} / {g['smad4_ge10mm']:.2f} (pooled {pooled:.2f}, target {target:.2f})")
    add(G, "SMAD4 hit: < 1 cm / ≥ 1 cm", "18q loss 0.12 / 0.47, Vogelstein 1988", "calibrated", cells)
    add(G, "TP53 hit: < 1 cm / ≥ 1 cm", "17p loss rare in adenomas, Vogelstein 1988", "calibrated",
        {f: same(f, f"{gen[f]['tp53_lt10mm']:.2f} / {gen[f]['tp53_ge10mm']:.2f}") for f in reps})

    K = "Colorectal cancer (crypt-level lesions to 85, 3,000 people; nothing fitted)" + stale("incidence")
    for lo, hi in SEER_BANDS:
        band = f"{lo}-{hi - 1}"
        s = inc[reps[0]]["by_sojourn"]["2.0"][band]
        cells, vals = {}, {}
        for f in reps:
            r2, r3 = (inc[f]["by_sojourn"][m][band] for m in ("2.0", "3.0"))
            bad = all(out_of(r["model"], s["seer_low"], s["seer_high"]) for r in (r2, r3))
            count(f, "predicted", bad)
            vals[f] = dict(sojourn2=r2["model"], sojourn3=r3["model"], cases2=r2["cases"])
            cells[f] = same(f, f"{r2['model']:.0f} / {r3['model']:.0f} [{r2['cases']}]{mark(bad)}")
        add(K, f"Incidence per 100,000 per year, {lo}–{hi - 1}: sojourn 2 y / 3 y [cases]",
            f"{s['seer']:g} ({s['seer_low']:g}–{s['seer_high']:g}), SEER 1975–79", "predicted", cells, values=vals)
    add(K, "Diagnosed by 80 (sojourn 2 y)", "—", "reported",
        {f: same(f, pct(inc[f]["by_sojourn"]["2.0"]["cumulative_by_80"])) for f in reps})

    add("Summary", "Outside tolerance (†): fitted / growth filter / predicted", "", "",
        {f: " / ".join(f"{outside[f][r][1]} of {outside[f][r][0]}" for r in ("fitted", "filter", "predicted"))
         for f in reps})
    from tumorsim.niche_model import LESION_RULE
    summary_path, ens = ENS / "summary.json", None
    if summary_path.exists():
        summary = json.loads(summary_path.read_text())
        rule, summary = (1, summary) if isinstance(summary, list) else (summary["rule"], summary["rows"])
        ens = ensemble_validation(summary, fits)
        ens["legacy_rule"] = rule if rule != LESION_RULE else None
    _write_validation(rows, reps, groups, ens)
    (OUT / "validation.json").write_text(json.dumps(dict(rows=rows, outside=outside, legacy=legacy,
                                                         ensemble=ens and ens["by_M"],
                                                         ensemble_legacy_rule=ens and ens["legacy_rule"]), indent=1))
    print(f"wrote {VALIDATION_DOC} and {OUT / 'validation.json'}")


def band_outside(by_sojourn: dict, band: str) -> bool:
    """Outside SEER's tolerance at both sojourn means, as in the main table."""
    return all(not r["seer_low"] <= r["model"] <= r["seer_high"]
               for r in (by_sojourn[str(m)][band] for m in SOJOURN_MEANS))


def ensemble_validation(summary: list[dict], fits: dict) -> dict:
    """The whole growth ensemble at each M from ensemble-summary: per M, how many growth
    settings (and fits) keep TP53 rare and match SEER in every band, with the spread of
    KRAS and incidence over the admissible ones; and one row per growth setting and M."""
    bands = [f"{lo}-{hi - 1}" for lo, hi in SEER_BANDS]
    by_M = {}
    for M in sorted({r["M"] for r in summary}):
        rs = [r for r in summary if r["M"] == M]
        adm = [r for r in rs if r.get("admissible") and "by_sojourn" in r]
        ok = [r for r in adm if not any(band_outside(r["by_sojourn"], b) for b in bands)]
        ok50 = [r for r in adm if not any(band_outside(r["by_sojourn"], b) for b in bands[1:])]
        by_M[M] = dict(settings=len(rs), fits=sum(len(r["fits"]) for r in rs),
                       admissible=(len(adm), sum(len(r["fits"]) for r in adm)),
                       all_bands=(len(ok), sum(len(r["fits"]) for r in ok)),
                       from_50=(len(ok50), sum(len(r["fits"]) for r in ok50)),
                       band_ok={b: sum(not band_outside(r["by_sojourn"], b) for r in adm) for b in bands},
                       kras_ge10mm=[r["kras_ge10mm"] for r in adm],
                       incidence={b: [r["by_sojourn"]["2.0"][b]["model"] for r in adm] for b in bands},
                       C=[r["C"] for r in rs if r["C"] is not None])
    rng = lambda xs, f="{:.0f}": f"{f.format(np.median(xs))} [{f.format(min(xs))}–{f.format(max(xs))}]" if xs else "—"  # noqa: E731
    Ms = list(by_M)
    head = "| | Data | " + " | ".join(f"M = {M:g}" for M in Ms) + " |"
    seer = {f"{lo}-{hi - 1}": v for (lo, hi), v in SEER_BANDS.items()}
    lines = [head, "|---" * (2 + len(Ms)) + "|",
             "| Growth settings (fits) | |" + "".join(f" {v['settings']} ({v['fits']}) |" for v in by_M.values()),
             "| 18q LOH factor C: median [range] | SMAD4 18q loss 0.12 / 0.47 | "
             + " | ".join(rng(v["C"], "{:g}") for v in by_M.values()) + " |",
             "| TP53 rare (pooled ≤ 0.10): settings (fits) | 17p loss rare in adenomas | "
             + " | ".join(f"{v['admissible'][0]} ({v['admissible'][1]})" for v in by_M.values()) + " |",
             "| KRAS in ≥ 1 cm adenomas: median [range] | ≈ 0.55 | "
             + " | ".join(rng(v["kras_ge10mm"], "{:.2f}") for v in by_M.values()) + " |"]
    for b in bands:
        s = seer[b]
        lines.append(f"| Incidence {b.replace('-', '–')} (sojourn 2 y): median [range]; settings within | "
                     f"{s[0]:g} ({s[1]:g}–{s[2]:g}), SEER | "
                     + " | ".join(f"{rng(v['incidence'][b])}; {v['band_ok'][b]} of {v['admissible'][0]}"
                                  for v in by_M.values()) + " |")
    lines.append("| Within SEER in all four bands: settings (fits) | | "
                 + " | ".join(f"**{v['all_bands'][0]} ({v['all_bands'][1]})**" for v in by_M.values()) + " |")
    lines.append("| Within SEER at 50–84 (20–49 has few cases): settings (fits) | | "
                 + " | ".join(f"**{v['from_50'][0]} ({v['from_50'][1]})**" for v in by_M.values()) + " |")

    per = ["| Growth (factor, σ, saturation, ×initiation, arrest) | Fits | M | C | KRAS < 1 / ≥ 1 cm | TP53 | "
           + " | ".join(b.replace("-", "–") for b in bands) + " | People |",
           "|---" * (6 + len(bands) + 1) + "|"]
    for r in summary:
        f = fits[r["head"]]
        first = r["M"] == min(x["M"] for x in summary if x["head"] == r["head"])
        growth = (f"{r['head']}: {f['factor']:g}, {f['sigma']:g}, {f['saturation']:,.0f}, ×{f['multiplier']:g}, "
                  f"{f['arrest']:g}") if first else ""
        n = str(len(r["fits"])) if first else ""
        if r["C"] is None:
            per.append(f"| {growth} | {n} | {r['M']:g} | … | | | " + " | " * len(bands) + " |")
            continue
        tp53 = f"{r['tp53_pooled']:.2f}" + ("" if r["admissible"] else " (not rare)")
        inc = (" | ".join(f"{r['by_sojourn']['2.0'][b]['model']:.0f}{' †' if band_outside(r['by_sojourn'], b) else ''}"
                          for b in bands) + f" | {r['people']:,}") if "by_sojourn" in r else " | ".join("—" for _ in bands) + " | —"
        per.append(f"| {growth} | {n} | {r['M']:g} | {r['C']:g} | {r['kras_lt10mm']:.2f} / {r['kras_ge10mm']:.2f} "
                   f"| {tp53} | {inc} |")
    return dict(by_M=by_M, lines=lines, per_setting=per)


ROLES = {"input": "taken from the literature, not fitted",
         "calibrated": "set to match these data (agent model, or the inside-adenoma factors M and C)",
         "fitted": "the growth ensemble was fitted to these data (fitgrowth)",
         "filter": "used only to reject fits whose 95 % interval misses the band",
         "check": "not used to set anything; compared afterwards",
         "predicted": "not used to set any parameter, but used afterwards to compare M values and growth settings, so not independent of those choices",
         "reported": "no matching data, shown for completeness"}


def _write_validation(rows: list[dict], reps: list[str], groups: dict, ens: dict | None = None) -> None:
    head = "| Observable | Data | Role | " + " | ".join(reps) + " |"
    lines = ["# Validation table", "",
             "Generated by `python -m scripts.run_hybrid validate`; do not edit by hand. Whether the",
             "representative fits of `configs/lesion_fits.json` explain normal crypt dynamics,",
             "adenoma prevalence, histology and growth, adenoma genetics and colorectal cancer",
             "incidence, with what each number was used for. Discussion:",
             "[human_calibration.md](human_calibration.md#validation-across-scales).", "",
             "Roles: " + "; ".join(f"**{k}**, {v}" for k, v in ROLES.items()) + ".",
             "† outside the tolerance in the Data column (fitted rows: ± 0.3 × target + 0.5 points,",
             "the fit's assumed tolerance, with histology targets at the scale the fit was accepted",
             "at; growth: the 95 % interval misses the band; incidence: outside SEER's tolerance at",
             "both sojourn means; drivers at 50: above the bound). ″ = the same for every fit. "
             + "; ".join(f"{', '.join(fs[1:])} share {h}'s growth, so their drivers and incidence are {h}'s"
                         for h, fs in groups.items() if len(fs) > 1) + ".", ""]
    block = None
    for r in rows:
        if r["block"] != block:
            block = r["block"]
            lines += ["", f"**{block}**", "", head, "|---" * (3 + len(reps)) + "|"]
        lines.append(f"| {r['name']} | {r['data']} | {r['role']} | "
                     + " | ".join(r["cells"][f] for f in reps) + " |")
    lines += ["", "Sources of the model values (regenerate them, then rerun `validate`):",
              "* normal crypts: `python -m scripts.run_niche_model`, `python -m scripts.niche_competition`"
              " (human_2d_final);",
              "* adenomas: recomputed here with the fast size model at fitgrowth's second-stage seeds;",
              "* genetics: `run_hybrid genetics --fit <id> --colons 300 --mutation-factor M --loh-factor C"
              " --tag sweep_<id>/M<M>_C<C>`;",
              "* incidence: `run_hybrid incidence --fit <id> --colons 500 --seed 10<k> --tag"
              " ensemble/<id>/<id>_s<k>` for k = 1–6, then `incidence-summary --tag ensemble/<id> --figure none`.", ""]
    if ens:
        lines += ["## The whole growth ensemble", ""]
        if ens.get("legacy_rule") is not None:
            from tumorsim.niche_model import LESION_RULE
            lines += [f"**Legacy: every number in this section was made under lesion rule {ens['legacy_rule']},",
                      f"not the current rule {LESION_RULE}; rerun `run_hybrid ensemble` and `ensemble-summary`",
                      "before drawing conclusions from it.**", ""]
        lines += ["Every fit in `configs/lesion_fits.json`, grouped by growth setting (fits that differ",
                  "only in histology share drivers and incidence), at three inside-adenoma mutation",
                  "factors M. At each M, C is set from the SMAD4 data alone (ladder search, 300 colons,",
                  "seed 7); an M is ruled out for a setting if TP53 loss is then not rare in adenomas;",
                  "incidence is predicted for the rest (1,500 people; 3,000 where the representative",
                  "runs were reused) and never used to set anything. † as above: outside SEER's",
                  "tolerance at both sojourn means.", ""] + ens["lines"] + \
                 ["", "**Per growth setting** (incidence per 100,000 per year, sojourn 2 y)", ""] + \
                 ens["per_setting"] + \
                 ["", "Source: `run_hybrid ensemble` (resumable; about a day on 11 workers), then"
                  " `run_hybrid ensemble-summary`.", ""]
    VALIDATION_DOC.write_text("\n".join(lines))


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
# 2011, 180,904 screening colonoscopies); any adenoma 40s ≈ 12 %, 50s ≈ 18 %. Advanced is
# the clinical endpoint (Kolligs et al. 2011): ≥ 10 mm OR high-grade dysplasia OR villous /
# tubulovillous histology; the model computes it from size and its histology hazard.
DATA_ADV = {45: 0.02, 55: 0.045, 65: 0.078, 75: 0.095}
DATA_ANY = {45: 0.12, 55: 0.18}
# Advanced histology (villous / tubulovillous or high-grade dysplasia) by the size of a
# person's largest polyp (Lieberman et al. 2008, Gastroenterology 135:1100; 13,992
# average-risk screening colonoscopies, Table 3a). Among people with an adenoma, leaving
# out serrated lesions (another pathway) and cancers from numerators and denominators:
# 1–5 mm 45 / 1,862, 6–9 mm 62 / 794, ≥ 10 mm 249 / 737. The model reads the same thing
# per person, by largest adenoma, pooled over ages with the cohort's age bands.
HIST_CLASSES = {"le5mm": (ADENOMA, crypts(5.5)), "6to9mm": (crypts(5.5), ADVANCED),
                "ge10mm": (ADVANCED, np.inf)}
HIST_DATA = {"le5mm": 45 / 1862, "6to9mm": 62 / 794, "ge10mm": 249 / 737}
HIST_AGE_WEIGHTS = {45: 1075, 55: 6770, 65: 3877, 75: 1884 + 386}   # screened per age band
# Villous change is read inconsistently between pathologists (Tsai & Strum 2011 report
# advanced histology in 10 % of ≤ 5 mm and 27 % of 6–9 mm polyps; Butterly et al. 2006 in
# 1.7 % of ≤ 4 mm and 10.1 % of 5–10 mm adenomas), so the histology targets are also fitted
# at half and twice these values.
HIST_SCALES = (0.5, 1.0, 2.0)
TARGET_KEYS = ([f"advanced_{a}" for a in DATA_ADV] + [f"any_{a}" for a in DATA_ANY]
               + [f"hist_{k}" for k in HIST_DATA])
TARGETS = np.array(list(DATA_ADV.values()) + list(DATA_ANY.values()) + list(HIST_DATA.values()))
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
        name = (f"fit {fid}: factor {f['factor']:g}, init ×{f['multiplier']:g}, "
                f"arrest {f['arrest']:g}/y, histology {f['hist_rate']:g}/y")
        fits[name], ids[name] = (fit_params(f), f["multiplier"]), fid
    rates = {name: p.histology_rate_per_year for name, (p, _) in fits.items()}
    rates[next(iter(fits))] = 0.0                     # the one-rate curve: size only
    curves = {}
    for name, (p, mult) in fits.items():
        any_c, adv_c = [], []
        for rep_ in range(4):                         # 4 × 300 colons
            rng = np.random.default_rng(100 + rep_)
            C = 300
            start, colon = draw_lesions(C, mult, rng)
            S, E = lesion_sizes(start, ages, p, seed=200 + rep_,
                                exposure_exponents=[p.histology_size_exponent])
            prev = lambda m: np.bincount(colon[m], minlength=C).astype(bool).mean()   # noqa: E731
            any_c.append([prev(s >= ADENOMA) for s in S])
            adv = []
            for s, e in zip(S, E[:, 0]):              # clinical: ≥ 10 mm or advanced histology
                ad = s >= ADENOMA
                expo = np.bincount(colon[ad], weights=e[ad], minlength=C)
                big = np.bincount(colon[s >= ADVANCED], minlength=C) > 0
                adv.append(np.where(big, 1.0, -np.expm1(-rates[name] * expo)).mean())
            adv_c.append(adv)
        curves[name] = (np.mean(any_c, 0), np.mean(adv_c, 0))
    full = {name: json.loads((OUT / "lesions" / f"fit_{fid}.json").read_text())["by_age"]
            for name, fid in ids.items() if (OUT / "lesions" / f"fit_{fid}.json").exists()}

    ink, muted, grid = "#0b0b0b", "#52514e", "#e4e3df"
    blues = iter(("#2a78d6", "#0d3a73", "#7fb1ec", "#4a5fc1", "#1baf7a", "#b0479a"))
    colours = {name: ("#eb6834" if name.startswith("one") else next(blues)) for name in fits}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
    for ax, k, data, title in ((axes[0], 0, DATA_ANY, f"Any adenoma (≥ 2 mm, ≈ {ADENOMA} crypts)"),
                                (axes[1], 1, DATA_ADV, "Advanced adenoma (≥ 1 cm, high-grade dysplasia or villous)")):
        for name, c in curves.items():
            ax.plot(ages, 100 * c[k], color=colours[name], lw=2, label=f"model, {name}")
        key = "adenoma" if k == 0 else "advanced"
        for name, rows in full.items():
            ax.plot([r["age"] for r in rows], [100 * r[key] for r in rows], "s", color=colours[name],
                    mfc="white", ms=5, label=f"full simulation, fit {ids[name]}")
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
    axes[1].set_ylim(0, 20)      # the one-growth-rate curve (size only) runs off this scale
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
    for k in FIT_KEYS:
        le.add_argument(f"--{k.replace('_', '-')}", type=float, default=None, help="override the fitted value")
    le.add_argument("--fit", default="", help=f"fit id in {FITS} (default: its default fit)")
    le.add_argument("--tag", default="", help="write outputs/hybrid/lesions/<tag>.json")
    ge = sub.add_parser("genetics")
    ge.add_argument("--colons", type=int, default=300)
    ge.add_argument("--seed", type=int, default=7)
    ge.add_argument("--fit", default="")
    ge.add_argument("--ages", type=float, nargs="+", default=[55, 65, 75, 80])
    ge.add_argument("--mutation-factor", type=float, default=1.0)
    ge.add_argument("--loh-factor", type=float, default=0.0)
    ge.add_argument("--tag", default="")
    inc = sub.add_parser("incidence")
    inc.add_argument("--colons", type=int, default=3000)
    inc.add_argument("--seed", type=int, default=11)
    inc.add_argument("--fit", default="")
    inc.add_argument("--mutation-factor", type=float, default=None, help=f"default: from {GENETICS}")
    inc.add_argument("--loh-factor", type=float, default=None, help=f"default: from {GENETICS}")
    inc.add_argument("--tag", default="")
    isum = sub.add_parser("incidence-summary")
    isum.add_argument("--tag", required=True, help="folder under outputs/hybrid/incidence")
    isum.add_argument("--figure", default="docs/figures/crc_incidence.png",
                      help="where to draw the figure, or 'none' (other fits: don't overwrite the default's)")
    iens = sub.add_parser("incidence-ensemble")
    iens.add_argument("--summary", nargs="*", default=[],
                      help="FIT=TAG for pooled summaries not at ensemble/<fit>")
    iens.add_argument("--figure", default="docs/figures/crc_incidence_ensemble.png")
    ens = sub.add_parser("ensemble")
    ens.add_argument("--M", type=float, nargs="+", default=list(ENSEMBLE_M), help="mutation factors")
    ens.add_argument("--fits", nargs="*", default=[], help="growth-group heads (default: all)")
    ens.add_argument("--people", type=int, default=1500, help="people per incidence estimate")
    ens.add_argument("--colons", type=int, default=300, help="colons per incidence run")
    ens.add_argument("--workers", type=int, default=11)
    ens.add_argument("--min-free-gb", type=float, default=8.0, help="hold new runs below this free memory")
    ens.add_argument("--dry-run", action="store_true")
    kr = sub.add_parser("kras")
    kr.add_argument("--fit", default="")
    kr.add_argument("--q", type=float, nargs="+", default=list(KRAS_FIRST), help="KRAS-first fractions")
    kr.add_argument("--k", type=float, nargs="+", default=list(KRAS_LESION_FACTOR), help="lesion KRAS factors")
    kr.add_argument("--M", type=float, help="inside-adenoma mutation factor (default: tracked)")
    kr.add_argument("--C", type=float, help="18q LOH factor (default: tracked)")
    kr.add_argument("--colons", type=int, default=500)
    kr.add_argument("--seeds", type=int, nargs="+", default=[7, 8])
    kr.add_argument("--workers", type=int, default=11)
    ki = sub.add_parser("kras-incidence")
    ki.add_argument("--fit", default="")
    ki.add_argument("--q", type=float, required=True, help="KRAS-first fraction")
    ki.add_argument("--k", type=float, required=True, help="lesion KRAS factor")
    ki.add_argument("--M", type=float, help="inside-adenoma mutation factor (default: tracked)")
    ki.add_argument("--C", type=float, help="18q LOH factor (default: tracked)")
    ki.add_argument("--colons", type=int, default=500)
    ki.add_argument("--seeds", type=int, nargs="+", default=list(range(101, 107)))
    ki.add_argument("--workers", type=int, default=6)
    esum = sub.add_parser("ensemble-summary")
    esum.add_argument("--M", type=float, nargs="+", default=list(ENSEMBLE_M))
    val = sub.add_parser("validate")
    val.add_argument("--refresh", action="store_true", help="recompute the cached fast-model read-outs")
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
    fg.add_argument("--hist-scale", type=float, nargs="+", default=list(HIST_SCALES),
                    help="scales of the advanced-histology targets")
    fg.add_argument("--primary-scale", type=float, default=1.0,
                    help="histology scale whose best fit is the default")
    sub.add_parser("pool-initiations")
    args = ap.parse_args()
    {"colon": colon, "spatial": spatial, "lesions": lesions_cmd, "advanced": advanced,
     "summary": summary, "agecurve": agecurve, "fitgrowth": fitgrowth,
     "pool-initiations": pool_initiations, "genetics": genetics,
     "incidence": incidence, "incidence-summary": incidence_summary,
     "incidence-ensemble": incidence_ensemble, "validate": validate, "ensemble": ensemble,
     "ensemble-summary": ensemble_summary, "kras": kras_cmd,
     "kras-incidence": kras_incidence_cmd}[args.cmd](args)


if __name__ == "__main__":
    main()
