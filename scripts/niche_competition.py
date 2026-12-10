"""Single-cell niche competition, after Vermeulen et al. 2013 (Science 342:995) and
Snippert et al. 2014 (EMBO Rep 15:62).

    python -m scripts.niche_competition run --dim 2 --genotype KRAS --seeds 1-30
    python -m scripts.niche_competition analyse
    python -m scripts.niche_competition rates --dim 2      # divisions per niche cell

One stem cell per crypt (a niche slot chosen at random, the same slot for every genotype
at a given seed) is given a genotype; its clone is then followed until it fills the niche
(fixed) or leaves it (lost). Both are absorbing: nothing re-enters the niche from above.
"WT" labels an unmodified cell, the neutral control.

Two measures:
* fixation probability, per crypt (2D: 3 niche slots, 3D: 9);
* P_R, the probability that the clone wins a replacement at its boundary: each step in
  which its niche count rises is a win, each fall a loss, P_R = wins / (wins + losses).
  This is Vermeulen et al.'s bias parameter, which does not depend on niche size, so it
  can be set against their values from a 5-cell niche. Neutral competition gives 0.5.

New driver mutations are off (configs/no_mutation[_3d].yaml); angiogenesis and immunity
are on, as in the seeded controls. Seeded cells carry one burden unit per altered allele.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from tumorsim import genotype
from tumorsim.config import Config
from tumorsim.simulation import Simulation

OUT = Path("outputs/niche_competition")
GENOTYPES = {"WT": [], "APC+/-": [("APC", 1)], "APC": [("APC", 2)], "KRAS": [("KRAS", 1)],
             "TP53": [("TP53", 2)]}
CONFIG = {2: "configs/no_mutation.yaml", 3: "configs/no_mutation_3d.yaml"}
MAX_DAYS = {2: 60, 3: 120}       # after seeding
BURN_IN_DAYS = 7.0               # seed into tissue in homeostasis, not the initial layout
# Vermeulen et al. 2013, proximal small intestine (N = 5, λ = 0.1 per day); P_R with 95 % CI.
# TP53 there is the R172H missense allele in colon, not a loss; ours is a two-allele loss.
PUBLISHED_PR = {"WT": (0.50, 0.48, 0.52), "APC+/-": (0.62, 0.58, 0.66),
                "APC": (0.79, 0.75, 0.82), "KRAS": (0.78, 0.75, 0.81),
                "TP53": (0.48, None, None)}


def seed_cell(sim: Simulation, i: int, hits: list[tuple[str, int]]) -> None:
    """Give cell i these hits (gene, alleles altered) and the matching mutation burden."""
    before = int(sim.pop.alleles[i].sum())
    for gene, n in hits:
        g = genotype.GENE_INDEX[gene]
        for a in range(n):
            sim.pop.alleles[i, g, a] = True
    sim.pop.tmb[i] = int(sim.pop.alleles[i].sum()) - before
    sim._note_lineage(i)


def one_run(dim: int, name: str, seed: int, max_days: float, config: str | None = None,
            overrides: list[str] = ()) -> dict:
    cfg = Config.from_yaml(config or CONFIG[dim])
    cfg.mutation.mu = 0.0                             # no new driver mutations
    for item in overrides:                            # e.g. geometry.niche_replacement=-1
        path, _, value = item.partition("=")
        section, key = path.split(".")
        setattr(getattr(cfg, section), key, type(getattr(getattr(cfg, section), key))(value))
    sim = Simulation(cfg, seed=seed)
    sim.run(BURN_IN_DAYS * 24)                        # identical for every genotype
    pick = np.random.default_rng(10_000 + seed)       # same slots for every genotype
    trials = []
    next_clone = int(sim.pop.clone.max()) + 1
    for k, crypt in enumerate(sim.tissue.crypts):
        niche = crypt.base_slots
        slot = int(pick.choice(niche))
        i = int(sim.chains[k][slot])
        seed_cell(sim, i, GENOTYPES[name])
        # a fresh clone label: after the burn-in, niche neighbours can share the old one
        sim.pop.clone[i] = next_clone
        next_clone += 1
        trials.append(dict(crypt=k, slot=slot, clone=int(sim.pop.clone[i]), niche=niche,
                           count=1, wins=0, losses=0, outcome=None, day=None))
    open_trials = list(trials)
    steps_per_day = int(round(24 / cfg.simulation.dt))
    for step in range(int(max_days * steps_per_day)):
        sim.step()
        for tr in list(open_trials):
            occ = sim.chains[tr["crypt"]][tr["niche"]]
            live = occ[occ >= 0]
            n = int((sim.pop.clone[live] == tr["clone"]).sum())
            if n > tr["count"]:
                tr["wins"] += n - tr["count"]
            elif n < tr["count"]:
                tr["losses"] += tr["count"] - n
            tr["count"] = n
            if n == 0 or (n == len(tr["niche"]) and len(live) == n):
                tr["outcome"] = "lost" if n == 0 else "fixed"
                tr["day"] = round(sim.t / 24 - BURN_IN_DAYS, 3)   # days after seeding
                open_trials.remove(tr)
        if not open_trials:
            break
    for tr in trials:
        tr["niche"] = len(tr["niche"])
        tr["outcome"] = tr["outcome"] or "unresolved"
    return dict(dim=dim, genotype=name, seed=seed, config=config or CONFIG[dim],
                overrides=list(overrides),
                burn_in_days=BURN_IN_DAYS,
                days=round(sim.t / 24 - BURN_IN_DAYS, 3),
                niche_size=trials[0]["niche"], trials=trials)


def run(args) -> None:
    lo, _, hi = args.seeds.partition("-")
    out = OUT / (args.tag or f"{args.dim}d") / args.genotype.replace("/", "")
    out.mkdir(parents=True, exist_ok=True)
    for seed in range(int(lo), int(hi or lo) + 1):
        path = out / f"seed{seed}.json"
        if path.exists() and not args.overwrite:
            print(f"skip {path} (exists)")
            continue
        res = one_run(args.dim, args.genotype, seed, args.max_days or MAX_DAYS[args.dim],
                      args.config, args.set)
        path.write_text(json.dumps(res))
        k = [t["outcome"] for t in res["trials"]]
        print(f"{args.dim}D {args.genotype} seed {seed}: fixed {k.count('fixed')}, lost "
              f"{k.count('lost')}, unresolved {k.count('unresolved')} by day {res['days']}",
              flush=True)


# ---------------------------------------------------------------- analysis
def clopper_pearson(k: int, n: int) -> tuple[float, float]:
    lo = beta.ppf(0.025, k, n - k + 1) if k else 0.0
    hi = beta.ppf(0.975, k + 1, n - k) if k < n else 1.0
    return lo, hi


def bootstrap_pr(trials: list[dict], reps: int = 4000, rng=None) -> tuple[float, float, float]:
    """P_R pooled over trials, with a 95 % interval from resampling whole trials (events
    within a trial are not independent)."""
    rng = rng or np.random.default_rng(0)
    w = np.array([t["wins"] for t in trials], float)
    l = np.array([t["losses"] for t in trials], float)
    pr = w.sum() / max(w.sum() + l.sum(), 1)
    idx = rng.integers(0, len(trials), (reps, len(trials)))
    boot = w[idx].sum(1) / np.maximum(w[idx].sum(1) + l[idx].sum(1), 1)
    return float(pr), float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975))


def replacement_rate(trials: list[dict], run_days: float) -> float:
    """Implied replacement rate λ per stem cell per day: in Vermeulen et al.'s ring model a
    clone's size changes at 2λ per day (one boundary on each side), so λ ≈ events / 2 per
    day of follow-up while the clone was still competing."""
    events = sum(t["wins"] + t["losses"] for t in trials)
    days = sum(t["day"] if t["day"] is not None else run_days for t in trials)
    return events / (2 * days) if days else float("nan")


def ring_fixation(pr: float, n: int) -> float:
    """Fixation probability of one cell in Vermeulen et al.'s 1D ring model of n cells."""
    if abs(pr - 0.5) < 1e-12:
        return 1 / n
    r = (1 - pr) / pr
    return (1 - r) / (1 - r ** n)


def analyse(args) -> None:
    print("Single-cell niche competition (Vermeulen et al. 2013 design)")
    print("P_R = wins / (wins + losses) of the seeded clone at its niche boundary; 95 % CI by")
    print("resampling crypts. Fixation probability with an exact 95 % CI over crypts.")
    print("Published P_R: Vermeulen et al. 2013, mouse proximal small intestine, N = 5.\n")
    head = (f"{'':10}{'genotype':<9}{'crypts':>7}{'fixed':>7}{'lost':>6}{'open':>6}"
            f"{'P(fix) [95% CI]':>22}{'neutral 1/N':>12}{'P_R [95% CI]':>22}"
            f"{'published P_R':>20}{'ring model P(fix)':>19}{'λ /day':>8}")
    print(head)
    for tag in sorted(d.name for d in OUT.iterdir() if d.is_dir() and d.name != "logs"):
        for name in GENOTYPES:
            files = sorted((OUT / tag / name.replace("/", "")).glob("seed*.json"))
            if not files:
                continue
            runs = [json.loads(f.read_text()) for f in files]
            trials = [t for r in runs for t in r["trials"]]
            n = len(trials)
            fixed = sum(t["outcome"] == "fixed" for t in trials)
            lost = sum(t["outcome"] == "lost" for t in trials)
            lo, hi = clopper_pearson(fixed, fixed + lost)
            pr, plo, phi = bootstrap_pr(trials)
            pub = PUBLISHED_PR[name]
            pub_s = f"{pub[0]:.2f}" + (f" [{pub[1]:.2f}–{pub[2]:.2f}]" if pub[1] else "")
            N = runs[0]["niche_size"]
            p = fixed / max(fixed + lost, 1)
            print(f"{tag:<10}{name:<9}{n:>7}{fixed:>7}{lost:>6}{n - fixed - lost:>6}"
                  f"{f'{p:.2f} [{lo:.2f}–{hi:.2f}]':>22}{1 / N:>12.2f}"
                  f"{f'{pr:.2f} [{plo:.2f}–{phi:.2f}]':>22}{pub_s:>20}"
                  f"{ring_fixation(pr, N):>19.2f}"
                  f"{np.mean([replacement_rate(r['trials'], r['days']) for r in runs]):>8.2f}")
        print()
    print("'ring model P(fix)' is the fixation probability a 1D ring of N cells would give for")
    print("the measured P_R; agreement with the observed column says the ring model describes")
    print("this niche. Open = neither fixed nor lost by the end of the run (excluded from P(fix)).")
    print("λ: implied stem-cell replacement rate (ring model); published 0.1 per day (Vermeulen")
    print("et al. 2013, N = 5) and 0.25 per day (Snippert et al. 2014, N = 8), mouse small intestine.")


def rates(args) -> None:
    """Divisions per niche cell per day, and the share placed off the layer, with whole
    niches seeded: crypt 0 wild type, 1 APC⁻/⁻, 2 KRAS*, 3 APC⁻/⁻ + KRAS*."""
    arms = {0: [], 1: ["APC"], 2: ["KRAS"], 3: ["APC", "KRAS"], 4: ["TP53"]}
    cfg = Config.from_yaml(args.config or CONFIG[args.dim])
    cfg.mutation.mu = 0.0
    for item in args.set:
        path, _, value = item.partition("=")
        section, key = path.split(".")
        setattr(getattr(cfg, section), key, type(getattr(getattr(cfg, section), key))(value))
    if cfg.geometry.dim == 2:
        cfg.geometry.n_crypts = max(cfg.geometry.n_crypts, len(arms))
    for seed in (1, 2):
        sim = Simulation(cfg, seed=seed, initial_genotypes={k: g for k, g in arms.items() if g})
        sim.run(48)
        niche = {k: set(int(s) for s in sim.tissue.crypts[k].base_slots) for k in arms}
        div, off = dict.fromkeys(arms, 0), dict.fromkeys(arms, 0)
        divide, divide_free = sim._divide, sim._divide_free

        def in_niche(i):
            k = int(sim.pop.crypt[i])
            return k if k in niche and int(sim.pop.slot[i]) in niche[k] else None

        def counted_divide(i):
            if (k := in_niche(i)) is not None:
                div[k] += 1
            divide(i)

        def counted_free(i):
            if (k := in_niche(i)) is not None:
                off[k] += 1
            return divide_free(i)

        sim._divide, sim._divide_free = counted_divide, counted_free
        sim.run(args.days * 24)
        for k, g in arms.items():
            print(f"{args.dim}D seed {seed} {'+'.join(g) or 'WT':9s}: "
                  f"{div[k] / len(niche[k]) / args.days:.2f} divisions per niche cell per day, "
                  f"{off[k] / max(div[k], 1):.0%} placed off the layer")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--dim", type=int, choices=(2, 3), required=True)
    r.add_argument("--genotype", choices=list(GENOTYPES), required=True)
    r.add_argument("--seeds", default="1-10", help="e.g. 1-30")
    r.add_argument("--max-days", type=float, default=None)
    r.add_argument("--overwrite", action="store_true")
    r.add_argument("--config", default=None, help="YAML config (default: no_mutation[_3d])")
    r.add_argument("--tag", default=None, help="output folder name (default: 2d / 3d)")
    r.add_argument("--set", nargs="*", default=[], metavar="SECTION.KEY=VALUE",
                   help="override config values, e.g. geometry.niche_replacement=-1")
    sub.add_parser("analyse")
    ra = sub.add_parser("rates")
    ra.add_argument("--dim", type=int, choices=(2, 3), required=True)
    ra.add_argument("--days", type=float, default=10.0)
    ra.add_argument("--config", default=None)
    ra.add_argument("--set", nargs="*", default=[], metavar="SECTION.KEY=VALUE")
    args = ap.parse_args()
    {"run": run, "analyse": analyse, "rates": rates}[args.cmd](args)


if __name__ == "__main__":
    main()
