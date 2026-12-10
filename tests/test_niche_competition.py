"""The single-cell niche-competition experiment (scripts/niche_competition.py)."""
import numpy as np
import pytest

from scripts.niche_competition import bootstrap_pr, one_run, ring_fixation, seed_cell
from tumorsim import genotype
from tumorsim.config import Config
from tumorsim.simulation import Simulation


def test_ring_fixation_matches_neutral_and_published_kras():
    assert ring_fixation(0.5, 5) == pytest.approx(0.2)
    assert ring_fixation(0.5, 9) == pytest.approx(1 / 9)
    # Vermeulen et al. 2013: P_R = 0.78 in a 5-cell ring gives about 70 % fixation
    assert ring_fixation(0.78, 5) == pytest.approx(0.72, abs=0.01)


def test_seed_cell_sets_alleles_and_burden():
    sim = Simulation(Config(), seed=0)
    i = int(sim.chains[0][sim.tissue.crypts[0].base_slots[0]])
    seed_cell(sim, i, [("APC", 1)])
    g = genotype.GENE_INDEX["APC"]
    assert sim.pop.alleles[i, g].tolist() == [True, False] and sim.pop.tmb[i] == 1
    assert genotype.tsg_function(sim.pop.alleles[i:i + 1], "APC")[0] > 0   # one hit: still works


def test_bootstrap_pr_pools_events_over_trials():
    trials = [dict(wins=3, losses=1), dict(wins=1, losses=3)]
    pr, lo, hi = bootstrap_pr(trials, reps=500)
    assert pr == pytest.approx(0.5) and lo <= 0.5 <= hi


def test_short_run_tracks_one_clone_per_crypt():
    res = one_run(2, "KRAS", seed=3, max_days=0.5)
    assert len(res["trials"]) == 8 and res["niche_size"] == 3
    for t in res["trials"]:
        assert t["outcome"] in ("fixed", "lost", "unresolved")
        if t["outcome"] == "lost":
            assert t["count"] == 0 and t["losses"] >= t["wins"] + 1
