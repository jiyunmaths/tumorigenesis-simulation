"""Read-outs and tracked parameters of the hybrid fit (scripts/run_hybrid.py)."""
import numpy as np
import pytest

from scripts import run_hybrid as rh
from tumorsim.niche_model import NicheModelParams


def test_growth_thresholds_annualize_volume_change_linearly():
    """Pickhardt et al. annualize change against baseline (203 % over 16 months is 153 % a
    year), so a lesion gaining 30 % in crypts over 2.3 years (+48 % volume, 21 %/yr) grew."""
    def annual(r):
        return (r ** 1.5 - 1) / rh.FOLLOW_UP_Y
    assert annual(rh.GROW_RATIO) == pytest.approx(0.2)
    assert annual(rh.SHRINK_RATIO) == pytest.approx(-0.2)
    S = {rh.SCREEN_AGE: np.array([5000, 5000, 5000, 100]),
         rh.SCREEN_AGE + rh.FOLLOW_UP_Y: np.array([6500, 5000, 3000, 10_000])}
    assert rh.growth_counts(S) == (1, 1, 3)          # the 100-crypt lesion is not 6–9 mm


def test_wilson_interval_covers_the_proportion_and_narrows_with_n():
    lo, hi = rh.wilson(46, 100)
    assert lo < 0.46 < hi
    lo2, hi2 = rh.wilson(460, 1000)
    assert hi2 - lo2 < (hi - lo) / 2
    assert rh.wilson(0, 0) == (0.0, 1.0)


def test_thinning_lesions_gives_the_initiation_rate_of_a_smaller_multiplier():
    rng = np.random.default_rng(0)
    start, colon_of = rh.draw_lesions(4000, 2.0, rng)
    keep = rng.random(len(start)) < 0.25 / 2.0
    counts = np.bincount(colon_of[keep], minlength=4000)
    mean = 0.25 * rh.initiation_ages()[1]
    assert counts.mean() == pytest.approx(mean, rel=0.03)
    assert counts.var() == pytest.approx(mean, rel=0.1)       # still Poisson


def test_tracked_default_fit_is_complete_and_matches_the_model_defaults():
    """The default fit (with its initiation multiplier) lives in a tracked file, so runs do
    not depend on untracked outputs, and NicheModelParams defaults are that fit."""
    fit = rh.growth_fit()
    assert set(rh.FIT_KEYS) <= set(fit)
    p = NicheModelParams()
    assert (p.apc_fission_factor, p.apc_fission_sigma, p.lesion_saturation_crypts,
            p.lesion_arrest_per_year) == (fit["factor"], fit["sigma"], fit["saturation"], fit["arrest"])
    for fid in rh.json.loads(rh.FITS.read_text())["representatives"]:
        assert set(rh.FIT_KEYS) <= set(rh.growth_fit(fid))


def test_block_prevalence_averages_to_the_prevalence_over_all_colons():
    rng = np.random.default_rng(3)
    start, colon_of = rh.draw_lesions(500, 1.0, rng)
    S = {a: rng.integers(0, 3 * rh.ADVANCED, len(start)) for a in (45, 55, 65, 75)}
    S.update({rh.SCREEN_AGE: S[55], rh.SCREEN_AGE + rh.FOLLOW_UP_Y: S[55]})
    r = rh.size_and_growth(S, colon_of, 500)
    assert rh.block_prevalence(S, colon_of, 500).mean(0) == pytest.approx([r[k] for k in rh.TARGET_KEYS])


def test_bootstrap_measures_the_loss_of_averaged_prevalence():
    """Every block is off by one tolerance, up or down at random: each block's own loss is
    6, so per-block losses do not vary at all, but the loss of the averaged prevalence does
    (≈ 6·χ²₁/40, SD ≈ 0.2), and the bootstrap must see that."""
    tol = 0.3 * rh.TARGETS + 0.005
    rng = np.random.default_rng(0)
    blocks = rh.TARGETS + tol * rng.choice([-1, 1], (40, 6))
    assert np.std(rh.prevalence_loss(blocks)) < 1e-9
    boot = rh.bootstrap_delta(np.stack([blocks, np.tile(rh.TARGETS, (40, 1))]), 4.0)
    assert 0.1 < boot["loss_sd"][0] < 0.5
    assert boot["loss_sd"][1] < 1e-9 and boot["p_within"][1] == 1.0     # the exact fit


def test_size_share_scales_only_the_advanced_targets():
    t = rh.targets(0.31)
    n = len(rh.DATA_ADV)
    assert t[:n] == pytest.approx(0.31 * np.array(list(rh.DATA_ADV.values())))
    assert t[n:] == pytest.approx(list(rh.DATA_ANY.values()))
    r = dict(zip(rh.TARGET_KEYS, t))
    assert rh.prevalence_loss(r, 0.31) == pytest.approx(0.0)
    assert rh.prevalence_loss(r, 1.0) > 10


def test_fit_creates_its_output_directory_before_computing(tmp_path, monkeypatch):
    """A fresh checkout has no outputs/; the fit must not lose hours of work at the end."""
    monkeypatch.setattr(rh, "OUT", tmp_path / "absent" / "hybrid")
    args = rh.argparse.Namespace(out="sub/fit.json", save=False, size_share=[0.6], colons=40, reps=2,
                                 workers=1, primary_share=0.6,
                                 grid='{"factor": [30], "sigma": [0.5], "saturation": [30000], '
                                      '"multiplier": [0.25], "arrest": [0.1]}')
    rh.fitgrowth(args)
    assert (tmp_path / "absent" / "hybrid" / "sub" / "fit.json").stat().st_size > 0
