"""Read-outs and tracked parameters of the hybrid fit (scripts/run_hybrid.py)."""
import json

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
            p.lesion_arrest_per_year, p.histology_rate_per_year, p.histology_size_exponent) == (
        fit["factor"], fit["sigma"], fit["saturation"], fit["arrest"], fit["hist_rate"], fit["hist_beta"])
    for fid in rh.json.loads(rh.FITS.read_text())["representatives"]:
        assert set(rh.FIT_KEYS) <= set(rh.growth_fit(fid))


def test_block_values_give_the_clinical_endpoint_and_histology_by_largest_adenoma():
    """Ten colons: colon 0 has one 3 mm adenoma with exposure x, colon 1 one ≥ 10 mm
    adenoma with exposure y, the rest nothing. Clinical advanced counts colon 1 for sure and
    colon 0 with probability 1 − exp(−r·x); histology is read by largest adenoma."""
    colons, r, x, y = 10, 0.05, 2.0, 6.0
    colon_of = np.array([0, 1])
    sizes = np.array([rh.crypts(3), rh.ADVANCED + 1])
    ages = set(rh.DATA_ADV) | set(rh.DATA_ANY) | set(rh.HIST_AGE_WEIGHTS)
    S = {a: sizes for a in ages}
    E = {a: np.array([x, y]) for a in ages}
    v = rh.block_values(S, E, colon_of, colons, [r]).mean(0)[0]
    out = dict(zip(rh.TARGET_KEYS, rh.readout(v)))
    p0, p1 = -np.expm1(-r * x), -np.expm1(-r * y)
    for a in rh.DATA_ADV:
        assert out[f"advanced_{a}"] == pytest.approx((p0 + 1) / colons)
    for a in rh.DATA_ANY:
        assert out[f"any_{a}"] == pytest.approx(2 / colons)
    assert out["hist_le5mm"] == pytest.approx(p0)
    assert out["hist_ge10mm"] == pytest.approx(p1)
    assert out["hist_6to9mm"] == 0


def test_bootstrap_measures_the_loss_of_averaged_readouts():
    """Every block's prevalences are off by one tolerance, up or down at random (histology
    exact): each block's own loss is 6, so per-block losses do not vary at all, but the loss
    of the averaged read-outs does (≈ 6·χ²₁/40, SD ≈ 0.2), and the bootstrap must see that."""
    t = rh.TARGETS[:rh.N_PREV]
    tol = 0.3 * t + 0.005
    rng = np.random.default_rng(0)
    nh = len(rh.HIST_DATA)
    hist = np.tile(np.concatenate([rh.TARGETS[rh.N_PREV:], np.ones(nh)]), (40, 1))
    noisy = np.hstack([t + tol * rng.choice([-1, 1], (40, rh.N_PREV)), hist])
    exact = np.hstack([np.tile(t, (40, 1)), hist])
    assert np.std(rh.calibration_loss(rh.readout(noisy))) < 1e-9
    boot = rh.bootstrap_delta(np.stack([noisy, exact]), 4.0)
    assert 0.1 < boot["loss_sd"][0] < 0.5
    assert boot["loss_sd"][1] < 1e-9 and boot["p_within"][1] == 1.0     # the exact fit


def test_histology_scale_changes_only_the_histology_targets():
    t = rh.targets(2.0)
    assert t[:rh.N_PREV] == pytest.approx(rh.TARGETS[:rh.N_PREV])
    assert t[rh.N_PREV:] == pytest.approx(2 * rh.TARGETS[rh.N_PREV:])
    r = dict(zip(rh.TARGET_KEYS, t))
    assert rh.calibration_loss(r, 2.0) == pytest.approx(0.0)
    assert rh.calibration_loss(r, 1.0) > 10


def test_fit_creates_its_output_directory_before_computing(tmp_path, monkeypatch):
    """A fresh checkout has no outputs/; the fit must not lose hours of work at the end."""
    monkeypatch.setattr(rh, "OUT", tmp_path / "absent" / "hybrid")
    args = rh.argparse.Namespace(out="sub/fit.json", save=False, hist_scale=[1.0], colons=40, reps=2,
                                 workers=1, primary_scale=1.0,
                                 grid='{"factor": [30], "sigma": [0.5], "saturation": [30000], '
                                      '"multiplier": [0.25], "arrest": [0.1], "hist_rate": [0.01], '
                                      '"hist_beta": [1.0]}')
    rh.fitgrowth(args)
    assert (tmp_path / "absent" / "hybrid" / "sub" / "fit.json").stat().st_size > 0


def test_incidence_counts_cases_per_cancer_free_person_year():
    """1,000 people, 10 invaded at 60 with no sojourn spread to speak of: 10 cases in the
    60s band over ≈ 10,000 − 10·(70 − dx) person-years, none elsewhere."""
    first = np.full(1000, np.inf)
    first[:10] = 60.0
    r = rh.incidence_rates(first, 1000, 2.0, np.random.default_rng(0))
    assert r["60-69"]["cases"] == 10 and r["50-59"]["cases"] == 0 and r["70-84"]["cases"] == 0
    assert 99 < r["60-69"]["model"] < 102
    assert r["cumulative_by_80"] == pytest.approx(0.01)


def test_adenoma_genetics_calibration_is_tracked_for_the_default_fit():
    cal = rh.json.loads(rh.GENETICS.read_text())["fits"]
    default = rh.json.loads(rh.FITS.read_text())["default"]
    assert {"adenoma_mutation_factor", "adenoma_loh_factor"} <= set(cal[default])


def test_every_representative_has_tracked_adenoma_factors_shared_within_its_growth():
    """validate reads drivers and incidence once per growth group, under its first fit, so
    fits that share growth must share the inside-adenoma factors too."""
    d = rh.json.loads(rh.FITS.read_text())
    cal = rh.json.loads(rh.GENETICS.read_text())["fits"]
    groups = rh.growth_groups(d["fits"], d["representatives"])
    assert groups["E01"] == ["E01", "E16", "E20"]          # differ only in histology
    assert sum(len(fs) for fs in groups.values()) == len(d["representatives"])
    for head, fs in groups.items():
        assert all(cal[f] == cal[head] for f in fs)


def test_loh_search_steps_toward_the_target_and_stops_when_bracketed():
    assert rh.next_loh({}, 30.0) == 0.6 and rh.next_loh({}, 15.0) == 1.3     # 18 / M on the ladder
    assert rh.next_loh({0.6: 0.03}, 30.0) == 0.45                            # too much 18q loss: lower
    assert rh.next_loh({0.6: -0.04}, 30.0) == 0.8                            # too little: higher
    assert rh.next_loh({0.45: -0.1, 0.6: 0.03}, 30.0) is None                # neighbouring rungs bracket it
    assert rh.next_loh({0.3: -0.1, 1.0: 0.2}, 30.0) == 0.6                   # bisect a wide bracket
    assert rh.next_loh({0.1: 0.5}, 30.0) is None                             # end of the ladder
    assert rh.chosen_loh({0.45: -0.1, 0.6: 0.03}) == 0.6


def test_smad4_gap_weights_the_data_by_the_runs_size_mix():
    rec = dict(adenomas_lt10mm=75, adenomas_ge10mm=25, smad4_lt10mm=0.2, smad4_ge10mm=0.2)
    assert rh.smad4_gap(rec) == pytest.approx(0.2 - (0.75 * 0.12 + 0.25 * 0.47))


def test_ensemble_validation_counts_admissible_settings_and_seer_matches():
    def band(model, lo, hi):
        return dict(model=model, cases=1, seer=0.0, seer_low=lo, seer_high=hi)

    def by_sojourn(rates):
        r = {f"{lo}-{hi - 1}": band(x, *rh.SEER_BANDS[(lo, hi)][1:]) for (lo, hi), x in zip(rh.SEER_BANDS, rates)}
        return {str(m): r for m in rh.SOJOURN_MEANS}

    fit = dict(factor=3, sigma=1, saturation=3000, multiplier=1, arrest=0.1)
    drivers = dict(kras_lt10mm=0.0, kras_ge10mm=0.3, tp53_pooled=0.0)
    summary = [dict(head="A", fits=["A", "B"], M=30.0, C=0.6, admissible=True, people=1500, **drivers,
                    by_sojourn=by_sojourn([7, 70, 168, 344])),                # every band within SEER
               dict(head="C", fits=["C"], M=30.0, C=0.6, admissible=True, people=1500, **drivers,
                    by_sojourn=by_sojourn([30, 70, 168, 344])),               # only 20-49 outside
               dict(head="D", fits=["D"], M=30.0, C=0.2, admissible=False, **drivers)]   # TP53 not rare
    v = rh.ensemble_validation(summary, {h: fit for h in "ACD"})["by_M"][30.0]
    assert v["settings"] == 3 and v["fits"] == 4
    assert v["admissible"] == (2, 3)
    assert v["all_bands"] == (1, 2) and v["from_50"] == (2, 3)
    assert v["band_ok"]["20-49"] == 1 and v["band_ok"]["70-84"] == 2


def test_pooled_gap_and_kras_rows_pool_runs_by_adenoma_counts():
    rec = dict(adenomas_lt10mm=60, adenomas_ge10mm=40, kras_lt10mm=0.2, kras_ge10mm=0.55)
    assert rh.pooled_gap(rec, "kras") == pytest.approx(0.0)
    fit = dict(rh.growth_fit("E01"))
    counts = dict(values=[0.1] * rh.N_PREV + [0.1] * 3 + [1.0] * 3, grew=1, shrank=0, followed=10,
                  detected=10, size_counts={k: 5 for k in rh.SIZE_CLASSES},
                  ge10mm={str(a): 0.1 for a in rh.DATA_ADV})
    run = lambda nl, ng, kl, kg: dict(fit=fit, exploded=False, adenomas_lt10mm=nl, adenomas_ge10mm=ng,  # noqa: E731
                                      kras_lt10mm=kl, kras_ge10mm=kg, smad4_lt10mm=0.1, smad4_ge10mm=0.4,
                                      tp53_lt10mm=0.0, tp53_ge10mm=0.0, colons=500, counts=counts, largest=10)
    rows = rh.kras_rows({(0.1, 3.0): [run(30, 10, 0.1, 0.5), run(10, 30, 0.3, 0.3)],
                         (0.3, 40.0): [dict(exploded=True, exploded_at=61.0), run(1, 1, 0, 0)]})
    assert rows[0]["kras_lt10mm"] == pytest.approx((30 * 0.1 + 10 * 0.3) / 40)
    assert rows[0]["kras_ge10mm"] == pytest.approx((10 * 0.5 + 30 * 0.3) / 40)
    assert rows[1] == dict(q=0.3, k=40.0, exploded=True, exploded_at=61.0)


def test_pooled_readouts_pool_counts_not_fractions():
    """Growth from summed counts (1/14 and 3/12 grew: 4/26, not the mean 16.1 %), and
    histology from pooled numerators and denominators, as fitgrowth pools blocks."""
    nh = len(rh.HIST_DATA)
    def run(grew, followed, num, den):
        return dict(colons=500, counts=dict(values=[0.05] * rh.N_PREV + [num] * nh + [den] * nh,
                                            grew=grew, shrank=0, followed=followed, detected=20,
                                            size_counts={k: 1 for k in rh.SIZE_CLASSES},
                                            ge10mm={str(a): 0.05 for a in rh.DATA_ADV}))
    r = rh.pooled_readouts([run(1, 14, 0.1, 0.2), run(3, 12, 0.3, 1.0)])
    assert r["grew"] == pytest.approx(4 / 26) and r["small_followed"] == 26
    hist = [k for k in rh.TARGET_KEYS if k.startswith("hist_")]
    assert r[hist[0]] == pytest.approx(0.4 / 1.2)              # not (0.5 + 0.3) / 2


def test_cached_runs_are_reused_only_with_the_same_config(tmp_path):
    fit = dict(rh.growth_fit("E01"))
    a = rh.run_config(fit, rh.lesion_params(fit, 30, 0.6, 0.1, 3.0))
    assert a == rh.run_config(fit, rh.lesion_params(fit, 30, 0.6, 0.1, 3.0))
    assert a != rh.run_config(fit, rh.lesion_params(fit, 30, 0.6, 0.1, 4.0))
    assert a != rh.run_config({**fit, "saturation": 30_000}, rh.lesion_params(fit, 30, 0.6, 0.1, 3.0))
    path = tmp_path / "run.json"
    path.write_text(json.dumps(dict(config=a, x=1)))
    assert rh.cached(path, a) == dict(config=a, x=1) and rh.cached(path, "other") is None
    assert rh.cached(tmp_path / "missing.json", a) is None


def _genetics_rec(config, smad4):
    return dict(config=config, adenomas_lt10mm=75, adenomas_ge10mm=25, smad4_lt10mm=smad4, smad4_ge10mm=smad4,
                tp53_lt10mm=0.0, tp53_ge10mm=0.0)


def test_ensemble_state_counts_only_runs_with_the_current_config(tmp_path, monkeypatch):
    """Runs from an older lesion rule (another fingerprint) neither finish a C search nor
    count towards the incidence cohort; they are reported as stale."""
    monkeypatch.setattr(rh, "_cal_path", lambda h, M, C: tmp_path / "cal" / f"M{M:g}_C{C:g}.json")
    monkeypatch.setattr(rh, "_inc_dir", lambda h, M, C: tmp_path / "inc" / f"M{M:g}_C{C:g}")
    fit = rh.growth_fit("E01")
    now = lambda C: rh.run_config(fit, rh.lesion_params(fit, 30.0, C))  # noqa: E731
    for C in (0.6, 0.8):                                                  # a bracketed search, but old
        rh._write_atomic(rh._cal_path("E01", 30.0, C), _genetics_rec("old", 0.1 if C == 0.6 else 0.4))
    s = rh.ensemble_state(["E01"], [30.0], 0)[("E01", 30.0)]
    assert s["gaps"] == {} and s["next"] == 0.6 and s["C"] is None and s["stale"]["genetics"] == 2
    for C in (0.6, 0.8):
        rh._write_atomic(rh._cal_path("E01", 30.0, C), _genetics_rec(now(C), 0.1 if C == 0.6 else 0.4))
    rh._write_atomic(rh._inc_dir("E01", 30.0, 0.6) / "s101.json", dict(config=now(0.6), first_invasion=[None] * 500))
    rh._write_atomic(rh._inc_dir("E01", 30.0, 0.6) / "s102.json", dict(config="old", first_invasion=[None] * 500))
    s = rh.ensemble_state(["E01"], [30.0], 0)[("E01", 30.0)]
    assert s["C"] == 0.6 and s["next"] is None and s["stale"] == dict(genetics=0, incidence=1)   # gaps -0.11, +0.19
    assert s["people"] == 500 and [p.name for p in s["incidence_runs"]] == ["s101.json"]


def test_kras_summary_keeps_earlier_points_only_from_current_runs(tmp_path, monkeypatch):
    monkeypatch.setattr(rh, "KRAS", tmp_path)
    fit = rh.growth_fit("E01")
    M, C, colons, seeds = 30.0, 0.6, 500, [1, 2]

    def save(q, k, seed, config=None, exploded=False):
        cfg = config or rh.run_config(fit, rh.lesion_params(fit, M, C, q, k))
        rh._write_atomic(rh.kras_path("E01", M, C, q, k, seed, colons),
                         dict(kras_first=q, lesion_kras=k, seed=seed, config=cfg, exploded=exploded))
    for s in seeds:
        save(0.1, 3.0, s)                   # complete and current: kept
        save(0.0, 10.0, s)                  # scanned in this call: not an earlier point
    save(0.2, 3.0, 1)
    save(0.2, 3.0, 2, config="old")         # one seed from the old rule: dropped
    save(0.3, 40.0, 1, exploded=True)       # exploded; seed 2 was skipped, never saved: kept
    save(0.05, 1.0, 1)                      # a seed missing: dropped
    keep, dropped = rh.kras_earlier_points("E01", M, C, colons, seeds, {(0.0, 10.0)})
    assert set(keep) == {(0.1, 3.0), (0.3, 40.0)} and dropped == 2
    assert [r["seed"] for r in keep[(0.1, 3.0)]] == [1, 2]


def test_incidence_summary_refuses_runs_from_different_configs(tmp_path, monkeypatch):
    from types import SimpleNamespace
    monkeypatch.setattr(rh, "OUT", tmp_path)
    for i, cfg in enumerate(("a", "b")):
        rh._write_atomic(tmp_path / "incidence" / "x" / f"s{i}.json", dict(config=cfg, first_invasion=[None] * 10))
    with pytest.raises(SystemExit):
        rh.incidence_summary(SimpleNamespace(tag="x", figure="none"))


def test_validation_marks_an_ensemble_from_an_older_rule_as_legacy(tmp_path, monkeypatch):
    monkeypatch.setattr(rh, "VALIDATION_DOC", tmp_path / "v.md")
    fit = dict(factor=3, sigma=1, saturation=3000, multiplier=1, arrest=0.1)
    ens = rh.ensemble_validation([dict(head="A", fits=["A"], M=30.0, C=None)], {"A": fit})
    rh._write_validation([], [], {}, dict(ens, legacy_rule=1))
    assert "Legacy: every number in this section was made under lesion rule 1" in (tmp_path / "v.md").read_text()
    rh._write_validation([], [], {}, dict(ens, legacy_rule=None))
    assert "Legacy" not in (tmp_path / "v.md").read_text()
