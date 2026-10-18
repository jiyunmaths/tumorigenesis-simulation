"""Censoring-aware timing summaries and exact comparisons used by analyse_immune."""
import pytest

from scripts.analyse_immune import km_median, permutation_p, rmst

# Lynch immunoediting runs: carcinoma day, or None if never reached by day 120
ON = [54.1, None, 50.56, 66.3, None]
OFF = [43.25, 85.46, 29.8, 80.43, 70.92]


def _pairs(days):
    return [(d, 1) if d is not None else (120.0, 0) for d in days]


def test_censored_runs_count_in_the_kaplan_meier_median():
    t, e = zip(*_pairs(ON))
    assert km_median(t, e) == pytest.approx(66.3)        # not 54.1 (progressing runs only)
    t, e = zip(*_pairs(OFF))
    assert km_median(t, e) == pytest.approx(70.92)
    assert km_median([120.0] * 3, [0] * 3) is None        # median not reached


def test_restricted_mean_is_the_area_under_the_curve():
    assert rmst(*zip(*_pairs(ON))) == pytest.approx(82.19, abs=0.01)
    assert rmst(*zip(*_pairs(OFF))) == pytest.approx(61.97, abs=0.01)
    assert rmst([120.0] * 4, [0] * 4) == pytest.approx(120.0)   # nobody progresses


def test_permutation_p_is_exact_and_two_sided():
    assert permutation_p([1, 2, 3], [4, 5, 6], lambda x: sum(x) / len(x)) == pytest.approx(2 / 20)
    assert permutation_p([1, 2], [1, 2], lambda x: sum(x)) == 1.0
