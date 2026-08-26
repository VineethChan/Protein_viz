"""Unit tests for the statistical helpers."""
import math

from analysis import wilson_ci


def test_wilson_ci_zero_denominator():
    assert wilson_ci(0, 0) == (0.0, 0.0)


def test_wilson_ci_bounds_within_unit_interval():
    lo, hi = wilson_ci(3, 100)
    assert 0.0 <= lo < hi <= 1.0


def test_wilson_ci_contains_point_estimate():
    k, n = 5, 200
    lo, hi = wilson_ci(k, n)
    assert lo < k / n < hi


def test_wilson_ci_zero_successes_has_zero_lower_bound():
    lo, hi = wilson_ci(0, 50)
    assert lo == 0.0
    assert hi > 0.0


def test_wilson_ci_all_successes_has_upper_bound_one():
    lo, hi = wilson_ci(50, 50)
    assert math.isclose(hi, 1.0)
    assert lo < 1.0


def test_wilson_ci_narrows_with_more_samples():
    narrow = wilson_ci(50, 1000)
    wide = wilson_ci(5, 100)  # same proportion, fewer samples
    assert (narrow[1] - narrow[0]) < (wide[1] - wide[0])
