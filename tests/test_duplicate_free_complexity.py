import math

from pairtools.lib.stats import estimate_library_complexity


def test_duplicate_free_complexity():
    assert math.isinf(estimate_library_complexity(100, 0))
    assert math.isinf(estimate_library_complexity(100, 3, 3))
    assert math.isfinite(estimate_library_complexity(100, 3))
