# -*- coding: utf-8 -*-
import os
import sys
import subprocess
import pytest
import pandas as pd
import io

testdir = os.path.dirname(os.path.realpath(__file__))


def test_scaling():
    mock_pairsam_path = os.path.join(testdir, "data", "mock.pairsam")
    try:
        result = subprocess.check_output(
            ["python", "-m", "pairtools", "scaling", mock_pairsam_path],
        ).decode("ascii")
    except subprocess.CalledProcessError as e:
        print(e.output)
        print(sys.exc_info())
        raise e

    output = pd.read_csv(io.StringIO(result), sep="\t", header=0)

    assert output["n_pairs"].sum() == 7  # unmapped pairs are ignored by lib.scaling


@pytest.mark.parametrize("start,factor", [(0, 2), (1, 1), (1, 0.5)])
def test_geomrange_non_increasing(start, factor):
    from pairtools.lib.scaling import _geomrange

    with pytest.raises(ValueError, match="geomrange"):
        next(_geomrange(start, 10, factor, False))


def test_geomrange_endpoint():
    from pairtools.lib.scaling import geomrange

    assert geomrange(1, 10, 2, endpoint=True).tolist() == [1, 2, 4, 8, 10]
