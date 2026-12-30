import numpy as np
import pandas as pd

from pairtools.lib.stats import PairCounter


def test_signed_cis_distances():
    pairs = pd.DataFrame({
        "chrom1": "chr1", "chrom2": "chr1", "pair_type": "UU",
        "strand1": "+", "strand2": "-",
        "pos1": [200, 100, 3100], "pos2": [100, 200, 100],
    })
    counts = []
    for dtype in (np.int64, np.uint32):
        counter = PairCounter()
        counter.add_pairs_from_dataframe(pairs.astype({"pos1": dtype, "pos2": dtype}))
        counts.append(counter)
    assert counts[1]["cis_1kb+"] == 1
    assert counts[1]["cis_40kb+"] == 0
    assert counts[1]["dist_freq"] == counts[0]["dist_freq"]
