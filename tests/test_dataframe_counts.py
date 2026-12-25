import pandas as pd

from pairtools.lib.stats import PairCounter


def test_dataframe_counts_match_individual_pairs():
    rows = [
        ("chr1", 10, "+", "chr1", 15010, "-", "UU"),
        ("chr1", 10, "+", "chr1", 15010, "-", "DD"),
        ("chr1", 10, "-", "chr2", 40, "+", "UU"),
        ("!", 0, "-", "chr2", 40, "+", "NU"),
        ("!", 0, "-", "!", 0, "-", "NN"),
    ]
    expected = PairCounter()
    for row in rows:
        expected.add_pair(*row)
    columns = ["chrom1", "pos1", "strand1", "chrom2", "pos2", "strand2", "pair_type"]
    df = pd.DataFrame(rows, columns=columns)
    df["readID"] = list("abcde")
    for explicit in (False, True):
        if explicit:
            df["duplicate"] = df["pair_type"] == "DD"
        original = df.copy()
        actual = PairCounter()
        actual.add_pairs_from_dataframe(df)
        assert actual._stat == expected._stat
        pd.testing.assert_frame_equal(df, original)
