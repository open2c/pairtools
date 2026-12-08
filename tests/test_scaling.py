# -*- coding: utf-8 -*-
import os
import sys
import subprocess
import pytest
import numpy as np
import pandas as pd
import io

from pairtools.lib import scaling as scaling_lib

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


# ---------------------------------------------------------------------------
# Blacklist
# ---------------------------------------------------------------------------

CHROMSIZES = pd.Series({"chr1": 1000, "chr2": 500})
DIST_RANGE = (10, 1000)
BLACKLIST = pd.DataFrame({"chrom": ["chr1"], "start": [250], "end": [350]})


def _make_pairs(rows):
    return pd.DataFrame(
        rows, columns=["chrom1", "pos1", "chrom2", "pos2"]
    ).assign(strand1="+", strand2="-")


def _scaling(pairs, **kwargs):
    return scaling_lib.compute_scaling(
        pairs,
        chromsizes=CHROMSIZES,
        dist_range=DIST_RANGE,
        n_dist_bins_decade=2,
        **kwargs,
    )


def _expected_cis_n_bp2(sc, chrom, seg_starts, seg_ends):
    rows = sc[sc.chrom1 == chrom]
    return scaling_lib._contact_areas_with_gaps(
        rows["min_dist"].values, rows["max_dist"].values, seg_starts, seg_ends
    )


def test_read_blacklist(tmp_path):
    bed = tmp_path / "bl.bed"
    bed.write_text(
        "# a comment\n"
        'track name="blacklist"\n'
        "chr1\t100\t200\tlowmap\n"
        "chr1\t150\t300\toverlapping\n"
        "chr1\t300\t300\tempty\n"
        "chr2\t0\t10\n"
    )
    bl = scaling_lib.read_blacklist(str(bed))
    assert bl.to_dict("list") == {
        "chrom": ["chr1", "chr2"],
        "start": [100, 0],
        "end": [300, 10],
    }
    pd.testing.assert_frame_equal(
        scaling_lib.read_blacklist(bl.assign(name="x")).reset_index(drop=True),
        bl.reset_index(drop=True),
    )
    assert len(scaling_lib.read_blacklist(pd.DataFrame(columns=["chrom", "start", "end"]))) == 0


def test_contact_areas_with_gaps_match_brute_force():
    length = 1200
    blacklist = pd.DataFrame(
        {"chrom": ["chr1", "chr1"], "start": [300, 700], "end": [400, 720]}
    )
    by_chrom = scaling_lib._blacklist_by_chrom(blacklist)
    seg_starts, seg_ends = scaling_lib._unmasked_segments(
        "chr1", 0, length, by_chrom
    )
    assert list(seg_starts) == [0, 400, 720]
    assert list(seg_ends) == [300, 700, 1200]

    unmasked = np.concatenate(
        [np.arange(s, e) for s, e in zip(seg_starts, seg_ends)]
    )
    dists = np.abs(unmasked[:, None] - unmasked[None, :])[
        np.triu_indices(len(unmasked), k=1)
    ]
    bins = [(10, 40), (40, 160), (160, 640), (640, 1200)]
    expected = np.array([((dists >= a) & (dists < b)).sum() for a, b in bins])
    areas = scaling_lib._contact_areas_with_gaps(
        [a for a, _ in bins], [b for _, b in bins], seg_starts, seg_ends
    )
    np.testing.assert_allclose(areas, expected, rtol=0.01)

    # Without gaps this reduces to the usual areas of a whole region
    whole = scaling_lib._contact_areas_with_gaps(
        [a for a, _ in bins], [b for _, b in bins], [0], [length]
    )
    np.testing.assert_allclose(
        whole,
        scaling_lib.contact_areas_same_reg(
            np.array([a for a, _ in bins]), np.array([b for _, b in bins]), length
        ),
    )


def test_blacklist_filter_coordinates():
    # pairs positions are 1-based, BED is 0-based half-open: [250, 350) in BED
    # covers pair positions 251..350
    filter_f = scaling_lib._make_blacklist_filter(BLACKLIST)
    pairs = _make_pairs(
        [
            ["chr1", 250, "chr1", 800],  # kept: 0-based 249 is outside
            ["chr1", 251, "chr1", 800],  # dropped: 0-based 250 is the first masked base
            ["chr1", 350, "chr1", 800],  # dropped: 0-based 349 is the last masked base
            ["chr1", 351, "chr1", 800],  # kept
            ["chr1", 800, "chr1", 300],  # dropped: second side masked
            ["chr2", 300, "chr2", 400],  # kept: other chromosome
        ]
    )
    kept = filter_f(pairs)
    assert list(kept.index) == [0, 3, 5]


def test_compute_scaling_blacklist():
    pairs = _make_pairs(
        [
            ["chr1", 100, "chr1", 600],  # cis, kept
            ["chr1", 100, "chr1", 200],  # cis, kept
            ["chr1", 300, "chr1", 600],  # cis, dropped (side 1 in blacklist)
            ["chr1", 100, "chr1", 340],  # cis, dropped (side 2 in blacklist)
            ["chr1", 600, "chr1", 900],  # cis, kept, entirely right of the blacklist
            ["chr1", 200, "chr1", 800],  # cis, kept, spans the blacklisted gap
            ["chr2", 100, "chr2", 300],  # cis on another chromosome, kept
            ["chr1", 300, "chr2", 100],  # trans, dropped
            ["chr1", 100, "chr2", 100],  # trans, kept
        ]
    )
    sc0, trans0 = _scaling(pairs)
    sc, trans = _scaling(pairs, blacklist=BLACKLIST)

    # Counts: only pairs touching the blacklist are removed
    assert sc0["n_pairs"].sum() == 7
    assert sc["n_pairs"].sum() == 5
    assert trans0["n_pairs"].sum() == 2
    assert trans["n_pairs"].sum() == 1

    # Pairs spanning the blacklisted gap are still counted as cis
    spanning = sc[(sc.chrom1 == "chr1") & (sc.min_dist <= 600) & (sc.max_dist > 600)]
    assert spanning["n_pairs"].sum() >= 1

    # Normalisation: only the chromosome with a blacklist changes
    expected = _expected_cis_n_bp2(sc, "chr1", [0, 350], [250, 1000])
    np.testing.assert_allclose(sc.loc[sc.chrom1 == "chr1", "n_bp2"], expected)
    assert (sc.loc[sc.chrom1 == "chr1", "n_bp2"].values
            < sc0.loc[sc0.chrom1 == "chr1", "n_bp2"].values).any()
    np.testing.assert_allclose(
        sc.loc[sc.chrom1 == "chr2", "n_bp2"], sc0.loc[sc0.chrom1 == "chr2", "n_bp2"]
    )

    # Trans levels are normalised by the number of unmasked locus pairs
    row = trans[(trans.chrom1 == "chr1") & (trans.chrom2 == "chr2")]
    assert (row["n_bp2"] == (1000 - 100) * 500).all()
    row0 = trans0[(trans0.chrom1 == "chr1") & (trans0.chrom2 == "chr2")]
    assert (row0["n_bp2"] == 1000 * 500).all()


def test_compute_scaling_blacklist_noop():
    pairs = _make_pairs(
        [["chr1", 100, "chr1", 600], ["chr2", 100, "chr2", 300], ["chr1", 1, "chr2", 1]]
    )
    sc0, trans0 = _scaling(pairs)
    for empty in (
        pd.DataFrame(columns=["chrom", "start", "end"]),
        pd.DataFrame({"chrom": ["chr3"], "start": [0], "end": [100]}),
    ):
        sc, trans = _scaling(pairs, blacklist=empty)
        pd.testing.assert_frame_equal(sc, sc0)
        pd.testing.assert_frame_equal(trans, trans0)


def test_compute_scaling_blacklist_with_filter_f_and_regions():
    pairs = _make_pairs(
        [
            ["chr1", 100, "chr1", 400],  # in the view, kept
            ["chr1", 300, "chr1", 400],  # in the view, dropped by the blacklist
            ["chr1", 100, "chr1", 800],  # outside of the view (second side)
            ["chr2", 100, "chr2", 300],  # dropped by the user filter
        ]
    )
    regions = pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [500]})
    sc, trans = scaling_lib.compute_scaling(
        pairs,
        regions=regions,
        dist_range=DIST_RANGE,
        n_dist_bins_decade=2,
        filter_f=lambda df: df[df.chrom1 != "chr2"],
        blacklist=BLACKLIST,
    )
    assert sc["n_pairs"].sum() == 1
    expected = _expected_cis_n_bp2(sc, "chr1", [0, 350], [250, 500])
    np.testing.assert_allclose(sc["n_bp2"], expected)


def test_compute_scaling_blacklist_requires_region_ends():
    pairs = _make_pairs([["chr1", 100, "chr1", 600]])
    with pytest.raises(ValueError, match="ends of all regions"):
        scaling_lib.compute_scaling(
            pairs, dist_range=DIST_RANGE, n_dist_bins_decade=2, blacklist=BLACKLIST
        )


def test_scaling_cli_blacklist(tmp_path):
    pairs_path = tmp_path / "test.pairs"
    pairs_path.write_text(
        "## pairs format v1.0.0\n"
        "#shape: upper triangle\n"
        "#chromsize: chr1 1000\n"
        "#chromsize: chr2 500\n"
        "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n"
        "r1\tchr1\t100\tchr1\t600\t+\t-\tUU\n"
        "r2\tchr1\t300\tchr1\t600\t+\t-\tUU\n"
        "r3\tchr1\t200\tchr1\t800\t+\t-\tUU\n"
        "r4\tchr2\t100\tchr2\t300\t+\t-\tUU\n"
        "r5\tchr1\t300\tchr2\t100\t+\t-\tUU\n"
        "r6\tchr1\t100\tchr2\t100\t+\t-\tUU\n"
    )
    bed_path = tmp_path / "bl.bed"
    bed_path.write_text("chr1\t250\t350\n")

    def run(*extra):
        out = subprocess.check_output(
            ["python", "-m", "pairtools", "scaling", "--dist-range", "10", "1000",
             "--n-dist-bins-decade", "2", *extra, str(pairs_path)]
        ).decode("ascii")
        return pd.read_csv(io.StringIO(out), sep="\t", header=0)

    plain = run()
    blacklisted = run("--blacklist", str(bed_path))

    assert plain["n_pairs"].sum() == 6
    assert blacklisted["n_pairs"].sum() == 4  # r2 and r5 touch the blacklist
    cis = blacklisted[blacklisted.chrom1 == blacklisted.chrom2]
    cis_plain = plain[plain.chrom1 == plain.chrom2]
    expected = scaling_lib._contact_areas_with_gaps(
        cis[cis.chrom1 == "chr1"]["min_dist"].values,
        cis[cis.chrom1 == "chr1"]["max_dist"].values,
        [0, 350],
        [250, 1000],
    )
    np.testing.assert_allclose(cis[cis.chrom1 == "chr1"]["n_bp2"], expected)
    np.testing.assert_allclose(
        cis[cis.chrom1 == "chr2"]["n_bp2"], cis_plain[cis_plain.chrom1 == "chr2"]["n_bp2"]
    )
