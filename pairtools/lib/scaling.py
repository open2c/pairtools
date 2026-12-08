import numpy as np
import pandas as pd

from .regions import assign_regs_c
from . import pairsio
import bioframe


def geomprog(factor, start=1):
    yield start
    while True:
        start *= factor
        yield start


def _geomrange(start, end, factor, endpoint):
    prev = np.nan
    for i in geomprog(factor, start):
        x = int(round(i))

        if x > end:
            break

        if x == prev:
            continue

        prev = x
        yield x

    if endpoint and prev != end:
        yield end


def geomrange(start, end, factor, endpoint=False):
    return np.fromiter(_geomrange(start, end, factor, endpoint), dtype=int)


def geomspace(start, end, num=50, endpoint=True):
    factor = (end / start) ** (1 / num)
    return geomrange(start, end, factor, endpoint=endpoint)


def _to_float(arr_or_scalar):
    if np.isscalar(arr_or_scalar):
        return float(arr_or_scalar)
    else:
        return np.asarray(arr_or_scalar).astype(float)


def assign_regs(chroms, pos, regs):
    gb_regs = regs.sort_values(["chrom", "start", "end"]).groupby("chrom")

    regs_dict = {
        chrom.encode(): regs_per_chrom[["start", "end"]]
        .values.flatten()
        .astype(np.int64)
        for chrom, regs_per_chrom in gb_regs
    }

    return assign_regs_c(np.asarray(chroms).astype("bytes"), np.asarray(pos), regs_dict)


def cartesian_df_product(df1, df2, suffixes=["1", "2"]):
    return pd.merge(
        left=df1.assign(cartesian_product_dummy=1),
        right=df2.assign(cartesian_product_dummy=1),
        on=["cartesian_product_dummy"],
        how="outer",
        suffixes=suffixes,
    ).drop("cartesian_product_dummy", axis="columns")


def make_empty_scaling(regions, dist_bins, multiindex=True):

    if dist_bins[0] != 0:
        dist_bins = np.r_[0, dist_bins]
    if dist_bins[-1] != np.iinfo(np.int64).max:
        dist_bins = np.r_[dist_bins, np.iinfo(np.int64).max]

    strands_table = pd.DataFrame(
        {"strand1": ["+", "+", "-", "-"], "strand2": ["+", "-", "+", "-"]}
    )
    dists_table = pd.DataFrame(
        list(zip(dist_bins[:-1], dist_bins[1:])), columns=["min_dist", "max_dist"]
    )

    out = regions.join(regions, on=None, lsuffix="1", rsuffix="2")
    out = cartesian_df_product(out, strands_table)
    out = cartesian_df_product(out, dists_table)

    if multiindex:
        index_by = [
            "chrom1",
            "start1",
            "end1",
            "chrom2",
            "start2",
            "end2",
            "strand1",
            "strand2",
            "min_dist",
            "max_dist",
        ]
        out.set_index(index_by, inplace=True)

    return out


def make_empty_cross_region_table(
    regions, drop_same_reg=True, split_by_strand=True, multiindex=True
):
    out = cartesian_df_product(regions, regions)
    if split_by_strand:
        strands_table = pd.DataFrame(
            {"strand1": ["+", "+", "-", "-"], "strand2": ["+", "-", "+", "-"]}
        )
        out = cartesian_df_product(out, strands_table)

    if drop_same_reg:
        out = out[
            (out["chrom1"] != out["chrom2"])
            | (out["start1"] != out["start2"])
            | (out["end1"] != out["end2"])
        ]

    if multiindex:
        index_by = ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]
        if split_by_strand:
            index_by += ["strand1", "strand2"]

        out.set_index(index_by, inplace=True)

    return out


def bins_pairs_by_distance(
    pairs_df,
    dist_bins,
    regions=None,
    chromsizes=None,
    ignore_trans=False,
    keep_unassigned=False,
):

    dist_bins = np.r_[dist_bins, np.iinfo(np.int64).max]
    # Explicitly remove unmapped pair
    pairs_df = pairs_df[(pairs_df["chrom1"] != "!") & (pairs_df["chrom2"] != "!")]
    if regions is None:
        if chromsizes is None:
            chroms = sorted(
                set.union(set(pairs_df.chrom1.unique()), set(pairs_df.chrom2.unique()))
            )
            regions = pd.DataFrame({"chrom": chroms, "start": 0, "end": -1})
            regions = regions[["chrom", "start", "end"]]

            region_starts1, region_starts2 = 0, 0
            region_ends1, region_ends2 = -1, -1

        else:
            region_ends1 = pairs_df.chrom1.map(chromsizes).fillna(-1).astype(np.int64)
            region_ends2 = pairs_df.chrom2.map(chromsizes).fillna(-1).astype(np.int64)
            region_starts1 = np.where(region_ends1 > 0, 0, -1)
            region_starts2 = np.where(region_ends2 > 0, 0, -1)
            regions = pd.DataFrame(
                [
                    {"chrom": chrom, "start": 0, "end": length}
                    for chrom, length in chromsizes.items()
                ]
            )
            regions = regions[["chrom", "start", "end"]]

        try:
            regions = bioframe.from_any(regions)
        except Exception as e:
            raise ValueError(f"Invalid viewframe created from pairs file, {e}")

    else:

        if not bioframe.is_viewframe(regions):
            try:
                regions = bioframe.from_any(regions)
            except Exception as e:
                raise ValueError(
                    f"Provided regions cannot be converted to viewframe, {e}"
                )

        regions = regions[["chrom", "start", "end"]]

        _, region_starts1, region_ends1 = assign_regs(
            pairs_df.chrom1.values, pairs_df.pos1.values, regions
        ).T
        _, region_starts2, region_ends2 = assign_regs(
            pairs_df.chrom2.values, pairs_df.pos2.values, regions
        ).T

    pairs_reduced_df = pd.DataFrame(
        {
            "chrom1": pairs_df.chrom1.values,
            "start1": region_starts1,
            "end1": region_ends1,
            "chrom2": pairs_df.chrom2.values,
            "start2": region_starts2,
            "end2": region_ends2,
            "strand1": pairs_df.strand1.values,
            "strand2": pairs_df.strand2.values,
            "dist_bin_idx": np.searchsorted(
                dist_bins, np.abs(pairs_df.pos1 - pairs_df.pos2), side="right"
            ),
            "n_pairs": 1,
        },
        copy=False,
    )

    if not keep_unassigned:
        pairs_reduced_df = (
            pairs_reduced_df.query("(start1 >= 0) and (start2 >= 0)")
            # do not test for end1 and end2, as they can be -1 if regions and not specified
            .reset_index(drop=True)
        )

    pairs_reduced_df["min_dist"] = np.where(
        pairs_reduced_df["dist_bin_idx"] > 0,
        dist_bins[pairs_reduced_df["dist_bin_idx"] - 1],
        0,
    )

    pairs_reduced_df["max_dist"] = np.where(
        pairs_reduced_df["dist_bin_idx"] < len(dist_bins) - 1,
        dist_bins[pairs_reduced_df["dist_bin_idx"]],
        np.iinfo(np.int64).max,
    )

    # importantly, in the future, we may want to extend the function to plot scalings
    # for pairs from different regions!

    cis_region_pairs = (
        (pairs_reduced_df.chrom1 == pairs_reduced_df.chrom2)
        & (pairs_reduced_df.start1 == pairs_reduced_df.start2)
        & (pairs_reduced_df.end1 == pairs_reduced_df.end2)
    )

    pairs_for_scaling_mask = (
        cis_region_pairs
        & (pairs_reduced_df.min_dist > 0)
        & (pairs_reduced_df.max_dist < np.iinfo(np.int64).max)
    )

    pairs_for_scaling_df = pairs_reduced_df.loc[pairs_for_scaling_mask]

    pairs_for_scaling_counts = pairs_for_scaling_df.groupby(
        by=[
            "chrom1",
            "start1",
            "end1",
            "chrom2",
            "start2",
            "end2",
            "strand1",
            "strand2",
            "min_dist",
            "max_dist",
        ]
    ).agg({"n_pairs": "sum"})

    pairs_for_scaling_counts = (
        make_empty_scaling(regions, dist_bins)
        .assign(n_pairs=0)
        .add(pairs_for_scaling_counts, fill_value=0)
    )
    pairs_for_scaling_counts["n_pairs"] = pairs_for_scaling_counts["n_pairs"].astype(
        np.int64
    )

    if ignore_trans:
        pairs_no_scaling_counts = None
    else:
        pairs_no_scaling_df = pairs_reduced_df.loc[~cis_region_pairs]

        pairs_no_scaling_counts = pairs_no_scaling_df.groupby(
            by=[
                "chrom1",
                "start1",
                "end1",
                "chrom2",
                "start2",
                "end2",
                "strand1",
                "strand2",
            ]
        ).agg({"n_pairs": "sum"})

        pairs_no_scaling_counts = (
            make_empty_cross_region_table(regions)
            .assign(n_pairs=0)
            .add(pairs_no_scaling_counts, fill_value=0)
        )
        pairs_no_scaling_counts["n_pairs"] = pairs_no_scaling_counts["n_pairs"].astype(
            np.int64
        )

    return pairs_for_scaling_counts, pairs_no_scaling_counts


def contact_areas_same_reg(min_dist, max_dist, region_length):

    min_dist = _to_float(min_dist)
    max_dist = _to_float(max_dist)
    scaffold_length = _to_float(region_length)
    outer_areas = np.maximum(region_length - min_dist, 0) ** 2
    inner_areas = np.maximum(region_length - max_dist, 0) ** 2
    return 0.5 * (outer_areas - inner_areas)


def _contact_areas_diff_reg(
    min_dist, max_dist, region_start1, region_end1, region_start2, region_end2
):

    return (
        contact_areas_same_reg(min_dist, max_dist, np.abs(region_end2 - region_start1))
        + contact_areas_same_reg(
            min_dist, max_dist, np.abs(region_end1 - region_start2)
        )
        - contact_areas_same_reg(
            min_dist, max_dist, np.abs(region_start1 - region_start2)
        )
        - contact_areas_same_reg(min_dist, max_dist, np.abs(region_end1 - region_end2))
    )


def _contact_areas_trans(min_dist, max_dist, region_length1, region_length2):

    return (
        contact_areas_same_reg(min_dist, max_dist, region_length1 + region_length2)
        - contact_areas_same_reg(min_dist, max_dist, region_length1)
        - contact_areas_same_reg(min_dist, max_dist, region_length2)
    )


def read_blacklist(blacklist):
    """Read and normalise a blacklist of genomic intervals to be excluded.

    Parameters
    ----------
    blacklist : str, path-like or pd.DataFrame
        A path to a BED file (the first three columns are used; comment, "track" and
        "browser" lines are skipped) or a DataFrame with "chrom", "start" and "end"
        columns. Coordinates are 0-based, half-open, as in BED.

    Returns
    -------
    pd.DataFrame
        Sorted, non-overlapping intervals with "chrom", "start" and "end" columns.
    """
    if isinstance(blacklist, pd.DataFrame):
        bl = blacklist[["chrom", "start", "end"]].copy()
    else:
        bl = pd.read_table(
            blacklist,
            header=None,
            usecols=[0, 1, 2],
            names=["chrom", "start", "end"],
            comment="#",
            dtype={"chrom": str},
        )
        bl = bl[~bl["chrom"].str.startswith(("track", "browser"))]
    bl = bl.dropna().astype({"start": np.int64, "end": np.int64})
    bl = bl[bl["end"] > bl["start"]]
    if len(bl) == 0:
        return bl.reset_index(drop=True)
    return bioframe.merge(bl)[["chrom", "start", "end"]]


def _blacklist_by_chrom(blacklist):
    return {
        chrom: (g["start"].values.astype(np.int64), g["end"].values.astype(np.int64))
        for chrom, g in blacklist.groupby("chrom")
    }


def _make_blacklist_filter(blacklist):
    """Return a function that drops pairs with either side inside the blacklist.

    Positions in pairs are 1-based, while the blacklist is 0-based half-open (BED),
    so a pair at position p is masked if start <= p - 1 < end.
    """
    by_chrom = _blacklist_by_chrom(blacklist)

    def masked(chroms, pos):
        out = np.zeros(len(pos), dtype=bool)
        zero_based = np.asarray(pos).astype(np.int64) - 1
        for chrom, (starts, ends) in by_chrom.items():
            sel = np.flatnonzero(chroms == chrom)
            if len(sel) == 0:
                continue
            idx = np.searchsorted(starts, zero_based[sel], side="right") - 1
            valid = idx >= 0
            hit = np.zeros(len(sel), dtype=bool)
            hit[valid] = zero_based[sel][valid] < ends[idx[valid]]
            out[sel] = hit
        return out

    def filter_f(pairs_df):
        keep = ~(
            masked(pairs_df["chrom1"].values, pairs_df["pos1"].values)
            | masked(pairs_df["chrom2"].values, pairs_df["pos2"].values)
        )
        return pairs_df[keep]

    return filter_f


def _unmasked_segments(chrom, start, end, blacklist_by_chrom):
    """Parts of the region chrom:start-end that are not covered by the blacklist."""
    mask_starts, mask_ends = blacklist_by_chrom.get(
        chrom, (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64))
    )
    overlapping = (mask_ends > start) & (mask_starts < end)
    mask_starts = np.maximum(mask_starts[overlapping], start)
    mask_ends = np.minimum(mask_ends[overlapping], end)
    seg_starts = np.r_[start, mask_ends]
    seg_ends = np.r_[mask_starts, end]
    nonempty = seg_ends > seg_starts
    return seg_starts[nonempty], seg_ends[nonempty]


def _contact_areas_with_gaps(min_dist, max_dist, seg_starts, seg_ends):
    """Number of locus pairs separated by [min_dist, max_dist) with both loci
    inside the given non-overlapping segments of one region.

    For segments S_1..S_n this is the sum of the within-segment areas, plus the
    areas between all pairs of segments S_k, S_l with k < l. Pairs of loci in
    different segments are included, i.e. they still count as cis.
    """
    min_dist = np.asarray(min_dist, dtype=float)[:, None]
    max_dist = np.asarray(max_dist, dtype=float)[:, None]
    seg_starts = np.asarray(seg_starts, dtype=float)
    seg_ends = np.asarray(seg_ends, dtype=float)

    area = contact_areas_same_reg(
        min_dist, max_dist, (seg_ends - seg_starts)[None, :]
    ).sum(axis=1)

    k, l = np.triu_indices(len(seg_starts), k=1)
    for chunk in np.array_split(np.arange(len(k)), max(1, len(k) // 20000)):
        kk, ll = k[chunk], l[chunk]
        area += _contact_areas_diff_reg(
            min_dist,
            max_dist,
            seg_starts[kk][None, :],
            seg_ends[kk][None, :],
            seg_starts[ll][None, :],
            seg_ends[ll][None, :],
        ).sum(axis=1)
    return np.maximum(area, 0)


def _n_bp2_with_blacklist(sc, trans_counts, blacklist):
    """Normalisation (n_bp2) for cis scaling and trans levels counting only
    bases outside of the blacklist."""
    region_cols = ["chrom1", "start1", "end1"]
    if (sc["end1"] < 0).any() or (
        trans_counts is not None
        and ((trans_counts["end1"] < 0).any() or (trans_counts["end2"] < 0).any())
    ):
        raise ValueError(
            "The blacklist can only be used if the ends of all regions are known: "
            "provide regions or chromsizes, or a .pairs file with chromsizes in the header."
        )
    by_chrom = _blacklist_by_chrom(blacklist)

    bins = sc[["min_dist", "max_dist"]].drop_duplicates().reset_index(drop=True)
    areas = []
    for chrom, start, end in sc[region_cols].drop_duplicates().itertuples(index=False):
        seg_starts, seg_ends = _unmasked_segments(chrom, start, end, by_chrom)
        areas.append(
            pd.DataFrame(
                {
                    "chrom1": chrom,
                    "start1": start,
                    "end1": end,
                    "min_dist": bins["min_dist"].values,
                    "max_dist": bins["max_dist"].values,
                    "n_bp2": _contact_areas_with_gaps(
                        bins["min_dist"].values,
                        bins["max_dist"].values,
                        seg_starts,
                        seg_ends,
                    ),
                }
            )
        )
    keys = region_cols + ["min_dist", "max_dist"]
    cis_n_bp2 = sc[keys].merge(pd.concat(areas), on=keys, how="left")["n_bp2"].values

    trans_n_bp2 = None
    if trans_counts is not None:
        unmasked_len = {}
        for chrom, start, end in pd.concat(
            [
                trans_counts[["chrom1", "start1", "end1"]].set_axis(
                    ["chrom", "start", "end"], axis=1
                ),
                trans_counts[["chrom2", "start2", "end2"]].set_axis(
                    ["chrom", "start", "end"], axis=1
                ),
            ]
        ).drop_duplicates().itertuples(index=False):
            seg_starts, seg_ends = _unmasked_segments(chrom, start, end, by_chrom)
            unmasked_len[(chrom, start, end)] = (seg_ends - seg_starts).sum()
        len1 = [
            unmasked_len[r]
            for r in trans_counts[["chrom1", "start1", "end1"]].itertuples(index=False)
        ]
        len2 = [
            unmasked_len[r]
            for r in trans_counts[["chrom2", "start2", "end2"]].itertuples(index=False)
        ]
        trans_n_bp2 = np.asarray(len1) * np.asarray(len2)

    return cis_n_bp2, trans_n_bp2


def compute_scaling(
    pairs,
    regions=None,
    chromsizes=None,
    dist_range=(int(1e0), int(1e9)),
    n_dist_bins_decade=8,
    chunksize=int(1e7),
    ignore_trans=False,
    keep_unassigned=False,
    filter_f=None,
    nproc_in=4,
    blacklist=None,
):
    """
    Compute the contact-frequency-vs-distance (aka "scaling") curve from a table of contacts.

    Parameters
    ----------
    pairs : pd.DataFrame or str or file-like object
        A table with pairs of genomic coordinates representing contacts.
        It can be a pandas DataFrame, a path to a pairs file, or a file-like object.
    regions : bioframe viewframe or None, optional
        Genomic regions of interest. It can be anything that can serve as input to bioframe.from_any,
        or None if not applicable.
    chromsizes : pd.DataFrame or None, optional
        Additional dataframe with chromosome sizes, if different from regions.
    dist_range : tuple of int, optional
        The range of distances to calculate the scaling curve. Default is (10, 1000000000).
    n_dist_bins_decade : int, optional
        The number of distance bins per order of magnitude in a log10-space. Default is 8.
    chunksize : int, optional
        Size of chunks for calculations. Default is 10000000.
    ignore_trans : bool, optional
        Ignore trans interactions or not. Default is False.
    keep_unassigned : bool, optional
        Keep pairs that are not assigned to any region or not. Default is False.
    filter_f : function or None, optional
        A function that to filter contacts. Default is None.
    nproc_in : int, optional
        Number of processes to use for reading pairs file. Default is 1.
    blacklist : str, path-like, pd.DataFrame or None, optional
        Genomic intervals to exclude, e.g. the ENCODE blacklist: a path to a BED file or
        a DataFrame with "chrom", "start" and "end" columns (0-based, half-open).
        Pairs with either side inside these intervals are dropped (before `filter_f`
        is applied), and the normalisation `n_bp2` is computed counting only the bases
        outside of them. Pairs that span a blacklisted gap within a region still
        count as cis. The ends of all regions must be known, i.e. regions or
        chromsizes must be available. Default is None.

    Returns
    -------
    sc : pd.DataFrame
        Scaling information for each distance bin.
    trans_counts : pd.DataFrame or None
        Trans interaction counts for each distance bin. None if ignore_trans is True.
    """

    dist_bins = geomspace(
        dist_range[0],
        dist_range[1],
        int(np.round(np.log10(dist_range[1] / dist_range[0]) * n_dist_bins_decade)),
    )

    if isinstance(pairs, pd.DataFrame):
        pairs_df = pairs

    elif isinstance(pairs, str) or hasattr(pairs, "buffer") or hasattr(pairs, "peek"):
        pairs_df, _, chromsizes_extracted = pairsio.read_pairs(
            pairs, nproc=nproc_in, chunksize=chunksize
        )
        # Use chromsizes from the header if not provided explicitly
        if chromsizes is None:
            chromsizes = chromsizes_extracted
    else:
        raise ValueError(
            "pairs must be either a path to a pairs file or a pd.DataFrame"
        )

    if blacklist is not None:
        blacklist = read_blacklist(blacklist)
        if len(blacklist) == 0:
            blacklist = None
    if blacklist is not None:
        blacklist_filter_f = _make_blacklist_filter(blacklist)
        user_filter_f = filter_f
        filter_f = (
            (lambda df: user_filter_f(blacklist_filter_f(df)))
            if user_filter_f
            else blacklist_filter_f
        )

    sc, trans_counts = None, None
    for pairs_chunk in [pairs_df] if isinstance(pairs_df, pd.DataFrame) else pairs_df:
        if filter_f:
            pairs_chunk = filter_f(pairs_chunk)
        sc_chunk, trans_counts_chunk = bins_pairs_by_distance(
            pairs_chunk,
            dist_bins,
            regions=regions,
            chromsizes=chromsizes,
            ignore_trans=ignore_trans,
            keep_unassigned=keep_unassigned,
        )

        sc = sc_chunk if sc is None else sc.add(sc_chunk, fill_value=0)

        trans_counts = (
            trans_counts_chunk
            if trans_counts is None
            else trans_counts.add(trans_counts_chunk, fill_value=0)
        )

    #         if not (isinstance(regions, pd.DataFrame) and
    #                  (set(regions.columns) == set(['chrom', 'start','end']))):
    #             raise ValueError('regions must be provided as a dict or chrom-indexed Series of chromsizes or as a bedframe.')

    sc.reset_index(inplace=True)
    if not ignore_trans:
        trans_counts.reset_index(inplace=True)

    if blacklist is None:
        sc["n_bp2"] = contact_areas_same_reg(
            sc["min_dist"], sc["max_dist"], sc["end1"] - sc["start1"]
        )

        if not ignore_trans:
            trans_counts["n_bp2"] = (trans_counts["end1"] - trans_counts["start1"]) * (
                trans_counts["end2"] - trans_counts["start2"]
            )
    else:
        sc["n_bp2"], trans_n_bp2 = _n_bp2_with_blacklist(
            sc, None if ignore_trans else trans_counts, blacklist
        )
        if not ignore_trans:
            trans_counts["n_bp2"] = trans_n_bp2

    return sc, trans_counts


def norm_scaling_factor(bins, cfreqs, norm_window):
    """
    Calculate the normalization factor for a contact-frequency-vs-distance curve,
    by setting the average contact frequency in a specified range of distances to 1.0.

    Args:
        bins (array-like): The distance bins.
        cfreqs (array-like): The contact frequencies.
        norm_window (tuple of float): A tuple with the range of distances to use for normalization.

    Returns:
        float: The normalization scaling factor.
    """

    lo, hi = np.searchsorted(bins, norm_window)
    return cfreqs[lo : hi + 1].mean()


def norm_scaling(bins, cfreqs, norm_window, log_input=False):
    """
    Normalize a contact-frequency-vs-distance curve, by setting the average contact frequency
    in a given window to 1.0.

    Args:
        bins (array-like): The distance bins.
        cfreqs (array-like): The contact frequencies.
        norm_window (tuple of float): A tuple with the range of distances to use for normalization.
        log_input (bool, optional): Whether the input contact frequencies were log-transformed. Defaults to False.

    Returns:
        float or array-like: The normalized contact frequencies.
    """

    norm = norm_scaling_factor(bins, cfreqs, norm_window)
    if log_input:
        return cfreqs - norm
    else:
        return cfreqs / norm


def unity_norm_scaling(bins, cfreqs, norm_range=(1e4, 1e9)):
    bin_lens = np.diff(bins)
    bin_mids = np.sqrt(bins[1:] * bins[:-1])

    if norm_range is None:
        norm_cfreqs = cfreqs / np.sum(1.0 * (bin_lens * cfreqs)[np.isfinite(cfreqs)])
    else:
        norm_cfreqs = cfreqs / np.sum(
            1.0
            * (bin_lens * cfreqs)[
                np.isfinite(cfreqs)
                & (bin_mids > norm_range[0])
                & (bin_mids < norm_range[1])
            ]
        )

    return norm_cfreqs
