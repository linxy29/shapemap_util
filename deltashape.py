#!/usr/bin/env python3
"""Notebook-friendly deltaSHAPE analysis helpers (merged module).

This file is used to find nucleotides whose SHAPE-MaP reactivity changes
significantly between two conditions (e.g. with vs without a bound protein or
ligand). For each condition it smooths the reactivity profile, then calls a
position significant when (1) the difference is large compared with the
measurement errors (Z-factor > z_thresh) and (2) the smoothed difference is an
outlier across the whole RNA (|standard score| >= ss_thresh), and (3) enough
such positions cluster together within a small window (find_site). Positive
deltaSHAPE = more reactive in condition 1 (data1 - data2). Output is a table
of significant nucleotides plus a deltaSHAPE profile plot with significant
regions shaded green (positive) or purple (negative).

Combines deltashape_module.py (importable deltaSHAPE calculations without the
command-line interface) and deltashape_module_v2.py (gap-aware merging of
significant nucleotides into regions). merge_gap=0 (default) reproduces the
original strictly consecutive region grouping.

Command line (same flags as the original deltaSHAPE.py, plus --merge-gap):
    python deltashape.py data1.map data2.map -o differences.txt --pdf --noshow
    python deltashape.py -h

Notebook usage:
    from deltashape import analyze
    result = analyze("data1.map", "data2.map", merge_gap=1)
    df = result.to_dataframe(include_all=True)
    fig, ax = result.plot(dots=True)

    # Profiles already in memory (no .map files): full-length arrays, NaN = missing.
    from deltashape import analyze_arrays
    result = analyze_arrays(react1, err1, react2, err2, sequence)
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np

__version__ = "3.0"


OUTPUT_COLUMNS = [
    "Nuc",
    "Seq",
    "DeltaSHAPE",
    "Z-factor",
    "Std_Score",
    "Smoothed_Data1",
    "Smoothed_Data2",
    "Unsmoothed_Diff",
    "Data1",
    "Data2",
]


def load_map(filename, mask5=0, mask3=0):
    """Load a SHAPE-MaP .map file and return data, errors, and sequence."""
    # vs original (open_map): opened with mode "rU" (removed in Python 3.11)
    # and called sys.exit() on errors; here we raise ValueError instead.
    path = Path(filename)
    with path.open("r") as data_file:
        datalines = data_file.readlines()

    # vs original: no empty-file or mask-range checks (crashed with IndexError).
    if not datalines:
        raise ValueError(f"Input file {filename} is empty.")
    if len(datalines[0].split()) < 4:
        raise ValueError(
            f"Input file {filename} contains fewer than 4 data columns. "
            "Please provide a file in .map format."
        )

    data = np.array([float(line.split()[1]) for line in datalines], dtype=float)
    errs = np.array([float(line.split()[2]) for line in datalines], dtype=float)
    sequence = "".join(line.split()[3] for line in datalines)
    data, errs = mask_profile(data, errs, mask5=mask5, mask3=mask3)
    return data, errs, sequence


def mask_profile(data, errs, mask5=0, mask3=0):
    """Apply the 5'/3' masks and turn missing values (-999 or NaN) into NaN.

    The part of load_map() after reading the file, for profiles already in memory.
    vs original: NEW (split out of open_map). NaN input counts as missing too.
    """
    data = np.array(data, dtype=float)
    errs = np.array(errs, dtype=float)
    if len(data) != len(errs):
        raise ValueError("data and errs must have the same length.")
    if mask5 < 0 or mask3 < 0:
        raise ValueError("mask5 and mask3 must be non-negative.")
    if mask5 + mask3 > len(data):
        raise ValueError("mask5 + mask3 cannot exceed the sequence length.")

    if mask3:
        data[-mask3:] = -999
        errs[-mask3:] = 0
    if mask5:
        data[:mask5] = -999
        errs[:mask5] = 0

    missing = (data == -999) | np.isnan(data)
    data[missing] = np.nan
    errs[missing] = np.nan
    return data, errs


def smooth(data, err, pad):
    """Smooth reactivity values over a centered window of size 2 * pad + 1."""
    if pad < 0:
        raise ValueError("pad must be non-negative.")

    data = np.asarray(data, dtype=float)
    err = np.asarray(err, dtype=float)
    new_data, new_err = [], []
    mask = [i for i, value in enumerate(data) if value == -999 or np.isnan(value)]

    for _ in range(pad):
        new_data.append(np.nan)
        new_err.append(np.nan)

    for i in range(pad, len(data) - pad):
        data_window = data[i - pad : i + pad + 1]
        err_window = err[i - pad : i + pad + 1]

        masked = np.ma.MaskedArray(data_window, np.isnan(data_window))
        mean = masked.mean()
        # vs original: an all-NaN window appended a numpy "masked" constant;
        # here it is NaN. The centre is NaN then and gets re-masked below,
        # so the output is the same.
        new_data.append(np.nan if np.ma.is_masked(mean) else float(mean))

        squared_errors = np.power(err_window[~np.isnan(err_window)], 2)
        new_err.append(float(np.sqrt(np.sum(squared_errors)) / len(data_window)))

    for _ in range(pad):
        new_data.append(np.nan)
        new_err.append(np.nan)

    for i in mask:
        new_data[i] = np.nan
        new_err[i] = np.nan

    return np.array(new_data), np.array(new_err)


def z_factor(data1, data2, err1, err2, factor=1.96):
    """Calculate per-nucleotide Z-factors."""
    z_factors = []
    for i in range(len(data1)):
        # vs original: `data1[i] == 'nan'` was always False, so NaN only
        # propagated through the arithmetic. The explicit check gives the same
        # values without RuntimeWarnings. Returns an array, not a list.
        if np.isnan(data1[i]) or np.isnan(data2[i]):
            z_factors.append(np.nan)
            continue

        difference = abs(data2[i] - data1[i])
        if difference == 0:
            z_factors.append(np.nan)
        else:
            z_factors.append(1 - (factor * (err2[i] + err1[i]) / difference))

    return np.array(z_factors)


def calc_z_scores(diffs):
    """Calculate standard scores from smoothed differences."""
    mean = np.nanmean(diffs)
    sigma = np.nanstd(diffs)
    # vs original: no guard; SD = 0 divided by zero (inf/NaN plus warnings).
    if sigma == 0 or np.isnan(sigma):
        return np.full(len(diffs), np.nan)
    return np.array((diffs - mean) / sigma)


def parse_find_site(find_site):
    """Return site_pad and site_min from a 'pad,min' string or pair."""
    # vs original: only the window-vs-hits check existed. Malformed strings,
    # negative values and (pad, min) tuples are new.
    if isinstance(find_site, str):
        parts = find_site.split(",")
        if len(parts) != 2:
            raise ValueError("find_site must look like '2,3'.")
        site_pad, site_min = (int(parts[0]), int(parts[1]))
    else:
        site_pad, site_min = find_site
        site_pad, site_min = int(site_pad), int(site_min)

    if site_pad < 0 or site_min < 1:
        raise ValueError("find_site values must be non-negative pad and positive hit count.")
    if site_pad * 2 + 1 < site_min:
        raise ValueError("Binding site window size and hit minimum are incompatible.")
    return site_pad, site_min


def find_significant_indices(diff, z_factors, z_scores, site_pad, site_min, z_thresh, ss_thresh):
    """Identify nucleotide indices that pass deltaSHAPE significance filters."""
    # Same logic as the original STEP 6. `diff` is used only for its length.
    # Kept on purpose: strict `z_factors > z_thresh` here vs `>=` in the plot
    # dots, and window centres skip the first and last site_pad positions.
    significant = []
    for i in range(site_pad, len(diff) - site_pad):
        window = range(i - site_pad, i + site_pad + 1)
        maybes = [
            j
            for j in window
            if z_factors[j] > z_thresh and np.abs(z_scores[j]) >= ss_thresh
        ]
        if len(maybes) >= site_min:
            for index in maybes:
                if index not in significant:
                    significant.append(index)
    return significant


def group_consecutive_with_gaps(indices, max_gap=1):
    """Group zero-based indices, allowing up to max_gap missing indices between hits.

    e.g. [2, 3, 5] -> one region with max_gap=1, two regions with max_gap=0.
    Gap positions are not inserted; groups only contain the original hits.

    vs original: NEW (from deltashape_module_v2). The original grouped strictly
    consecutive runs with itertools.groupby, which equals max_gap=0.
    """
    max_gap = int(max_gap)
    if max_gap < 0:
        raise ValueError("max_gap must be non-negative.")

    sorted_indices = sorted({int(index) for index in indices})
    if not sorted_indices:
        return []

    regions = [[sorted_indices[0]]]
    for index in sorted_indices[1:]:
        if index - regions[-1][-1] - 1 <= max_gap:
            regions[-1].append(index)
        else:
            regions.append([index])
    return regions


def group_consecutive(indices):
    """Group strictly consecutive integer indices (max_gap=0)."""
    return group_consecutive_with_gaps(indices, max_gap=0)


@dataclass
class DeltaShapeResult:
    """Container returned by analyze().

    vs original: NEW. The original kept these as local variables in its main
    block, and its only outputs were the text file and the plot.
    """

    sequence: str
    data1: np.ndarray
    data2: np.ndarray
    err1: np.ndarray
    err2: np.ndarray
    smoothed_data1: np.ndarray
    smoothed_data2: np.ndarray
    smoothed_err1: np.ndarray
    smoothed_err2: np.ndarray
    diff: np.ndarray
    smoothed_diff: np.ndarray
    z_factors: np.ndarray
    z_scores: np.ndarray
    significant_indices: list
    positive_regions: list
    negative_regions: list
    mask5: int = 0
    mask3: int = 0
    pad: int = 1
    z_coeff: float = 1.96
    z_thresh: float = 0
    ss_thresh: float = 1
    site_pad: int = 2
    site_min: int = 3
    merge_gap: int = 0

    def rows(self, include_all=False, fill_nan=-999, magnitude_rank=False):
        """Return output rows as a list of dictionaries."""
        # Same columns and order as the original STEP 9. With include_all,
        # non-significant positions get DeltaSHAPE = 0. vs original: NaN was
        # always written as -999; fill_nan makes that configurable.
        significant = set(self.significant_indices)
        if include_all:
            indices = range(len(self.sequence))
        else:
            indices = sorted(significant)

        rows = []
        for i in indices:
            delta = self.smoothed_diff[i] if i in significant else 0
            values = [
                i + 1,
                self.sequence[i],
                delta,
                self.z_factors[i],
                self.z_scores[i],
                self.smoothed_data1[i],
                self.smoothed_data2[i],
                self.diff[i],
                self.data1[i],
                self.data2[i],
            ]
            rows.append(dict(zip(OUTPUT_COLUMNS, [_replace_nan(value, fill_nan) for value in values])))

        if magnitude_rank:
            rows.sort(reverse=True, key=lambda row: abs(row["DeltaSHAPE"]))
        else:
            rows.sort(key=lambda row: row["Nuc"])
        return rows

    def to_dataframe(self, include_all=False, fill_nan=-999, magnitude_rank=False):
        """Return output rows as a pandas DataFrame."""
        try:
            import pandas as pd
        except ModuleNotFoundError as exc:
            raise ModuleNotFoundError("to_dataframe() requires pandas to be installed.") from exc

        return pd.DataFrame(
            self.rows(
                include_all=include_all,
                fill_nan=fill_nan,
                magnitude_rank=magnitude_rank,
            ),
            columns=OUTPUT_COLUMNS,
        )

    def write(self, filename, include_all=False, fill_nan=-999, magnitude_rank=False):
        """Write deltaSHAPE output rows to a tab-delimited text file."""
        path = Path(filename)
        rows = self.rows(
            include_all=include_all,
            fill_nan=fill_nan,
            magnitude_rank=magnitude_rank,
        )
        with path.open("w", newline="") as output_file:
            output_file.write("\t".join(OUTPUT_COLUMNS) + "\n")
            for row in rows:
                output_file.write("\t".join(str(row[column]) for column in OUTPUT_COLUMNS) + "\n")
        return path

    def plot(self, **kwargs):
        """Plot the deltaSHAPE profile and return (figure, axes)."""
        return plot_deltashape(self, **kwargs)


def analyze(
    map_file1,
    map_file2,
    mask5=0,
    mask3=0,
    pad=1,
    z_coeff=1.96,
    z_thresh=0,
    ss_thresh=1,
    find_site="2,3",
    merge_gap=0,
):
    """Run deltaSHAPE analysis and return a DeltaShapeResult.

    Steps 1-6 are the original's STEP ONE-SIX: load, smooth, subtract,
    Z-factor, standard score, site-window search. merge_gap is new.

    merge_gap controls how significant indices are grouped into regions
    (separately for positive and negative differences):
    0 = strictly consecutive only (original behavior); 1 = merge regions
    separated by one missing index; 2 = up to two; and so on.
    Significance calls are unaffected by merge_gap.
    """
    if z_thresh > 1:
        raise ValueError("Z-factor can never exceed 1.")
    parse_find_site(find_site)
    data1, err1, seq1 = load_map(map_file1)
    data2, err2, seq2 = load_map(map_file2)
    if len(seq1) != len(seq2):
        raise ValueError("Input .map files must contain sequences of the same length.")
    return analyze_arrays(
        data1, err1, data2, err2, seq1,
        mask5=mask5, mask3=mask3, pad=pad, z_coeff=z_coeff, z_thresh=z_thresh,
        ss_thresh=ss_thresh, find_site=find_site, merge_gap=merge_gap,
    )


def analyze_arrays(
    data1,
    err1,
    data2,
    err2,
    sequence,
    mask5=0,
    mask3=0,
    pad=1,
    z_coeff=1.96,
    z_thresh=0,
    ss_thresh=1,
    find_site="2,3",
    merge_gap=0,
):
    """analyze() on profiles in memory instead of .map files.

    data1/err1 and data2/err2 are full-length arrays (one value per nucleotide of
    `sequence`); missing positions are NaN or -999. Same options and result as
    analyze(), so nothing has to be written to disk.

    vs original: NEW. The original only read .map files.
    """
    if z_thresh > 1:
        raise ValueError("Z-factor can never exceed 1.")

    site_pad, site_min = parse_find_site(find_site)
    data1, err1 = mask_profile(data1, err1, mask5=mask5, mask3=mask3)
    data2, err2 = mask_profile(data2, err2, mask5=mask5, mask3=mask3)
    seq1 = str(sequence)

    if len(data1) != len(data2):
        raise ValueError("Input .map files must contain the same number of rows.")
    if len(seq1) != len(data1):
        raise ValueError("sequence length must match the number of positions.")

    smoothed_data1, smoothed_err1 = smooth(data1, err1, pad)
    smoothed_data2, smoothed_err2 = smooth(data2, err2, pad)
    diff = data1 - data2
    # As in the original: err1 is only a dummy argument; smoothed errors are discarded.
    smoothed_diff = smooth(diff, err1, pad)[0]
    z_factors = z_factor(smoothed_data1, smoothed_data2, smoothed_err1, smoothed_err2, z_coeff)
    z_scores = calc_z_scores(smoothed_diff)

    significant_indices = find_significant_indices(
        diff,
        z_factors,
        z_scores,
        site_pad,
        site_min,
        z_thresh,
        ss_thresh,
    )
    positive_regions = group_consecutive_with_gaps(
        (index for index in significant_indices if smoothed_diff[index] >= 0),
        max_gap=merge_gap,
    )
    negative_regions = group_consecutive_with_gaps(
        (index for index in significant_indices if smoothed_diff[index] < 0),
        max_gap=merge_gap,
    )

    return DeltaShapeResult(
        sequence=seq1,
        data1=data1,
        data2=data2,
        err1=err1,
        err2=err2,
        smoothed_data1=smoothed_data1,
        smoothed_data2=smoothed_data2,
        smoothed_err1=smoothed_err1,
        smoothed_err2=smoothed_err2,
        diff=diff,
        smoothed_diff=smoothed_diff,
        z_factors=z_factors,
        z_scores=z_scores,
        significant_indices=significant_indices,
        positive_regions=positive_regions,
        negative_regions=negative_regions,
        mask5=mask5,
        mask3=mask3,
        pad=pad,
        z_coeff=z_coeff,
        z_thresh=z_thresh,
        ss_thresh=ss_thresh,
        site_pad=site_pad,
        site_min=site_min,
        merge_gap=int(merge_gap),
    )


def analyze_with_gap(*args, merge_gap=1, **kwargs):
    """Convenience wrapper for analyze(..., merge_gap=1)."""
    return analyze(*args, merge_gap=merge_gap, **kwargs)


def plot_deltashape(
    result,
    colorfill=False,
    dots=False,
    zdots=False,
    ssdots=False,
    xmin=None,
    xmax=None,
    ymin=None,
    ymax=None,
    ax=None,
    figsize=(11, 4),
):
    """Plot a DeltaShapeResult for notebook use.

    Same plot as the original STEP 8: step line, green/purple significant
    regions, optional dots. vs original: draws on a given `ax` (or a new
    figure of `figsize`), returns (fig, ax) instead of calling plt.show(),
    None (not -999) means automatic axis limits, and the grey mask shading
    is drawn only when mask5/mask3 > 0.
    """
    try:
        import matplotlib.pyplot as plt
    except ModuleNotFoundError as exc:
        raise ModuleNotFoundError("plot_deltashape() requires matplotlib to be installed.") from exc

    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    x = np.arange(1, len(result.smoothed_diff) + 1)
    ax.plot(x, result.smoothed_diff, drawstyle="steps-mid", color="black")
    ax.axhline(0, color="black")

    if result.mask5:
        ax.axvspan(0, result.mask5 + 0.5, color="grey", alpha=0.25)
    if result.mask3:
        ax.axvspan(
            len(result.diff) - result.mask3 + 0.5,
            len(result.diff) + 0.5,
            color="grey",
            alpha=0.25,
        )

    if colorfill:
        _fill_regions(ax, result.positive_regions, result.smoothed_diff, "#3EB452")
        _fill_regions(ax, result.negative_regions, result.smoothed_diff, "#7F3B95")
    else:
        _span_regions(ax, result.positive_regions, "#3EB452")
        _span_regions(ax, result.negative_regions, "#7F3B95")

    ax.set_xlim(1 if xmin is None else xmin, len(result.diff) if xmax is None else xmax)
    valid_s_diff = [value for value in result.smoothed_diff if not np.isnan(value)]
    # vs original: min() of an empty list crashed here.
    if not valid_s_diff:
        raise ValueError("No valid smoothed differences are available to plot.")

    dot_mode = dots or zdots or ssdots
    y_min = min(valid_s_diff) - 0.25 if ymin is None else ymin
    y_max = max(valid_s_diff) + (0.6 if dot_mode else 0.25) if ymax is None else ymax
    ax.set_ylim(y_min, y_max)

    if dot_mode:
        for i in range(len(result.z_scores)):
            if (dots or ssdots) and abs(result.z_scores[i]) >= result.ss_thresh:
                ax.scatter(i + 1, y_max - 0.2, marker="s", s=5, color="none", edgecolor="black", zorder=3)
            if (dots or zdots) and result.z_factors[i] >= result.z_thresh:
                ax.scatter(i + 1, y_max - 0.4, marker="o", s=5, color="black", zorder=3)

    ax.set_xlabel("Nucleotide")
    ax.set_ylabel(r"$\Delta$SHAPE")
    ax.tick_params(which="both", direction="out", top=False, right=False)
    fig.tight_layout()
    return fig, ax


def _replace_nan(value, fill_nan):
    if isinstance(value, (float, np.floating)) and np.isnan(value):
        return fill_nan
    if isinstance(value, np.generic):
        return value.item()
    return value


def _span_regions(ax, regions, color):
    for region in regions:
        ax.axvspan(region[0] + 0.5, region[-1] + 1.5, color=color)


def _fill_regions(ax, regions, smoothed_diff, color):
    for region in regions:
        shade, x_values = [], []
        for i in region:
            shade.extend((smoothed_diff[i], smoothed_diff[i]))
            x_values.extend((i + 0.5, i + 1.5))
        ax.fill_between(x_values, shade, color=color)


def build_parser():
    """Return the argparse parser for the command-line interface.

    The flags match the original deltaSHAPE.py, plus the new --merge-gap.
    vs original: no sys.argv rewriting for negative numbers (argparse already
    accepts e.g. `--ymin -1.5`), and axis limits default to None, not -999.
    """
    import argparse

    parser = argparse.ArgumentParser(
        description=(
            "deltaSHAPE computes statistically significant changes in SHAPE-MaP "
            "reactivity between two conditions (mapFile1 - mapFile2)."
        ),
        epilog="Based on deltaSHAPE v1.0 by Matt Smola (Weeks Lab, UNC).",
    )
    required = parser.add_argument_group("Required files")
    required.add_argument("mapFile1", help="SHAPE-MaP .map file")
    required.add_argument(
        "mapFile2", help="SHAPE-MaP .map file; its values are subtracted from mapFile1"
    )

    data_opt = parser.add_argument_group("Data manipulation")
    data_opt.add_argument("--mask5", type=int, default=0, help="Nucleotides to ignore at the 5' end. Default: 0")
    data_opt.add_argument("--mask3", type=int, default=0, help="Nucleotides to ignore at the 3' end. Default: 0")
    data_opt.add_argument("-p", "--pad", type=int, default=1, help="Smoothing window = 2*pad+1; 0 turns smoothing off. Default: 1")
    data_opt.add_argument("-z", "--Zcoeff", type=float, default=1.96, help="Z-factor coefficient (1.96 = 95%% CI). Default: 1.96")
    data_opt.add_argument("-t", "--Zthresh", type=float, default=0, help="Z-factor cutoff; must be <= 1. Default: 0")
    data_opt.add_argument("-s", "--SSthresh", type=float, default=1, help="Standard score cutoff. Default: 1")
    data_opt.add_argument("-f", "--FindSite", default="2,3", help="'pad,min': min hits within a 2*pad+1 window. Default: 2,3")
    data_opt.add_argument(
        "--merge-gap", type=int, default=0,
        help="Merge same-sign regions separated by up to N missing positions "
             "(affects plot shading only). Default: 0",
    )

    out_opt = parser.add_argument_group("Output")
    out_opt.add_argument("-o", "--out", default="differences.txt", help="Output text file. Default: ./differences.txt")
    out_opt.add_argument("--magrank", action="store_true", help="Sort output by decreasing |deltaSHAPE|")
    out_opt.add_argument("--all", action="store_true", help="Report all nucleotides; insignificant deltaSHAPE = 0")
    out_opt.add_argument("--pdf", action="store_true", help="Save the plot as PDF with the output file's prefix")
    out_opt.add_argument("--noshow", action="store_true", help="Do not open a plot window")
    out_opt.add_argument("--noplot", action="store_true", help="Skip plotting entirely")
    out_opt.add_argument("--dots", action="store_true", help="Mark nucleotides passing Z-factor and standard score filters")
    out_opt.add_argument("--Zdots", action="store_true", help="Mark only nucleotides passing the Z-factor filter")
    out_opt.add_argument("--SSdots", action="store_true", help="Mark only nucleotides passing the standard score filter")
    out_opt.add_argument("--colorfill", action="store_true", help="Shade significant sites between the line and zero")
    out_opt.add_argument("--ymin", type=float, default=None, help="Plot y-axis minimum")
    out_opt.add_argument("--ymax", type=float, default=None, help="Plot y-axis maximum")
    out_opt.add_argument("--xmin", type=float, default=None, help="Plot x-axis minimum")
    out_opt.add_argument("--xmax", type=float, default=None, help="Plot x-axis maximum")
    return parser


def main(argv=None):
    """Command-line entry point. Returns 0 on success."""
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.ymin is not None and args.ymax is not None and args.ymin >= args.ymax:
        parser.error("--ymin must be less than --ymax.")
    if args.xmin is not None and args.xmax is not None and args.xmin >= args.xmax:
        parser.error("--xmin must be less than --xmax.")
    if args.merge_gap < 0:
        parser.error("--merge-gap must be non-negative.")

    try:
        result = analyze(
            args.mapFile1,
            args.mapFile2,
            mask5=args.mask5,
            mask3=args.mask3,
            pad=args.pad,
            z_coeff=args.Zcoeff,
            z_thresh=args.Zthresh,
            ss_thresh=args.SSthresh,
            find_site=args.FindSite,
            merge_gap=args.merge_gap,
        )
    except (ValueError, OSError) as exc:
        parser.exit(1, f"ERROR: {exc}\n")

    # vs original: the text file is written before plotting (the original
    # wrote it after plt.show() returned), and a summary line is printed.
    out_path = result.write(args.out, include_all=args.all, magnitude_rank=args.magrank)
    print(
        f"{len(result.significant_indices)} significant nucleotides "
        f"({len(result.positive_regions)} positive, {len(result.negative_regions)} negative regions) "
        f"-> {out_path}"
    )

    # vs original: with --noshow and no --pdf, the plot is skipped instead of
    # being drawn and thrown away.
    if not args.noplot and (args.pdf or not args.noshow):
        import matplotlib

        if args.noshow:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, _ = result.plot(
            colorfill=args.colorfill,
            dots=args.dots,
            zdots=args.Zdots,
            ssdots=args.SSdots,
            xmin=args.xmin,
            xmax=args.xmax,
            ymin=args.ymin,
            ymax=args.ymax,
        )
        if args.pdf:
            # vs original: split(".t")[0] + ".pdf" broke on paths like results.tmp/out.txt.
            pdf_path = Path(args.out).with_suffix(".pdf")
            fig.savefig(pdf_path, format="pdf")
            print(f"plot -> {pdf_path}")
        if not args.noshow:
            plt.show()
        plt.close(fig)
    return 0


__all__ = [
    "OUTPUT_COLUMNS",
    "DeltaShapeResult",
    "analyze",
    "analyze_arrays",
    "analyze_with_gap",
    "build_parser",
    "calc_z_scores",
    "find_significant_indices",
    "group_consecutive",
    "group_consecutive_with_gaps",
    "load_map",
    "main",
    "mask_profile",
    "parse_find_site",
    "plot_deltashape",
    "smooth",
    "z_factor",
]


if __name__ == "__main__":
    raise SystemExit(main())
