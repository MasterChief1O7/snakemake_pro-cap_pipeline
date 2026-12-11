"""QC and summary plots."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from .peaks import low_height_threshold  # noqa: E402

STYLE = {
    "font.size": 14,
    "axes.linewidth": 1.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.size": 6,
    "xtick.major.width": 1.5,
    "ytick.major.size": 6,
    "ytick.major.width": 1.5,
    "savefig.dpi": 150,
    "savefig.bbox": "tight",
}


def set_style():
    plt.rcParams.update(STYLE)


def _safe_log10(x):
    x = np.asarray(x, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.log10(x)
    out[~np.isfinite(out)] = np.nan
    return out


def _counts_text(ax, text, loc="lower right"):
    x, ha = (0.98, "right") if "right" in loc else (0.02, "left")
    y, va = (0.02, "bottom") if "lower" in loc else (0.98, "top")
    ax.text(x, y, text, ha=ha, va=va, transform=ax.transAxes, fontsize=11)


def _empty(ax, msg="no pairs"):
    ax.text(0.5, 0.5, msg, ha="center", va="center", transform=ax.transAxes)
    ax.set_axis_off()


def peak_height_hist(peaks, bins=100, title=""):
    """log10 height histogram of raw peaks with the background cut-off."""
    fig, ax = plt.subplots(figsize=(7, 5))
    if peaks.empty:
        _empty(ax, "no peaks")
        return fig
    thr = low_height_threshold(peaks["height"], bins=bins)
    kept = int((peaks["height"] > thr).sum())
    ax.hist(_safe_log10(peaks["height"]), bins=bins, color="0.4")
    ax.axvline(np.log10(thr), c="k", ls="--", label=f"threshold: {thr:.3g}")
    ax.set(xlabel="log10(peak height)", ylabel="Number of peaks", title=title)
    ax.legend(loc="upper right", frameon=False)
    _counts_text(ax, f"total: {len(peaks)}\nkept: {kept}\nremoved: {len(peaks) - kept}")
    return fig


def pair_coverage_qc(pairs, min_coverage, title=""):
    """Distributions of rev/fwd coverage around best pairs, with the cut-off."""
    fig, axes = plt.subplots(1, 3, figsize=(17, 5), constrained_layout=True)
    if pairs.empty:
        for ax in axes:
            _empty(ax)
        return fig
    passed = int(
        ((pairs["rev_cov"] >= min_coverage) & (pairs["fwd_cov"] >= min_coverage)).sum()
    )
    logthr = np.log10(min_coverage) if min_coverage > 0 else None
    for ax, col, color in [
        (axes[0], "rev_cov", "tab:red"),
        (axes[1], "fwd_cov", "tab:green"),
    ]:
        ax.hist(_safe_log10(pairs[col]), bins=50, color=color, alpha=0.8)
        if logthr is not None:
            ax.axvline(logthr, c="k", ls="--", label=f"threshold: {min_coverage}")
            ax.legend(loc="best", frameon=False)
        ax.set(xlabel=f"log10({col.split('_')[0]} coverage)", ylabel="Number of pairs")
    _counts_text(
        axes[1], f"total: {len(pairs)}\nkept: {passed}\nremoved: {len(pairs) - passed}"
    )

    x, y = _safe_log10(pairs["fwd_cov"]), _safe_log10(pairs["rev_cov"])
    ok = np.isfinite(x) & np.isfinite(y)
    h = axes[2].hist2d(x[ok], y[ok], bins=50, cmap="viridis", cmin=1)
    fig.colorbar(h[3], ax=axes[2], shrink=0.8, label="Number of pairs")
    if logthr is not None:
        axes[2].axvline(logthr, c="w", ls="--")
        axes[2].axhline(logthr, c="w", ls="--")
    axes[2].set(xlabel="log10(fwd coverage)", ylabel="log10(rev coverage)")
    fig.suptitle(title)
    return fig


def pair_length_hist(pairs, title=""):
    """Histogram of pair lengths (distance between the rev and fwd peak)."""
    fig, ax = plt.subplots(figsize=(7, 5))
    if pairs.empty:
        _empty(ax)
        return fig
    lengths = pairs["end"] - pairs["start"]
    ax.hist(lengths, bins=60, color="tab:blue")
    ax.axvline(
        lengths.median(), c="k", ls="--", label=f"median: {lengths.median():.0f} bp"
    )
    ax.set(xlabel="Pair length (bp)", ylabel="Number of pairs", title=title)
    ax.legend(loc="upper right", frameon=False)
    _counts_text(ax, f"n = {len(pairs)}", loc="upper left")
    return fig


def adjacent_distance_plot(pairs, title=""):
    """2D histogram of distances to the next upstream vs downstream pair."""
    pairs = pairs.sort_values(["chrom", "start"])
    centers = (pairs["start"] + pairs["end"]) // 2
    d = []
    for _, c in centers.groupby(pairs["chrom"]):
        gaps = np.diff(c.to_numpy())
        d.append(np.column_stack([gaps[:-1], gaps[1:]]))  # (upstream, downstream)
    d = np.vstack(d) if d else np.empty((0, 2))
    d = d[(d > 0).all(axis=1)]

    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_axes([0.1, 0.1, 0.65, 0.65])
    if len(d) < 2:
        _empty(ax, "too few pairs")
        return fig
    ax_x = fig.add_axes([0.1, 0.77, 0.65, 0.18], sharex=ax)
    ax_y = fig.add_axes([0.77, 0.1, 0.18, 0.65], sharey=ax)
    up, down = np.log10(d[:, 0]), np.log10(d[:, 1])
    ax.hist2d(down, up, bins=60, cmap="viridis", cmin=1)
    ax.set(
        xlabel="log10(distance to next downstream pair, bp)",
        ylabel="log10(distance to next upstream pair, bp)",
    )
    ax_x.hist(down, bins=60, color="0.4")
    ax_y.hist(up, bins=60, color="0.4", orientation="horizontal")
    med = 10 ** np.median(down)
    ax_x.axvline(np.median(down), c="k", ls="--", label=f"median: {med:.0f} bp")
    ax_x.legend(frameon=False, fontsize=10)
    ax_x.tick_params(labelbottom=False)
    ax_y.tick_params(labelleft=False)
    ax_x.set_title(title)
    return fig


def coverage_pileup(cov_rev, cov_fwd, flank, bin_size, vmax=0.1, title=""):
    """Heatmaps of rev, fwd and combined coverage around pair centres.

    Rows are pairs (sorted by length by the caller), columns are bins of
    ``bin_size`` bp spanning ``-flank .. +flank`` around the pair centre.
    """
    fig, axes = plt.subplots(
        1, 3, figsize=(10, 10), sharex=True, sharey=True, constrained_layout=True
    )
    if cov_rev.size == 0:
        for ax in axes:
            _empty(ax)
        return fig
    nbins = cov_rev.shape[1]
    kw = dict(aspect="auto", vmin=0, vmax=vmax, origin="lower", interpolation="none")
    panels = [
        (cov_rev, "Reds", "rev"),
        (cov_fwd, "Greens", "fwd"),
        ((cov_rev + cov_fwd) / 2, "Blues", "mean(fwd, rev)"),
    ]
    for ax, (data, cmap, name) in zip(axes, panels):
        im = ax.imshow(data, cmap=cmap, **kw)
        cb = fig.colorbar(
            im, ax=ax, orientation="horizontal", pad=0.01, ticks=[0, vmax]
        )
        cb.set_ticklabels(["0", f"≥{vmax}"])
        ax.axvline(nbins / 2 - 0.5, c="k", ls="--", alpha=0.3)
        ax.set_title(name)
    axes[0].set_xticks(
        [-0.5, nbins / 2 - 0.5, nbins - 0.5],
        [f"-{flank / 1000:g}", "0", f"+{flank / 1000:g}"],
    )
    axes[0].set_ylabel(f"pairs, sorted by length (n = {cov_rev.shape[0]})")
    fig.supxlabel("Distance from pair centre (kb)")
    fig.suptitle(title)
    return fig


def save(fig, path):
    fig.savefig(path)
    plt.close(fig)
