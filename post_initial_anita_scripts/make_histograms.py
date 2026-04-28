import os
import re
import glob

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


# ---------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------

ROOT_DIR = "/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs/trgt/graphpad_reads"
OUT_DIR  = os.path.join(ROOT_DIR, "python_histograms_svg")

os.makedirs(OUT_DIR, exist_ok=True)

X_MIN = 0
# change X_MAX in future runs if it increases!!
X_MAX = 6000
BIN_WIDTH = 25

# colours to match the example
ALLELE1_COLOR = "#0000FF"  # blue
ALLELE2_COLOR = "#FF0000"  # red


# ---------------------------------------------------------------------
# HELPERS
# ---------------------------------------------------------------------

def nice_ceil(x, base=5):
    """Round x up to a 'nice' multiple of base."""
    if x <= 0:
        return base
    return int(base * np.ceil(float(x) / base))


def parse_sample_from_dir(sample_dir):
    """
    From a directory name like:
      - 'blood_sample_16_PB_Dec'
      - 'blood_sample_16_QIAGEN_PB_Dec'
      - 'cornea_sample_16'
      - 'cornea_sample_37_1004'
      - 'imm_cornea_sample_34_iHCEC-FE_p8_UCL_June_2025'
    return: (sample_num: int, sample_type: 'blood' or 'cornea')
    or (None, None) if it doesn't match.
    """
    if sample_dir.startswith("blood_"):
        s_type = "blood"
    elif sample_dir.startswith("cornea_") or sample_dir.startswith("imm_cornea_"):
        s_type = "cornea"
    else:
        return None, None

    m = re.search(r'(?:blood|cornea|imm_cornea)_sample_(\d+)', sample_dir)
    if not m:
        return None, None

    sample_num = int(m.group(1))
    return sample_num, s_type


def load_allele_sizes(csv_path):
    """
    Read a single CSV and return (allele1_sizes, allele2_sizes) as numpy arrays.
    Uses sep=None so pandas guesses comma/tab/space.
    Values > X_MAX are dropped (since x-axis is 0-6000).
    """
    df = pd.read_csv(csv_path, sep=None, engine="python")

    cols = {c.lower().strip(): c for c in df.columns}
    if "allele1" not in cols or "allele2" not in cols:
        raise ValueError(
            f"Expected 'allele1' and 'allele2' columns in {csv_path}, "
            f"got columns: {list(df.columns)}"
        )

    a1 = pd.to_numeric(df[cols["allele1"]], errors="coerce").dropna().to_numpy()
    a2 = pd.to_numeric(df[cols["allele2"]], errors="coerce").dropna().to_numpy()

    # filter to 0–X_MAX
    a1 = a1[(a1 >= X_MIN) & (a1 <= X_MAX)]
    a2 = a2[(a2 >= X_MIN) & (a2 <= X_MAX)]

    return a1, a2


def get_bins():
    """Global bins for 0–6000 with fixed BIN_WIDTH."""
    return np.arange(X_MIN - 0.5, X_MAX + BIN_WIDTH + 0.5, BIN_WIDTH)


def prettify_label(sample_dir, sample_type, sample_num):
    """
    Make a human-friendly panel title from the directory name.
    E.g. 'blood_sample_16_QIAGEN_PB_Dec' -> 'Blood 16 QIAGEN PB Dec'
         'cornea_sample_37_1004'        -> 'Cornea 37 1004'
    """
    if sample_type == "blood":
        base = "Blood"
        prefix = "blood_sample_"
    else:
        # lump 'cornea_' and 'imm_cornea_' together as 'Cornea'
        base = "Cornea"
        prefix = "cornea_sample_"
        if sample_dir.startswith("imm_cornea_"):
            prefix = "imm_cornea_sample_"

    # strip prefix up to the sample number
    suffix = re.sub(rf'^{prefix}{sample_num}_?', "", sample_dir)
    suffix = suffix.replace("_", " ").strip()

    if suffix:
        return f"{base} {sample_num} ({suffix})"
    else:
        return f"{base} {sample_num}"


def _add_common_x_ticks(ax):
    """Add major + extra minor ticks on the x-axis (labels only on majors)."""
    # Major ticks every 1000 (0, 1000, ..., 6000)
    major_ticks = np.arange(X_MIN, X_MAX + 1, 1000)
    ax.set_xticks(major_ticks)
    ax.set_xticklabels([str(t) for t in major_ticks])

    # Minor ticks every 500 (unlabelled)
    minor_ticks = np.arange(X_MIN, X_MAX + 1, 500)
    ax.set_xticks(minor_ticks, minor=True)


def _legend_handles():
    """Return consistent legend handles for allele1 and allele2."""
    return [
        Patch(facecolor=ALLELE1_COLOR, edgecolor=ALLELE1_COLOR, label="allele1"),
        Patch(facecolor=ALLELE2_COLOR, edgecolor=ALLELE2_COLOR, label="allele2"),
    ]


def _bump_ylabel_up(ax, delta=0.18):
    """
    Move the y-axis label slightly upward in axes coordinates while preserving
    the current horizontal (x) position.
    """
    label = ax.yaxis.get_label()
    x, y = label.get_position()
    label.set_position((x, y + delta))


def plot_panel_with_ybreak(fig, outer_cell, a1, a2, title):
    """
    Make one panel (one blood or one cornea) inside the given outer GridSpec cell.
    """
    bins = get_bins()
    counts1, _ = np.histogram(a1, bins=bins)
    counts2, _ = np.histogram(a2, bins=bins)
    max_count = int(
        max(counts1.max() if len(counts1) else 0,
            counts2.max() if len(counts2) else 0)
    )

    left_edges = bins[:-1]
    widths = np.diff(bins)

    # If nothing at all, still make a blank panel for consistency
    if max_count == 0:
        inner_gs = outer_cell.subgridspec(1, 1)
        ax = fig.add_subplot(inner_gs[0])
        ax.set_xlim(X_MIN, X_MAX)
        ax.set_ylim(0, 10)
        ax.set_yticks(np.arange(0, 11, 2))
        _add_common_x_ticks(ax)
        ax.set_xlabel("CTG18.1 repeat size", fontweight="bold")
        ax.set_ylabel("Number of CCS reads", fontweight="bold", labelpad = 20)
        _bump_ylabel_up(ax)
        ax.set_title(title, fontsize=10, loc="left", fontweight="bold")
        # remove box
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        return

    use_break = max_count > 10

    if not use_break:
        # Simple one-axis case: use bar plots
        inner_gs = outer_cell.subgridspec(1, 1)
        ax = fig.add_subplot(inner_gs[0])

        ax.bar(left_edges, counts1, width=widths, align="edge",
               color=ALLELE1_COLOR, edgecolor=ALLELE1_COLOR, label="allele1")
        ax.bar(left_edges, counts2, width=widths, align="edge",
               color=ALLELE2_COLOR, edgecolor=ALLELE2_COLOR, label="allele2")

        ax.set_xlim(X_MIN, X_MAX)
        ax.set_ylim(0, 10)
        ax.set_yticks(np.arange(0, 11, 2))
        _add_common_x_ticks(ax)

        ax.set_xlabel("CTG18.1 repeat size", fontweight="bold")
        ax.set_ylabel("Number of CCS reads", fontweight="bold", labelpad = 20)
        _bump_ylabel_up(ax)
        ax.set_title(title, fontsize=10, loc="left", fontweight="bold")

        ax.legend(handles=_legend_handles(), frameon=False, loc="upper right",
                  handlelength=0.8, borderpad=0.2, labelspacing=0.3)

        # remove box (top & right)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    else:
        # Broken y-axis: top + bottom sharing x
        inner_gs = outer_cell.subgridspec(2, 1, height_ratios=[1, 3], hspace=0.05)
        ax_top = fig.add_subplot(inner_gs[0])
        ax_bottom = fig.add_subplot(inner_gs[1], sharex=ax_top)

        # ---- bottom axis: bars truncated at 10 ----
        height1_bottom = np.minimum(counts1, 10)
        height2_bottom = np.minimum(counts2, 10)

        ax_bottom.bar(left_edges, height1_bottom, width=widths, align="edge",
                      color=ALLELE1_COLOR, edgecolor=ALLELE1_COLOR, label="allele1")
        ax_bottom.bar(left_edges, height2_bottom, width=widths, align="edge",
                      color=ALLELE2_COLOR, edgecolor=ALLELE2_COLOR, label="allele2")

        # ---- top axis: only the part above 10, starting from 10 ----
        height1_top = counts1 - 10
        height2_top = counts2 - 10
        mask1_top = height1_top > 0
        mask2_top = height2_top > 0

        if mask1_top.any():
            ax_top.bar(left_edges[mask1_top], height1_top[mask1_top],
                       width=widths[mask1_top], align="edge",
                       bottom=10,
                       color=ALLELE1_COLOR, edgecolor=ALLELE1_COLOR,
                       label="allele1")
        if mask2_top.any():
            ax_top.bar(left_edges[mask2_top], height2_top[mask2_top],
                       width=widths[mask2_top], align="edge",
                       bottom=10,
                       color=ALLELE2_COLOR, edgecolor=ALLELE2_COLOR,
                       label="allele2")

        # x limits
        ax_top.set_xlim(X_MIN, X_MAX)
        ax_bottom.set_xlim(X_MIN, X_MAX)

        # x ticks (only labels/ticks on bottom axis)
        _add_common_x_ticks(ax_bottom)
        ax_top.tick_params(
            axis="x",
            which="both",
            bottom=False,
            top=False,
            labelbottom=False
        )

        # y limits bottom (0–10; ticks 0,2,4,6,8)
        ax_bottom.set_ylim(0, 10)
        ax_bottom.set_yticks(np.arange(0, 10, 2))

        # y limits top: ensure exactly TWO tick labels above 10
        y_max_raw = nice_ceil(max_count * 1.05, base=10)
        if y_max_raw <= 10:
            y_max_raw = 20

        span_needed = y_max_raw - 10
        step = nice_ceil(span_needed / 2.0, base=10)  # one step for each extra tick
        y_top = 10 + 2 * step

        ax_top.set_ylim(10, y_top)
        top_ticks = [10, 10 + step, 10 + 2 * step]
        ax_top.set_yticks(top_ticks)

        # Hide the spines where the break is
        ax_top.spines["bottom"].set_visible(False)
        ax_bottom.spines["top"].set_visible(False)
        # remove right AND top spines for clean look
        ax_top.spines["right"].set_visible(False)
        ax_bottom.spines["right"].set_visible(False)
        ax_top.spines["top"].set_visible(False)      # NEW: hide top spine
        # (ax_bottom top spine is already hidden above)

        # Diagonal lines to indicate break (LEFT SIDE ONLY)
        d = .015  # size of break marker
        kwargs = dict(color='k', clip_on=False)

        # Top: bottom-left diag only
        kwargs.update(transform=ax_top.transAxes)
        ax_top.plot((-d, +d), (-d, +d), **kwargs)

        # Bottom: top-left diag only
        kwargs.update(transform=ax_bottom.transAxes)
        ax_bottom.plot((-d, +d), (1 - d, 1 + d), **kwargs)

        # Labels & title
        ax_bottom.set_xlabel("CTG18.1 repeat size", fontweight="bold")
        ax_bottom.set_ylabel("Number of CCS reads", fontweight="bold", labelpad =20)
        _bump_ylabel_up(ax_bottom)
        ax_top.set_title(title, fontsize=10, loc="left", fontweight="bold")

        # Legend once per panel (fixed handles so allele2 is always present)
        ax_top.legend(handles=_legend_handles(), frameon=False, loc="upper right",
                      handlelength=0.8, borderpad=0.2, labelspacing=0.3)


# ---------------------------------------------------------------------
# 1) Scan directory tree and collect CSVs by sample number
# ---------------------------------------------------------------------

samples = {}  # {sample_num: {"blood": [ {dir, csv}, ...], "cornea": [...] }}

csv_paths = glob.glob(os.path.join(ROOT_DIR, "**", "*.csv"), recursive=True)

for csv_path in csv_paths:
    rel = os.path.relpath(csv_path, ROOT_DIR)
    # first component under ROOT_DIR is the sample directory
    sample_dir = rel.split(os.sep)[0]

    sample_num, sample_type = parse_sample_from_dir(sample_dir)
    if sample_num is None:
        continue

    samples.setdefault(sample_num, {"blood": [], "cornea": []})
    samples[sample_num][sample_type].append({"dir": sample_dir, "csv": csv_path})

# Only keep sample numbers which have at least one blood and one cornea
matched_nums = sorted(
    num for num, d in samples.items()
    if len(d["blood"]) > 0 and len(d["cornea"]) > 0
)

print(f"Found {len(matched_nums)} matched blood/cornea sample numbers: {matched_nums}")

# ---------------------------------------------------------------------
# 2) Make one SVG figure per matched sample number
# ---------------------------------------------------------------------

for num in matched_nums:
    entry = samples[num]

    # Blood panels first, then cornea panels
    panels = [("blood", s) for s in sorted(entry["blood"], key=lambda x: x["dir"])]
    panels += [("cornea", s) for s in sorted(entry["cornea"], key=lambda x: x["dir"])]

    n_panels = len(panels)
    if n_panels == 0:
        continue

    fig = plt.figure(figsize=(7, 3.0 * n_panels))
    outer_gs = fig.add_gridspec(n_panels, 1, hspace=0.4)

    for idx, (stype, info) in enumerate(panels):
        csv_path   = info["csv"]
        sample_dir = info["dir"]

        a1, a2 = load_allele_sizes(csv_path)
        title = prettify_label(sample_dir, stype, num)

        plot_panel_with_ybreak(fig, outer_gs[idx], a1, a2, title)

    fig.suptitle(
        f"Sample {num}: blood / cornea",
        fontsize=12,
        fontweight="bold"
    )
    out_path = os.path.join(OUT_DIR, f"sample_{num:02d}_blood_cornea.svg")
    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)

    print(f"Wrote: {out_path}")