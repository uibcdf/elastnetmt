"""Plot NH-R6 angular errors using Matplotlib and the local CSV.

From the source root run python examples/amide_linearization.py comparison.svg.
"""

import argparse
import csv
from pathlib import Path
from statistics import fmean

import matplotlib as mpl
from matplotlib.figure import Figure

TABLE = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/2026-12-27-amide-linear.csv"
)
INK, MUTED, LINE = "#18334a", "#466078", "#dce5ed"
GREEN, RED, BLUE = "#126d66", "#a74110", "#5458a4"
LABELS = {
    "2JUO": "OST",
    "2LZJ": "FCCH",
    "2RQS": "CsPin",
    "9QUX": "EVH1",
    "2L6B": "NR1C",
    "5MWW": "Sigma 1.1",
}
STEPS = ("gap_sixteenth", "gap_eighth", "gap_quarter", "gap_half", "gap")


def figure():
    """Distinguish target errors from the discrepancy between estimates."""
    with TABLE.open(newline="") as source:
        rows = [row for row in csv.DictReader(source) if row["fit"] == "whole"]
    if len(rows) != 18 or any(r["angle_unit"] != "degree" for r in rows):
        raise ValueError("Expected the six NH-R6 proteins and three strata in degrees")
    fig = Figure(figsize=(12.6, 6.25), facecolor="white")
    fig.text(
        0.05,
        0.92,
        "When is a linearized triplet rotation accurate?",
        weight="bold",
        size=18,
        color=INK,
    )
    fig.text(
        0.05,
        0.865,
        "NH-R6    /    Whole Cα alignment    /    Structure zero versus each target    /    Mean angles in degrees",
        size=11,
        color=MUTED,
    )
    left = fig.add_axes([0.124, 0.265, 0.35, 0.45])
    right = fig.add_axes([0.587, 0.265, 0.37, 0.45])
    for ax, title, grid in (
        (left, "A   Error against deposited N–H at full motion", "x"),
        (right, "B   Angle between estimates at each fraction", "y"),
    ):
        ax.spines[:].set_visible(False)
        ax.set_title(title, loc="left", size=12, weight="bold", color=INK, pad=16)
        ax.tick_params(which="both", length=0, labelsize=10, colors=MUTED, pad=7)
        ax.set_axisbelow(True)
        ax.grid(axis=grid, color=LINE, lw=0.8)

    proteins = {r["code"]: r for r in rows if r["region"] == "all"}
    for i, code in enumerate(LABELS):
        y = proteins[code]
        left.plot(
            [float(y["finite"]), float(y["linear"])],
            [i - 0.09, i + 0.09],
            color="#95abb9",
            lw=2,
        )
    for method, label, offset, colour, marker in (
        ("unchanged", "Fixed", 0, MUTED, "|"),
        ("finite", "Finite fit", -0.09, GREEN, "o"),
        ("linear", "Linearized", 0.09, RED, "D"),
    ):
        left.plot(
            [float(proteins[c][method]) for c in LABELS],
            [i + offset for i in range(len(LABELS))],
            marker=marker,
            color=colour,
            ls="",
            ms=14 if method == "unchanged" else 7,
            mew=2 if method == "unchanged" else 1,
            label=label,
        )
    left.set(
        xlim=(0, 40),
        xticks=range(0, 41, 5),
        ylim=(5.55, -0.58),
        yticks=range(6),
        yticklabels=list(LABELS.values()),
    )
    left.axhspan(3.55, 5.55, color="#eef4f7", zorder=0)
    left.axhline(3.5, ls="--", lw=0.8, color=MUTED)
    for region, label, colour, marker in (
        ("terminal", "Terminal", RED, "s"),
        ("all", "All sites", BLUE, "o"),
        ("internal", "Internal", GREEN, "^"),
    ):
        group = [r for r in rows if r["role"] == "primary" and r["region"] == region]
        values = [fmean(float(r[key]) for r in group) for key in STEPS]
        right.plot(
            range(5), values, color=colour, marker=marker, lw=1.8, ms=6, label=label
        )
        right.annotate(
            f"{values[-1]:.2f}°",
            (4, values[-1]),
            xytext=(8, 3 if region == "all" else -4 if region == "internal" else 0),
            textcoords="offset points",
            va="center",
            size=10,
            color=colour,
            weight="bold",
        )
    right.set(
        yscale="log",
        xlim=(-0.12, 4.84),
        ylim=(0.01, 70),
        xticks=range(5),
        xticklabels=["1/16", "1/8", "1/4", "1/2", "Full"],
        yticks=[0.01, 0.1, 1, 10, 50],
        yticklabels=["0.01°", "0.1°", "1°", "10°", "50°"],
    )
    for ax in (left, right):
        ax.legend(
            frameon=False,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.14),
            ncol=3,
            fontsize=10,
            labelcolor=INK,
            handletextpad=0.5,
            columnspacing=1.5,
        )
    fig.text(
        0.05,
        0.055,
        "A   Shading marks shortened constructs.      B   Four complete proteins, equal weights. Only the full displacement has a deposited target.",
        color=MUTED,
        size=10,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with mpl.rc_context({"svg.hashsalt": "NH-R6", "svg.fonttype": "none"}):
        figure().savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
