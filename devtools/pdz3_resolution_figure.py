"""Render the primary PDZ3-R1 comparison from the checked archive."""

import argparse
import json
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure

from . import pdz3_resolution as study

MODELS = {
    "backbone": "Backbone (28)",
    "alpha": "Cα only (7)",
    "footprint": "Existing edges",
    "all_pairs": "All site pairs",
}
INK = "#192e44"
MUTED = "#495f70"


def figure(data):
    """Keep signed errors for the four variants beside each model's cycle."""
    rows = study.summarize(data)["options"]
    ref = rows["heavy.unit"]
    selected = [rows[f"{key}.relaxed"] for key in MODELS]
    errors = np.asarray([row["D"] for row in selected]) - ref["D"]
    cycles = [row["cycle_D"] for row in selected]
    fig = Figure(figsize=(11, 4.35), facecolor="white")
    fig.text(
        0.02,
        0.91,
        "Peptide resolution in PDZ3 bound to T-2F",
        size=17,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.02,
        0.84,
        "Shared nodes   /   7.8 Å receptor network   /   Matched effective stiffness   /   Reduced GNM units",
        size=10,
        color=MUTED,
    )
    left = fig.add_axes([0.154, 0.16, 0.40, 0.48])
    right = fig.add_axes([0.62, 0.16, 0.35, 0.48])
    fig.text(
        0.02,
        0.72,
        "A    Error in the peptide effect by variant",
        size=12,
        color=INK,
        weight="bold",
    )
    fig.text(0.62, 0.72, "B    Mutation cycle", size=12, color=INK, weight="bold")
    cmap = LinearSegmentedColormap.from_list("error", ["#176f99", "#f4f6f6", "#b9461f"])
    # Keep the matrix cells as editable vector paths alongside the labels.
    bounds = np.arange(5) - 0.5
    left.pcolormesh(bounds, bounds, errors, cmap=cmap, vmin=-0.05, vmax=0.05)
    left.invert_yaxis()
    left.set_yticks(range(4), list(MODELS.values()))
    left.set_xticks(range(4), ["WT", "G330T", "H372A", "Double"])
    for (i, j), delta in np.ndenumerate(errors):
        left.text(
            j,
            i,
            f"{delta:+.4f}",
            ha="center",
            va="center",
            size=11,
            color="white" if abs(delta) > 0.03 else INK,
        )
    for pos in [0.5, 1.5, 2.5]:
        left.axhline(pos, lw=2, color="white")
        left.axvline(pos, lw=2, color="white")
    target = ref["cycle_D"]
    right.set_ylim(3.5, -0.5)
    right.set_xlim(-0.103, -0.033)
    right.set_xticks([-0.10, -0.08, -0.06, -0.04])
    right.set_yticks([])
    right.axvline(target, ls="--", color=MUTED, lw=1.3)
    for i, value in enumerate(cycles):
        right.axhline(i, color="#e4e9ec", lw=1, zorder=0)
        right.plot([target, value], [i, i], color="#778e9e", lw=2)
        right.scatter(value, i, s=55, color=INK, zorder=3)
        right.annotate(
            f"{value:.4f}",
            (value, i),
            xytext=(11, 0),
            textcoords="offset points",
            va="center",
            color=INK,
            size=10,
            backgroundcolor="white",
        )
    for ax in (left, right):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7, colors=INK)
    fig.text(
        0.02,
        0.038,
        "Error = D(model) − D(heavy). Positive values indicate less suppression.",
        size=9.5,
        color=MUTED,
    )
    fig.text(
        0.62,
        0.038,
        f"Dashed line = 58-atom reference ({target:.5f})",
        size=9.5,
        color=MUTED,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = json.loads(args.record.read_text())
    study.verify(data)
    with mpl.rc_context({"svg.hashsalt": "PDZ3-R1", "svg.fonttype": "none"}):
        figure(data).savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
