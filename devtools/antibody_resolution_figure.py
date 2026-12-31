"""Plot 3PGF model errors at equal effective stiffness on four measurement scales."""

import argparse
import json
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure

from . import antibody_resolution as study

STYLES = (
    ("binary.relaxed", "Mobile, binary contacts", "#05716c", "o"),
    ("ca.relaxed", "Mobile, Cα cutoff", "#3361a3", "s"),
    ("footprint.relaxed", "Local footprint", "#ae481a", "^"),
)
PANELS = (
    ("domains", "gap_points", "All domain anchors", [0, 0.3, 0.6, 0.9]),
    ("remote", "gap_points", "Distant anchors", [0, 0.8, 1.6, 2.4]),
    ("interface", "gap_points", "Interface mean", [0, 1, 2, 3, 4]),
    ("interface", "pair_rms_percent", "Individual pairs", [0, 5, 10, 15, 20]),
)


def figure(data):
    ink = "#1c2f42"
    fig = Figure(figsize=(12.3, 5.2), facecolor="white")
    fig.text(
        0.04,
        0.91,
        "How closely does each model recover the antibody response?",
        weight="bold",
        size=17,
        color=ink,
    )
    fig.text(
        0.04,
        0.84,
        "3PGF    /    Reference weighted by atomic contacts    /    Matched effective stiffness    /    Smaller errors are closer",
        size=11,
        color="#475c70",
    )
    labels = [
        "12 Å  ·  Maltose",
        "12 Å  ·  No sugar",
        "14 Å  ·  Maltose",
        "14 Å  ·  No sugar",
    ]
    for col, (field, score, title, ticks) in enumerate(PANELS):
        ax = fig.add_axes([0.16 + 0.213 * col, 0.273, 0.173, 0.425])
        for y in range(4):
            ax.axhline(y, lw=0.8, color="#dbe3eb", zorder=0)
        for i, (key, label, color, symbol) in enumerate(STYLES):
            vals = []
            for law in study.RADII:
                row = study.summarize(data, law, field)[key]
                vals.extend([row["with_" + score], row["without_" + score]])
            ax.scatter(
                vals,
                [y + (1 - i) * 0.175 for y in (3, 2, 1, 0)],
                s=52,
                marker=symbol,
                color=color,
                label=label,
                edgecolors="white",
                linewidths=0.6,
                zorder=3,
            )
        ax.set_title(title, loc="left", size=11.6, weight="bold", color=ink, pad=10)
        ax.set(
            xlim=(-0.04 * ticks[-1], ticks[-1] * 1.04), ylim=(-0.45, 3.45), xticks=ticks
        )
        ax.set_yticks([3, 2, 1, 0], labels if col == 0 else [""] * 4)
        ax.set_xlabel(
            "RMS error (%)" if col == 3 else "Gap (percentage points)",
            color=ink,
            labelpad=7,
        )
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=5, colors=ink)
        ax.grid(axis="x", color="#ebeff3", lw=0.7)
        ax.set_axisbelow(True)
        if col == 0:
            handles, names = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        names,
        loc="lower center",
        bbox_to_anchor=(0.54, 0.025),
        frameon=False,
        ncols=3,
        labelcolor=ink,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = json.loads(args.record.read_text())
    study.verify(data)
    with mpl.rc_context({"svg.hashsalt": "3PGF-R1", "svg.fonttype": "none"}):
        figure(data).savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
