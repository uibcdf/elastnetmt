"""Plot the NH-R5 direction errors from the bundled CSV without molecular data.

From the checkout root run python examples/amide_directions.py directions.svg.
The same command accepts a PNG output path. Only Matplotlib is required.
"""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

DATA = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/2026-12-27-amide-direction.csv"
)
INK, MUTED = "#18334a", "#466078"
WHOLE, INNER, LOCAL = "#aa4814", "#5458a4", "#126d66"


def figure():
    """Compare frozen directions and triplet transport on identical site sets."""
    with DATA.open(newline="") as source:
        rows = list(csv.DictReader(source))
    if not rows or any(row["angle_unit"] != "degree" for row in rows):
        raise ValueError("Expected NH-R5 angular errors in degrees")
    fig = Figure(figsize=(12.2, 5.8), facecolor="white")
    fig.text(
        0.045,
        0.911,
        "How closely do three Cα atoms follow a deposited N–H direction?",
        size=16,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.045,
        0.852,
        "Mean angular error in degrees    /    Lower is better    /    Each target compared with structure zero",
        size=11,
        color=MUTED,
    )
    methods = [
        ("whole", WHOLE, "D", "Unchanged, whole fit"),
        ("interior", INNER, "|", "Unchanged, interior fit"),
        ("triplet", LOCAL, "o", "Carried by the local triplet"),
    ]
    handles = [
        Line2D(
            [],
            [],
            marker=marker,
            color=color,
            ls="",
            ms=13 if marker == "|" else 7,
            label=label,
            mew=2 if marker == "|" else 1,
        )
        for _, color, marker, label in methods
    ]
    fig.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(0.034, 0.767),
        ncol=3,
        frameon=False,
        fontsize=10.5,
        labelcolor=INK,
        handletextpad=0.36,
    )
    for j, (region, title, limit, step) in enumerate(
        (
            ("all", "All eligible amides", 40, 10),
            ("internal", "Internal sites", 40, 10),
            ("terminal", "Terminal sites", 100, 20),
        )
    ):
        ax = fig.add_axes([0.13 + 0.292 * j, 0.19, 0.246, 0.44])
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#dce5ed", lw=0.8)
        ax.tick_params(length=0, colors=MUTED, labelsize=10, pad=7)
        ax.set_title(title, loc="left", fontsize=12, color=INK, weight="bold", pad=13)
        data = [r for r in rows if r["region"] == region]
        for i, row in enumerate(data):
            left, right = float(row["triplet"]), float(row["whole"])
            ax.plot([left, right], [i, i], color="#b3c0c9", lw=2)
            for key, color, marker, _ in methods:
                ax.plot(
                    float(row[key]),
                    i,
                    marker=marker,
                    color=color,
                    ms=13 if marker == "|" else 7,
                    mew=2 if marker == "|" else 1,
                )
        labels = [r["family"] for r in data]
        ax.set(
            ylim=(len(data) - 0.45, -0.55),
            xlim=(0, limit),
            xticks=range(0, limit + 1, step),
            yticks=range(len(data)),
            yticklabels=labels if j == 0 else [],
        )
        ax.axhline(3.5, color=MUTED, lw=0.8, ls="--")
        ax.axhspan(3.52, 5.55, color="#eef4f7", zorder=0)
    fig.text(
        0.045,
        0.061,
        "Shading marks the shortened constructs. Terminal sites are within five positions of either end. The terminal panel uses a wider scale.",
        size=10,
        color=MUTED,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with mpl.rc_context({"svg.hashsalt": "NH-R5", "svg.fonttype": "none"}):
        figure().savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
