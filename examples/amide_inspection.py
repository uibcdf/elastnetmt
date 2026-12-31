"""Plot NH-R8 detection and review yield from the local CSV.

Run python examples/amide_inspection.py inspection.svg in the source root.
"""

import argparse
import csv
from pathlib import Path
from statistics import fmean

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import PercentFormatter

TABLE = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/2026-12-27-amide-screen.csv"
)
INK, NOTE, LINE = "#182f48", "#486078", "#dce5ed"
DESIGNS = (
    ("fixed_rms", "Fixed RMS", "#126b68", "o"),
    ("modal_load", "Equal modal load", "#824291", "D"),
)
LABELS = {
    "strain": "Side length",
    "node": "Central node",
    "bend": "Bend angle",
    "vector": "Side vector",
    "end": "Chain end",
    "peak": "Peak",
    "rms": "Global RMS",
}


def read():
    """Use whole proteins only. The two additional FCCH rows repeat observations."""
    with TABLE.open(newline="") as source:
        rows = [
            r
            for r in csv.DictReader(source)
            if r["role"] == "primary"
            and r["structure_index"] == "all"
            and r["sign"] == "both"
            and r["region"] == "all"
        ]
    for key in LABELS:
        for design, *_ in DESIGNS:
            group = [r for r in rows if r["rule"] == key and r["design"] == design]
            if len(group) != 4 or {r["code"] for r in group} != {
                "2JUO",
                "2LZJ",
                "2RQS",
                "9QUX",
            }:
                raise ValueError("Incomplete NH-R8 primary results")
            if any(abs(float(r["inspection_fraction"]) - 0.05) > 1e-10 for r in group):
                raise ValueError("Changed NH-R8 budget")
    return rows


def figure():
    rows = read()
    fig = Figure(figsize=(12.8, 6.4), facecolor="white")
    fig.text(
        0.052,
        0.915,
        "Which local changes deserve a finite rotation check?",
        color=INK,
        weight="bold",
        size=18,
    )
    fig.text(
        0.052,
        0.855,
        "NH-R8    /    Four complete proteins    /    Review 5% of cases    /    A case is one site in one signed proposal",
        color=NOTE,
        size=11,
    )
    ax = fig.add_axes([0.163, 0.22, 0.35, 0.515])
    ax.set_title(
        "A    Share of gaps ≥ 5° detected",
        loc="left",
        pad=15,
        color=INK,
        size=12,
        weight="bold",
    )
    ax.set(
        xlim=(0, 1.06),
        ylim=(6.45, -0.55),
        xticks=[0, 0.25, 0.5, 0.75, 1],
        yticks=range(len(LABELS)),
        yticklabels=list(LABELS.values()),
    )
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=7, colors=NOTE, labelsize=10)
    ax.grid(axis="x", color=LINE, lw=0.9)
    ax.set_axisbelow(True)
    ax.axhspan(-0.55, 1.5, color="#f0f5f8", zorder=-1)
    for j, (design, label, colour, marker) in enumerate(DESIGNS):
        group = [r for r in rows if r["design"] == design]
        means = [
            fmean(float(r["recall"]) for r in group if r["rule"] == k) for k in LABELS
        ]
        ax.scatter(
            means,
            [i + (j - 0.5) * 0.27 for i in range(len(means))],
            c=colour,
            label=label,
            marker=marker,
            s=45,
            zorder=3,
        )
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.46, -0.12),
        ncol=2,
        fontsize=10,
        frameon=False,
        labelcolor=INK,
        handletextpad=0.3,
    )
    fig.text(
        0.575,
        0.767,
        "B    What did those checks find?",
        color=INK,
        size=12,
        weight="bold",
    )
    fig.text(
        0.575, 0.704, "Side-vector rule, all reviews pooled", color=NOTE, size=10.5
    )
    for j, (design, label, colour, _) in enumerate(DESIGNS):
        selected = [r for r in rows if r["design"] == design and r["rule"] == "vector"]
        checked = sum(float(r["inspections"]) for r in selected)
        found = sum(int(r["events"]) - float(r["misses"]) for r in selected)
        fraction = found / checked
        y = 0.524 - 0.218 * j
        fig.text(0.575, y + 0.065, label, color=INK, weight="bold", size=11)
        fig.text(
            0.949,
            y + 0.065,
            f"{fraction:.1%} ≥ 5°",
            ha="right",
            color=colour,
            weight="bold",
            size=11,
        )
        bar = fig.add_axes([0.575, y, 0.374, 0.042])
        bar.barh(0, 1, height=1, color=LINE)
        bar.barh(0, fraction, height=1, color=colour)
        bar.set(xlim=(0, 1), ylim=(-0.5, 0.5))
        bar.set_axis_off()
        fig.text(
            0.575,
            y - 0.047,
            f"{found:,.0f} at or above threshold",
            size=10,
            color=colour,
        )
        fig.text(
            0.949,
            y - 0.047,
            f"{checked - found:,.0f} below",
            size=10,
            color=NOTE,
            ha="right",
        )
    fig.text(
        0.052,
        0.046,
        "A    Each protein has equal weight. Shading marks the primary pair.        B    Each design uses 10,575 of 211,500 checks.",
        size=10,
        color=NOTE,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with mpl.rc_context({"svg.hashsalt": "NH-R8", "svg.fonttype": "none"}):
        figure().savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
