"""Plot the two NH-R7 designs from the local CSV with Matplotlib.

From the source root run python examples/amide_modal_gaps.py gaps.svg.
"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import fmean

import matplotlib as mpl
from matplotlib.figure import Figure

TABLE = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/2026-12-27-amide-modal.csv"
)
INK, MUTED = "#142f46", "#465e72"
SERIES = (
    ("max_gap", "Largest site gap", "#973b1f", "D"),
    ("terminal", "Terminal mean", "#a46706", "s"),
    ("gap", "All sites", "#4c4ca3", "o"),
    ("internal", "Internal mean", "#00746a", "^"),
)


def groups():
    """Use the four complete proteins and retain structure and mode nesting."""
    data = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    with TABLE.open(newline="") as source:
        for r in csv.DictReader(source):
            if r["role"] != "primary":
                continue
            if r["length_unit"] != "angstrom" or r["angle_unit"] != "degree":
                raise ValueError("Expected lengths in Å and angles in degrees")
            key = r["design"], float(r["amplitude"])
            data[key][r["code"]][r["structure_index"]].append(r)
    if len(data) != 10 or any(len(v) != 4 for v in data.values()):
        raise ValueError("Incomplete primary panel")
    return data


def aggregate(group, key):
    if key == "max_gap":
        return max(
            float(row[key]) for p in group.values() for s in p.values() for row in s
        )
    return fmean(
        fmean(fmean(float(row[key]) for row in s) for s in p.values())
        for p in group.values()
    )


def figure():
    data = groups()
    levels = sorted({a for _, a in data})
    fig = Figure(figsize=(12.8, 6.6), facecolor="white")
    fig.text(
        0.056,
        0.92,
        "How large can a local rotation gap be?",
        color=INK,
        size=19,
        weight="bold",
    )
    fig.text(
        0.056,
        0.866,
        "NH-R7    /    Angle between finite and linearized N–H estimates    /    Four complete proteins, three modes, both signs",
        color=MUTED,
        size=11,
    )
    for j, (design, title) in enumerate(
        [
            ("fixed_rms", "A    Same nodal RMS in each mode"),
            ("modal_load", "B    Same modal load in each network"),
        ]
    ):
        ax = fig.add_axes([0.093 + j * 0.475, 0.255, 0.383, 0.506])
        ax.spines[:].set_visible(False)
        ax.set_title(title, color=INK, size=12, weight="bold", loc="left", pad=14)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dae4ea", lw=0.8)
        ax.tick_params(which="both", length=0, labelsize=10, colors=MUTED, pad=7)
        ax.set(
            yscale="log",
            xlim=(-0.15, 5.05),
            ylim=(0.00025, 220),
            xticks=range(5),
            xticklabels=[f"{a:.2f}" for a in levels],
            yticks=[0.001, 0.01, 0.1, 1, 10, 100],
            yticklabels=["0.001°", "0.01°", "0.1°", "1°", "10°", "100°"],
        )
        ax.set_xlabel(
            "RMS per mode (Å)" if j == 0 else "RMS of mode zero (Å)",
            size=10,
            color=INK,
            labelpad=9,
        )
        for key, label, colour, symbol in SERIES:
            values = [aggregate(data[design, a], key) for a in levels]
            ax.plot(
                range(5),
                values,
                marker=symbol,
                color=colour,
                ls="--" if key == "max_gap" else "-",
                ms=6,
                lw=1.9,
                label=label,
            )
            dy = {"gap": 4, "internal": -5}.get(key, 0)
            ax.annotate(
                f"{values[-1]:.2f}°",
                (4, values[-1]),
                xytext=(9, dy),
                textcoords="offset points",
                va="center",
                color=colour,
                weight="bold",
                size=10,
            )
    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="lower center",
        bbox_to_anchor=(0.5, 0.078),
        ncol=4,
        frameon=False,
        fontsize=10,
        labelcolor=INK,
    )
    fig.text(
        0.056,
        0.041,
        "Log scale. Means weight each protein equally. The dashed line follows the largest individual gap across all sites and signs.",
        color=MUTED,
        size=10,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with mpl.rc_context({"svg.hashsalt": "NH-R7", "svg.fonttype": "none"}):
        figure().savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
