"""Compare the NH-R9 inspection budgets and the time spent using them.

Run python examples/amide_mixtures.py mixtures.svg in the source root.
"""

import argparse
import csv
from pathlib import Path
from statistics import fmean

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.ticker import PercentFormatter

BASE = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/2026-12-28-amide-mixtures"
)
PRIMARY = {"2JUO": 10, "2LZJ": 20, "2RQS": 20, "9QUX": 20}
GRID = (0.05, 0.1, 0.25, 0.5, 1.0)
INK, NOTE, LINE = "#182f48", "#486078", "#dce5ed"
POLICIES = {
    "none": ("No fits", "#96a9ba"),
    "proposal": ("Per proposal", "#824291"),
    "batch": ("Shared", "#126b68"),
    "all": ("All sites", "#385879"),
}


def read():
    """Count each amplitude and each timed structure once per protein."""
    with BASE.with_suffix(".csv").open(newline="") as source:
        rows = [
            r
            for r in csv.DictReader(source)
            if r["role"] == "primary"
            and r["structure_index"] == "all"
            and r["group"] == "mixture"
            and r["amplitude"] != "all"
            and r["sign"] == "both"
            and r["rule"] == "vector"
        ]
    fractions = {}
    for policy in ("batch", "proposal"):
        curve = []
        for level in GRID:
            group = [
                r
                for r in rows
                if r["allocation"] == policy and float(r["amplitude"]) == level
            ]
            if sorted(r["code"] for r in group) != sorted(PRIMARY):
                raise ValueError("Incomplete amplitude stratum")
            curve.append(fmean(float(r["inspection_fraction"]) for r in group))
        if abs(fmean(curve) - 0.05) > 1e-10:
            raise ValueError("Changed inspection budget")
        fractions[policy] = curve
    with BASE.with_name(BASE.name + "-clock.csv").open(newline="") as source:
        times = [r for r in csv.DictReader(source) if r["code"] in PRIMARY]
    expected = sorted((c, i) for c, n in PRIMARY.items() for i in range(n))
    measured = {}
    for policy in POLICIES:
        group = [
            r for r in times if r["policy"] == policy and r["time_unit"] == "second"
        ]
        if sorted((r["code"], int(r["structure_index"])) for r in group) != expected:
            raise ValueError("Incomplete timing records")
        measured[policy] = (
            sum(float(r["total"]) for r in group),
            sum(int(r["calls"]) for r in group),
            sum(int(r["found"]) for r in group),
        )
    return fractions, measured


def figure():
    fractions, measured = read()
    fig = Figure(figsize=(12.8, 6.0), facecolor="white")
    fig.text(
        0.05,
        0.91,
        "How far does a 5% inspection budget go?",
        size=18,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.05,
        0.845,
        "NH-R9    /    Directed side change    /    70 starting structures    /    100 signed mixtures per structure",
        color=NOTE,
        size=11,
    )
    ax = fig.add_axes([0.083, 0.255, 0.37, 0.43])
    fig.text(
        0.05,
        0.744,
        "A    Fraction of sites checked at each RMS",
        color=INK,
        size=12,
        weight="bold",
    )
    ax.set(
        xlim=(-0.55, 4.55),
        ylim=(0, 0.155),
        xticks=range(5),
        xticklabels=[f"{v:.2f}" for v in GRID],
        yticks=[0, 0.05, 0.10, 0.15],
    )
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.spines[:].set_visible(False)
    ax.grid(axis="y", color=LINE)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=7, colors=NOTE, labelsize=10)
    ax.set_xlabel("Nodal RMS displacement (Å)", color=NOTE, size=10, labelpad=6)
    for j, (policy, curve) in enumerate(fractions.items()):
        label, color = POLICIES[policy]
        ax.bar(
            [k + (j - 0.5) * 0.36 for k in range(len(curve))],
            curve,
            width=0.33,
            color=color,
            label=label,
        )
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.23),
        ncol=2,
        frameon=False,
        fontsize=10,
        labelcolor=INK,
    )
    fig.text(
        0.51,
        0.744,
        "B    Time and detections after sampling",
        color=INK,
        size=12,
        weight="bold",
    )
    fig.text(0.795, 0.656, "Seconds", ha="right", color=NOTE, size=10)
    fig.text(0.863, 0.656, "Fit calls", ha="right", color=NOTE, size=10)
    fig.text(0.953, 0.656, "Gaps ≥ 5°", ha="right", color=NOTE, size=10)
    for j, (policy, (seconds, calls, found)) in enumerate(measured.items()):
        label, color = POLICIES[policy]
        y = 0.555 - 0.116 * j
        fig.text(0.51, y, label, color=INK, size=10.5)
        bar = fig.add_axes([0.602, y - 0.008, 0.123, 0.038])
        bar.barh(0, seconds, height=1, color=color, snap=False)
        bar.set(xlim=(0, measured["all"][0]), ylim=(-0.5, 0.5))
        bar.set_axis_off()
        fig.text(
            0.795, y, f"{seconds:.2f}", color=INK, ha="right", size=10.5, weight="bold"
        )
        fig.text(0.863, y, f"{calls:,}", color=INK, ha="right", size=10.5)
        fig.text(0.953, y, f"{found:,}", color=INK, ha="right", size=10.5)
    fig.text(
        0.05,
        0.044,
        "A    Mean over four proteins, including ties.          B    One timed pass per structure and policy. Each call fits one site across selected proposals.",
        size=10,
        color=NOTE,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with mpl.rc_context({"svg.hashsalt": "NH-R9", "svg.fonttype": "none"}):
        figure().savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
