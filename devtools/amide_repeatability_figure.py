"""Plot the within-state spread and the four matched prediction errors in NH-R2."""

import argparse
import json
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from . import amide_repeatability_score as score
from .amide_order_figure import DIRECT, INK, MUTED, OUTSIDE, TITLES

GEOM = "#315d96"


def figure(stats):
    panels = stats["anm12"]["windows"]["full"]["families"]
    fig = Figure(figsize=(13.2, 7.7), facecolor="white")
    fig.text(
        0.06,
        0.942,
        "How much does the choice of structure change predicted amide order?",
        color=INK,
        size=17,
        weight="bold",
    )
    fig.text(
        0.06,
        0.899,
        "Two free and two bound structures per protein    /    12 Å ANM    /    Full spectrum    /    Same paired NMR sites throughout",
        size=11,
        color=MUTED,
    )
    fig.text(
        0.06,
        0.83,
        "A    Mean absolute differences in S²",
        size=12.5,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.06,
        0.415,
        "B    Mean absolute error in ΔS² for each free / bound pair",
        size=12.5,
        weight="bold",
        color=INK,
    )
    for i, (key, title) in enumerate(TITLES.items()):
        data = panels[key]
        x = 0.123 + 0.313 * i
        bars = fig.add_axes([x, 0.565, 0.205, 0.145])
        bars.set_title(title, loc="left", color=INK, weight="bold", size=12, pad=22)
        role = "Sensitivity" if key == "hewl" else "Primary"
        bars.text(
            0,
            1.05,
            f"{role}   ·   {data['paired']} paired amides",
            transform=bars.transAxes,
            size=10,
            color=MUTED,
        )
        for y, (label, value, color) in enumerate(
            [
                ("NMR change", data["measured"], OUTSIDE),
                ("Free spread", data["A"]["mean"], GEOM),
                ("Bound spread", data["C"]["mean"], DIRECT),
                ("ΔS² range", data["mean_range"], INK),
            ]
        ):
            bars.barh(y, value, color=color, height=0.58)
            bars.text(-0.002, y, label, ha="right", va="center", color=INK, size=9.5)
            bars.text(
                value + 0.0015, y, f"{value:.4f}", va="center", color=INK, size=9.5
            )
        bars.set(xlim=(0, 0.076), ylim=(3.5, -0.5))
        bars.set_axis_off()
        bars.text(
            0,
            -0.23,
            f"Range exceeds |ΔS²| at {data['larger_range']} of {data['paired']} sites",
            transform=bars.transAxes,
            weight="bold",
            color=INK,
            size=9.5,
        )
        dots = fig.add_axes([x, 0.131, 0.205, 0.19])
        dots.axvline(data["measured"], color=OUTSIDE, ls="--", lw=1.5)
        for y, (pair, cell) in enumerate(data["cells"].items()):
            a, b = [cell[k]["mae"] for k in ("geometry", "heavy")]
            if (
                not 0.015
                < min(a, b, data["measured"])
                <= max(a, b, data["measured"])
                < 0.065
            ):
                raise ValueError("Error outside the plotted range")
            # Offset the two symbols so the near-ties in lysozyme remain visible.
            dots.plot([a, b], [y - 0.16, y + 0.16], color=MUTED, lw=1.0)
            dots.plot(a, y - 0.16, "o", color=GEOM, ms=7)
            dots.plot(b, y + 0.16, "D", color=DIRECT, ms=6)
            dots.text(
                0.013,
                y,
                pair.replace(".", " ").replace("/", " / "),
                ha="right",
                va="center",
                size=9.5,
                color=INK,
            )
        dots.set(
            xlim=(0.015, 0.065),
            ylim=(3.5, -0.5),
            yticks=[],
            xticks=[0.02, 0.03, 0.04, 0.05, 0.06],
        )
        dots.tick_params(length=0, colors=MUTED, pad=6, labelsize=9)
        dots.spines[:].set_visible(False)
        dots.grid(axis="x", color="#dce6ed", lw=0.8)
        dots.set_axisbelow(True)
    fig.legend(
        handles=[
            Line2D([], [], ls="--", color=OUTSIDE, label="Zero change"),
            Line2D([], [], marker="o", ls="", color=GEOM, label="Bound geometry alone"),
            Line2D([], [], marker="D", ls="", color=DIRECT, label="Explicit ligand"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.515, 0.336),
        ncols=3,
        frameon=False,
        labelcolor=INK,
    )
    fig.text(
        0.06,
        0.036,
        "Each site's range spans the four explicit predictions. Pairs share structures and experimental values. Smaller errors indicate closer agreement.",
        size=10,
        color=MUTED,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    stats = score.summarize(json.loads(args.record.read_text()))
    with mpl.rc_context({"svg.hashsalt": "NH-R2", "svg.fonttype": "none"}):
        figure(stats).savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
