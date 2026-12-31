"""Render paired, signed NH-R1 errors and the prespecified baselines."""

import argparse
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

from . import amide_order_audit as audit

TITLES = {
    "fkbp": "FKBP12 · rapamycin",
    "hbp": "HBP D24R · histamine",
    "hewl": "Lysozyme · chitotriose",
}
INK = "#18334a"
MUTED = "#466078"
DIRECT = "#b44b15"
OUTSIDE = "#18726e"


def figure(pred, result):
    rows = list(audit.paired_table(pred, result))
    fig = Figure(figsize=(12.8, 7.8), facecolor="white")
    fig.text(
        0.072,
        0.94,
        "Predicting the change in backbone amide order",
        color=INK,
        size=18,
        weight="bold",
    )
    fig.text(
        0.072,
        0.896,
        "Bound minus free S²    /    12 Å ANM    /    All ligand heavy atoms    /    One point per paired amide",
        color=MUTED,
        size=11,
    )
    for i, (family, title) in enumerate(TITLES.items()):
        stats = result["scores"]["families"][family]["scores"]["anm12"]["all"]
        paired = [
            row for row in rows if row["family"] == family and row["law"] == "anm12"
        ]
        left = 0.092 + i * 0.307
        ax = fig.add_axes([left, 0.438, 0.253, 0.335])
        ax.set_title(title, loc="left", color=INK, size=12.5, weight="bold", pad=24)
        role = "Sensitivity" if family == "hewl" else "Primary"
        ax.text(
            0,
            1.035,
            f"{role}   ·   {len(paired)} paired amides",
            transform=ax.transAxes,
            size=10,
            color=MUTED,
        )
        ax.axhline(0, color="#98adbc", lw=0.8)
        ax.axvline(0, color="#98adbc", lw=0.8)
        ax.plot(
            [-0.21, 0.21],
            [-0.21, 0.21],
            "--",
            lw=1.3,
            color=INK,
            label="Exact agreement",
        )
        for flag, label, color in (
            (False, "Outside contact site", OUTSIDE),
            (True, "Direct contact", DIRECT),
        ):
            points = [
                (row["observed"], row["heavy"])
                for row in paired
                if row["direct"] == flag
            ]
            x, y = np.asarray(points).reshape(-1, 2).T
            if (
                max(abs(x), default=0) > 0.2
                or min(y, default=0) < -0.32
                or max(y, default=0) > 0.55
            ):
                raise ValueError("A point would be out of range")
            ax.scatter(
                x,
                y,
                s=31 if not flag else 48,
                marker="o" if not flag else "D",
                alpha=0.75 if not flag else 1,
                color=color,
                edgecolor="white",
                lw=0.5,
                label=label,
                zorder=3,
            )
        ax.set(
            xlim=(-0.21, 0.21),
            ylim=(-0.34, 0.58),
            xticks=[-0.2, -0.1, 0, 0.1, 0.2],
            yticks=[-0.3, -0.15, 0, 0.15, 0.3, 0.45],
        )
        ax.set_xlabel("Measured ΔS²", color=INK, labelpad=5)
        if i == 0:
            ax.set_ylabel("Predicted ΔS²", color=INK, labelpad=8)
            handles, labels = ax.get_legend_handles_labels()
        ax.tick_params(length=0, colors=MUTED, pad=5, labelsize=9)
        ax.spines[:].set_visible(False)
        ax.grid(color="#e7edf2", lw=0.75)
        ax.set_axisbelow(True)
        bars = fig.add_axes([left, 0.067, 0.253, 0.16])
        for y, (name, label, col) in enumerate(
            [
                ("heavy", "Explicit ligand", "#a44217"),
                ("geometry", "Geometry", "#315d96"),
                ("packing", "Packing", "#567382"),
                ("zero", "Zero", "#18726e"),
            ]
        ):
            val = stats["errors"][name]["mae"]
            bars.barh(y, val, height=0.52, color=col)
            bars.text(val + 0.0015, y, f"{val:.4f}", va="center", size=9.5, color=INK)
            if i == 0:
                bars.text(
                    -0.002, y, label, ha="right", va="center", size=9.5, color=INK
                )
        bars.set(xlim=(0, 0.078), ylim=(-0.55, 3.55))
        bars.set_axis_off()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        bbox_to_anchor=(0.51, 0.3),
        ncols=3,
        frameon=False,
        labelcolor=INK,
    )
    fig.text(
        0.072, 0.247, "Mean absolute error in ΔS²", weight="bold", size=12, color=INK
    )
    fig.text(
        0.30,
        0.247,
        "Smaller values indicate closer agreement with NMR.",
        size=10.5,
        color=MUTED,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("results", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    pred, result = audit.read(args.predictions, args.results)
    with mpl.rc_context({"svg.hashsalt": "NH-R1", "svg.fonttype": "none"}):
        figure(pred, result).savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
