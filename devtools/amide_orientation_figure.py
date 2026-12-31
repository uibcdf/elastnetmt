"""NH-R4. Contrast the reference effect with the remaining prediction error."""

import argparse
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from . import amide_free as free
from . import amide_orientation_score as replay
from .amide_order_figure import DIRECT, INK, MUTED, OUTSIDE

BLUE = "#50559e"
LIGHT = "#dce5ed"
METHODS = (
    ("whole", "Whole", DIRECT, "D"),
    ("interior", "Interior", OUTSIDE, "o"),
    ("packed", "Packed", BLUE, "+"),
    ("packing", "Inverse degree", INK, "|"),
)


def style(ax, title, grid):
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, colors=MUTED, labelsize=10, pad=6)
    ax.grid(axis=grid, color=LIGHT, linewidth=0.75)
    ax.set_title(title, loc="left", color=INK, fontsize=12, pad=12, weight="bold")


def terminal(ax, controls):
    style(ax, "A    Central probes with a weak attachment", "y")
    rows = [s for s in controls if s["strength"] in (None, 0.01)]
    lengths = [s["length"] for s in rows]
    for name, label, color, marker in (
        ("whole", "Whole", DIRECT, "D"),
        ("centre", "Centre", OUTSIDE, "o"),
    ):
        y = [np.mean(s["fits"][name]["variance"]) for s in rows]
        ax.plot(lengths, y, lw=2.1, color=color, marker=marker, ms=6)
        ax.text(
            12.55,
            y[-1],
            f"{label}   {y[-1]:.2f}",
            color=color,
            weight="bold",
            va="center",
        )
    ax.set(xlim=(-0.5, 17.4), ylim=(-0.7, 18), yticks=[0, 4, 8, 12, 16], xticks=lengths)
    ax.set_ylabel("Mean angular variance", color=INK, labelpad=6)
    ax.set_xlabel("Appended nodes   ·   bridge stiffness 0.01", color=MUTED, labelpad=8)


def fcch(ax, detail):
    style(ax, "B    FCCH error across the 20 structures", "y")
    x = np.arange(len(detail))
    for i in (8, 15):
        ax.axvspan(i - 0.46, i + 0.46, color="#fcf2e7", zorder=0)
    rows = [detail[str(i)] for i in x]
    ax.vlines(
        x,
        [r["interior"]["mae"] for r in rows],
        [r["whole"]["mae"] for r in rows],
        colors="#a4b3c1",
        lw=1.3,
    )
    for name, _, color, marker in METHODS[:3]:
        ax.plot(
            x,
            [r[name]["mae"] for r in rows],
            color=color,
            ls="",
            marker=marker,
            mfc="white" if name == "interior" else color,
            ms=7 if name == "interior" else 5,
            mew=1.5,
        )
    ax.set(
        ylim=(0, 0.91),
        xlim=(-0.6, 19.6),
        yticks=np.arange(0, 0.9, 0.2),
        xticks=[0, 4, 8, 12, 15, 19],
    )
    ax.set_ylabel("MAE in S²", color=INK, labelpad=6)
    ax.set_xlabel(
        "Structure index   ·   71 amides per structure", color=MUTED, labelpad=8
    )


def comparison(ax, scores, key, title):
    style(ax, title, "x")
    families = free.panel()
    rows = [scores["families"][c] for c in free.PRIMARY] + [scores["primary"]]
    labels = [families[c]["family"] for c in free.PRIMARY] + ["Mean"]
    y = np.arange(len(labels))
    ax.axhspan(3.53, 4.47, color="#ecf4f9", zorder=0)
    for i, row in enumerate(rows):
        a = row["whole_fixed"][key]
        b = row["interior_fixed"][key]
        ax.plot([a, b], [i - 0.18, i], lw=1.5, color="#abbcc9")
    for (name, _, color, marker), offset in zip(
        METHODS, (-0.18, 0, 0.19, 0), strict=True
    ):
        field = name if name == "packing" else name + "_fixed"
        ax.plot(
            [r[field][key] for r in rows],
            y + offset,
            ls="",
            color=color,
            ms=14 if name == "packing" else 7 if name == "packed" else 6,
            marker=marker,
            mfc="white" if name == "interior" else color,
            mew=1.7,
        )
    ax.set(ylim=(4.56, -0.56), yticks=y, yticklabels=labels)
    ax.get_yticklabels()[-1].set_weight("bold")
    if key == "mae":
        ax.set(xlim=(0, 0.35), xticks=np.arange(0, 0.36, 0.05))
    else:
        ax.set(xlim=(-0.3, 0.35), xticks=np.arange(-3, 4) / 10)
        ax.axvline(0, color=MUTED, lw=0.9)


def figure(controls, scores):
    fig = Figure(figsize=(12.4, 8.2), facecolor="white")
    fig.text(
        0.045,
        0.935,
        "How much do the reference axes change predicted amide order?",
        fontsize=17,
        color=INK,
        weight="bold",
    )
    fig.text(
        0.045,
        0.896,
        "NH-R4    /    Synthetic control and four previously studied proteins    /    12 Å ANM, all internal modes, fixed ubiquitin scale",
        fontsize=10.5,
        color=MUTED,
    )
    terminal(fig.add_axes([0.097, 0.594, 0.364, 0.207]), controls["terminal"])
    fcch(fig.add_axes([0.58, 0.594, 0.38, 0.207]), scores["detail"]["2LZJ"])
    handles = [
        Line2D(
            [],
            [],
            ls="",
            color=color,
            label=label,
            marker=marker,
            ms=12 if name == "packing" else 7,
            mew=1.6,
            mfc="white" if name == "interior" else color,
        )
        for name, label, color, marker in METHODS
    ]
    fig.legend(
        handles=handles,
        ncol=4,
        bbox_to_anchor=(0.5, 0.457),
        loc="center",
        frameon=False,
        columnspacing=2.6,
        handletextpad=0.4,
        fontsize=10.5,
        labelcolor=INK,
    )
    comparison(
        fig.add_axes([0.097, 0.125, 0.364, 0.236]),
        scores,
        "mae",
        "C    Mean absolute error in S²    ·    lower is better",
    )
    comparison(
        fig.add_axes([0.58, 0.125, 0.38, 0.236]),
        scores,
        "spearman",
        "D    Site ordering, Spearman ρ    ·    higher is better",
    )
    fig.text(
        0.045,
        0.036,
        "B–D    Interior omits 10% at each end from the fit. Packed uses nodes at or above the median degree. The scored sites stay fixed.",
        color=MUTED,
        size=9.5,
    )
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    archive = replay.read()
    data = replay.score(archive)
    with mpl.rc_context({"svg.hashsalt": "NH-R4", "svg.fonttype": "none"}):
        figure(archive["controls"], data["scores"]["anm12"]).savefig(
            args.output, metadata={"Date": None}
        )
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
