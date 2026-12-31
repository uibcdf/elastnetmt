"""Show the held-out NH-R3 scores and the subsequent FCCH soft-mode diagnostic."""

import argparse
import json
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from . import amide_free as model
from . import amide_free_audit as audit
from . import amide_free_score as score
from .amide_order_figure import DIRECT, INK, MUTED, OUTSIDE

BLUE = "#355c99"
LIGHT = "#dbe4eb"
KEYS = (*model.PRIMARY, "mean", *model.SENSITIVITY)


def style(ax):
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, colors=MUTED, labelsize=10, pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=LIGHT, linewidth=0.7)


def comparison(ax, data, field):
    style(ax)
    samples = model.panel()
    for i, key in enumerate(KEYS):
        if key == "mean":
            row = data["primary"]["anm12"]["all"]["average"]
            label = "Primary mean"
        else:
            panel = data["families"][key]["anm12"]["all"]
            row = {name: x["average"] for name, x in panel["profiles"].items()}
            label = samples[key]["family"] + "   ·   " + str(panel["n"])
        x, y = row["packing"][field], row["anm"][field]
        ax.plot([x, y], [i, i], linewidth=2, color="#aebdc8", zorder=2)
        if field == "mae":
            ax.scatter(
                row["constant"][field], i, marker="|", lw=2, s=175, color=BLUE, zorder=3
            )
        ax.scatter(
            x, i, marker="o", s=60, facecolor="white", edgecolor=OUTSIDE, lw=2, zorder=4
        )
        ax.scatter(y, i, marker="D", s=35, color=DIRECT, zorder=5)
        if field == "mae":
            ax.text(
                -0.032,
                i,
                label,
                ha="right",
                va="center",
                transform=ax.get_yaxis_transform(),
                color=INK,
                size=10,
                weight="bold" if key == "mean" else "normal",
            )
    ax.set(ylim=(6.55, -0.52), yticks=[])
    ax.axhspan(3.54, 4.46, color="#e9f2f8", zorder=0)
    ax.axhline(4.62, color=MUTED, lw=0.7, ls="--")
    if field == "mae":
        ax.set(xlim=(0, 0.35), xticks=np.arange(0, 0.36, 0.05))
    else:
        ax.set(xlim=(-0.32, 0.68), xticks=np.arange(-0.2, 0.7, 0.2))
        ax.axvline(0, color=MUTED, lw=0.85)


def figure(data, spectra):
    fig = Figure(figsize=(12.6, 8.35), facecolor="white")
    fig.text(
        0.05,
        0.937,
        "How well does an elastic network predict free-protein amide order?",
        size=17,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.05,
        0.897,
        "One ubiquitin calibration    /    12 Å cutoff    /    Each protein contributes one mean across its deposited structures",
        size=11,
        color=MUTED,
    )
    fig.legend(
        handles=[
            Line2D([], [], marker="D", color=DIRECT, ls="", ms=6, label="Angular ANM"),
            Line2D(
                [],
                [],
                marker="o",
                color=OUTSIDE,
                mfc="white",
                mew=2,
                ls="",
                ms=7,
                label="Inverse degree",
            ),
            Line2D(
                [],
                [],
                marker="|",
                color=BLUE,
                mew=2,
                ms=12,
                ls="",
                label="Constant 0.851 (error only)",
            ),
        ],
        loc="upper left",
        bbox_to_anchor=(0.04, 0.881),
        ncol=3,
        frameon=False,
        fontsize=10.5,
        labelcolor=INK,
        handletextpad=0.2,
    )
    for field, x, title in [
        ("mae", 0.165, "A    Mean absolute error in S²"),
        ("spearman", 0.608, "B    Spearman rank correlation"),
    ]:
        fig.text(x, 0.792, title, color=INK, size=12.5, weight="bold")
        ax = fig.add_axes([x, 0.496, 0.338, 0.273])
        comparison(ax, data, field)
    fig.text(
        0.05,
        0.419,
        "Counts give measured sites. The two proteins below the dashed line have incomplete terminal sequences and are scored separately.",
        color=MUTED,
        size=10,
    )
    fig.text(
        0.05, 0.359, "C    Soft modes in FCCH", size=12.5, color=INK, weight="bold"
    )
    fig.text(
        0.05,
        0.304,
        "Each point represents one of 20 structures.\nThe same 71 sites enter every comparison.",
        size=10.5,
        color=INK,
        linespacing=1.45,
    )
    fig.text(
        0.05,
        0.216,
        "In structures 8 and 15 at 12 Å, the softest\ninternal mode accounts for more than 99%\nof the measured sites’ angular variance.",
        size=10.5,
        color=INK,
        linespacing=1.45,
    )
    fig.text(
        0.05,
        0.128,
        "This check uses the original predictions.\nAll internal modes and structures were kept.",
        size=10,
        color=MUTED,
        linespacing=1.4,
    )
    ax = fig.add_axes([0.465, 0.126, 0.479, 0.244])
    style(ax)
    for law, col, sym in [("anm12", DIRECT, "D"), ("anm14", BLUE, "o")]:
        x = np.array([row[law]["minimum_stiffness"] for row in spectra["2LZJ"]])
        rows = data["families"]["2LZJ"][law]["all"]["profiles"]["anm"]["per_structure"]
        y = np.array([r["mae"] for r in rows])
        ax.scatter(
            x,
            y,
            marker=sym,
            color=col,
            label=law[-2:] + " Å",
            s=40,
            alpha=0.83,
            lw=0.6,
            edgecolor="white",
        )
        if law == "anm12":
            ax.annotate(
                "8, 15",
                (x[15], y[15]),
                xytext=(10, -3),
                textcoords="offset points",
                color=INK,
                fontsize=10,
            )
    ax.set_xscale("log")
    ax.set(xlim=(1.5e-7, 0.35), ylim=(0, 0.94), yticks=np.arange(0, 0.9, 0.2))
    ax.set_ylabel("ANM error in S²", size=10, color=INK, labelpad=8)
    ax.set_xlabel(
        "Lowest internal stiffness in unit-spring coordinates",
        size=10,
        color=INK,
        labelpad=9,
    )
    ax.legend(frameon=False, loc="upper right", ncol=2, fontsize=10, labelcolor=INK)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    _, result = audit.read()
    archive = json.loads(
        model.BASE.with_name(model.BASE.name + "-spectra.json").read_text()
    )
    if archive["inputs"] != {
        p.name: score.mb.digest(p) for p in (score.PRED, score.RESULT)
    }:
        raise ValueError("Wrong spectral record")
    with mpl.rc_context({"svg.hashsalt": "NH-R3", "svg.fonttype": "none"}):
        figure(result["scores"], archive["families"]).savefig(
            args.output, metadata={"Date": None}
        )
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
