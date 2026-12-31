"""Render the two empirical distributions of 1TCD distance-variance errors."""

import argparse
import json
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

from . import interface_resolution as study

STYLES = (
    ("binary.relaxed", "Mobile, binary contacts", "#05716c", "-"),
    ("ca.relaxed", "Mobile, Cα cutoff", "#3361a3", "--"),
    ("footprint.relaxed", "Local footprint", "#ae481a", "-."),
)


def figure(data):
    ink = "#1c2f42"
    fig = Figure(figsize=(10.8, 5.2), facecolor="white")
    fig.text(
        0.06,
        0.92,
        "Errors across the 1TCD interface",
        weight="bold",
        size=17,
        color=ink,
    )
    fig.text(
        0.06,
        0.855,
        "595 internal distances per chain    /    12 Å ANM    /    Matched effective stiffness",
        size=11,
        color="#475c70",
    )
    for i, ch in enumerate("AB"):
        ax = fig.add_axes([0.105 + 0.473 * i, 0.25, 0.395, 0.48])
        panel = data["results"]["anm12"][ch]
        variances = panel["pair_variances"]
        ref = np.asarray(variances["count.raw"])
        for key, label, color, style in STYLES:
            errors = 100 * np.abs(variances[key] - ref) / panel["B"]["mean"]
            ordered = np.sort(errors)
            x = np.r_[0, ordered, ordered[-1] + 100]
            y = 100 * np.r_[0, np.arange(1, len(ref) + 1), len(ref)] / len(ref)
            ax.step(x, y, where="post", color=color, ls=style, lw=2.1, label=label)
        ax.set_title(
            "Chain " + ch, loc="left", size=12, color=ink, weight="bold", pad=11
        )
        ax.set(xlim=(0, 60), ylim=(0, 102), yticks=[0, 25, 50, 75, 100])
        ax.spines[:].set_visible(False)
        ax.grid(axis="y", color="#dbe3eb", lw=0.8)
        ax.tick_params(length=0, colors=ink, pad=5)
        ax.set_axisbelow(True)
        if i == 0:
            ax.set_ylabel("Pairs within the error limit (%)", labelpad=8, color=ink)
            handles, labels = ax.get_legend_handles_labels()
    fig.text(
        0.536,
        0.136,
        "Absolute error in distance variance (% of the isolated-chain mean)",
        ha="center",
        size=10.5,
        color=ink,
    )
    fig.legend(
        handles,
        labels,
        loc="lower center",
        bbox_to_anchor=(0.52, 0.013),
        frameon=False,
        ncols=3,
        handlelength=3.0,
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
    with mpl.rc_context({"svg.hashsalt": "1TCD-R1", "svg.fonttype": "none"}):
        figure(data).savefig(args.output, metadata={"Date": None})
    if args.output.suffix == ".svg":
        lines = args.output.read_text().splitlines()
        args.output.write_text("".join(line.rstrip() + "\n" for line in lines))
