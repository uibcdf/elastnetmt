"""Replay the four calibration studies at matched effective stiffness."""

import json
from hashlib import sha256
from pathlib import Path

from devtools import antibody_resolution as antibody
from devtools import interface_resolution as interface
from devtools import ligand_resolution as ligand
from devtools import pdz3_resolution as peptide

ROOT = Path(__file__).parents[1] / "devguide/validation"


def run():
    """Keep placements, receptor laws and endpoint-specific errors separate."""
    sources = {}

    def read(label, study):
        path = ROOT / f"2026-12-27-{label}.json"
        data = json.loads(path.read_text())
        study.verify(data)
        sources[path.name] = {
            "sha256": sha256(path.read_bytes()).hexdigest(),
            "attribution_field": "attribution",
        }
        return data

    rows = []

    def append(case, family, law, metric, units, values):
        rows.append(
            dict(
                case=case,
                family=family,
                law=law,
                metric=metric,
                units=units,
                errors=values,
            )
        )

    molecules = read("ligand-resolution", ligand)
    for law in ligand.LAWS:
        for code, panels in ligand.summarize(molecules, law=law).items():
            append(
                code,
                "MBP" if code.startswith("1ANF") else "AdK",
                law,
                "domain_load",
                "percentage points",
                {
                    name: panels["gap_points"][name + ".relaxed"]
                    for name in ("carbon", "footprint")
                },
            )
    peptides = read("pdz3-resolution", peptide)
    for law in ("ca", "heavy_count", "uniform75"):
        choices = peptide.summarize(peptides, panel="shared", law=law)["options"]
        for metric in ("cycle_error", "max_variant_error"):
            append(
                "T-2F",
                "PDZ3",
                law,
                metric,
                "inverse model spring units",
                {
                    name: choices[name + ".relaxed"][metric]
                    for name in ("backbone", "alpha", "footprint", "all_pairs")
                },
            )
    dimer = read("1tcd-interface", interface)
    for law in dimer["results"]:
        for chain, measurements in interface.summarize(dimer, law=law).items():
            for metric, units in (
                ("gap_points", "percentage points"),
                ("pair_rms_percent", "percent of isolated mean"),
            ):
                append(
                    "1TCD." + chain,
                    "TcTIM",
                    law,
                    metric,
                    units,
                    {
                        name: measurements["models"][name + ".relaxed"][metric]
                        for name in ("binary", "ca", "footprint")
                    },
                )
    fab = read("3pgf-antibody", antibody)
    for law in fab["results"]:
        for field in ("domains", "interface"):
            measurements = antibody.summarize(fab, law=law, field=field)
            for group in ("with", "without"):
                append(
                    "3PGF",
                    "MBP",
                    law,
                    field + "_" + group + "_maltose",
                    "percentage points",
                    {
                        name: measurements[name + ".relaxed"][group + "_gap_points"]
                        for name in ("binary", "ca", "footprint")
                    },
                )
    return dict(
        inputs=sources,
        matching="relaxed effective stiffness",
        scope="calibration against detailed model",
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
