"""Sweep pocket PRS in 181L–1L17 and compare chain environments in 1BRS."""

import argparse
import csv
import json
from hashlib import file_digest
from itertools import product
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

from .family_prs_181l import _NODES, _POCKET_CUTOFF, pocket_atoms

_CUTOFFS = (8, 10, 12)
_MODES = (5, 10, 20)
_INTERFACE_DISTANCE = 8.0


def _input_identity(path):
    with path.open("rb") as stream:
        return {"file": path.name, "sha256": file_digest(stream, "sha256").hexdigest()}


def _family_cases(source, homolog, pocket):
    for cutoff, count in product(_CUTOFFS, _MODES):
        result = enm.family_perturbation_response(
            {"181L": source, "1L17": homolog},
            sources=pocket,
            selection=_NODES,
            cutoff=f"{cutoff} angstrom",
            n_modes=count,
            sparse=True,
        )
        yield cutoff, count, result.responses


def _chain_cases(source):
    full_selection = f'{_NODES} and (chain_id == "A" or chain_id == "D")'
    isolated_selection = f'{_NODES} and chain_id == "A"'
    nodes = np.asarray(msm.select(source, selection=full_selection))
    chain_a = np.asarray(msm.select(source, selection=isolated_selection))
    retained = np.flatnonzero(np.isin(nodes, chain_a))
    distances = msm.structure.get_distances(
        source,
        selection=nodes[retained],
        selection_2=nodes[~np.isin(nodes, chain_a)],
        structure_indices=0,
        pbc=False,
    )
    distance_values = puw.get_value(distances[0], to_unit="angstrom")
    interface = np.flatnonzero((distance_values <= _INTERFACE_DISTANCE).any(axis=1))

    for cutoff in _CUTOFFS:
        length = f"{cutoff} angstrom"
        full = enm.AnisotropicNetworkModel(
            source, selection=full_selection, cutoff=length, pbc=False
        )
        if not np.array_equal(full.atom_indices, nodes):
            raise ValueError("The 1BRS models must preserve the declared source axes.")
        for count in _MODES:
            yield (
                cutoff,
                count,
                full.compare_subsystem_response(
                    retained, sources=interface, n_modes=count
                ).responses,
            )


def _write_sweep(output, source, reference, cases, description, controls=()):
    output.mkdir()
    original_axes = {}
    sweeps = {}
    configurations = {}
    for cutoff, count, responses in cases:
        configuration = f"{cutoff}A-{count}modes"
        archives = {}
        for label, response in responses.items():
            axes = (response.source_atoms, response.receiver_atoms)
            expected = original_axes.setdefault(label, axes)
            if not all(
                np.array_equal(a, b) for a, b in zip(axes, expected, strict=True)
            ):
                raise ValueError(f"PRS axes changed across configurations for {label}.")
            filename = f"{label}-{configuration}.npz"
            response.save(output / filename)
            archives[label] = filename
            sweeps.setdefault(label, {})[configuration] = output / filename
        configurations[configuration] = {
            "cutoff_angstrom": cutoff,
            "n_modes": count,
            "archives": archives,
            "rms_sensitivity_change": {},
        }

    reference_atoms = original_axes[reference][1]
    groups = msm.get(source, element="atom", selection=reference_atoms, group_id=True)
    rows = []
    for label in sweeps:
        if label == reference:
            continue
        atom_map = {
            int(ref): int(atom)
            for ref_axis, axis in zip(
                original_axes[reference], original_axes[label], strict=True
            )
            for ref, atom in zip(ref_axis, axis, strict=True)
        }
        for measure in ("raw", "normalized"):
            summary = enm.summarize_prs_robustness(
                sweeps[reference], sweeps[label], atom_map=atom_map, measure=measure
            )
            for configuration, changes in zip(
                summary.configurations, summary.deltas, strict=True
            ):
                observed = changes[np.isfinite(changes)]
                rms = float(np.sqrt(np.mean(observed**2))) if observed.size else None
                configurations[configuration]["rms_sensitivity_change"].setdefault(
                    label, {}
                )[measure] = rms
            rows.extend(
                {
                    "member": label,
                    "measure": measure,
                    "reference_group_id": str(group),
                    **stats,
                }
                for group, stats in zip(groups, summary.rows(), strict=True)
            )
    with (output / "receivers.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    report = {
        "producers": {"elastnetmt": enm.__version__, "molsysmt": msm.__version__},
        "reference": reference,
        "selection": description,
        "difference": "member minus reference",
        "rank": "absolute receiver sensitivity change within each configuration",
        "top_k": 10,
        "source_atoms": {
            label: axes[0].tolist() for label, axes in original_axes.items()
        },
        "receiver_atoms": {
            label: axes[1].tolist() for label, axes in original_axes.items()
        },
        "configurations": list(configurations.values()),
        "controls": [row for row in rows if row["reference_group_id"] in controls],
    }
    with (output / "report.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


def run(directory):
    """Write both robustness sweeps, with one portable PRS archive per solve."""
    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)
    lysozyme = msm.systems["T4 lysozyme L99A"]
    lysozyme_inputs = {"181L": lysozyme["181l.pdb"], "1L17": lysozyme["1l17.pdb"]}
    source = msm.convert(lysozyme_inputs["181L"], to_form="molsysmt.MolSys")
    complex_input = msm.systems["Barnase-Barstar"]["1brs.bcif.gz"]
    complex_source = msm.convert(
        complex_input, to_form="molsysmt.MolSys", structure_indices=0
    )
    with enm.attribution():
        _write_sweep(
            output / "181l-1l17",
            source,
            "181L",
            _family_cases(source, lysozyme_inputs["1L17"], pocket_atoms(source)),
            {
                "inputs": {
                    label: _input_identity(path)
                    for label, path in lysozyme_inputs.items()
                },
                "source_rule": "Cα of a residue with a heavy atom near benzene in 181L",
                "pocket_cutoff_angstrom": _POCKET_CUTOFF,
                "receivers": "shared homologous Cα sites",
            },
            controls=("51", "141"),
        )
        _write_sweep(
            output / "1brs",
            complex_source,
            "full",
            _chain_cases(complex_source),
            {
                "input": _input_identity(complex_input),
                "source_rule": "chain A Cα near at least one chain D Cα",
                "interface_cutoff_angstrom": _INTERFACE_DISTANCE,
                "receivers": "all chain A Cα sites",
                "models": {
                    "full": "chains A and D",
                    "relaxed": "chain A with D statically relaxed by Schur complement",
                    "isolated": "chain A with the original springs internal to A",
                },
            },
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new output directory")
    arguments = parser.parse_args()
    run(arguments.directory)
