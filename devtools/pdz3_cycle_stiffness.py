"""Check the GNM decomposition against deposited and prepared PDZ3 panels."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import pdz3_contact_comparison as contacts
from devtools import pdz3_partner_check as prior
from devtools import pdz3_resolution as resolution
from devtools.pdz3_mutation_cycle import CODES, correspondence, credit_panel, node_index

TERMS = (
    "raw_contribution",
    "relaxation_contribution",
    "inversion_contribution",
    "stiffness_contribution",
)
LAWS = {"heavy_count": 4.5, "wide_count": 5.0}


def _panel(systems, maps, archived, panel):
    inputs, keys = {}, {}
    for name, code in CODES.items():
        if panel == "prepared":
            template = resolution.TEMPLATE
            source, receipt = contacts._prepare(
                systems[template], maps[template], template, code
            )
            if (
                source is None
                or receipt != archived["common_backbone"]["preparation"][code]
            ):
                raise ValueError(f"Incomplete or changed preparation for {code}")
            receptor, peptide = receipt["shared"]
            skipped = []
        else:
            source = systems[code]
            receptor, peptide = maps[code][panel]
            skipped = maps[code]["skipped_atom_indices"]
        keys[name] = node_index(source, receptor, peptide)
        inputs[name] = (source, receptor, peptide, skipped)
    return inputs, *correspondence(keys)


def _models(inputs, cutoff, weighting="count"):
    models = {}
    for key, (source, receptor, peptide, skipped) in inputs.items():
        selection = contacts._HEAVY
        if skipped:
            selection += f" and atom_index not in {skipped}"
        law = enm.AtomicContactSpring(
            selection=selection, cutoff=f"{cutoff} angstrom", weighting=weighting
        )
        protein = contacts._receptor(source, receptor, law)
        n = len(receptor)
        nodes = np.concatenate((receptor, peptide))
        weights = resolution.network(source, nodes, 7.8).contact_weights.copy()
        # A single representative per amino acid, unit springs involving the peptide.
        weights[:n, :n] = -protein.get_force_constant_matrix()
        np.fill_diagonal(weights, 0.0)
        models[key] = resolution.weighted(source, nodes, weights)
    return models


def _value(matrix, pair):
    return None if matrix is None else float(matrix[pair])


def decompose_panel(models, mapping):
    """Use the same eight-graph comparison for every PDZ3 contact law."""
    cycle = enm.compare_partner_mutation_cycle(
        **models, receptor='chain_id=="A"', partner='chain_id=="B"', atom_maps=mapping
    )
    return enm.decompose_mutation_cycle(cycle)


def _measure(models, mapping, atoms, records, law):
    result = decompose_panel(models, mapping)
    cycle = result.cycle
    pair = tuple(cycle.reference_atoms.tolist().index(atom) for atom in atoms)
    errors = []
    for name, code in CODES.items():
        old = records[code][law]
        errors.extend(
            [
                abs(cycle.without_partner[name][pair] - old["B"]),
                abs(cycle.with_partner[name][pair] - old["C"]),
            ]
        )
    np.testing.assert_allclose(errors, 0, atol=prior._ATOL, rtol=0)
    springs = list(cycle.spring_rows())
    report = dict(
        max_abs_error=float(max(errors)),
        effect_cycle=float(result.effect_cycle[pair]),
        **{term: _value(getattr(result, term), pair) for term in TERMS},
    )
    for context, row in (("B", result.without_partner), ("C", result.with_partner)):
        raw = [s for s in springs if context == "C" or s["retained"]]
        known = [s["additive_weight"] for s in raw if s["additive_weight"] is not None]
        retained = row.retained_atoms["reference"].tolist()
        kept_pair = tuple(retained.index(atom) for atom in atoms)
        check = []
        for name, op in row.operators.items():
            expected = resolution.balanced_response(op, kept_pair)
            check.append(abs(expected - row.measurements[name][pair]))
        for op, response in (
            (row.additive_operator, row.operator_prediction),
            (row.relaxed_additive_operator, row.spring_prediction),
        ):
            if response is not None:
                check.append(
                    abs(resolution.balanced_response(op, kept_pair) - response[pair])
                )
        np.testing.assert_allclose(check, 0, atol=prior._ATOL, rtol=0)
        report[context] = dict(
            incomplete_predictions=len(raw) - len(known),
            negative_predictions=sum(weight < 0 for weight in known),
            minimum_predicted_weight=min(known),
            retained=len(retained),
            eliminated={name: len(v) for name, v in row.eliminated_atoms.items()},
            operator_cycle_max=float(abs(row.operator_cycle).max()),
            observed_cycle=float(row.observed_cycle[pair]),
            operator_status=row.operator_status,
            spring_status=row.spring_status,
            balanced_load_max_error=float(max(check)),
            **{term: _value(getattr(row, term), pair) for term in TERMS},
        )
    return report


def run(directory):
    """Check complete panels against the original contact record."""
    import ackredit

    archived = json.loads(resolution.PRIOR.read_text())
    systems, maps = contacts._load(
        directory, json.loads(contacts._BASELINE.read_text())
    )
    if maps != archived["node_maps_receptor_then_peptide"]:
        raise ValueError("Changed deposited atom maps")
    report = dict(
        baseline_sha256=resolution.digest(resolution.PRIOR),
        codes=CODES,
        pair=[330, 372],
        peptide_cutoff_angstrom=7.8,
        atomic_cutoffs_angstrom=LAWS,
        prepared_template=resolution.TEMPLATE,
        absolute_tolerance=prior._ATOL,
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )
    with ackredit.capture("PDZ3 cycle stiffness") as capture, enm.attribution():
        for panel in resolution.PANELS:
            inputs, mapping, pair = _panel(systems, maps, archived, panel)
            rows = report[panel] = {}
            prepared = archived["common_backbone"]
            for law, cutoff in LAWS.items():
                records = (
                    prepared["results"]
                    if panel == "prepared"
                    else archived["results"][panel]
                )
                rows[law] = _measure(
                    _models(inputs, cutoff), mapping, pair, records, law
                )
                if panel == "prepared":
                    for key in ("B", "C"):
                        np.testing.assert_allclose(
                            rows[law][key]["operator_cycle_max"],
                            prepared["maximum_absolute_stiffness_cycle"][law][key],
                            rtol=0,
                            atol=prior._ATOL,
                        )
        credit_panel()
    report["attribution"] = capture.attribution.to_dict()
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(run(parser.parse_args().directory), allow_nan=False, indent=2))
