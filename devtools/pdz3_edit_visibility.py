"""Measure each PDZ3 substitution on both backgrounds at a fixed contact cutoff."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import pdz3_contact_comparison as contacts
from devtools import pdz3_cycle_stiffness as study
from devtools import pdz3_resolution as resolution
from devtools.pdz3_mutation_cycle import CODES, correspondence, credit_panel, node_index

CONTRASTS = (
    ("330_on_reference", "reference", "single_a"),
    ("330_on_mutated_372", "single_b", "double"),
    ("372_on_reference", "reference", "single_b"),
    ("372_on_mutated_330", "single_a", "double"),
)
REPORTER = (330, 372)
CUTOFF = 4.5
ATOL = 1e-8


def _prepare(systems, maps, template):
    archived = json.loads(resolution.PRIOR.read_text())
    if template == "deposited":
        inputs, maps, pair = study._panel(systems, maps, archived, "shared")
        return inputs, maps, pair, {}

    inputs, keys, receipts = {}, {}, {}
    for name, code in CODES.items():
        source, receipt = contacts._prepare(
            systems[template], maps[template], template, code
        )
        receipts[name] = receipt
        if source is not None:
            receptor, peptide = receipt["shared"]
            keys[name] = node_index(source, receptor, peptide)
            inputs[name] = (source, receptor, peptide, [])
    if len(inputs) != len(CODES):
        return inputs, keys, None, receipts
    return inputs, *correspondence(keys), receipts


def _raw_changes(springs, start, end, with_partner):
    known, unavailable = [], 0
    for spring in springs:
        if with_partner or spring["retained"]:
            before, after = (spring["weights"][name] for name in (start, end))
            if before is None or after is None:
                unavailable += 1
            else:
                known.append((before, after))
    return {
        "compared_edges": len(known),
        "unavailable_edges": unavailable,
        "gained": sum(a == 0 and b > 0 for a, b in known),
        "lost": sum(a > 0 and b == 0 for a, b in known),
        "reweighted": sum(a > 0 and b > 0 and abs(b - a) > ATOL for a, b in known),
        "max_abs_weight_change": max((abs(b - a) for a, b in known), default=None),
    }


def _measure(result, reporter):
    cycle = result.cycle
    springs = list(cycle.spring_rows())
    pair = tuple(cycle.reference_atoms.tolist().index(atom) for atom in reporter)
    report = {}
    for label, context in (("B", result.without_partner), ("C", result.with_partner)):
        outcomes = {}
        for contrast, start, end in CONTRASTS:
            raw = _raw_changes(springs, start, end, label == "C")
            op = context.operators[end] - context.operators[start]
            response = context.measurements[end] - context.measurements[start]
            op_max = float(np.max(np.abs(op)))
            finite = response[np.isfinite(response)]
            response_max = float(np.max(np.abs(finite))) if finite.size else None
            before, after = (
                float(context.measurements[name][pair]) for name in (start, end)
            )
            observed = bool(np.isfinite([before, after]).all())
            equivalent = (
                raw["max_abs_weight_change"] == 0 and not raw["unavailable_edges"]
            )
            if equivalent:
                np.testing.assert_allclose(op_max, 0, atol=ATOL, rtol=0)
                np.testing.assert_allclose(response_max, 0, atol=ATOL, rtol=0)
            outcomes[contrast] = dict(
                states=[start, end],
                **raw,
                same_mapped_raw_weights=equivalent,
                max_abs_operator_change=op_max,
                max_abs_response_change=response_max,
                reporter_before_after=[before, after] if observed else None,
                reporter_change=after - before if observed else None,
            )
        report[label] = dict(
            retained_sites=len(context.retained_atoms["reference"]),
            eliminated_sites={
                name: len(ids) for name, ids in context.eliminated_atoms.items()
            },
            contrasts=outcomes,
        )
    return report


def _partial(inputs, keys, cutoff, law):
    """Measure usable paired preparations without imputing the rest of the quartet."""
    runnable = [(name, a, b) for name, a, b in CONTRASTS if a in inputs and b in inputs]
    if not runnable:
        return {}
    involved = {state for _, a, b in runnable for state in (a, b)}
    models = study._models({k: inputs[k] for k in sorted(involved)}, cutoff, law)
    retained, without = {}, {}
    for state, model in models.items():
        source, receptor, _, _ = inputs[state]
        receptor = np.asarray(receptor)
        positions = np.searchsorted(model.atom_indices, receptor)
        retained[state] = model.reduce(positions).get_force_constant_matrix()
        without[state] = resolution.weighted(
            source, receptor, model.contact_weights[np.ix_(positions, positions)]
        ).get_force_constant_matrix()

    rows = {"B": {}, "C": {}}
    for name, start, end in runnable:
        mapping = {i: keys[end][key] for key, i in keys[start].items()}
        comparison = enm.compare_partner_fluctuations(
            models[start],
            models[end],
            receptor='chain_id=="A"',
            partner='chain_id=="B"',
            atom_map=mapping,
        )
        np.testing.assert_array_equal(
            [mapping[i] for i in inputs[start][1]], inputs[end][1]
        )
        reporter = [keys[start]["A", residue, "CA"] for residue in REPORTER]
        pair = tuple(comparison.reference_atoms.tolist().index(i) for i in reporter)
        for context, result, matrices in (
            ("B", comparison.without_partner, without),
            ("C", comparison.with_partner, retained),
        ):
            springs = [
                {
                    "retained": True,
                    "weights": {start: s["reference_weight"], end: s["variant_weight"]},
                }
                for s in result.rows()
            ]
            before = result.reference_relative_fluctuations
            after = result.variant_relative_fluctuations
            rows[context][name] = dict(
                states=[start, end],
                **_raw_changes(springs, start, end, context == "C"),
                max_abs_operator_change=float(
                    np.max(np.abs(matrices[end] - matrices[start]))
                ),
                max_abs_response_change=float(np.max(np.abs(after - before))),
                reporter_before_after=[float(before[pair]), float(after[pair])],
                reporter_change=float(after[pair] - before[pair]),
            )
    return rows


def run(directory, template, cutoff=CUTOFF):
    """Replay a complete quartet and retain explicit failures of preparation."""
    import ackredit

    baseline = json.loads(contacts._BASELINE.read_text())
    with ackredit.capture("PDZ3 single-edit visibility") as cap, enm.attribution():
        systems, maps = contacts._load(directory, baseline)
        inputs, mapping, pair, receipts = _prepare(systems, maps, template)
        laws, partial = {}, {}
        if pair is not None:
            for law in ("count", "binary"):
                result = study.decompose_panel(
                    study._models(inputs, cutoff, law), mapping
                )
                laws[law] = _measure(result, pair)
        else:
            partial = {
                law: rows
                for law in ("count", "binary")
                if (rows := _partial(inputs, mapping, cutoff, law))
            }
        credit_panel()
    return dict(
        template=template,
        status="measured"
        if laws
        else "partial"
        if partial
        else "incomplete_preparation",
        codes=CODES,
        atomic_cutoff_angstrom=cutoff,
        peptide_cutoff_angstrom=7.8,
        response_tolerance=ATOL,
        reporter_residue_ids=REPORTER,
        preparation=receipts,
        laws=laws,
        partial=partial,
        input_sha256={
            f"{code}.pdb": resolution.digest(directory / f"{code}.pdb")
            for code in CODES.values()
        },
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            ackredit=ackredit.__version__,
        ),
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("template", choices=("deposited", *CODES.values()))
    parser.add_argument("--atomic-cutoff", type=float, default=CUTOFF)
    args = parser.parse_args()
    print(
        json.dumps(
            run(args.directory, args.template, args.atomic_cutoff),
            allow_nan=False,
            indent=2,
        )
    )
