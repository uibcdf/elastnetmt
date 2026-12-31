"""Compare the original PDZ3 contact laws at fixed and varying preparations."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import pdz3_contact_comparison as contacts
from devtools import pdz3_cycle_stiffness as study
from devtools import pdz3_resolution as resolution
from devtools.pdz3_mutation_cycle import CODES, credit_panel, node_index

CUTOFFS = {"heavy": 4.5, "wide": 5.0}
WEIGHTINGS = ("count", "binary")
ATOL = 1e-8


def _diagnostics(result, prepared):
    """Independently check the spectrum and look for mechanically identical edits."""
    minima = {}
    record = {"operator_minimum_eigenvalue": minima}
    for key, context in (("B", result.without_partner), ("C", result.with_partner)):
        eigenvalues = np.linalg.eigvalsh(context.additive_operator)
        minimum = float(eigenvalues[0])
        if context.operator_status == "invalid_spectrum":
            assert minimum < -ATOL
        else:
            assert abs(minimum) < ATOL and eigenvalues[1] > ATOL
        minima[key] = minimum
    if prepared:
        springs = [s["weights"] for s in result.cycle.spring_rows()]
        assert all(None not in edge.values() for edge in springs)
        record["changed_edges"] = {
            f"{start}_to_{end}": sum(e[start] != e[end] for e in springs)
            for start, end in (
                ("reference", "single_a"),
                ("reference", "single_b"),
                ("single_a", "double"),
                ("single_b", "double"),
            )
        }
    return record


def _grid(directory, original):
    systems, maps = contacts._load(
        directory, json.loads(contacts._BASELINE.read_text())
    )
    if maps != original["node_maps_receptor_then_peptide"]:
        raise ValueError("Unexpected deposited atom indices")
    cycles, atom_maps, settings = {}, {}, {}
    for panel in resolution.PANELS:
        inputs, mapping, pair = study._panel(systems, maps, original, panel)
        source, receptor, peptide, _ = inputs["reference"]
        sites = {
            k: v
            for k, v in node_index(source, receptor, peptide).items()
            if k[0] == "A"
        }
        if not cycles:
            reference, reporters = sites, pair
        correspondence = {atom: sites[key] for key, atom in reference.items()}
        if tuple(correspondence[i] for i in reporters) != pair:
            raise ValueError("Reporter identity changed")
        for weighting in WEIGHTINGS:
            for prefix, cutoff in CUTOFFS.items():
                law = f"{prefix}_{weighting}"
                label = f"{panel}_{law}"
                if cycles:
                    atom_maps[label] = correspondence
                settings[label] = dict(
                    panel=panel, weighting=weighting, cutoff_angstrom=cutoff, law=law
                )
                models = study._models(inputs, cutoff, weighting)
                cycles[label] = study.decompose_panel(models, mapping)
                settings[label].update(_diagnostics(cycles[label], panel == "prepared"))
    summary = enm.summarize_mutation_cycle_robustness(
        cycles, atom_maps=atom_maps, zero_tolerance=ATOL
    )
    return summary, reporters, settings


def _check_pair(summary, j, settings, original):
    errors = []
    cases = {}
    for i, (name, config) in enumerate(settings.items()):
        panel, law = config["panel"], config["law"]
        records = (
            original["common_backbone"]["results"]
            if panel == "prepared"
            else original["results"][panel]
        )
        for state, code in CODES.items():
            ref = records[code][law]
            for key, values in (
                ("B", summary.without_partner),
                ("C", summary.with_partner),
            ):
                errors.append(abs(values.measurements[state][i, j] - ref[key]))
        cases[name] = dict(
            **config,
            B=float(summary.without_partner.observed_cycle[i, j]),
            C=float(summary.with_partner.observed_cycle[i, j]),
            effect_cycle=float(summary.effect_cycle[i, j]),
            predictions={
                role: [
                    summary.inputs[name][context][key]
                    for key in ("spring_status", "operator_status")
                ]
                for role, context in (("B", "without_partner"), ("C", "with_partner"))
            },
        )
    np.testing.assert_allclose(errors, 0, atol=ATOL, rtol=0)
    return cases, float(max(errors))


def _signed(summary, labels):
    stats = summary.statistics(configurations=labels)
    return dict(
        labels=labels,
        supported=int((stats.observed == len(labels)).sum()),
        reversals=int(stats.changes_sign.sum()),
        zero_and_nonzero=int(stats.has_zero_and_nonzero.sum()),
        all_zero=int((stats.zero == len(labels)).sum()),
        all_positive=int((stats.positive == len(labels)).sum()),
        all_negative=int((stats.negative == len(labels)).sum()),
    )


def _by_law(summary, j, settings, weighting):
    names = [name for name, s in settings.items() if s["weighting"] == weighting]
    sections = {}
    for support in ("available", "stiffness", "complete"):
        stats = summary.statistics(configurations=names, support=support)
        sections[support] = dict(
            observed=int(stats.observed[j]),
            minimum=float(stats.minimum[j]) if stats.observed[j] else None,
            maximum=float(stats.maximum[j]) if stats.observed[j] else None,
            positive=int(stats.positive[j]),
            negative=int(stats.negative[j]),
            zero=int(stats.zero[j]),
        )
    # Hold the preparation fixed for the cutoff contrast, then hold the
    # cutoff fixed for each of two changes in the preparation and coverage.
    selections = {}
    for panel in resolution.PANELS:
        selections[f"{panel}_cutoffs"] = _signed(
            summary, [name for name in names if settings[name]["panel"] == panel]
        )
    for prefix in CUTOFFS:
        for alternative in ("observed", "prepared"):
            selections[f"shared_to_{alternative}_{prefix}"] = _signed(
                summary, [f"{p}_{prefix}_{weighting}" for p in ("shared", alternative)]
            )
    return dict(reporter=sections, all_pairs=selections)


def run(directory, archive=None):
    """Build twelve matched controls and check all 96 original measurements."""
    import ackredit

    original = json.loads(resolution.PRIOR.read_text())
    with ackredit.capture("PDZ3 cycle robustness") as cap, enm.attribution():
        summary, pair, settings = _grid(directory, original)
        j = next(k for k, atoms in enumerate(summary.pairs) if set(atoms) == set(pair))
        cases, error = _check_pair(summary, j, settings, original)
        by_law = {name: _by_law(summary, j, settings, name) for name in WEIGHTINGS}
        contrast = {
            f"{panel}_{cutoff}": _signed(
                summary, [f"{panel}_{cutoff}_{law}" for law in WEIGHTINGS]
            )
            for panel in resolution.PANELS
            for cutoff in CUTOFFS
        }
        credit_panel()
    if archive is not None:
        summary.save(archive)
    return dict(
        baseline_sha256=resolution.digest(resolution.PRIOR),
        codes=CODES,
        pair=[330, 372],
        reference_pair=list(map(int, pair)),
        reference_configuration=summary.reference_configuration,
        pair_count=len(summary.pairs),
        absolute_tolerance=ATOL,
        max_abs_error=error,
        prediction_order=["spring_status", "operator_status"],
        cases=cases,
        by_weighting=by_law,
        count_vs_binary=contrast,
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.directory, args.archive), allow_nan=False, indent=2))
