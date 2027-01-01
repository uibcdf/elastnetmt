"""Edit only PDZ3 peptide residue 7 while preserving each receptor."""

import argparse
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import pdz3_contact_comparison as contacts
from devtools import pdz3_resolution as study
from devtools.pdz3_mutation_cycle import credit_panel
from devtools.pdz3_native_templates import TEMPLATES
from devtools.representation_inputs import credit_structure

PRIOR = contacts.reference


def _measure(source, ca, partner):
    nodes = np.array(sorted([*ca, *partner]), dtype=int)
    model = study.network(source, nodes, 7.8)
    labels = list(
        map(int, msm.get(source, element="atom", selection=ca, group_id=True))
    )
    pair = [labels.index(key) for key in (330, 372)]
    positions = np.searchsorted(nodes, ca)
    values = model.get_relative_fluctuations(nodes=positions)
    result = float(values[tuple(pair)])
    control = study.balanced_response(
        model.get_force_constant_matrix(), positions[pair]
    )
    np.testing.assert_allclose(result, control, rtol=1e-9)
    return result


def _panel(source, mapping, code):
    all_receptor = msm.select(source, selection=contacts._HEAVY)
    all_peptide = msm.select(source, selection=PRIOR._PEPTIDE)
    keep = np.setdiff1d([*all_receptor, *all_peptide], mapping["skipped_atom_indices"])
    original = msm.extract(source, selection=keep)
    receptor = mapping["shared"][0]
    backbone = np.intersect1d(
        mapping["observed"][1], msm.select(source, selection=contacts._BACKBONE)
    )
    ca = np.searchsorted(keep, receptor)
    bare = _measure(original, ca, [])
    neutral = _measure(original, ca, np.searchsorted(keep, backbone))
    site = f'({PRIOR._PEPTIDE}) and group_id=="7"'
    labels, group = msm.get(
        original, element="atom", selection=site, group_name=True, group_index=True
    )
    if len(set(group)) != 1 or set(labels) != {PRIOR._PANEL[code][2][:3]}:
        raise ValueError("Expected one native peptide residue 7")
    native = labels[0]
    prepared = {}
    original_peptide = msm.select(original, selection=PRIOR._PEPTIDE)
    endpoint = _measure(original, ca, original_peptide)
    common = [receptor, backbone, np.intersect1d(all_receptor, keep)]
    for target in ("ALA", "PHE" if native == "THR" else "THR"):
        output, report = contacts._mutate(
            original, keep, {int(group[0]): target}, common
        )
        if output is None:
            prepared[target] = dict(status="rejected", report=report)
            continue
        fixed, anchors, all_kept = report.pop("shared")
        np.testing.assert_array_equal(
            all_kept, msm.select(output, selection=contacts._HEAVY)
        )
        if set(msm.get(output, element="atom", selection=site, group_name=True)) != {
            target
        }:
            raise ValueError("Unexpected output peptide identity")
        deletion = _measure(output, fixed, [])
        backbone_control = _measure(output, fixed, anchors)
        np.testing.assert_allclose(
            [deletion, backbone_control], [bare, neutral], rtol=0, atol=1e-12
        )
        peptide = msm.select(output, selection=PRIOR._PEPTIDE)
        value = _measure(output, fixed, peptide)
        prepared[target] = dict(
            status="measured",
            report=report,
            peptide_atoms=len(peptide),
            relative=value,
            delta=value - endpoint,
            backbone=backbone_control,
            deletion=deletion,
        )
    return dict(
        sha256=mapping["sha256"],
        native=native,
        native_relative=endpoint,
        native_atoms=len(original_peptide),
        receptor_ca=len(ca),
        backbone_atoms=len(backbone),
        deletion=bare,
        backbone=neutral,
        edits=prepared,
    )


def run(directory):
    baseline = json.loads(contacts._BASELINE.read_text())
    with (
        ackredit.capture("PDZ3 fixed-receptor peptide edits") as cap,
        enm.attribution(),
    ):
        systems, maps = contacts._load(directory, baseline, codes=TEMPLATES)
        cases = {code: _panel(systems[code], maps[code], code) for code in TEMPLATES}
        for code in TEMPLATES:
            credit_structure(code)
        credit_panel(TEMPLATES)
    return dict(
        cases=cases,
        reporter=[330, 372],
        cutoff_angstrom=7.8,
        versions={m.__name__: m.__version__ for m in (msm, np, enm, ackredit)},
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(run(parser.parse_args().directory), indent=2, allow_nan=False))
