"""Compare two fixed PDZ3 backbones and their distinct native peptides."""

import argparse
import json
from pathlib import Path

import ackredit
import molsysmt as msm

import elastnetmt as enm
from devtools import pdz3_cycle_stiffness as stiffness
from devtools import pdz3_edit_visibility as study
from devtools import pdz3_preparation_sensitivity as sensitivity
from devtools.representation_inputs import credit_structure

TEMPLATES = ("5HF1", "5HEY")
PRIOR = study.contacts.reference


def run(directory, cutoff):
    baseline = json.loads(study.contacts._BASELINE.read_text())
    templates = {}
    with (
        ackredit.capture("Two PDZ3 backbones with native peptides") as cap,
        enm.attribution(),
    ):
        systems, maps = study.contacts._load(directory, baseline, codes=TEMPLATES)
        for code in TEMPLATES:
            credit_structure(code)
            # Match only the receptor across crystals. Keep each peptide intact.
            r = maps[code]["shared"][0]
            p = maps[code]["observed"][1]
            maps[code]["shared"] = [r, p]
            residues, names = msm.get(
                systems[code],
                element="atom",
                selection=p,
                group_id=True,
                group_name=True,
            )
            identities = {
                f"{name}{int(number)}"
                for name, number in zip(names, residues, strict=True)
            }
            if identities != set(baseline["results"][code]["peptide_groups"]):
                raise ValueError("Peptide identity differs from the deposited control")
            inputs, mapping, pair, receipts = study._prepare(systems, maps, code)
            if pair is None:
                raise ValueError(f"Unusable native-template quartet for {code}")
            laws = {}
            for law in ("binary", "count"):
                result = stiffness.decompose_panel(
                    stiffness._models(inputs, cutoff, law), mapping
                )
                measured = study._measure(result, pair)
                laws[law] = {
                    name: sensitivity._effect(
                        dict(preparation=receipts, laws={law: measured}),
                        law,
                        name,
                        start,
                        end,
                    )
                    for name, start, end in study.CONTRASTS
                }
            templates[code] = dict(
                sha256=maps[code]["sha256"],
                peptide=PRIOR._PANEL[code][2],
                peptide_atoms=len(p),
                receptor_ca=msm.get(
                    systems[code], element="atom", selection=r, group_id=True
                ),
                preparations={
                    k: {field: value for field, value in v.items() if field != "shared"}
                    for k, v in receipts.items()
                },
                skipped_atom_indices=maps[code]["skipped_atom_indices"],
                changes=laws,
            )
        study.credit_panel(TEMPLATES)
    if templates["5HF1"]["receptor_ca"] != templates["5HEY"]["receptor_ca"]:
        raise ValueError("Inconsistent ordered receptor positions")
    return dict(
        templates=templates,
        contact_cutoff_angstrom=cutoff,
        peptide_cutoff_angstrom=7.8,
        tolerance=study.ATOL,
        reporter=study.REPORTER,
        receptor_identities={k: PRIOR._PANEL[v][:2] for k, v in study.CODES.items()},
        versions={m.__name__: m.__version__ for m in (msm, enm, ackredit)},
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "--atomic-cutoff", type=float, choices=(4.5, 5.0), required=True
    )
    args = parser.parse_args()
    print(
        json.dumps(run(args.directory, args.atomic_cutoff), indent=2, allow_nan=False)
    )
