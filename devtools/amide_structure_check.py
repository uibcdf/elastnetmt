"""Run the new structural preparation against frozen NH-R1 and NH-R2 results."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm

from . import amide_order as nh
from . import amide_order_audit as audit
from . import amide_order_data as data
from . import amide_repeatability as repeat
from . import amide_repeatability_score as scoring
from . import amide_structures as inputs
from . import mbp_partner as mb

RECORD = repeat.PRED.with_name("2026-12-27-amide-repeatability.json")


def prepare_case(root, key, pred):
    code, chain, *_ = key.split(".")
    parent, partner, first = repeat.CASES[key]
    path = root / (code + ".cif")
    if mb.digest(path) != repeat.SOURCES[code]:
        raise ValueError("Changed structure " + code)
    return inputs.prepare(
        path,
        chain=chain,
        first=first,
        offset=pred["mapping"][parent]["offset"],
        sequence=pred["design"]["samples"][parent]["sequence"],
        ligand=(partner, *data.LIGANDS[parent][1:]) if partner else None,
    )


def verify(root):
    import ackredit

    pred, _ = audit.read(repeat.PRED, repeat.RESULT)
    archived = json.loads(RECORD.read_text())
    scoring.summarize(archived)
    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    errors = {}

    def compare(name, new, old):
        np.testing.assert_allclose(new, old, atol=mb.ATOL, rtol=0, equal_nan=False)
        error = float(np.max(np.abs(np.subtract(new, old))))
        errors[name] = max(errors.get(name, 0.0), error)

    with (
        ackredit.capture("Amide structure comparison", context=versions) as cap,
        enm.attribution(),
    ):
        receptors = {key: prepare_case(root, key, pred) for key in repeat.CASES}
        for key, rec in receptors.items():
            mapping = rec.mapping.copy()
            mapping.pop("carbon")
            if mapping != archived["mapping"][key]:
                raise ValueError("Changed NH-R2 axis " + key)
        for name, (a, b) in repeat.COMPARISONS.items():
            measured = inputs.compare_structures(receptors[a], receptors[b])
            old = archived["rmsd"][name]
            if measured.keys() != old.keys():
                raise ValueError("Missing fit " + name)
            for field, value in measured.items():
                compare(
                    field + "_rmsd_angstrom",
                    value,
                    scoring.rmsd_value(old[field], field),
                )
        n_states = 0
        for law, rows in archived["results"].items():
            for key, rec in receptors.items():
                observed = repeat.solve(rec, law)
                if rows[key].keys() != observed.keys():
                    raise ValueError("Missing state " + key)
                for state, result in observed.items():
                    old = rows[key][state]
                    for field in ("edges", "degree", "cuts"):
                        if result[field] != old[field]:
                            raise ValueError("Changed " + field + " in " + key)
                    for field in ("angular", "trace"):
                        compare(field, result[field], old[field])
                    n_states += 1
            for family, (a, b) in data.FAMILIES.items():
                model = pred["results"][law]["families"][family]
                ref = pred["results"][law]["scale"]
                free, bound = [
                    receptors[code + (".A.full" if family == "hbp" else ".A")]
                    for code in (a, b)
                ]
                for code, rec in ((a, free), (b, bound)):
                    if rec.mapping != pred["mapping"][code]:
                        raise ValueError("Changed NH-R1 axis " + code)
                states = nh.measure(bound, law)
                states["B"] = states.pop("isolated")
                states["A"] = nh.measure(free, law)["isolated"]
                for field, values in nh.predict(states, ref).items():
                    compare("order", values, model["orders"][field])
        repeat.credit_sources()
    return dict(
        inputs={p.name: mb.digest(p) for p in (repeat.PRED, repeat.RESULT, RECORD)},
        versions=versions,
        axes=len(receptors),
        fits=len(repeat.COMPARISONS),
        states=n_states,
        tolerance=mb.ATOL,
        maximum_absolute_difference=errors,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("structures", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.structures), indent=2, allow_nan=False))
