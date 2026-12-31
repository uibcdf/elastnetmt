"""Replay the deposited PDZ3 T-2F cycle using the public library operation."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import pdz3_partner_check as prior
from devtools.pdz3_contact_comparison import _BASELINE, _load

LABELS = ("reference", "single_a", "single_b", "double")
CODES = dict(zip(LABELS, prior._T2F, strict=True))


def node_index(source, receptor, peptide):
    """Keep author numbering and both chain namespaces on every panel."""
    return {
        (chain, int(residue), atom): int(i)
        for chain, axis in (("A", receptor), ("B", peptide))
        for (residue, atom), i in prior._node_map(source, axis).items()
    }


def correspondence(keys):
    """Map each preparation directly to the WT and locate the two reporters."""
    wt = keys["reference"]
    atom_maps = {
        name: {wt[key]: index[key] for key in wt if key in index}
        for name, index in keys.items()
        if name != "reference"
    }
    return atom_maps, (wt["A", 330, "CA"], wt["A", 372, "CA"])


def _models(systems, maps, shared):
    models, keys = {}, {}
    for name, code in CODES.items():
        r, p = maps[code]["shared" if shared else "observed"]
        source = systems[code]
        index = node_index(source, r, p)
        models[name] = enm.GaussianNetworkModel(
            source,
            selection=f"atom_index in {sorted(index.values())}",
            cutoff=f"{prior._CUTOFF} angstrom",
            pbc=False,
            spring=enm.MultiscaleSpring(
                (f"{prior._DECAY} angstrom",), (1.0,), exponent=1.0
            ),
        )
        keys[name] = index
    return models, *correspondence(keys)


def _verify(result, pair, baseline, shared):
    records = baseline["t2f_common_nodes" if shared else "results"]
    old = baseline["t2f_double_minus_singles_plus_wt"][
        "common_nodes" if shared else "observed_nodes"
    ]
    i, j = (result.reference_atoms.tolist().index(atom) for atom in pair)
    values = []
    errors = []
    for label, code in CODES.items():
        b = result.without_partner[label][i, j]
        c = result.with_partner[label][i, j]
        values.append([float(b), float(c), float(c - b)])
        errors.extend(
            [
                abs(b - records[code]["R_330_372_without_peptide"]),
                abs(c - records[code]["R_330_372"]),
            ]
        )
    b0, c0 = old["R_330_372_without_peptide"], old["R_330_372"]
    cycles = [
        float(matrix[i, j])
        for matrix in (
            result.without_partner_cycle,
            result.with_partner_cycle,
            result.effect_cycle,
        )
    ]
    np.testing.assert_allclose(errors, 0, rtol=0, atol=prior._ATOL)
    np.testing.assert_allclose(cycles, [b0, c0, c0 - b0], rtol=0, atol=prior._ATOL)
    np.testing.assert_allclose(
        result.effect_cycle,
        result.with_partner_cycle - result.without_partner_cycle,
        atol=prior._ATOL,
        rtol=0,
        equal_nan=True,
    )
    comparable = int(result.paired_counts.sum() // 2)
    shared_sites = baseline["t2f_common_nodes"][CODES["reference"]]["receptor_nodes"]
    np.testing.assert_equal(comparable, shared_sites * (shared_sites - 1) // 2)
    springs = list(result.spring_rows())
    return dict(
        reference_sites=len(result.reference_atoms),
        comparable_pairs=comparable,
        mapped_spring_cycles=sum(row["weight_cycle"] is not None for row in springs),
        incomplete_spring_cycles=sum(row["weight_cycle"] is None for row in springs),
        unmapped_variant_contacts={
            name: getattr(result, name).with_partner.summary()["unmapped_variant"]
            for name in LABELS[1:]
        },
        max_abs_error=float(max(errors)),
        values=values,
        cycles=cycles,
    )


def credit_panel(codes=None):
    """Credit the PDZ3 criterion with the actual structures used."""
    import ackredit

    for doi, title, authors, year, role in prior._ARTICLES[:2]:
        key = "doi:" + doi
        ackredit.register_item(
            id=key, type="article", title=title, doi=doi, authors=authors, year=year
        )
        context = {
            "panel": "PSD-95 PDZ3",
            "pdb": list(CODES.values() if codes is None else codes),
        }
        if role == "scientific_criterion":
            context.update(implementation="adaptation", observable="R(330,372)")
        with ackredit.scope(
            "PDZ3 T-2F calibration" if codes is None else "PDZ3 preparation comparison"
        ):
            ackredit.track_item(key, roles=[role], context=context)


def run(directory):
    """Verify both node choices, retaining the methods actually exercised here."""
    import ackredit

    baseline = json.loads(_BASELINE.read_text())
    inputs = _load(directory, baseline)
    report = dict(
        baseline_sha256=sha256(_BASELINE.read_bytes()).hexdigest(),
        codes=CODES,
        columns=["B", "C", "D"],
        pair=[330, 372],
        cutoff_angstrom=prior._CUTOFF,
        exponential_decay_length_angstrom=prior._DECAY,
        absolute_tolerance=prior._ATOL,
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )
    with ackredit.capture("PDZ3 pair fluctuation cycle") as capture, enm.attribution():
        for shared in (False, True):
            models, atom_maps, pair = _models(*inputs, shared)
            result = enm.compare_partner_mutation_cycle(
                **models,
                receptor='chain_id=="A"',
                partner='chain_id=="B"',
                atom_maps=atom_maps,
            )
            report["shared" if shared else "observed"] = _verify(
                result, pair, baseline, shared
            )
        credit_panel()
    report["attribution"] = capture.attribution.to_dict()
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(run(parser.parse_args().directory), indent=2, allow_nan=False))
