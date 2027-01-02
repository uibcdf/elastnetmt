"""Read a consumer's retained archive in nm and Å and check both saved stages."""

import argparse
import json
from hashlib import file_digest
from pathlib import Path
from tempfile import TemporaryDirectory

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw


def _coordinates(system):
    return puw.get_value(msm.get(system, coordinates=True), to_unit="nm")


def run(path):
    with path.open("rb") as source:
        checksum = file_digest(source, "sha256").hexdigest()
    reference = enm.load_result(path)
    baseline = _coordinates(reference.molecular_system)
    policies = {}
    for unit in ("nm", "angstrom"):
        with (
            puw.context(standard_units=[unit, "ps", "kJ/mol", "radians"]),
            TemporaryDirectory(prefix="elastnetmt-receiving-") as tmp,
        ):
            samples = enm.load_result(path)
            out = Path(tmp, "roundtrip.npz")
            samples.save(out)
            samples = enm.load_result(out)
            proposal = samples.get_proposal_system()
            final = samples.molecular_system
            for key in (
                "parents",
                "generations",
                "atom_indices",
                "proposal_coordinates_nm",
            ):
                np.testing.assert_array_equal(
                    getattr(samples, key), getattr(reference, key)
                )
            assert samples.proposal_history == reference.proposal_history
            digest = samples.parameters["proposal_coordinates_digest"]
            assert digest == reference.parameters["proposal_coordinates_digest"]
            attributes = dict(atom_name=True, group_index=True, bonded_atom_pairs=True)
            for lhs, rhs in zip(
                msm.get(proposal, element="atom", **attributes),
                msm.get(final, element="atom", **attributes),
                strict=True,
            ):
                np.testing.assert_array_equal(lhs, rhs)
            observed = _coordinates(proposal)
            np.testing.assert_allclose(
                observed, samples.proposal_coordinates_nm, rtol=2e-15, atol=0
            )
            terminal = _coordinates(final)
            np.testing.assert_allclose(terminal, baseline, rtol=2e-15, atol=0)
            policies[unit] = dict(
                proposal_coordinates_digest=digest,
                proposal_readback_error_nm=float(
                    np.max(np.abs(observed - samples.proposal_coordinates_nm))
                ),
                final_readback_error_nm=float(np.max(np.abs(terminal - baseline))),
                max_stage_displacement_nm=float(
                    np.max(np.linalg.norm(observed - terminal, axis=-1))
                ),
                moved_structures=np.flatnonzero(
                    np.any(np.abs(observed - terminal) > 1e-12, axis=(1, 2))
                ).tolist(),
            )
    return dict(
        file=path.name,
        sha256=checksum,
        atom_count=len(reference.atom_indices),
        parents=reference.parents.tolist(),
        generations=reference.generations.tolist(),
        policies=policies,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    print(json.dumps(run(parser.parse_args().archive), indent=2, allow_nan=False))
