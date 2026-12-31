"""Compare 1TCD chain fluctuations in the complex and receptor reference frames."""

import json
from hashlib import file_digest

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from examples.subsystem_prs_1tcd import _NODES


def _compare(source, cutoff, tolerance):
    options = {"cutoff": f"{cutoff} angstrom", "pbc": False, "spring": 1.0}
    full = enm.GaussianNetworkModel(source, selection=_NODES, **options)
    covariance = full.get_covariance()
    rows = []
    for chain in ("A", "B"):
        isolated = enm.GaussianNetworkModel(
            source, selection=f'({_NODES}) and chain_id == "{chain}"', **options
        )
        axis = np.flatnonzero(np.isin(full.atom_indices, isolated.atom_indices))
        np.testing.assert_array_equal(full.atom_indices[axis], isolated.atom_indices)
        reference = isolated.get_covariance()
        block = covariance[np.ix_(axis, axis)]
        # Recenter the dimer fluctuations on the receptor's own node mean.
        center = np.eye(len(axis)) - np.ones_like(block) / len(axis)
        common = center @ block @ center
        pair = enm.compare_partner_mobility(
            full, axis, np.setdiff1d(np.arange(full.n_nodes), axis)
        )
        np.testing.assert_allclose(
            pair.with_partner, block.diagonal(), atol=tolerance, rtol=0
        )
        np.testing.assert_allclose(
            pair.without_partner, reference.diagonal(), atol=tolerance, rtol=0
        )
        np.testing.assert_allclose(
            pair.centered_with_partner, common.diagonal(), atol=tolerance, rtol=0
        )
        np.testing.assert_allclose(
            pair.centered_without_partner, reference.diagonal(), atol=tolerance, rtol=0
        )
        # Use reversed receptor order to check the retained source mapping.
        relaxed = full.reduce(axis[::-1])
        np.testing.assert_array_equal(relaxed.atom_indices[::-1], isolated.atom_indices)
        reduced = relaxed.get_covariance()[::-1, ::-1]
        np.testing.assert_allclose(common, reduced, atol=tolerance, rtol=0)

        delta = common - reference
        variances = delta.diagonal()
        pairs = variances[:, None] + variances[None, :] - 2 * delta
        upper = np.triu_indices(len(axis), k=1)
        if variances.max() > tolerance or pairs[upper].max() > tolerance:
            raise ValueError(
                "Unexpected compliance increase on the fixed receptor graph"
            )
        rows.append(
            {
                "chain": chain,
                "cutoff_angstrom": cutoff,
                "receptor_nodes": len(axis),
                "raw_increases": int(
                    np.count_nonzero((block - reference).diagonal() > tolerance)
                ),
                "centred_increases": int(np.count_nonzero(variances > tolerance)),
                "largest_pair_variance_change": float(pairs[upper].max()),
                "centred_to_isolated_trace": float(
                    np.trace(common) / np.trace(reference)
                ),
                "maximum_reduction_error": float(np.abs(common - reduced).max()),
            }
        )
    return rows


def run():
    """Return a JSON-compatible control and the actual method attribution."""
    path = msm.systems["TcTIM"]["1tcd.pdb"]
    with path.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    tolerance = 1e-9
    with ackredit.capture("1TCD GNM partner comparison") as capture, enm.attribution():
        source = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
        rows = [
            row for cutoff in (7.5, 10) for row in _compare(source, cutoff, tolerance)
        ]
    return {
        "source": "TcTIM/1tcd.pdb",
        "sha256": digest,
        "structure_index": 0,
        "selection": _NODES,
        "pbc": False,
        "spring": 1.0,
        "n_modes": "all",
        "covariance_units": "dimensionless",
        "absolute_tolerance": tolerance,
        "versions": {
            "elastnetmt": enm.__version__,
            "molsysmt": msm.__version__,
            "numpy": np.__version__,
            "ackredit": ackredit.__version__,
        },
        "results": rows,
        "attribution": capture.attribution.to_dict(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
