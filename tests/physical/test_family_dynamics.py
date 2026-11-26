"""Physical controls on the aligned family axis and its signatures."""

import numpy as np
import pytest

from elastnetmt import ArgumentError, family_perturbation_response, family_signatures


def write_chain(path, residues, points):
    lines = []
    for index, (residue, (x, y, z)) in enumerate(zip(residues, points, strict=True), 1):
        lines.append(
            f"ATOM  {index:5d}  CA  {residue} A{index:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{10:6.2f}           C  \n"
        )
    path.write_text("".join(lines) + "TER\nEND\n")
    return str(path)


def test_signatures_map_sequence_gaps_and_align_rotated_anm_members(tmp_path):
    residues = "ALA VAL ASN THR HIS GLU ILE PRO MET".split()
    points = np.round(np.random.default_rng(84).uniform(-3.5, 3.5, (9, 3)), 3)
    rotated = points[:, [1, 2, 0]] + [6, 4, -2]
    shared = np.array([0, 1, 3, 4, 5, 6, 7, 8])
    members = {
        "anchor": write_chain(tmp_path / "anchor.pdb", residues, points),
        "rotated": write_chain(tmp_path / "rotated.pdb", residues, rotated),
        "deletion": write_chain(
            tmp_path / "deletion.pdb", [residues[i] for i in shared], rotated[shared]
        ),
    }
    result = family_signatures(members, n_modes=4, correlations=True)
    assert result.labels == tuple(members) and result.reference == "anchor"
    np.testing.assert_array_equal(result.atom_maps[0], shared)
    np.testing.assert_array_equal(result.atom_maps[1], shared)
    np.testing.assert_array_equal(result.atom_maps[2], np.arange(len(shared)))
    np.testing.assert_allclose(
        result.fluctuations[0], result.fluctuations[1], rtol=2e-7
    )
    np.testing.assert_allclose(result.rmsip[0, 1], 1, atol=1e-13)
    np.testing.assert_allclose(result.covariance_overlap[0, 1], 1, atol=5e-8)
    assert not np.allclose(result.fluctuations[0], result.fluctuations[2])
    np.testing.assert_allclose(
        result.mean_fluctuations, result.fluctuations.mean(axis=0)
    )
    np.testing.assert_array_equal(result.correlation_counts, np.full((8, 8), 3))

    for solver, name, doi in (
        ("shift-invert", "Faer sparse shift-invert", "10.1007/BF02219773"),
        ("lanczos", "Rust unshifted Lanczos", "10.1137/S0895479898334605"),
    ):
        sparse = family_signatures(
            members,
            n_modes=4,
            sparse=True,
            solver=solver,
            correlations=True,
            eigen_tolerance=1e-10,
        )
        np.testing.assert_allclose(sparse.fluctuations, result.fluctuations, rtol=1e-7)
        np.testing.assert_allclose(sparse.rmsip, result.rmsip, atol=1e-8)
        np.testing.assert_allclose(
            sparse.covariance_overlap, result.covariance_overlap, atol=5e-8
        )
        np.testing.assert_allclose(
            sparse.correlation_mean, result.correlation_mean, atol=1e-8
        )
        np.testing.assert_allclose(
            sparse.correlation_std, result.correlation_std, atol=1e-8
        )
        np.testing.assert_array_equal(
            sparse.correlation_counts, result.correlation_counts
        )
        assert tuple(sparse.parameters["member_spectra"]) == tuple(members)
        for label, n_nodes in zip(members, (9, 9, 8), strict=True):
            info = sparse.parameters["member_spectra"][label]
            assert info["solver"] == name
            assert info["n_nodes"] == n_nodes
            assert info["n_modes"] == 4
            assert info["available_modes"] == 3 * n_nodes - 6
            assert info["n_zero_modes"] == 6
            assert info["tolerance"] == 1e-10
            assert len(info["residuals"]) == 4
        assert doi in {
            reference.get("doi") for reference in sparse.attribution["references"]
        }

    assert family_signatures(members, n_modes=4, sparse=True).correlation_mean is None


def test_family_prs_preserves_axes_under_rotation_and_maps_a_deletion(tmp_path):
    residues = "ALA VAL ASN THR HIS GLU ILE PRO MET".split()
    points = np.round(np.random.default_rng(84).uniform(-3.5, 3.5, (9, 3)), 3)
    rotated = points[:, [1, 2, 0]] + [6, 4, -2]
    keep = np.array([0, 1, 3, 4, 5, 6, 7, 8])
    members = {
        "reference": write_chain(tmp_path / "reference.pdb", residues, points),
        "rotated": write_chain(tmp_path / "rotated.pdb", residues, rotated),
        "deletion": write_chain(
            tmp_path / "deletion.pdb", [residues[i] for i in keep], rotated[keep]
        ),
    }
    result = family_perturbation_response(
        members, sources=[8, 0], receivers=[5, 0, 7], sparse=True, n_modes=4
    )
    first = result.responses["reference"]
    deletion = result.responses["deletion"]
    np.testing.assert_array_equal(result.atom_maps["reference"], keep)
    np.testing.assert_array_equal(first.source_atoms, [8, 0])
    np.testing.assert_array_equal(first.receiver_atoms, [5, 0, 7])
    np.testing.assert_array_equal(deletion.source_atoms, [7, 0])
    np.testing.assert_array_equal(deletion.receiver_atoms, [4, 0, 6])
    np.testing.assert_allclose(result.difference("rotated"), 0, atol=2e-7)
    np.testing.assert_array_equal(
        result.difference("deletion"), deletion.matrix - first.matrix
    )
    assert first.total_modes == 21
    assert deletion.total_modes == 18
    assert first.attribution["operation"] == "perturbation_response"
    assert result.attribution["operation"] == "family_perturbation_response"

    with pytest.raises(ArgumentError, match="reference homologous core"):
        family_perturbation_response(members, sources=[2], n_modes=4)
