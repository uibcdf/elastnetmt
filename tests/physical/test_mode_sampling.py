"""Numerical controls for selected-mode sampling and its molecular handoff."""

import json
from importlib.resources import files
from pathlib import Path

import molsysmt as msm
import numpy as np
import pytest
from molsysmt.native import MolSys, Structures
from scipy import __version__ as scipy_version
from scipy.linalg import eigh
from scipy.spatial.distance import pdist

import elastnetmt as enm
from elastnetmt import dynamics
from elastnetmt import pyunitwizard as puw
from elastnetmt._private import interpolation
from elastnetmt._private.smonitor import ArgumentError
from elastnetmt.sampling import _target_coordinates


def coordinates(system):
    return puw.get_value(msm.get(system, coordinates=True), to_unit="nm")


@pytest.mark.skipif(
    not hasattr(msm.pbc, "get_crystal_neighbors"),
    reason="MolSysMT lacks crystal neighbors",
)
@pytest.mark.parametrize("motion", ["fixed", "relaxed"])
def test_crystal_sampling_preserves_images_and_balances_environment_forces(
    network_pdb, tmp_path, motion
):
    # Only the two nearest translated copies along x can contact the reference.
    pdb = tmp_path / "crystal.pdb"
    pdb.write_text(
        "REMARK 290   SMTRY1   1  1.000000  0.000000  0.000000        0.00000\n"
        "REMARK 290   SMTRY2   1  0.000000  1.000000  0.000000        0.00000\n"
        "REMARK 290   SMTRY3   1  0.000000  0.000000  1.000000        0.00000\n"
        "CRYST1   11.500   30.000   30.000  90.00  90.00  90.00 P 1           1\n"
        + Path(network_pdb).read_text()
    )
    model = enm.AnisotropicNetworkModel(str(pdb), cutoff="8.7 angstrom", pbc=False)
    reduced = enm.crystal_environment(
        model, environment_motion=motion, retain_environment=True
    )
    xyz = coordinates(model.molecular_system)[0]
    left, right = [1, 4, 5, 7], [0, 1, 2, 3, 4, 6]
    shift = np.array([1.15, 0, 0])
    expected = np.vstack((xyz, xyz[left] - shift, xyz[right] + shift))
    copies = reduced.crystal["copies"]
    assert [entry["source_atom_indices"] for entry in copies] == [left, right]
    assert [entry["lattice_shift"] for entry in copies] == [[-1, 0, 0], [1, 0, 0]]
    np.testing.assert_allclose(
        coordinates(reduced.molecular_system)[0], expected, atol=1e-14
    )

    sampled = enm.sample_conformations(
        reduced,
        mode_indices=[0],
        relative_coefficients=[[1.0]],
        amplitude="0.1 angstrom",
        generations=2,
        max_parents=1,
        output_selection="all",
    )
    archive = tmp_path / "crystal-generations.npz"
    sampled.save(archive)
    reopened = enm.SampledConformations.load(archive)
    assert reopened.parameters["crystal"] == reduced.crystal
    np.testing.assert_array_equal(reopened.parents, [-1, 0, 1])
    structures = coordinates(reopened.molecular_system)
    np.testing.assert_allclose(structures[0], expected, atol=1e-14)
    for generation, (parent, child) in enumerate(
        zip(structures[:-1], structures[1:], strict=True)
    ):
        # Independently assemble the contact extension operator on each parent.
        i, j = np.triu_indices(len(parent), 1)
        delta = parent[i] - parent[j]
        lengths = np.linalg.norm(delta, axis=1)
        selected = lengths <= 0.87
        incidence = np.eye(len(parent))[i] - np.eye(len(parent))[j]
        directions = delta / lengths[:, None]
        jacobian = (incidence[:, :, None] * directions[:, None, :])[selected].reshape(
            -1, parent.size
        )
        protein, environment = jacobian[:, : xyz.size], jacobian[:, xyz.size :]
        lift = np.zeros((environment.shape[1], protein.shape[1]))
        if motion == "relaxed":
            lift = np.linalg.lstsq(environment, -protein, rcond=None)[0]
        residual = protein + environment @ lift
        operator = residual.T @ residual
        if generation == 0:
            np.testing.assert_allclose(reduced.operator, operator, atol=1e-12)
        values, vectors = np.linalg.eigh(operator)
        mode = vectors[:, np.flatnonzero(values > 1e-10)[0]]
        displacement = (
            mode * np.sign(mode[np.argmax(abs(mode))]) * 0.01 * np.sqrt(len(xyz))
        )
        np.testing.assert_allclose(
            (child - parent).ravel(),
            np.r_[displacement, lift @ displacement],
            atol=1e-11,
            rtol=0,
        )

    reopened.parameters["crystal"]["copies"][1]["lattice_shift"] = [-1, 0, 0]
    with pytest.raises(ArgumentError, match="distinct crystal"):
        reopened.save(tmp_path / "duplicate.npz")
    assert reduced.crystal["copies"][1]["lattice_shift"] == [1, 0, 0]

    for name, result in (
        ("mode", enm.sample_modes(reduced, 0, "[0.1] angstrom")),
        (
            "force",
            enm.sample_force_response(
                reduced, [[1, 0, 0]], [0], amplitudes="[0.1] angstrom"
            ),
        ),
    ):
        path = tmp_path / f"{name}.npz"
        result.save(path)
        restored = enm.load_result(path)
        mapping = restored.parameters["model"]["crystal"]
        assert mapping == reduced.crystal
        mapping["copies"][0]["environment_atom_indices"][0] = 0
        with pytest.raises(ArgumentError, match="crystal sites"):
            restored.save(tmp_path / f"invalid-{name}.npz")


@pytest.fixture
def compact_model():
    xyz = np.random.default_rng(821).uniform(-0.4, 0.4, (1, 9, 3))
    source = MolSys(n_atoms=xyz.shape[1])
    source.structures = Structures(coordinates=puw.quantity(xyz, "nm"))
    return enm.AnisotropicNetworkModel(source, selection="all", cutoff="all", pbc=False)


def test_radial_interpolation_reproduces_multiple_affine_fields():
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.4, 0.2, 0.3]])
    targets = np.array([[0.1, 0.2, 0.3], [-1, 0.5, 2], [1, 0, 0]])
    gradient = np.arange(6).reshape(3, 2) / 4
    offset = np.array([1.5, -2.0])
    projected = interpolation.interpolate_radial_displacements(
        nodes, nodes @ gradient + offset, targets
    )
    np.testing.assert_allclose(projected, targets @ gradient + offset, atol=1e-14)


@pytest.mark.parametrize(
    ("extra", "height", "diagnostic"),
    [
        ([0, 0, 0], 1, "distinct radial anchor"),
        ([0.4, 0.3, 0], 0, "spanning three dimensions"),
        ([1e-12, 0, 0], 1, "well-separated anchors"),
    ],
)
def test_radial_interpolation_rejects_degenerate_anchors(extra, height, diagnostic):
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0.5, 0.4, height], extra])
    fields = np.arange(10).reshape(5, 2)
    with pytest.raises(ArgumentError, match=diagnostic):
        interpolation.interpolate_radial_displacements(
            nodes, fields, np.array([[0.25, 0.3, 0.1]])
        )


def test_radial_mode_samples_roundtrip_and_force_response(tmp_path):
    system = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    with (
        puw.context(standard_units=["angstroms", "ps", "kJ/mol"]),
        enm.attribution(),
    ):
        model = enm.AnisotropicNetworkModel(system, pbc=False)
        spectrum = model.get_low_modes(6)
        samples = enm.sample_modes(
            model,
            [5, 0, 2],
            "[[1, -0.4, 0.2], [0, 0, 0], [-1, 0.4, -0.2]] angstrom",
            reconstruction="radial",
            interpolation_scope="component",
            spectrum=spectrum,
        )
        force = enm.sample_force_response(
            model,
            [[1, 0, 0]],
            sources=[0],
            amplitudes="[-0.2, 0.2] angstrom",
            reconstruction="radial",
            spectrum=spectrum,
        )
        destination = tmp_path / "radial.npz"
        samples.save(destination)
        restored = enm.ModeSamples.load(destination)
    assert samples.parameters["reconstruction"] == "radial"
    assert samples.parameters["interpolation_scope"] == "component"
    assert samples.parameters["interpolation_engine"] == "scipy_rbf_linear"
    assert samples.parameters["interpolation_settings"] == {
        "kernel": "linear",
        "degree": 1,
        "smoothing": 0.0,
        "scipy_version": scipy_version,
    }
    assert (
        force.parameters["interpolation_settings"]
        == samples.parameters["interpolation_settings"]
    )
    references = {record["id"] for record in samples.attribution["references"]}
    assert {
        "doi:10.1063/1.3167410",
        "doi:10.1021/acs.jpcb.4c05077",
        f"software:scipy:{scipy_version}",
    } <= references
    assert not any(key.startswith("software:lindelint:") for key in references)
    np.testing.assert_array_equal(restored.atom_indices, samples.atom_indices)
    np.testing.assert_array_equal(
        restored.node_indices_on_output, samples.node_indices_on_output
    )
    np.testing.assert_array_equal(restored.coefficients_nm, samples.coefficients_nm)
    np.testing.assert_array_equal(
        samples.atom_indices[samples.node_indices_on_output], model.atom_indices
    )
    np.testing.assert_allclose(
        samples.realized_coefficients_nm, samples.coefficients_nm, atol=1e-14
    )
    displacements = (
        coordinates(samples.molecular_system) - samples.reference_coordinates_nm
    )
    np.testing.assert_allclose(displacements[0], -displacements[2], atol=1e-14)
    benzene = np.isin(samples.atom_indices, msm.select(system, 'group_name == "BNZ"'))
    assert benzene.any()
    np.testing.assert_array_equal(displacements[:, benzene], 0)
    assert restored.parameters == samples.parameters
    assert restored.attribution == samples.attribution


def test_gnm_sample_covariance_maps_amplitudes_before_squaring(tmp_path):
    source = MolSys(n_atoms=5)
    points = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.25, 0.2, 0.1]]
    source.structures = Structures(coordinates=puw.quantity([points], "nm"))
    model = enm.GaussianNetworkModel(
        source, selection="atom_index < 4", cutoff="all", pbc=False
    )
    result = enm.sample_scalar_modes(
        model, [2, 0, 1], n_samples=4096, seed=721, output_selection="all"
    )

    projection = np.vstack((np.eye(4), [0.45, 0.25, 0.2, 0.1]))
    expected = (
        projection @ np.linalg.pinv(4 * np.eye(4) - np.ones((4, 4))) @ projection.T
    )
    np.testing.assert_allclose(result.model_covariance(), expected, atol=1e-14)
    np.testing.assert_allclose(result.model_variance, np.diag(expected), atol=1e-14)
    np.testing.assert_allclose(
        np.cov(result.fields, rowvar=False), expected, atol=0.009
    )
    draws = np.random.default_rng(721).standard_normal((4096, 3)) / np.sqrt(
        result.eigenvalues
    )
    np.testing.assert_array_equal(result.modal_coefficients, draws)
    np.testing.assert_allclose(
        result.fields, result.fields[:, :4] @ projection.T, atol=1e-14
    )
    np.testing.assert_array_equal(coordinates(result.molecular_system), [points])
    assert result.mapped.all()
    references = {item["id"] for item in result.attribution["references"]}
    assert "doi:10.1016/S1359-0278(97)00024-2" in references
    assert any(ref.startswith("software:lindelint:") for ref in references)

    field = enm.interpolate_scalar_field(
        model,
        puw.quantity(model.get_fluctuations(), "angstrom**2"),
        output_selection=[4, 1],
    )
    np.testing.assert_array_equal(field.atom_indices, [1, 4])
    np.testing.assert_allclose(
        puw.get_value(field.values, to_unit="angstrom**2"), [0.1875, 0.1875]
    )
    assert field.mapped.all()
    assert result.model_variance[4] < 0.03
    projected = enm.project_scalar_fluctuations(model, output_selection=[4, 1])
    np.testing.assert_allclose(projected.values, np.diag(expected)[[1, 4]], atol=1e-14)

    archive = tmp_path / "gnm.npz"
    result.save(archive)
    reopened = enm.ScalarModeSamples.load(archive)
    np.testing.assert_array_equal(reopened.fields, result.fields)
    np.testing.assert_array_equal(reopened.mode_directions, result.mode_directions)
    assert (
        reopened.parameters == result.parameters
        and reopened.attribution == result.attribution
    )


def test_reduced_gnm_scalar_sampling_preserves_axis_and_harmonic_covariance(
    compact_model,
):
    full = enm.GaussianNetworkModel.parameter_free(
        compact_model.molecular_system, selection="all", pbc=False
    )
    retained = np.array([6, 0, 3, 1])
    environment = np.setdiff1d(np.arange(full.n_nodes), retained)
    model = full.reduce(
        retained, masses=np.linspace(80, 140, full.n_nodes), retain_environment=True
    )
    selected = [2, 0, 1]
    weights = [[0, 0, 0], [0.2, -0.3, 0.7]]
    compact = enm.sample_scalar_modes(model, selected, weights)
    recovered = enm.sample_scalar_modes(
        model, selected, weights, output_selection="all"
    )
    np.testing.assert_array_equal(compact.atom_indices, retained)
    np.testing.assert_allclose(
        compact.fields, recovered.fields[:, retained], atol=1e-14
    )
    np.testing.assert_array_equal(compact.fields[0], 0)
    assert (
        recovered.parameters["recovered_environment_atom_indices"]
        == environment.tolist()
    )
    hessian = full.get_force_constant_matrix()
    transfer = -np.linalg.solve(
        hessian[np.ix_(environment, environment)],
        hessian[np.ix_(environment, retained)],
    )
    projection = np.zeros((full.n_nodes, len(retained)))
    projection[retained] = np.eye(len(retained))
    projection[environment] = transfer
    np.testing.assert_allclose(recovered.fields, compact.fields @ projection.T)
    np.testing.assert_allclose(
        recovered.model_covariance(),
        projection @ model.get_covariance() @ projection.T,
        atol=1e-13,
    )
    assert "doi:10.1063/1.3013558" in {
        entry["id"] for entry in recovered.attribution["references"]
    }

    retained_only = full.reduce(retained)
    with pytest.raises(enm.ArgumentError, match="retain_environment=True"):
        enm.sample_scalar_modes(retained_only, [0], [0.1], output_selection="all")
    with pytest.raises(enm.ArgumentError, match="at least 4"):
        enm.sample_scalar_modes(model, [0], n_samples=4, max_samples=3)


def test_181l_sparse_gnm_fields_preserve_nodal_covariance_and_component_mask():
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    model = enm.GaussianNetworkModel(source, cutoff="12 angstrom", pbc=False)
    modes = [0, 2, 5]
    complete = enm.sample_scalar_modes(
        model,
        modes,
        [[1, -0.4, 0.2]],
        output_selection="all",
        interpolation_scope="component",
    )
    sparse = enm.sample_scalar_modes(model, modes, [[1, -0.4, 0.2]], sparse=True)
    nodes_on_output = np.searchsorted(complete.atom_indices, model.atom_indices)
    np.testing.assert_allclose(sparse.eigenvalues, complete.eigenvalues, atol=1e-11)
    np.testing.assert_allclose(
        sparse.model_variance, complete.model_variance[nodes_on_output], atol=1e-11
    )
    assert sparse.parameters["model"]["spectrum"] == "partial"
    assert complete.mapped[nodes_on_output].all()
    benzene = msm.select(model.molecular_system, selection="group_name == 'BNZ'")
    assert len(benzene) == 6
    assert not complete.mapped[benzene].any()
    np.testing.assert_array_equal(complete.fields[:, benzene], 0)

    one_node = model.reduce([25], retain_environment=True)
    np.testing.assert_array_equal(
        one_node.get_eigenvalues(include_null_modes=True), [0.0]
    )
    variance = enm.project_scalar_fluctuations(one_node, output_selection="all")
    assert variance.parameters["n_modes"] == 0
    np.testing.assert_array_equal(variance.values, 0)
    with pytest.raises(enm.ArgumentError, match="indices smaller than 0"):
        enm.sample_scalar_modes(one_node, [0])


def test_finite_rtb_preserves_distances_and_reopens_nodal_targets(
    compact_model, tmp_path
):
    blocks = {"body": [0, 2, 4, 5], "pair_a": [1, 3], "pair_b": [6, 8], "atom": [7]}
    model = enm.rigid_blocks(compact_model, blocks)
    eps = 1e-6
    coeff = puw.quantity([[-eps, eps], [0, 0], [eps, -eps], [0.28, -0.23]], "nm")
    result = enm.sample_modes(model, [0, 2], coeff)
    generated = coordinates(result.molecular_system)
    reference = result.reference_coordinates_nm
    assert model.blocks == tuple(blocks)
    for indices in result.parameters["rigid_block_indices_on_output"]:
        for structure in generated:
            np.testing.assert_allclose(
                pdist(structure[indices]), pdist(reference[indices]), rtol=0, atol=1e-13
            )
    np.testing.assert_array_equal(generated[1], reference)
    tangent = result.mode_directions[0] - result.mode_directions[1]
    np.testing.assert_allclose(
        (generated[2] - generated[0]) / (2 * eps), tangent, atol=1e-9
    )
    assert result.off_subspace_rms_nm[-1] > 0.01
    assert "pmid:10944387" in {
        entry["id"] for entry in result.attribution["references"]
    }

    archive = tmp_path / "rtb.npz"
    result.save(archive)
    reloaded = enm.ModeSamples.load(archive)
    assert reloaded.parameters == result.parameters
    np.testing.assert_allclose(
        _target_coordinates(reloaded, reloaded.coefficients_nm), generated, atol=1e-13
    )


def test_generational_rtb_rebuilds_every_parent_with_unchanged_block_geometry(
    compact_model, monkeypatch, tmp_path
):
    blocks = {"first": [0, 2, 4], "second": [1, 3, 7], "third": [5, 6, 8]}
    model = enm.rigid_blocks(compact_model, blocks)
    state = model.molecular_system.chemical_states.append_state()
    msm.set(model.molecular_system, structure_chemical_state_index=[state])
    rebuilt = []
    project = dynamics.rigid_blocks

    def track(local, partition):
        rebuilt.append(local._coordinates().copy())
        return project(local, partition)

    monkeypatch.setattr(dynamics, "rigid_blocks", track)
    options = dict(
        mode_indices=[2, 0],
        generations=2,
        samples_per_parent=5,
        max_parents=3,
        amplitude="0.8 angstrom",
        cluster_radius="0.00001 nm",
        clustering="average",
        seed=741,
    )
    result = enm.sample_conformations(model, **options)
    generated = coordinates(result.molecular_system)
    np.testing.assert_array_equal(result.generations, [0, 1, 1, 1, 2, 2, 2])
    assert result.parameters["spectral_solves"] == 4
    assert result.parameters["proposals_per_generation"] == [5, 15]
    assert result.parameters["mode_indices"] == [2, 0]
    assert result.parameters["spectral_solver"] == "Faer"
    assert result.parameters["interpolation_scope"] is None
    np.testing.assert_array_equal(rebuilt, generated[:4])
    assert list(
        msm.get(result.molecular_system, structure_chemical_state_index=True)
    ) == [state] * len(generated)
    for structure, parent in zip(generated[1:], result.parents[1:], strict=True):
        assert not np.array_equal(structure, generated[parent])
        for axis in blocks.values():
            np.testing.assert_allclose(
                pdist(structure[axis]),
                pdist(generated[parent, axis]),
                rtol=0,
                atol=1e-13,
            )
    assert {"pmid:10944387", "ref:prody:clustenm:cfbbacc6"} <= {
        reference["id"] for reference in result.attribution["references"]
    }
    replay = enm.sample_conformations(model, **options)
    np.testing.assert_array_equal(replay.parents, result.parents)
    np.testing.assert_array_equal(coordinates(replay.molecular_system), generated)
    with pytest.raises(enm.ArgumentError, match="dense eigensolver"):
        enm.sample_conformations(model, sparse=True)

    path = tmp_path / "rtb-ensemble.npz"
    result.save(path)

    def unexpected(*args, **kwargs):
        pytest.fail("Reopening an ensemble must not solve the network again.")

    monkeypatch.setattr(dynamics._LocalModes, "at_coordinates", unexpected)
    with puw.context(standard_units=["angstroms", "ps", "kJ/mol"]):
        restored = enm.SampledConformations.load(path)
        np.testing.assert_allclose(
            coordinates(restored.molecular_system), generated, rtol=0, atol=1e-13
        )
    np.testing.assert_array_equal(restored.generations, result.generations)
    np.testing.assert_array_equal(restored.parents, result.parents)
    np.testing.assert_array_equal(restored.atom_indices, result.atom_indices)
    assert restored.seed == result.seed
    assert restored.parameters == result.parameters
    assert restored.attribution == result.attribution
    assert list(
        msm.get(restored.molecular_system, structure_chemical_state_index=True)
    ) == [state] * len(generated)


def test_ensemble_archive_rejects_inconsistent_lineage_maps_and_payload(
    compact_model, tmp_path
):
    result = enm.sample_conformations(
        compact_model, generations=2, samples_per_parent=1
    )
    path = tmp_path / "ensemble.npz"
    result.save(path)
    with pytest.raises(FileExistsError):
        result.save(path)
    restored = enm.SampledConformations.load(path)
    np.testing.assert_array_equal(
        coordinates(restored.molecular_system), coordinates(result.molecular_system)
    )
    with np.load(path, allow_pickle=False) as archive:
        original = dict(archive)
    metadata = json.loads(original["metadata"].item())
    assert metadata["parameters"]["source_structure_index"] == 0
    bad_parent = original["parents"].copy()
    bad_parent[-1] = 0
    bad_atom = original["atom_indices"].copy()
    bad_atom[-1] = bad_atom[0]
    bad_payload = original["h5msm"].copy()
    bad_payload[-1] ^= 1
    metadata["parameters"]["amplitude"]["unit"] = "angstrom"
    for key, value, error in (
        ("parents", bad_parent, "parents in the previous generation"),
        ("atom_indices", bad_atom, "distinct, in-bounds atom indices"),
        ("h5msm", bad_payload, "H5MSM payload"),
        ("metadata", json.dumps(metadata), "amplitude in nm"),
    ):
        altered = tmp_path / f"altered-{key}.npz"
        np.savez_compressed(altered, **{**original, key: value})
        with pytest.raises(enm.ArgumentError, match=error):
            enm.SampledConformations.load(altered)


def test_average_linkage_chooses_medoids_by_population_and_proposal_order():
    nodes = np.array([2, 0])
    batch = []
    for offset in (0.0, 0.10, 0.19, 0.8, 0.86, 1.2):
        candidate = np.zeros((3, 3))
        candidate[nodes, 0] = offset
        candidate[1, 1] = len(batch)
        batch.append((0, candidate))
    assert dynamics._average_linkage_representatives(batch, nodes, 0.20, 2) == [1, 3]


def test_prody_cluster_representative_prefers_local_density(compact_model, tmp_path):
    offsets = (0.0, 0.02, 0.03, 0.55, 1.4, 1.5, 1.7)
    original = coordinates(compact_model.molecular_system)

    def run(rule):
        proposals = iter(offsets)

        def place(system):
            moved = original.copy()
            moved[:, :, 0] += next(proposals)
            msm.set(system, coordinates=puw.quantity(moved, "nm"))
            return system

        return enm.sample_conformations(
            compact_model,
            generations=1,
            samples_per_parent=len(offsets),
            max_parents=1,
            cluster_radius="2 nm",
            clustering="average",
            representative=rule,
            refine=place,
        )

    medoid = run(None)
    prody = run("prody")
    np.testing.assert_allclose(
        coordinates(medoid.molecular_system)[1, :, 0], original[0, :, 0] + 0.55
    )
    np.testing.assert_allclose(
        coordinates(prody.molecular_system)[1, :, 0], original[0, :, 0] + 0.02
    )
    np.testing.assert_array_equal(prody.parents, [-1, 0])
    archive = tmp_path / "prody-representative.npz"
    prody.save(archive)
    restored = enm.SampledConformations.load(archive)
    assert restored.parameters["representative"] == "prody"
    assert "doi:10.1093/bioinformatics/btab496" in {
        item["id"] for item in restored.attribution["references"]
    }
    uses = {use["item_id"]: use for use in restored.attribution["uses"]}
    selection = uses["doi:10.1093/bioinformatics/btab496"]
    assert selection["roles"] == ["scientific_background"]
    assert selection["context"]["stage"] == "representative_selection"
    assert uses["ref:prody:clustenm:cfbbacc6"]["roles"] == ["reference_implementation"]
    assert not any(key.startswith("software:openmm:") for key in uses)
    with pytest.raises(ArgumentError, match="average-linkage"):
        enm.sample_conformations(compact_model, representative="prody")


def test_ensemble_credit_tracks_reached_stages_and_survives_reopening(
    compact_model, tmp_path
):
    ackredit = pytest.importorskip("ackredit")
    options = dict(
        generations=1,
        clustering="average",
        representative="prody",
        cluster_radius="2 nm",
    )
    clustenm = "pmcid:PMC5088496"
    clustenmd = "doi:10.1093/bioinformatics/btab496"
    with ackredit.session("ensemble study"), enm.attribution():
        with ackredit.capture("sampling") as workflow:
            single = enm.sample_conformations(
                compact_model, samples_per_parent=1, **options
            )
            grouped = enm.sample_conformations(
                compact_model, samples_per_parent=4, **options
            )
        for result in (single, grouped):
            references = {item["id"]: item for item in result.attribution["references"]}
            assert references[clustenm]["doi"] == "10.1021/acs.jctc.6b00319"
            assert references[clustenm]["authors"] == [
                "Kurkcuoglu, Zeynep",
                "Bahar, Ivet",
                "Doruker, Pemra",
            ]
            observed = {
                use["item_id"]: use for use in result.attribution["ackredit"]["uses"]
            }
            for use in result.attribution["uses"]:
                recorded = observed[use["item_id"]]
                assert recorded["roles"] == use["roles"]
                assert recorded["context"] == use["context"]
            assert observed[clustenm]["context"]["implementation"] == "adaptation"
            assert (f"software:molsysmt:{msm.__version__}" in observed) == (
                result is grouped
            )
            assert (clustenmd in observed) == (result is grouped)
            assert ("ref:prody:clustenm:cfbbacc6" in observed) == (result is grouped)
            assert (f"software:scipy:{scipy_version}" in observed) == (
                result is grouped
            )
        assert {clustenm, clustenmd} <= {
            item["id"] for item in workflow.attribution.to_dict()["items"]
        }
        archive = tmp_path / "sampling-credit.npz"
        grouped.save(archive)
        with ackredit.capture("reading") as reading:
            restored = enm.SampledConformations.load(archive)
        assert restored.attribution == grouped.attribution
        assert not reading.attribution.to_dict()["uses"]


@pytest.mark.parametrize("limit, expected", [(1, 0), (2, 1)])
def test_leader_rmsd_credit_requires_an_actual_comparison(
    compact_model, limit, expected
):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.capture("leader sampling"), enm.attribution():
        result = enm.sample_conformations(
            compact_model,
            generations=1,
            clustering="leader",
            max_parents=limit,
            samples_per_parent=4,
        )
    items = [u["item_id"] for u in result.attribution["ackredit"]["uses"]]
    assert items.count(f"software:molsysmt:{msm.__version__}") == expected


def test_sampling_retains_offline_credit_if_ackredit_fails(compact_model, monkeypatch):
    from elastnetmt import _ackredit

    options = dict(seed=91, generations=1, samples_per_parent=3)
    baseline = enm.sample_conformations(compact_model, **options)
    diagnostics = []

    def unavailable(name):
        raise ImportError(name)

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: True)
    monkeypatch.setattr(_ackredit, "import_module", unavailable)
    monkeypatch.setattr(
        _ackredit, "emit_catalog", lambda code, **data: diagnostics.append(code)
    )
    with enm.attribution():
        result = enm.sample_conformations(compact_model, **options)
    assert "ENM-W020" in diagnostics
    assert result.attribution == baseline.attribution
    assert "ackredit" not in result.attribution
    np.testing.assert_array_equal(
        coordinates(result.molecular_system), coordinates(baseline.molecular_system)
    )


def test_prody_cluster_representative_uses_first_for_equal_distances():
    indices = np.array([1, 3, 4])
    distances = np.ones((5, 5)) - np.eye(5)
    assert dynamics._cluster_representative(indices, distances, "prody") == 1


def test_generational_rtb_keeps_the_oriented_membrane_operator(
    compact_model, monkeypatch
):
    oriented = enm.ImplicitMembraneANM(
        compact_model.molecular_system,
        selection="all",
        cutoff="all",
        slab="[-0.1, 0.2] nm",
        normal=[1, 1, -1],
        scale=3.5,
    )
    rtb = enm.rigid_blocks(oriented, {"first": [0, 1, 2, 3], "second": [4, 5, 6, 7, 8]})
    observed = []
    project = dynamics.rigid_blocks

    def track(local, partition):
        assert type(local) is enm.ImplicitMembraneANM
        np.testing.assert_array_equal(local.normal, oriented.normal)
        assert local.slab == oriented.slab
        assert local.scale == oriented.scale
        projected = project(local, partition)
        observed.append(projected.get_force_constant_matrix())
        return projected

    monkeypatch.setattr(dynamics, "rigid_blocks", track)
    result = enm.sample_conformations(
        rtb, mode_indices=[0, 2], relative_coefficients=[[1, -0.3]], generations=2
    )
    assert len(observed) == 2
    np.testing.assert_allclose(observed[0], rtb.get_force_constant_matrix(), atol=1e-13)
    assert not np.allclose(observed[1], observed[0])
    assert result.parameters["membrane"]["scale"] == 3.5
    generated = coordinates(result.molecular_system)
    for axis in result.parameters["rigid_block_indices_on_output"]:
        np.testing.assert_allclose(
            pdist(generated[2, axis]), pdist(generated[0, axis]), atol=1e-13
        )


@pytest.mark.parametrize(
    "variant", ["weighted", "generalized", "tensorial", "membrane"]
)
def test_generational_variants_match_independent_parent_networks(
    compact_model, variant
):
    source = compact_model.molecular_system
    options = {"selection": "all", "cutoff": "all", "pbc": False}
    if variant == "weighted":
        factory = enm.AnisotropicNetworkModel
        options["spring"] = enm.InversePowerSpring(reference_distance="5 angstrom")
    elif variant == "generalized":
        factory = enm.GeneralizedAnisotropicNetworkModel
        options.update(
            terms=[
                enm.HarmonicTerm("angle", (0, 2, 4), 0.7),
                enm.HarmonicTerm("torsion", (1, 3, 5, 8), 0.35),
            ],
            engine="rust",
        )
    elif variant == "tensorial":
        factory = enm.TensorialNetworkModel
        source = msm.convert(msm.systems["T4 lysozyme L99A"]["181l.pdb"])
        options.update(
            selection='atom_name == "CA"',
            cutoff="8 angstrom",
            bending_ratio="0.02 nm**2",
            twist_ratio="0.02 nm**2",
            engine="rust",
        )
    else:
        factory = enm.ImplicitMembraneANM
        options.update(
            slab="[-0.1, 0.16] nm", normal=[1, -2, 2], scale=3.5, engine="rust"
        )

    original = coordinates(source).copy()
    model = factory(source, **options)
    result = enm.sample_conformations(
        model,
        mode_indices=[0, 2],
        relative_coefficients=[[1, -0.3]],
        generations=2,
        amplitude="0.15 angstrom",
    )
    generated = coordinates(result.molecular_system)
    np.testing.assert_array_equal(result.generations, [0, 1, 2])
    np.testing.assert_array_equal(result.parents, [-1, 0, 1])
    np.testing.assert_array_equal(result.node_atom_indices, model.atom_indices)
    np.testing.assert_array_equal(coordinates(model.molecular_system), original)
    assert result.parameters["local_model_type"] == factory.__name__
    for parent, child in zip(generated[:-1], generated[1:], strict=True):
        parent_system = msm.copy(source)
        msm.set(
            parent_system,
            selection=model.atom_indices,
            coordinates=puw.quantity(parent[None], "nm"),
        )
        rebuilt = factory(parent_system, **options)
        expected = rebuilt.get_modes()[[0, 2]].reshape(2, -1)
        expected *= np.sign(
            expected[np.arange(2), np.argmax(np.abs(expected), axis=1)]
        )[:, None]
        step = np.array([1, -0.3]) @ expected
        step *= 0.015 * np.sqrt(model.n_nodes) / np.linalg.norm(step)
        np.testing.assert_allclose(child - parent, step.reshape(-1, 3), atol=1e-12)
    if variant == "tensorial":
        assert len(model.twist_quartets) > 0
        assert (
            result.parameters["tensorial"]["twist_quartets"]
            == model.twist_quartets.tolist()
        )
        assert (
            result.parameters["tensorial"]["n_bending_terms"] == model.n_bending_terms
        )


def test_adaptive_membrane_uses_the_same_slab_coordinate_system(
    compact_model, monkeypatch
):
    model = enm.ImplicitMembraneANM(
        compact_model.molecular_system,
        selection="all",
        cutoff="all",
        slab="[-0.1, 0.2] nm",
    )
    point = model._coordinates() + 0.03 * np.sqrt(model.n_nodes) * model.get_modes()[0]
    target = msm.copy(model.molecular_system)
    msm.set(target, coordinates=puw.quantity(point[None], "nm"))

    def unexpected(*args, **kwargs):
        pytest.fail("A free superposition changes the membrane coordinate system.")

    monkeypatch.setattr(msm.structure, "least_rmsd_fit", unexpected)
    path = enm.adaptive_anm(
        model, target, n_modes=3, step_size="0.1 angstrom", max_steps=8
    )
    separation = puw.get_value(path.rmsd_to_target, to_unit="nm")
    assert path.parameters["alignment"] == "reference_cartesian"
    assert separation[0] == pytest.approx(0.03)
    assert path.converged
    assert np.all(np.diff(separation) < 0)


def test_generational_sampling_accepts_explicit_signed_mode_mixtures(compact_model):
    selected = [4, 0, 2]
    coefficients = np.array([[1.0, 0.25, 0.0], [-1.5, 2.0, 1.0], [0.0, 0.0, -1.0]])
    result = enm.sample_conformations(
        compact_model,
        mode_indices=selected,
        relative_coefficients=coefficients,
        generations=1,
        clustering="average",
        amplitude="0.5 angstrom",
        cluster_radius="0.00001 nm",
    )
    generated = coordinates(result.molecular_system)
    basis = compact_model.get_modes()[selected].reshape(len(selected), -1)
    basis *= np.sign(basis[np.arange(len(basis)), np.argmax(np.abs(basis), axis=1)])[
        :, None
    ]
    expected = coefficients @ basis
    expected *= (
        0.05
        * np.sqrt(compact_model.n_nodes)
        / np.linalg.norm(expected, axis=1, keepdims=True)
    )
    np.testing.assert_allclose(
        (generated[1:] - generated[0]).reshape(3, -1), expected, atol=1e-13
    )
    np.testing.assert_array_equal(result.node_atom_indices, compact_model.atom_indices)
    np.testing.assert_array_equal(result.structure_indices, [0, 1, 2, 3])
    assert result.minimization_summary is None
    assert result.minimization_by_generation is None
    assert result.parameters["samples_per_parent"] == 3
    assert result.parameters["relative_coefficients"] == coefficients.tolist()
    with pytest.raises(enm.ArgumentError, match="nonzero rows"):
        enm.sample_conformations(
            compact_model, mode_indices=selected, relative_coefficients=[[0, 0, 0]]
        )


def test_signed_local_coefficients_reconstruct_each_generation(compact_model, tmp_path):
    with puw.context(standard_units=["nm", "ps"]):
        sampled = enm.sample_conformations(
            compact_model,
            mode_indices=[2, 0],
            relative_coefficients=[[1, 0], [1, -0.4]],
            generations=2,
            max_parents=2,
            cluster_radius="0.00001 nm",
            amplitude="0.4 angstrom",
        )
    path = tmp_path / "directions.npz"
    sampled.save(path)
    result = enm.load_result(path)
    assert result.parameters["proposal_history_version"] == 2
    xyz = coordinates(result.molecular_system)
    rows = result.proposal_history
    assert {r["parent_structure_index"] for r in rows} == {0, 1, 2}
    for row in rows:
        parent = row["parent_structure_index"]
        local = enm.AnisotropicNetworkModel(
            result.molecular_system,
            structure_index=parent,
            selection="all",
            cutoff="all",
            pbc=False,
        )
        path = enm.traverse_modes(
            local,
            [2, 0],
            weights=row["parent_mode_coefficients"],
            amplitude="0.4 angstrom",
            direction="positive",
            steps_per_direction=1,
        )
        np.testing.assert_allclose(
            np.asarray(row["parent_mode_coefficients"]) * 0.04,
            path.coefficients_nm[-1],
            atol=1e-13,
        )
        if "structure_index" in row:
            np.testing.assert_allclose(
                xyz[row["structure_index"]],
                coordinates(path.molecular_system)[-1],
                atol=1e-13,
            )
    ledger = result.parameters["proposals"]
    for key, bad in (
        ("mode_signs", [True, -1]),
        ("mode_rms", [1, 1]),
        ("parent_mode_coefficients", [0, 0]),
    ):
        before = ledger[1][key]
        ledger[1][key] = bad
        with pytest.raises(enm.ArgumentError, match="proposal history"):
            result.save(tmp_path / "bad.npz")
        ledger[1][key] = before
    for row in ledger:
        for key in ("mode_signs", "mode_rms", "parent_mode_coefficients"):
            del row[key]
    result.parameters["proposal_history_version"] = 1
    legacy = tmp_path / "legacy.npz"
    result.save(legacy)
    assert enm.load_result(legacy).proposal_history == ledger


def test_proposal_history_maps_each_draw_to_its_parent_and_outcome(
    compact_model, tmp_path
):
    def move_halfway(system):
        # Generation one has a common reference for all three proposals.
        xyz = (coordinates(system) + coordinates(compact_model.molecular_system)) / 2
        msm.set(system, coordinates=puw.quantity(xyz, "nm"))
        return system

    sampled = enm.sample_conformations(
        compact_model,
        generations=1,
        mode_indices=[2, 0],
        relative_coefficients=[[1, -1], [2, -2], [-1, 1]],
        amplitude="0.5 angstrom",
        cluster_radius="0.01 angstrom",
        clustering="average",
        refine=move_halfway,
    )
    path = tmp_path / "proposals.npz"
    sampled.save(path)
    restored = enm.load_result(path)
    rows = restored.proposal_history
    assert rows == sampled.proposal_history
    assert [r["status"] for r in rows] == ["retained", "clustered_out", "retained"]
    assert [r.get("structure_index") for r in rows] == [1, None, 2]
    assert [r["cluster_index"] for r in rows] == [0, 0, 1]
    basis = compact_model.get_modes()[[2, 0]].reshape(2, -1)
    basis *= np.sign(basis[np.arange(2), np.argmax(np.abs(basis), axis=1)])[:, None]
    xyz = coordinates(restored.molecular_system)
    for i, row in enumerate(rows):
        assert row["proposal_index"] == row["draw_index"] == i
        assert row["parent_structure_index"] == 0 and row["generation"] == 1
        assert row["node_rms_nm"] == pytest.approx(0.05)
        assert row["refined_node_rms_nm"] == pytest.approx(0.025)
        delta = row["scaled_modal_coefficients"] @ basis
        child = row.get("structure_index", 1)
        np.testing.assert_allclose(delta / 2, (xyz[child] - xyz[0]).ravel(), atol=1e-13)
    rows.clear()
    assert len(restored.proposal_history) == 3


@pytest.mark.parametrize("clustering", ["average", "leader"])
def test_cluster_history_separates_cap_from_cluster_members(
    compact_model, tmp_path, clustering
):
    sampled = enm.sample_conformations(
        compact_model,
        generations=1,
        mode_indices=[0, 1],
        relative_coefficients=[[1, 0], [1, 0], [0, 1], [-1, 0]],
        max_parents=2,
        clustering=clustering,
        cluster_radius="0.01 angstrom",
        seed=1,
    )
    path = tmp_path / "capped.npz"
    sampled.save(path)
    rows = enm.load_result(path).proposal_history
    if clustering == "average":
        assert [row["cluster_index"] for row in rows] == [0, 0, 1, 2]
    else:
        # The seeded leader visits the two identical proposals first.
        assert [row["cluster_index"] for row in rows] == [0, 0, 1, None]
    assert [row.get("structure_index") for row in rows] == [1, None, 2, None]


def test_proposal_history_counts_only_evaluated_density_replacements(
    compact_model, tmp_path, monkeypatch
):
    scores = iter([0.5, np.nan, -0.1, 0.5, 0.8, -0.5, -0.5, -0.5, -0.5, -0.5])
    grid = enm.DensityMap(
        np.arange(8).reshape(2, 2, 2),
        spacing=puw.quantity([0.1] * 3, "nm"),
        origin=puw.quantity([0] * 3, "nm"),
        resolution=puw.quantity(0.2, "nm"),
    )
    monkeypatch.setattr(enm.DensityMap, "_score", lambda *_: next(scores))
    result = enm.sample_conformations(
        compact_model,
        generations=3,
        max_parents=1,
        samples_per_parent=2,
        density_map=grid,
        minimum_density_score=0,
        density_replacements=3,
        retain_proposal_coordinates=True,
    )
    path = tmp_path / "filtered.npz"
    result.save(path)
    restored = enm.load_result(path)
    assert "proposals" not in restored.parameters
    assert restored.parameters["proposals_per_generation"] == [2, 0]
    np.testing.assert_array_equal(
        restored.proposal_coordinates_nm, coordinates(restored.molecular_system)
    )
    rows = restored.proposal_history
    assert rows == restored.parameters["density_selection"]["proposals"]
    assert [r["parent_structure_index"] for r in rows] == [0] * 4 + [1] * 5
    assert [r["draw_index"] for r in rows] == [0, 1, 2, 3, 0, 1, 2, 3, 4]
    assert rows[0]["status"] == "undefined_density"
    assert "cluster_index" not in rows[0]
    assert (
        sum("cluster_index" in row and row["cluster_index"] is None for row in rows)
        == 1
    )
    assert sum(r["status"] == "below_threshold" for r in rows) == 6
    assert [r["structure_index"] for r in rows if r["status"] == "retained"] == [1]
    result.parameters["density_selection"]["proposals"][0]["score"] = 1.0
    with pytest.raises(enm.ArgumentError, match="proposal history"):
        result.save(tmp_path / "wrong-filter.npz")


def test_proposal_history_rejects_broken_replay_and_reads_legacy(
    compact_model, tmp_path
):
    result = enm.sample_conformations(
        compact_model,
        generations=2,
        samples_per_parent=3,
        max_parents=2,
        mode_indices=[0, 2],
        cluster_radius="0.00001 nm",
        seed=256,
    )
    path = tmp_path / "history.npz"
    result.save(path)
    with np.load(path, allow_pickle=False) as archive:
        original = dict(archive)
    for index, change in enumerate(
        (
            {"parent_structure_index": 0},
            {"draw_index": 6},
            {"status": "clustered_out"},
            {"structure_index": 1},
            {"scaled_modal_coefficients": [1.0]},
            {"node_rms_nm": -0.01},
            {"node_rms_nm": 1.1},
            {"cluster_index": None},
            {"proposal_index": True},
        )
    ):
        metadata = json.loads(original["metadata"].item())
        rows = metadata["parameters"]["proposals"]
        next(r for r in rows if r.get("structure_index") == 3).update(change)
        altered = tmp_path / f"broken-{index}.npz"
        np.savez_compressed(altered, **{**original, "metadata": json.dumps(metadata)})
        with pytest.raises(enm.ArgumentError, match="proposal history"):
            enm.load_result(altered)
    result.parameters["proposals"].pop()
    with pytest.raises(enm.ArgumentError, match="proposal history"):
        result.save(tmp_path / "missing.npz")
    del result.parameters["proposals"], result.parameters["proposal_history_version"]
    legacy = tmp_path / "legacy.npz"
    result.save(legacy)
    assert enm.load_result(legacy).proposal_history is None


def test_require_convergence_needs_a_boolean_and_dynamics(compact_model):
    for value in ("False", 1, None):
        with pytest.raises(enm.ArgumentError, match="require_convergence"):
            enm.sample_conformations(compact_model, require_convergence=value)
    with pytest.raises(enm.ArgumentError, match="dynamics_steps"):
        enm.sample_conformations(compact_model, require_convergence=True)


def test_vsa_restores_static_environment_and_uses_mass_normalized_modes(compact_model):
    full = compact_model
    retained = np.array([6, 0, 3, 1])
    environment = np.setdiff1d(np.arange(full.n_nodes), retained)
    masses = puw.quantity(np.linspace(30, 200, full.n_nodes), "dalton")
    model = full.reduce(retained, masses=masses, retain_environment=True)
    modes = [3, 0]
    result = enm.sample_modes(
        model,
        modes,
        distribution="gaussian",
        mean_rms="0.6 angstrom",
        n_samples=16,
        seed=94,
    )

    generated = coordinates(result.molecular_system)
    displacement = generated - result.reference_coordinates_nm
    np.testing.assert_array_equal(result.node_atom_indices, retained)
    np.testing.assert_array_equal(
        result.parameters["recovered_environment_atom_indices"], environment
    )
    np.testing.assert_array_equal(model.environment_atom_indices, environment)
    dofs = (3 * retained[:, None] + np.arange(3)).ravel()
    env_dofs = (3 * environment[:, None] + np.arange(3)).ravel()
    hessian = full.get_force_constant_matrix()
    transform = (
        -np.linalg.pinv(hessian[np.ix_(env_dofs, env_dofs)])
        @ hessian[np.ix_(env_dofs, dofs)]
    )
    flat = displacement.reshape(len(displacement), -1)
    np.testing.assert_allclose(
        flat[:, env_dofs], flat[:, dofs] @ transform.T, atol=1e-13
    )
    np.testing.assert_allclose(flat @ hessian[env_dofs].T, 0, atol=1e-13)

    draws = np.random.default_rng(94).standard_normal((16, 2))
    weights = draws / np.sqrt(model.get_eigenvalues()[modes])
    expected = np.einsum("sm,mij->sij", weights, model.get_modes()[modes])
    expected *= 0.06 / np.sqrt(np.mean(np.sum(expected**2, axis=-1), axis=-1)).mean()
    np.testing.assert_allclose(displacement[:, retained], expected, atol=1e-13)
    relaxation = result.parameters["model"]["relaxation"]
    assert relaxation["environment_map_retained"]
    metric = relaxation["selected_mode_mass_metric"]
    basis = result.mode_directions.reshape(2, -1)
    assert metric["unit"] == "dalton"
    np.testing.assert_allclose(metric["value"], basis @ model.mass_matrix @ basis.T)
    assert "doi:10.1063/1.3013558" in {
        entry["id"] for entry in result.attribution["references"]
    }

    reduced_only = full.reduce([2, 0])
    sampled = enm.sample_modes(reduced_only, [0], "0.05 nm")
    np.testing.assert_array_equal(sampled.atom_indices, [2, 0])
    assert sampled.parameters["recovered_environment_atom_indices"] == []
    with pytest.raises(enm.ArgumentError, match="retain_environment=True"):
        enm.sample_modes(reduced_only, [0], "0.05 nm", output_selection="all")


def test_generational_vsa_rebuilds_harmonic_environment_and_mass(
    compact_model, tmp_path
):
    full = compact_model
    retained = np.array([6, 0, 3, 1])
    environment = np.setdiff1d(np.arange(full.n_nodes), retained)
    masses = np.linspace(30, 210, full.n_nodes)
    reduced = full.reduce(retained, masses=puw.quantity(masses, "dalton"))
    modes = [3, 0]
    mixture = np.array([1.0, -0.35])
    amplitude = 0.027
    options = dict(
        mode_indices=modes,
        relative_coefficients=[mixture],
        generations=3,
        amplitude=puw.quantity(amplitude, "nm"),
    )

    all_atoms = enm.sample_conformations(reduced, output_selection="all", **options)
    retained_only = enm.sample_conformations(reduced, **options)
    generated = coordinates(all_atoms.molecular_system)
    np.testing.assert_array_equal(all_atoms.generations, [0, 1, 2, 3])
    np.testing.assert_array_equal(all_atoms.parents, [-1, 0, 1, 2])
    np.testing.assert_array_equal(retained_only.parents, all_atoms.parents)
    np.testing.assert_array_equal(retained_only.atom_indices, retained)
    np.testing.assert_array_equal(all_atoms.node_atom_indices, retained)
    np.testing.assert_allclose(
        coordinates(retained_only.molecular_system), generated[:, retained], atol=1e-14
    )
    relaxation = all_atoms.parameters["relaxation"]
    assert relaxation["recovered_environment_atom_indices"] == environment.tolist()
    assert (
        retained_only.parameters["relaxation"]["recovered_environment_atom_indices"]
        == []
    )
    assert relaxation["modal_masses"]["structure_indices"] == [0, 1, 2]
    assert relaxation["modal_masses"]["unit"] == "dalton"
    assert all_atoms.parameters["spectral_solver"] == "Faer"
    assert "doi:10.1063/1.3013558" in {
        ref["id"] for ref in all_atoms.attribution["references"]
    }
    for selection, ensemble in (("all", all_atoms), ("retained", retained_only)):
        path = tmp_path / f"vsa-{selection}.npz"
        ensemble.save(path)
        restored = enm.SampledConformations.load(path)
        np.testing.assert_array_equal(restored.node_atom_indices, retained)
        np.testing.assert_array_equal(restored.parents, ensemble.parents)
        np.testing.assert_array_equal(
            coordinates(restored.molecular_system),
            coordinates(ensemble.molecular_system),
        )
        assert restored.parameters["relaxation"] == ensemble.parameters["relaxation"]

    s = (3 * retained[:, None] + np.arange(3)).ravel()
    e = (3 * environment[:, None] + np.arange(3)).ravel()
    weights = np.repeat(masses, 3)
    observed_metric = relaxation["modal_masses"]["value"]
    for index, (parent, child) in enumerate(
        zip(generated[:-1], generated[1:], strict=True)
    ):
        source = msm.copy(full.molecular_system)
        msm.set(source, coordinates=puw.quantity(parent[None], "nm"))
        rebuilt = enm.AnisotropicNetworkModel(
            source, selection="all", cutoff="all", pbc=False
        )
        hessian = rebuilt.get_force_constant_matrix()
        cross = hessian[np.ix_(e, s)]
        transform = -np.linalg.solve(hessian[np.ix_(e, e)], cross)
        metric = np.diag(weights[s]) + transform.T @ (weights[e, None] * transform)
        eigenvalues, basis = eigh(hessian[np.ix_(s, s)] + cross.T @ transform, metric)
        vectors = basis[:, eigenvalues > 1e-11][:, modes]
        peaks = np.argmax(np.abs(vectors), axis=0)
        vectors *= np.sign(vectors[peaks, np.arange(len(modes))])
        vectors /= np.linalg.norm(vectors, axis=0) / np.sqrt(len(retained))
        retained_delta = vectors @ mixture
        retained_delta *= (
            amplitude * np.sqrt(len(retained)) / np.linalg.norm(retained_delta)
        )
        displacement = (child - parent).ravel()
        np.testing.assert_allclose(displacement[s], retained_delta, atol=2e-13)
        np.testing.assert_allclose(
            displacement[e], transform @ retained_delta, atol=2e-13
        )
        np.testing.assert_allclose(hessian[e] @ displacement, 0, atol=2e-13)
        np.testing.assert_allclose(
            observed_metric[index], np.diag(vectors.T @ metric @ vectors)
        )
    assert not np.allclose(observed_metric[0], observed_metric[-1])
    np.testing.assert_array_equal(coordinates(full.molecular_system)[0], generated[0])


def test_generational_unweighted_vsa_keeps_the_rigid_nullspace_on_181l(monkeypatch):
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    full = enm.AnisotropicNetworkModel(source, cutoff="12 angstrom", pbc=False)
    model = full.reduce([9, 0, 1, 5, 25, 33])
    spectra = []
    solve = dynamics._LocalModes.solve

    def capture(self, local):
        example = solve(self, local)
        spectra.append(local.get_eigenvalues(include_null_modes=True))
        return example

    monkeypatch.setattr(dynamics._LocalModes, "solve", capture)
    ensemble = enm.sample_conformations(
        model,
        mode_indices=[0, 2],
        relative_coefficients=[[1, -0.35]],
        generations=3,
        amplitude="0.25 angstrom",
        output_selection="all",
        interpolation_scope="component",
    )
    assert len(ensemble.generations) == 4
    assert len(spectra) == 3
    for values in spectra:
        np.testing.assert_array_equal(values[:6], 0)
        assert values[6] > 0.01


@pytest.mark.parametrize("environment_motion", ["relaxed", "fixed"])
def test_generative_explicit_environment_uses_mass_weighted_draw_and_refines_full_axis(
    compact_model,
    environment_motion,
):
    node = MolSys(n_atoms=1)
    node.structures = Structures(coordinates=puw.quantity([[[0.24, 0.25, 0.16]]], "nm"))
    masses = np.arange(10.0, 20.0)
    reduced = enm.explicit_environment(
        compact_model,
        node,
        masses=masses,
        retain_environment=True,
        environment_motion=environment_motion,
    )
    modes = [2, 0]
    seed = 731
    requests = []

    def refine(candidate):
        requests.append(coordinates(candidate)[0].copy())
        return candidate

    result = enm.sample_conformations(
        reduced,
        mode_indices=modes,
        generations=1,
        samples_per_parent=1,
        amplitude="0.2 angstrom",
        seed=seed,
        refine=refine,
    )
    basis = reduced.get_modes()[modes].reshape(2, -1)
    weights = np.random.default_rng(seed).normal(size=2) / np.sqrt(
        reduced.get_eigenvalues()[modes]
    )
    shift = weights @ basis
    shift *= 0.02 * np.sqrt(reduced.n_nodes) / np.linalg.norm(shift)
    reference = coordinates(reduced.molecular_system)[0]
    assert len(requests) == 1
    np.testing.assert_allclose(
        requests[0][:-1], reference[:-1] + shift.reshape(-1, 3), atol=2e-13
    )
    if environment_motion == "fixed":
        np.testing.assert_array_equal(requests[0][-1], reference[-1])
    else:
        assert np.linalg.norm(requests[0][-1] - reference[-1]) > 1e-4
    np.testing.assert_array_equal(
        coordinates(result.molecular_system)[1], requests[0][:-1]
    )
    assert result.parameters["relaxation"]["modal_masses"]["unit"] == "dimensionless"
    assert result.parameters["relaxation"]["environment_motion"] == environment_motion


def test_oriented_implicit_and_explicit_environment_sampling(compact_model):
    source = compact_model.molecular_system
    xyz = coordinates(source)[0]
    normal = np.array([1, -2, 2]) / 3
    model = enm.ImplicitMembraneANM(
        source,
        slab="[-0.1, 0.16] nm",
        normal=normal,
        scale=3.5,
        selection="all",
        cutoff="all",
        engine="rust",
    )
    hessian = np.zeros((xyz.size, xyz.size))
    for i, j in zip(*np.triu_indices(len(xyz), 1), strict=True):
        direction = xyz[j] - xyz[i]
        unit = direction / np.linalg.norm(direction)
        endpoints = sum(-0.1 < p @ normal < 0.16 for p in (xyz[i], xyz[j]))
        normal_component = (unit @ normal) * normal
        scaled = (unit - normal_component) * 3.5 ** (endpoints / 4) + normal_component
        jacobian = np.zeros_like(xyz)
        jacobian[[i, j]] = [scaled, -scaled]
        hessian += np.outer(jacobian.ravel(), jacobian.ravel())

    result = enm.traverse_modes(
        model, [0, 2], amplitude="0.75 angstrom", steps_per_direction=1
    )
    expected = result.coefficients_nm @ result.mode_directions.reshape(2, -1)
    np.testing.assert_allclose(
        coordinates(result.molecular_system).reshape(3, -1),
        xyz.ravel() + expected,
        atol=1e-13,
    )
    directions = result.mode_directions.reshape(2, -1)
    np.testing.assert_allclose(
        directions @ hessian,
        model.get_eigenvalues()[[0, 2], None] * directions,
        atol=1e-13,
    )
    assert result.parameters["model"]["membrane"] == {
        "slab": {"unit": "nm", "value": [-0.1, 0.16]},
        "normal": normal.tolist(),
        "scale": 3.5,
    }
    assert "pmid:22455916" in {ref["id"] for ref in result.attribution["references"]}

    surrounding = np.array([[0.14, 0.25, 0.23], [-0.48, -0.54, 0.71]])
    environment = MolSys(n_atoms=len(surrounding))
    environment.structures = Structures(
        coordinates=puw.quantity(surrounding[None], "nm")
    )
    reduced = enm.explicit_environment(
        compact_model, environment, retain_environment=True
    )
    samples = enm.sample_modes(reduced, [0, 2], "[[0.05, -0.02]] nm")
    joined = np.vstack((xyz, surrounding))
    np.testing.assert_array_equal(samples.reference_coordinates_nm, joined)
    np.testing.assert_array_equal(
        samples.parameters["recovered_environment_atom_indices"], [9, 10]
    )
    displacement = coordinates(samples.molecular_system)[0] - joined
    assert np.linalg.norm(displacement[-2:]) > 0.01
    merged = enm.AnisotropicNetworkModel(
        reduced.molecular_system, selection="all", cutoff="all", pbc=False
    )
    hessian = merged.get_force_constant_matrix()
    np.testing.assert_allclose(hessian[-6:] @ displacement.ravel(), 0, atol=1e-13)


def test_selected_modes_reproduce_independent_signed_displacements(
    network_pdb, tmp_path
):
    source = msm.convert(network_pdb)
    original = coordinates(source)
    translated = msm.copy(source)
    msm.set(
        translated,
        coordinates=puw.quantity(original + [0.2, -0.1, 0.3], "nm"),
        structure_id=[2],
    )
    msm.append_structures(source, translated, in_place=True)
    source = msm.permute_atoms(source, np.arange(original.shape[1])[::-1])
    selected_state = source.chemical_states.append_state()
    msm.set(source, structure_chemical_state_index=[0, selected_state])
    model = enm.AnisotropicNetworkModel(source, structure_index=1, pbc=False)
    saved_source = coordinates(source).copy()
    modes = [5, 0, 2]
    requests = [[0, 0, 0], [0.1, -0.25, 0.15], [-0.3, 0, -0.2]]
    result = enm.sample_modes(model, modes, puw.quantity(requests, "nm"))

    expected = []
    for row in requests:
        moved = saved_source[1].copy()
        for mode, coefficient in zip(modes, row, strict=True):
            vector = model.get_modes()[mode]
            moved += (
                coefficient * vector * np.sqrt(model.n_nodes) / np.linalg.norm(vector)
            )
        expected.append(moved)
    np.testing.assert_allclose(
        coordinates(result.molecular_system), expected, atol=1e-13
    )
    np.testing.assert_array_equal(
        coordinates(result.molecular_system)[0], saved_source[1]
    )
    np.testing.assert_array_equal(coordinates(source), saved_source)
    np.testing.assert_array_equal(result.node_atom_indices, model.atom_indices)
    np.testing.assert_array_equal(result.mode_indices, modes)
    np.testing.assert_allclose(
        puw.get_value(result.realized_coefficients, to_unit="nm"), requests, atol=1e-13
    )
    np.testing.assert_allclose(result.off_subspace_rms_nm, 0.0, atol=1e-13)
    assert result.parameters["source_structure_index"] == 1
    assert result.parameters["interpolation_engine"] is None
    path = tmp_path / "nonreference-state.npz"
    result.save(path)
    saved = enm.ModeSamples.load(path)
    assert saved.parameters["source_chemical_state_index"] == selected_state
    assert msm.get(saved.molecular_system, structure_chemical_state_index=True) == [
        selected_state
    ] * len(requests)

    with np.load(path, allow_pickle=False) as archive:
        arrays = dict(archive)
    metadata = json.loads(arrays["metadata"].item())
    metadata["parameters"]["source_chemical_state_index"] = 0
    arrays["metadata"] = np.asarray(json.dumps(metadata))
    np.savez_compressed(path, **arrays)
    with pytest.raises(enm.ArgumentError, match="recorded chemical state"):
        enm.ModeSamples.load(path)


def test_traversal_and_seeded_bounds_have_declared_amplitudes(network_pdb):
    model = enm.AnisotropicNetworkModel(network_pdb, pbc=False)
    result = enm.traverse_modes(
        model, (0, 3), weights=[2, -1], amplitude="2 angstroms", steps_per_direction=2
    )
    np.testing.assert_allclose(result.nodal_rms_nm, [0.2, 0.1, 0, 0.1, 0.2], atol=1e-13)
    np.testing.assert_allclose(result.coefficients_nm[0], -result.coefficients_nm[-1])
    np.testing.assert_allclose(
        result.coefficients_nm[-1, 0], -2 * result.coefficients_nm[-1, 1]
    )
    one = enm.sample_modes(model, 0, "[-1, 0, 1] angstroms")
    np.testing.assert_allclose(one.nodal_rms_nm, [0.1, 0, 0.1], atol=1e-13)

    options = {"bounds": "[[-1, 2], [0.1, 1]] angstroms", "n_samples": 7, "seed": 27}
    first = enm.sample_modes(model, (0, 3), **options)
    again = enm.sample_modes(model, (0, 3), **options)
    np.testing.assert_array_equal(first.coefficients_nm, again.coefficients_nm)
    assert np.all(first.coefficients_nm >= [-0.1, 0.01])
    assert np.all(first.coefficients_nm <= [0.2, 0.1])


def test_regular_grid_matches_explicit_coefficients_after_reopening(
    network_pdb, tmp_path
):
    model = enm.AnisotropicNetworkModel(network_pdb, pbc=False)
    modes = (5, 0, 2)
    result = enm.sample_modes(
        model,
        modes,
        bounds="[[-1, 1], [0.2, 0.6], [-0.4, 0.4]] angstrom",
        grid_shape=(3, 1, 2),
        max_structures=6,
    )
    coefficients = [
        [first, 0.04, third] for first in (-0.1, 0.0, 0.1) for third in (-0.04, 0.04)
    ]
    explicit = enm.sample_modes(model, modes, puw.quantity(coefficients, "nm"))
    path = tmp_path / "grid.npz"
    result.save(path)
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        reopened = enm.ModeSamples.load(path)
    assert reopened.parameters["design"] == "grid"
    assert reopened.parameters["grid_shape"] == [3, 1, 2]
    np.testing.assert_allclose(
        reopened.parameters["bounds_nm"], [[-0.1, 0.1], [0.02, 0.06], [-0.04, 0.04]]
    )
    np.testing.assert_allclose(reopened.coefficients_nm, coefficients, atol=1e-15)
    np.testing.assert_allclose(
        coordinates(reopened.molecular_system),
        coordinates(explicit.molecular_system),
        rtol=0,
        atol=1e-14,
    )
    assert reopened.attribution == result.attribution
    singleton = enm.sample_modes(model, 0, bounds="[-1, 1] angstrom", grid_shape=1)
    np.testing.assert_array_equal(singleton.coefficients_nm, [[0]])


def test_fit_mode_samples_uses_the_joint_basis_on_ordered_nodes(
    compact_model, tmp_path
):
    model = compact_model
    modes = [5, 0, 2]
    nodes = np.array([7, 2, 0, 5])
    vectors = model.get_modes()[modes]
    norm = np.linalg.norm(vectors.reshape(len(modes), -1), axis=1)
    directions = vectors * (np.sqrt(model.n_nodes) / norm)[:, None, None]
    local = directions[:, nodes].reshape(len(modes), -1).T
    overlaps = local.T @ local
    assert np.max(np.abs(overlaps - np.diag(np.diag(overlaps)))) > 0.01

    coefficients = [[0.04, -0.02, 0.01], [-0.01, 0.03, 0.02]]
    target = (coefficients @ local.T).reshape(2, len(nodes), 3)
    orthogonal = np.linalg.qr(local, mode="complete")[0][:, -1]
    target[0] += 0.02 * orthogonal.reshape(len(nodes), 3)
    with enm.attribution():
        fitted = enm.fit_mode_samples(
            model, modes, puw.quantity(10 * target, "angstrom"), nodes=nodes
        )
    explicit = enm.sample_modes(model, modes, puw.quantity(coefficients, "nm"))

    np.testing.assert_allclose(fitted.coefficients_nm, coefficients, atol=1e-14)
    np.testing.assert_allclose(
        puw.get_value(fitted.fit_rms_error, to_unit="nm"), [0.01, 0.0], atol=1e-14
    )
    np.testing.assert_array_equal(fitted.fit_atom_indices, model.atom_indices[nodes])
    assert fitted.parameters["fit"]["rank"] == 3
    assert explicit.fit_target_displacements is None
    np.testing.assert_allclose(
        coordinates(fitted.molecular_system),
        coordinates(explicit.molecular_system),
        atol=1e-14,
        rtol=0,
    )
    assert any(
        ref["id"].startswith("software:molsysmt:")
        for ref in fitted.attribution["references"]
    )

    path = tmp_path / "fit.npz"
    fitted.save(path)
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        reopened = enm.ModeSamples.load(path)
    np.testing.assert_allclose(
        puw.get_value(reopened.fit_target_displacements, to_unit="nm"),
        target,
        atol=1e-14,
    )
    np.testing.assert_array_equal(reopened.fit_atom_indices, fitted.fit_atom_indices)
    np.testing.assert_array_equal(
        reopened.fit_target_displacements_nm, fitted.fit_target_displacements_nm
    )
    assert not reopened.fit_target_displacements_nm.flags.writeable
    assert reopened.parameters == fitted.parameters
    assert reopened.attribution == fitted.attribution
    with np.load(path, allow_pickle=False) as archive:
        damaged = dict(archive)
    damaged["fit_target_displacements_nm"] = fitted.fit_target_displacements_nm[:, :-1]
    wrong_shape = tmp_path / "damaged-fit.npz"
    np.savez_compressed(wrong_shape, **damaged)
    with pytest.raises(enm.ArgumentError, match="fit axes"):
        enm.ModeSamples.load(wrong_shape)


def test_fit_mode_samples_reports_nonunique_local_coefficients(
    compact_model, monkeypatch
):
    model = compact_model
    vectors = model.get_modes().copy()
    vectors[:2] = 0
    vectors[:2, 4, 1] = 1
    vectors[0, 0, 2] = vectors[1, 1, 2] = 1
    monkeypatch.setattr(model, "get_modes", lambda: vectors)
    result = enm.fit_mode_samples(model, [0, 1], "[[0.01, 0.04, 0]] nm", nodes=[4])
    assert result.parameters["fit"]["rank"] == 1
    coefficient = 0.02 * np.sqrt(2 / model.n_nodes)
    np.testing.assert_allclose(result.coefficients_nm, [[coefficient, coefficient]])
    np.testing.assert_allclose(
        puw.get_value(result.fit_rms_error, to_unit="nm"), [0.01]
    )


def test_full_force_sampling_matches_the_cartesian_pseudoinverse(compact_model):
    model = compact_model
    sources = [7, 1]
    forces = [[1.0, 0.0, -0.25], [-0.3, 0.4, 0.0]]
    applied = np.zeros((model.n_nodes, 3))
    applied[sources] = forces
    inverse = np.linalg.pinv(model.get_force_constant_matrix(), hermitian=True)
    response = (inverse @ applied.ravel()).reshape(-1, 3)
    rms = np.linalg.norm(response) / np.sqrt(len(response))
    samples = enm.sample_force_response(
        model, forces, sources, amplitudes="[-0.2, 0, 0.5] angstrom"
    )
    with pytest.raises(enm.ArgumentError, match="normalized spring units"):
        enm.sample_force_response(
            model, puw.quantity(forces, "kJ/mol/nm"), sources, amplitudes="0.5 angstrom"
        )
    assert samples.parameters["n_modes"] == samples.parameters["total_modes"] > 3
    np.testing.assert_allclose(samples.response, response, atol=1e-12)
    np.testing.assert_array_equal(
        samples.source_atom_indices, model.atom_indices[sources]
    )
    displacements = np.array([-0.02, 0.0, 0.05])[:, None, None] * response / rms
    np.testing.assert_allclose(
        coordinates(samples.molecular_system),
        coordinates(model.molecular_system) + displacements,
        rtol=0,
        atol=1e-13,
    )

    translation = np.tile([1, 0, 0], (model.n_nodes, 1))
    with pytest.raises(enm.ArgumentError, match="resolved directional response"):
        enm.sample_force_response(model, translation, amplitudes="0.5 angstrom")
    reference = enm.sample_force_response(model, translation, amplitudes="0 nm")
    np.testing.assert_array_equal(
        coordinates(reference.molecular_system), coordinates(model.molecular_system)
    )


def test_rtb_force_sampling_matches_the_projected_inverse_and_finite_blocks(
    compact_model, tmp_path
):
    blocks = {"body": [0, 2, 4, 5], "pair_a": [1, 3], "pair_b": [6, 8], "atom": [7]}
    model = enm.rigid_blocks(compact_model, blocks)
    applied = np.zeros((compact_model.n_nodes, 3))
    sources = [3, 7, 2]
    applied[sources] = [[1, -0.2, 0], [-0.3, 0.4, 0.6], [0, -0.5, 0]]
    inverse = np.linalg.pinv(model.get_force_constant_matrix(), hermitian=True)
    expected = model.basis @ inverse @ model.basis.T @ applied.ravel()
    direction = (
        expected.reshape(-1, 3) * np.sqrt(model.n_nodes) / np.linalg.norm(expected)
    )
    eps = 1e-6
    result = enm.sample_force_response(
        model,
        applied[sources],
        sources,
        amplitudes=puw.quantity([-eps, 0, eps, 0.3], "nm"),
    )
    np.testing.assert_allclose(result.response.ravel(), expected, atol=1e-12)
    assert result.parameters["amplitude_metric"] == "tangent_cartesian_nodal_rms"
    generated = coordinates(result.molecular_system)
    np.testing.assert_allclose(
        (generated[2] - generated[0]) / (2 * eps), direction, atol=1e-9
    )
    np.testing.assert_array_equal(generated[1], result.reference_coordinates_nm)
    for block in blocks.values():
        for row in generated:
            np.testing.assert_allclose(
                pdist(row[block]),
                pdist(result.reference_coordinates_nm[block]),
                atol=1e-13,
                rtol=0,
            )

    path = tmp_path / "rtb-force.npz"
    result.save(path)
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        reopened = enm.ForceResponseSamples.load(path)
    displacement = generated - result.reference_coordinates_nm
    np.testing.assert_allclose(
        puw.get_value(reopened.nodal_displacements, to_unit="nm"),
        displacement,
        atol=1e-14,
    )
    rms = np.sqrt(np.mean(np.sum(displacement**2, axis=2), axis=1))
    np.testing.assert_allclose(puw.get_value(reopened.nodal_rms, to_unit="nm"), rms)
    assert abs(rms[-1] - 0.3) > 1e-4
    assert reopened.attribution == result.attribution
    assert "pmid:10944387" in {
        item["id"] for item in reopened.attribution["references"]
    }


@pytest.mark.parametrize("mass_scale", [None, 1.0, 1e18])
def test_vsa_force_sampling_recovers_the_harmonic_environment(
    compact_model, tmp_path, mass_scale
):
    full = compact_model
    retained = np.array([6, 0, 3, 1])
    environment = np.setdiff1d(np.arange(full.n_nodes), retained)
    masses = (
        None if mass_scale is None else np.linspace(30, 200, full.n_nodes) * mass_scale
    )
    model = full.reduce(retained, masses=masses, retain_environment=True)
    force = [[1.0, -0.5, 0.2], [-0.3, 0.4, 0.0]]
    sources = [3, 0]
    result = enm.sample_force_response(
        model, force, sources, amplitudes="[-0.2, 0, 0.3] angstrom"
    )

    hessian = full.get_force_constant_matrix()
    kept = (3 * retained[:, None] + np.arange(3)).ravel()
    omitted = (3 * environment[:, None] + np.arange(3)).ravel()
    lift = -np.linalg.solve(
        hessian[np.ix_(omitted, omitted)], hessian[np.ix_(omitted, kept)]
    )
    stiffness = hessian[np.ix_(kept, kept)] + hessian[np.ix_(kept, omitted)] @ lift
    metric = None
    if masses is not None:
        metric = (
            np.diag(np.repeat(masses[retained], 3))
            + (lift.T * np.repeat(masses[environment], 3)) @ lift
        )
    eigenvalues, vectors = eigh(stiffness, metric)
    positive = eigenvalues > 1e-12 * np.max(eigenvalues)
    positive_vectors = vectors[:, positive]
    applied = np.zeros((len(retained), 3))
    applied[sources] = force
    expected = positive_vectors @ (
        (positive_vectors.T @ applied.ravel()) / eigenvalues[positive]
    )
    np.testing.assert_allclose(result.response.ravel(), expected, atol=1e-12)
    np.testing.assert_array_equal(result.node_atom_indices, retained)
    np.testing.assert_array_equal(result.source_atom_indices, retained[sources])
    np.testing.assert_array_equal(
        result.recovered_environment_atom_indices, environment
    )

    archive = tmp_path / "vsa-force.npz"
    result.save(archive)
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        reopened = enm.ForceResponseSamples.load(archive)
    displacement = (
        coordinates(reopened.molecular_system) - reopened.reference_coordinates_nm
    )
    flat = displacement.reshape(3, -1)
    np.testing.assert_allclose(flat[:, omitted], flat[:, kept] @ lift.T, atol=1e-14)
    np.testing.assert_allclose((flat @ hessian.T)[:, omitted], 0, atol=1e-13)
    np.testing.assert_allclose(
        puw.get_value(reopened.environment_displacements, to_unit="nm"),
        displacement[:, environment],
        atol=1e-14,
    )
    np.testing.assert_allclose(
        np.sqrt(np.mean(np.sum(displacement[:, retained] ** 2, axis=2), axis=1)),
        [0.02, 0, 0.03],
        atol=1e-14,
    )
    assert reopened.attribution == result.attribution
    assert "doi:10.1063/1.3013558" in {
        item["id"] for item in reopened.attribution["references"]
    }

    retained_model = full.reduce(retained, masses=masses)
    retained_only = enm.sample_force_response(
        retained_model, force, sources, amplitudes="0.3 angstrom"
    )
    np.testing.assert_array_equal(retained_only.atom_indices, retained)
    assert retained_only.environment_displacements is None
    with pytest.raises(enm.ArgumentError, match="retain_environment=True"):
        enm.sample_force_response(
            retained_model,
            force,
            sources,
            amplitudes="0.3 angstrom",
            output_selection="all",
        )


def test_181l_force_sampling_reopens_an_extended_sparse_response(tmp_path):
    data = msm.systems["T4 lysozyme L99A"]["t4_lysozyme_L99A.h5msm"]
    protein = msm.convert(data, selection='molecule_type == "protein"')
    model = enm.AnisotropicNetworkModel(protein, cutoff="8 angstrom", pbc=False)
    forces = [[1, 0, 0], [-1, 0, 0]]
    source_nodes = [99, 15]
    with enm.attribution():
        samples = enm.sample_force_response(
            model,
            forces,
            source_nodes,
            amplitudes="[-0.3, 0, 0.2] angstrom",
            n_modes=10,
            sparse=True,
        )
    path = tmp_path / "force-181l.npz"
    samples.save(path)
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        reopened = enm.ForceResponseSamples.load(path)
    expected = model.respond_to_force(forces, sources=source_nodes, n_modes=10)
    np.testing.assert_allclose(reopened.response, expected, rtol=0, atol=1e-9)
    np.testing.assert_array_equal(reopened.response, samples.response)
    np.testing.assert_array_equal(
        reopened.source_atom_indices, model.atom_indices[source_nodes]
    )
    np.testing.assert_array_equal(reopened.forces, forces)
    assert reopened.parameters["n_modes"] == 10
    assert reopened.parameters["model"]["spectrum"] == "partial"
    assert reopened.parameters["reconstruction"] == "residue"
    assert reopened.attribution == samples.attribution

    output = coordinates(reopened.molecular_system)
    assert output.shape == (3, 2612, 3)
    assert len(reopened.node_atom_indices) == 162
    moved = output - reopened.reference_coordinates_nm
    nodal = puw.get_value(reopened.nodal_displacements, to_unit="nm")
    np.testing.assert_allclose(
        moved[:, reopened.node_indices_on_output], nodal, atol=1e-14
    )
    np.testing.assert_allclose(
        np.sqrt(np.mean(np.sum(nodal**2, axis=-1), axis=1)),
        [0.03, 0, 0.02],
        atol=1e-14,
    )
    groups = np.asarray(msm.get(protein, element="atom", group_index=True))
    for i, atom in enumerate(reopened.node_atom_indices):
        positions = np.flatnonzero(groups == groups[atom])
        np.testing.assert_allclose(
            moved[:, positions],
            np.broadcast_to(nodal[:, i, None], (3, len(positions), 3)),
            rtol=0,
            atol=1e-14,
        )


def test_invalid_sampling_designs_fail_before_solving(network_pdb, monkeypatch):
    model = enm.AnisotropicNetworkModel(network_pdb, pbc=False)

    def unexpected():
        pytest.fail("An invalid design should fail before solving modes.")

    monkeypatch.setattr(model, "get_modes", unexpected)
    with pytest.raises(enm.ArgumentError, match="max_structures"):
        enm.sample_modes(model, 0, bounds="[-1, 1] nm", n_samples=4, max_structures=3)
    bounds = "[[-1, 1], [0, 1]] nm"
    with pytest.raises(enm.ArgumentError, match="max_structures"):
        enm.sample_modes(model, (0, 2), bounds=bounds, grid_shape=(10**20, 2))
    with pytest.raises(enm.ArgumentError, match="grid_shape"):
        enm.sample_modes(model, (0, 2), bounds=bounds, grid_shape=2)
    with pytest.raises(enm.ArgumentError, match="grid_shape"):
        enm.sample_modes(model, (0, 2), bounds=bounds, grid_shape=(2, 2), n_samples=4)
    with pytest.raises(enm.ArgumentError, match="bounds"):
        enm.sample_modes(model, 0, bounds="[0.1, 0.1] nm", grid_shape=2)
    with pytest.raises(enm.ArgumentError, match="target_displacement"):
        enm.fit_mode_samples(model, [0, 2], "[0.1, 0.0, 0.0] nm", nodes=[0])
    with pytest.raises(enm.ArgumentError, match="max_structures"):
        enm.fit_mode_samples(
            model,
            [0, 2],
            "[[[0.1, 0, 0]], [[0, 0, 0]]] nm",
            nodes=[0],
            max_structures=1,
        )
    with pytest.raises(enm.ArgumentError, match="modes"):
        enm.sample_modes(model, (0, 0), "[0, 0] nm")
    with pytest.raises(enm.ArgumentError, match="coefficients"):
        enm.sample_modes(model, (0, 1, 2), "[0, 0] nm")
    with pytest.raises(enm.ArgumentError, match="coefficients"):
        enm.sample_modes(model, 0, "[0, 1] picoseconds")
    with pytest.raises(enm.ArgumentError, match="weights"):
        enm.traverse_modes(model, (0, 2), weights=[0, 0])
    with pytest.raises(enm.ArgumentError, match="max_structures"):
        enm.sample_modes(
            model, 0, distribution="gaussian", n_samples=4, max_structures=3
        )
    with pytest.raises(enm.ArgumentError, match="distribution"):
        enm.sample_modes(
            model, 0, bounds="[-1, 1] nm", n_samples=4, distribution="gaussian"
        )
    with pytest.raises(enm.ArgumentError, match="mean_rms"):
        enm.sample_modes(model, 0, "[0, 1] nm", mean_rms="1 angstrom")


@pytest.mark.parametrize("variant", ["weighted", "generalized", "tensorial"])
def test_gaussian_variants_use_their_own_directions_and_eigenvalues(
    network_pdb, tmp_path, variant
):
    if variant == "weighted":
        model = enm.AnisotropicNetworkModel(
            network_pdb,
            spring=enm.InversePowerSpring(reference_distance="5 angstrom"),
            cutoff="8 angstrom",
            engine="rust",
            pbc=False,
        )
    elif variant == "generalized":
        model = enm.GeneralizedAnisotropicNetworkModel(
            network_pdb,
            terms=[enm.HarmonicTerm("angle", (0, 1, 2), 1.25)],
            engine="rust",
        )
    else:
        model = enm.TensorialNetworkModel(
            network_pdb,
            bending_ratio="0.02 nm**2",
            twist_ratio="0 nm**2",
            engine="rust",
        )
    modes = [4, 0, 2]
    vectors = model.get_modes()[modes]
    eigenvalues = model.get_eigenvalues()[modes]
    reference = coordinates(model.molecular_system)[0, model.atom_indices]
    options = dict(
        distribution="gaussian",
        mean_rms="0.6 angstrom",
        n_samples=24,
        output_selection=None,
    )
    for seed in (1729, 31):
        normal = np.random.default_rng(seed).standard_normal((24, 3))
        displacement = np.einsum("sm,mij->sij", normal / np.sqrt(eigenvalues), vectors)
        per_structure = np.sqrt(np.mean(np.sum(displacement**2, axis=-1), axis=-1))
        displacement *= 0.06 / per_structure.mean()
        result = enm.sample_modes(model, modes, seed=seed, **options)
        np.testing.assert_allclose(
            coordinates(result.molecular_system),
            reference + displacement,
            rtol=0,
            atol=1e-13,
        )
        assert result.nodal_rms_nm.mean() == pytest.approx(0.06)
        assert np.ptp(result.nodal_rms_nm) > 0.02
        np.testing.assert_array_equal(result.node_atom_indices, model.atom_indices)
        np.testing.assert_array_equal(
            result.parameters["selected_eigenvalues"]["value"], eigenvalues
        )
        assert "ref:prody:sampling:cfbbacc6" in {
            entry["id"] for entry in result.attribution["references"]
        }

    path = tmp_path / "gaussian.npz"
    result.save(path)
    recovered = enm.ModeSamples.load(path)
    np.testing.assert_array_equal(recovered.coefficients_nm, result.coefficients_nm)
    assert recovered.parameters == result.parameters
    assert recovered.parameters["model"]["type"] == type(model).__name__
    metadata = recovered.parameters["model"]
    if variant == "generalized":
        assert metadata["internal_terms"] == [
            {
                "kind": "angle",
                "node_indices": [0, 1, 2],
                "weight": 1.25,
                "weight_unit": None,
            }
        ]
    elif variant == "tensorial":
        assert metadata["tensorial"]["n_bending_terms"] > 0

    traversal = enm.traverse_modes(
        model,
        modes,
        weights=[1, 0.5, -0.25],
        amplitude="0.5 angstrom",
        steps_per_direction=1,
        output_selection=None,
    )
    np.testing.assert_allclose(traversal.nodal_rms_nm, [0.05, 0, 0.05], atol=1e-13)


def test_gaussian_sparse_sampling_keeps_the_certified_positive_window():
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    model = enm.AnisotropicNetworkModel(
        source,
        cutoff="12 angstrom",
        spring=enm.InversePowerSpring(),
        engine="rust",
        pbc=False,
    )
    options = dict(
        distribution="gaussian",
        n_samples=12,
        output_selection=None,
        sparse=True,
        seed=27,
    )
    first = enm.sample_modes(model, 2, **options)
    again = enm.sample_modes(model, 2, **options)
    np.testing.assert_array_equal(first.coefficients_nm, again.coefficients_nm)
    assert first.parameters["model"]["spectrum"] == "partial"
    assert first.nodal_rms_nm.mean() == pytest.approx(0.1)


def test_181l_projects_modes_once_and_reopens_mapped_structures(tmp_path, monkeypatch):
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    model = enm.AnisotropicNetworkModel(source, pbc=False, engine="rust")
    original = interpolation.interpolate_displacements
    calls = []

    def counted(nodes, fields, targets, engine):
        calls.append((len(nodes), fields.shape[1], engine))
        return original(nodes, fields, targets, engine)

    monkeypatch.setattr(interpolation, "interpolate_displacements", counted)
    result = enm.traverse_modes(
        model,
        (0, 2, 5),
        weights=[1, -0.5, 0.25],
        amplitude="1 angstrom",
        steps_per_direction=3,
        interpolation_scope="component",
        sparse=True,
    )
    assert calls == [(model.n_nodes, 9, "vectorized")]
    benzene = msm.select(result.molecular_system, selection='group_name == "BNZ"')
    assert len(benzene)
    xyz = coordinates(result.molecular_system)
    np.testing.assert_array_equal(
        xyz[:, benzene], np.broadcast_to(xyz[3, benzene], xyz[:, benzene].shape)
    )
    np.testing.assert_allclose(
        result.realized_coefficients_nm, result.coefficients_nm, atol=1e-13
    )
    assert any(
        reference["id"].startswith("software:lindelint:")
        for reference in result.attribution["references"]
    )

    path = tmp_path / "samples.npz"
    result.save(path)
    restored = enm.ModeSamples.load(path)
    np.testing.assert_array_equal(coordinates(restored.molecular_system), xyz)
    with puw.context(standard_units=["angstroms", "ps", "kJ/mol"]):
        restored_in_angstroms = enm.ModeSamples.load(path)
        np.testing.assert_allclose(
            coordinates(restored_in_angstroms.molecular_system), xyz, rtol=0, atol=1e-13
        )
    np.testing.assert_array_equal(restored.atom_indices, result.atom_indices)
    np.testing.assert_array_equal(restored.mode_directions, result.mode_directions)
    assert restored.parameters == result.parameters
    assert restored.attribution == result.attribution
    assert msm.get(restored.molecular_system, structure_chemical_state_index=True) == [
        0
    ] * len(xyz)

    residue = enm.sample_modes(
        model,
        result.mode_indices,
        result.coefficients,
        reconstruction="residue",
        sparse=True,
    )
    np.testing.assert_allclose(residue.nodal_rms_nm, result.nodal_rms_nm, atol=1e-13)
    assert "ref:prody:editing:cfbbacc6" in {
        reference["id"] for reference in residue.attribution["references"]
    }
    assert residue.parameters["interpolation_engine"] is None

    with np.load(path, allow_pickle=False) as archive:
        arrays = dict(archive)
    arrays["h5msm"][-1] ^= 1
    altered = tmp_path / "altered.npz"
    np.savez_compressed(altered, **arrays)
    with pytest.raises(enm.ArgumentError, match="H5MSM payload"):
        enm.ModeSamples.load(altered)


def test_component_projection_uses_the_selected_structure_chemistry(monkeypatch):
    source = msm.convert(msm.systems["T4 lysozyme L99A"]["181l.pdb"])
    state = source.chemical_states.append_state()
    msm.set(source, structure_chemical_state_index=[state])
    model = enm.AnisotropicNetworkModel(source, pbc=False)

    def unexpected(*_args, **_kwargs):
        pytest.fail("The selected chemical state has no assigned components.")

    monkeypatch.setattr(interpolation, "interpolate_displacements", unexpected)
    result = enm.traverse_modes(
        model, 0, steps_per_direction=1, interpolation_scope="component", sparse=True
    )
    other_atoms = np.setdiff1d(result.atom_indices, result.node_atom_indices)
    xyz = coordinates(result.molecular_system)[:, other_atoms]
    np.testing.assert_array_equal(xyz, np.broadcast_to(xyz[1], xyz.shape))
    assert result.parameters["component_chemical_state"] == state
    assert result.parameters["interpolation_engine"] is None


def _require_prepared_map():
    lindelint = pytest.importorskip("lindelint")
    if not hasattr(lindelint, "PreparedMap"):
        pytest.skip("LinDelInt does not provide PreparedMap")


def test_181l_prepared_mode_interpolation_reuses_maps_and_preserves_results(
    monkeypatch, tmp_path
):
    _require_prepared_map()
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    model = enm.AnisotropicNetworkModel(source, pbc=False, engine="rust")
    options = {"interpolation_scope": "component", "spectrum": model.get_low_modes(6)}
    modes = (0, 2, 5)
    path_options = {"weights": [1, -0.5, 0.25], "steps_per_direction": 4}
    direct = enm.traverse_modes(model, modes, **path_options, **options)
    build = interpolation._prepare_interpolation_map
    builds = []

    def counted(*args, **kwargs):
        prepared = build(*args, **kwargs)
        builds.append(prepared)
        return prepared

    monkeypatch.setattr(interpolation, "_prepare_interpolation_map", counted)
    cache = enm.ModeInterpolationCache()
    cached = enm.traverse_modes(
        model, modes, interpolation_cache=cache, **path_options, **options
    )
    sampled = enm.sample_modes(
        model, modes, direct.coefficients, interpolation_cache=cache, **options
    )
    assert len(builds) == 1
    xyz = coordinates(direct.molecular_system)
    for result in (cached, sampled):
        assert result.parameters["interpolation_engine"] == "prepared_map"
        np.testing.assert_array_equal(coordinates(result.molecular_system), xyz)
        np.testing.assert_array_equal(result.atom_indices, direct.atom_indices)
        np.testing.assert_array_equal(result.mode_directions, direct.mode_directions)
        np.testing.assert_array_equal(
            result.realized_coefficients_nm, direct.realized_coefficients_nm
        )

    filename = tmp_path / "prepared-path.npz"
    cached.save(filename)
    reopened = enm.ModeSamples.load(filename)
    np.testing.assert_array_equal(coordinates(reopened.molecular_system), xyz)
    assert reopened.parameters == cached.parameters
    assert reopened.parameters["coverage"] == "geometric"
    assert reopened.parameters["proposal_counts"] == {
        "proposed": 9,
        "accepted": 9,
        "rejected": 0,
    }
    assert reopened.attribution == cached.attribution == direct.attribution

    zero = enm.traverse_modes(
        model, modes, amplitude="0 nm", interpolation_cache=cache, **options
    )
    assert len(builds) == 1
    assert zero.parameters["interpolation_engine"] is None
    assert all(
        not reference["id"].startswith("software:lindelint:")
        for reference in zero.attribution["references"]
    )


@pytest.mark.parametrize(
    "changed", ["source", "target", "source_order", "target_order", "unit"]
)
def test_prepared_map_rebuilds_when_ordered_geometry_changes(changed):
    _require_prepared_map()
    source = np.vstack(([0, 0, 0], np.eye(3)))
    target = np.array([[0.2, 0.1, 0.3], [0.1, 0.4, 0.3]])
    match = interpolation._matching_interpolation_map
    original = match(None, source, target, coordinate_unit="nm")
    assert (
        match(original, source.copy(), target.copy(), coordinate_unit="nm") is original
    )

    unit = "nm"
    if changed == "source":
        source[1, 0] += 0.1
    elif changed == "target":
        target[0, 0] += 0.1
    elif changed == "source_order":
        source = source[::-1]
    elif changed == "target_order":
        target = target[::-1]
    else:
        unit = "angstrom"
    rebuilt = match(original, source, target, coordinate_unit=unit)
    assert rebuilt is not original
    assert rebuilt.matches_geometry(source, target, coordinate_unit=unit)
