import json
from importlib.resources import files

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm


def test_generalized_thermal_and_vibrational_scales_agree(tmp_path):
    source = msm.systems["Trp-Cage"]["1l2y.pdb"]
    puw = enm.pyunitwizard
    options = dict(pbc=False, cutoff="10 angstroms")
    scale = "2 kJ/mol/nm**2"

    def build(weight):
        return enm.GeneralizedAnisotropicNetworkModel(
            source, terms=[enm.HarmonicTerm("angle", (0, 1, 2), weight)], **options
        )

    normalized = build(1.0)
    masses = puw.quantity(np.full(normalized.n_nodes, 110.0), "dalton")
    quartet = msm.chemical_states.get_dihedral_quartets(
        normalized.molecular_system, phi=True
    )[1]
    with pytest.raises(enm.ArgumentError, match="common physical stiffness"):
        normalized.thermal_covariance("300 K", scale)
    with pytest.raises(enm.ArgumentError, match="common physical stiffness"):
        enm.vibrational_modes(normalized, masses, scale)
    with pytest.raises(enm.ArgumentError, match="common physical stiffness"):
        enm.torsional_modes(normalized, quartet, masses=masses).frequencies(scale)
    with puw.context(standard_units=["angstroms", "ps", "kJ/mol"]):
        calibrated = build("100 angstrom**2/rad**2")
        hessian = calibrated.get_force_constant_matrix()
        degrees = puw.quantity(100 * (np.pi / 180) ** 2, "angstrom**2/degree**2")
        np.testing.assert_allclose(
            build(degrees).get_force_constant_matrix(), hessian, atol=1e-13
        )
    np.testing.assert_allclose(
        hessian, normalized.get_force_constant_matrix(), atol=1e-13
    )
    covariance = puw.get_value(
        calibrated.thermal_covariance("300 K", scale), to_unit="nm**2"
    )
    np.testing.assert_allclose(
        covariance,
        np.linalg.pinv(hessian, hermitian=True) * (0.00831446261815324 * 150),
        atol=1e-11,
    )
    values = np.linalg.eigvalsh(hessian)[6:8]
    frequency = enm.vibrational_modes(calibrated, masses, scale, n_modes=2)
    archive = tmp_path / "frequencies.npz"
    frequency.save(archive)
    np.testing.assert_allclose(
        enm.load_result(archive).frequencies_hz,
        np.sqrt(values * 2e24 / 110) / (2 * np.pi),
    )
    with pytest.raises(enm.ArgumentError):
        build("2 nm")
    with np.load(archive, allow_pickle=False) as saved:
        arrays = dict(saved)
    meta = json.loads(arrays["metadata"].item())
    meta["units"]["frequency"] = "THz"
    np.savez(archive, **{**arrays, "metadata": json.dumps(meta)})
    with pytest.raises(enm.ArgumentError, match="units"):
        enm.load_result(archive)


def test_encom_coefficients_sum_directed_contacts_on_residue_axis():
    path = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    source = msm.convert(path, to_form="molsysmt.MolSys")
    nodes = np.asarray(msm.select(source, selection='atom_name=="CA"'))[:8]
    first, second, third, fourth = nodes[[0, 4, 1, 6]]
    groups = np.asarray(msm.get(source, element="atom", group_index=True))
    non_node = np.flatnonzero(groups == groups[first])[0]
    classes = np.zeros(len(groups), dtype=int)
    classes[non_node], classes[second], classes[third], classes[fourth] = 1, 4, 2, 3
    pairs = [[non_node, second], [second, non_node], [third, fourth]]
    areas = enm.pyunitwizard.quantity([0.15, 0.27, 0.04], "nm**2")
    coefficients = enm.encom_contact_coefficients(
        source,
        source_atoms=nodes,
        contact_pairs=pairs,
        contact_areas=areas,
        atom_classes=classes,
    )
    expected = np.zeros_like(coefficients)
    expected[0, 4] = expected[4, 0] = 42.0
    expected[1, 6] = expected[6, 1] = 12.0
    np.testing.assert_allclose(coefficients, expected, atol=1e-12)
    with pytest.raises(enm.ArgumentError, match="distinct directed source atom pairs"):
        enm.encom_contact_coefficients(
            source,
            source_atoms=nodes,
            contact_pairs=[pairs[0]] * 3,
            contact_areas=areas,
            atom_classes=classes,
        )


def test_prepared_encom_hessian_matches_directional_energy_curvature_on_181l():
    path = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    atoms = np.asarray(msm.select(path, selection='atom_name=="CA"'))[:7]
    selection = f"atom_index in {atoms.tolist()}"
    surface = np.zeros((len(atoms), len(atoms)))
    surface[0, 5] = surface[5, 0] = 6
    model = enm.PreparedENCoM(
        path,
        source_atoms=atoms,
        contact_coefficients=surface,
        surface_method="independent curvature control",
        selection=selection,
    )
    xyz = model._coordinates()
    vector = np.random.default_rng(147).normal(size=xyz.shape)
    vector /= np.linalg.norm(vector)
    step = 1e-5
    puw = enm.pyunitwizard
    structures = puw.quantity(
        np.array([xyz - step * vector, xyz, xyz + step * vector]), "nm"
    )
    pairs = np.column_stack(np.triu_indices(len(xyz), k=1))
    distance = puw.get_value(
        msm.structure.get_distances(structures, selection=pairs, pairs=True, pbc=False),
        to_unit="angstrom",
    )
    bends = [[i, i + 1, i + 2] for i in range(len(xyz) - 2)]
    dihedrals = [[i, i + 1, i + 2, i + 3] for i in range(len(xyz) - 3)]
    angle = puw.get_value(
        msm.structure.get_angles(structures, triplets=bends, pbc=False), to_unit="rad"
    )
    torsion = puw.get_value(
        msm.structure.get_dihedral_angles(
            structures, dihedral_quartets=dihedrals, pbc=False
        ),
        to_unit="rad",
    )
    separation = pairs[:, 1] - pairs[:, 0]
    near, distant = separation == 1, separation > 3
    energy = 1000 * np.square(distance[:, near] - distance[1, near]).sum(axis=1)
    energy += 10000 * np.square(angle - angle[1]).sum(axis=1)
    phase = torsion - torsion[1]
    energy += 10000 * (1 - np.cos(phase) + 0.5 * (1 - np.cos(3 * phase))).sum(axis=1)
    ratio = distance[1, distant] / distance[:, distant]
    beta = surface[tuple(pairs[distant].T)]
    energy += ((0.01 + beta) * (5 * ratio**12 - 6 * ratio**10 + 1)).sum(axis=1)
    measured = (energy[0] + energy[2] - 2 * energy[1]) / step**2
    expected = vector.ravel() @ model.get_force_constant_matrix() @ vector.ravel()
    np.testing.assert_allclose(measured, expected, rtol=5e-6)
    assert model.spring_parameters["kind"] == "prepared_encom"
    assert len(model.get_eigenvalues()) == 3 * len(atoms) - 6
    samples = enm.sample_modes(
        model, [0, 1], "[[0.03, -0.02]] nm", output_selection=None
    )
    np.testing.assert_array_equal(samples.atom_indices, atoms)
    assert (
        samples.parameters["model"]["spring"]["surface_method"]
        == "independent curvature control"
    )
    with pytest.raises(enm.ArgumentError, match="exact ordered atom indices"):
        enm.PreparedENCoM(
            path,
            source_atoms=atoms[::-1],
            contact_coefficients=surface,
            surface_method="permutation test",
            selection=selection,
        )


def test_ed_enm_matches_sequence_and_distance_law_on_181l():
    system = files("molsysmt").joinpath("data/pdb/181l.pdb")
    native = msm.convert(str(system), to_form="molsysmt.MolSys")
    atoms = msm.select(native, selection='chain_id=="A" and atom_name=="CA"')[:12]
    selected = np.asarray(atoms)[[0, 2, 4, 8, 11]]
    model = enm.GaussianNetworkModel(
        native,
        selection=f"atom_index in {selected.tolist()}",
        spring=enm.EDENMSpring(),
        cutoff="all",
        pbc=False,
    )
    coords = enm.pyunitwizard.get_value(
        msm.get(native, selection=selected, coordinates=True)[0], to_unit="angstrom"
    )
    sequence = np.array([0, 2, 4, 8, 11])
    i, j = np.triu_indices(len(selected), 1)
    span = sequence[j] - sequence[i]
    distance = np.linalg.norm(coords[j] - coords[i], axis=1)
    expected = np.where(span <= 3, 60.0 / span**2, (6.0 / distance) ** 6)
    actual = model.get_force_constant_matrix()
    np.testing.assert_allclose(-actual[i, j], expected, rtol=1e-12)
    np.testing.assert_allclose(actual.sum(axis=1), 0, atol=1e-13)
    assert model.spring_parameters["kind"] == "ed_enm"


def test_typed_radii_exclude_boundary_and_require_candidate_coverage(network_pdb):
    path = network_pdb
    with open(path) as stream:
        lines = stream.readlines()
    lines[0] = lines[0].replace(" CA ", " P  ")
    lines[1] = lines[1][:30] + f"{5.000:8.3f}" + lines[1][38:]
    with open(path, "w") as stream:
        stream.writelines(lines)
    spring = enm.TypedRadiusSpring(
        {"P": "0.375 nm"}, default_radius="0.125 nm", scale=2
    )
    options = dict(selection="all", spring=spring, pbc=False)
    model = enm.GaussianNetworkModel(path, cutoff=spring.candidate_cutoff, **options)
    assert not model.contacts[0, 1]
    with pytest.raises(enm.ArgumentError, match="selected typed radii"):
        enm.GaussianNetworkModel(path, cutoff="0.45 nm", **options)
    options["spring"] = enm.TypedRadiusSpring(
        {"P": "0.5 nm"}, default_radius="0.125 nm", scale=2
    )
    model = enm.GaussianNetworkModel(path, cutoff="0.65 nm", **options)
    assert model.contacts[0, 1]
    assert model.get_force_constant_matrix()[0, 1] == -2


@pytest.mark.parametrize(
    "klass", [enm.GaussianNetworkModel, enm.AnisotropicNetworkModel]
)
def test_multiscale_operator_is_sum_of_single_kernel_operators(network_pdb, klass):
    def make(lengths, weights):
        return klass(
            network_pdb,
            spring=enm.MultiscaleSpring(lengths, weights, kernel="lorentz"),
            selection="all",
            cutoff="all",
            pbc=False,
        ).get_force_constant_matrix()

    combined = make(("0.3 nm", "0.65 nm"), (2, 3))
    expected = 2 * make(("0.3 nm",), (1,)) + 3 * make(("0.65 nm",), (1,))
    np.testing.assert_allclose(combined, expected, atol=1e-13)
    np.testing.assert_allclose(combined, combined.T, atol=1e-14)
    eigenvalues = np.linalg.eigvalsh(combined)
    assert np.sum(np.abs(eigenvalues) < 1e-12) == (
        6 if klass is enm.AnisotropicNetworkModel else 1
    )


def test_physical_frequencies_with_mass_and_stiffness_scaling(network_pdb):
    model = enm.AnisotropicNetworkModel(network_pdb, selection="all", pbc=False)
    puw = enm.pyunitwizard
    masses = np.linspace(10.0, 20.0, model.n_nodes)
    stiffness = "2 kJ/mol/nm**2"
    report = enm.vibrational_modes(
        model, puw.quantity(masses, "g/mol"), stiffness, n_modes=4
    )
    modes = report.mass_normalized_modes
    np.testing.assert_allclose(
        modes.T @ (np.repeat(masses, 3)[:, None] * modes), np.eye(4), atol=1e-12
    )
    values = (2 * np.pi * report.frequencies_hz) ** 2 / (2e24)
    np.testing.assert_allclose(
        model.get_force_constant_matrix() @ modes,
        np.repeat(masses, 3)[:, None] * modes * values,
        atol=1e-12,
    )
    heavy = enm.vibrational_modes(
        model, puw.quantity(4 * masses, "g/mol"), stiffness, n_modes=4
    )
    stiff = enm.vibrational_modes(
        model, puw.quantity(masses, "dalton"), "8 kJ/mol/nm**2", n_modes=4
    )
    np.testing.assert_allclose(
        heavy.frequencies_hz, report.frequencies_hz / 2, rtol=1e-12
    )
    np.testing.assert_allclose(
        stiff.frequencies_hz, report.frequencies_hz * 2, rtol=2e-9
    )
    with pytest.raises(enm.ArgumentError, match="masses"):
        enm.vibrational_modes(model, puw.quantity(masses, "nm"), stiffness)


def test_heterogeneous_fit_recovers_resolved_springs(network_pdb, tmp_path):
    options = dict(selection="atom_index < 4", pbc=False, cutoff="all")
    reference = enm.AnisotropicNetworkModel(network_pdb, **options)
    pair_axis = np.column_stack(np.nonzero(np.triu(reference.contacts, k=1)))
    true_weights = np.array([0.6, 0.8, 1.15, 1.35, 2.2, 2.6])
    weight_by_pair = dict(zip(map(tuple, pair_axis), true_weights, strict=True))
    generated = enm.AnisotropicNetworkModel(
        network_pdb,
        spring=lambda distances, pairs: [weight_by_pair[tuple(pair)] for pair in pairs],
        **options,
    )
    targets = generated.get_distance_fluctuations(pair_axis)
    result = enm.fit_heterogeneous_springs(reference, targets, regularization=0.0)
    archive = tmp_path / "fitted-springs.npz"
    result.save(archive)
    restored = enm.load_result(archive)
    np.testing.assert_array_equal(restored.weights, result.weights)
    assert restored.parameters == result.parameters
    assert result.parameters["converged"]
    assert result.parameters["sensitivity_rank"] == len(true_weights)
    np.testing.assert_allclose(result.weights, true_weights, rtol=1e-8)
    reproduced = enm.AnisotropicNetworkModel(network_pdb, spring=result, **options)
    np.testing.assert_allclose(
        reproduced.get_force_constant_matrix(),
        generated.get_force_constant_matrix(),
        atol=1e-8,
    )
