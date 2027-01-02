from importlib.resources import files

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm


def test_torsional_projection_and_sampling_preserve_geometry_on_181l(tmp_path):
    path = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    model = enm.AnisotropicNetworkModel(path, pbc=False)
    system = model.molecular_system
    phi = msm.chemical_states.get_dihedral_quartets(system, phi=True)
    quartets = np.asarray(phi)[[7, 10, 17]]
    modes = enm.torsional_modes(model, quartets)
    jacobian = modes.jacobian_nm_per_rad
    hessian = model.get_force_constant_matrix()
    np.testing.assert_allclose(
        modes.projected_hessian, jacobian.T @ hessian @ jacobian, atol=1e-12
    )
    cartesian = modes.cartesian_modes
    np.testing.assert_allclose(cartesian.T @ cartesian, np.eye(3), atol=1e-12)
    np.testing.assert_allclose(
        jacobian @ modes.angular_modes_rad_per_nm, cartesian, atol=1e-12
    )

    amplitudes = np.array(
        [[0, 0, 0], [1e-4, -2e-4, 3e-4], [-1e-4, 2e-4, -3e-4], [0.05, -0.02, 0.03]]
    )
    puw = enm.pyunitwizard
    samples = enm.sample_torsional_modes(model, modes, puw.quantity(amplitudes, "nm"))
    assert msm.get(samples.molecular_system, n_structures=True) == 4
    assert samples.nodal_rms_nm[0] < 1e-12
    assert np.max(samples.tangent_rms_error_nm[1:3]) < 1e-8
    np.testing.assert_allclose(
        samples.realized_angles_rad, samples.requested_angles_rad, atol=1e-10
    )
    positions = puw.get_value(
        msm.get(samples.molecular_system, coordinates=True), to_unit="nm"
    )
    reference = positions[0, model.atom_indices]
    displacements = (positions[1:3, model.atom_indices] - reference).reshape(2, -1)
    energy_second_difference = 0.5 * np.einsum(
        "si,ij,sj->", displacements, hessian, displacements
    )
    angle_step = modes.angular_modes_rad_per_nm @ amplitudes[1]
    np.testing.assert_allclose(
        energy_second_difference,
        angle_step @ modes.projected_hessian @ angle_step,
        rtol=3e-6,
    )
    bonds = np.asarray(msm.get(system, element="atom", inner_bonded_atom_pairs=True))
    i, j = bonds.T
    lengths = np.linalg.norm(positions[:, i] - positions[:, j], axis=-1)
    np.testing.assert_allclose(
        lengths, np.broadcast_to(lengths[0], lengths.shape), atol=1e-12
    )
    triplets = np.vstack((quartets[:, :3], quartets[:, 1:]))
    bond_angles = puw.get_value(
        msm.structure.get_angles(
            samples.molecular_system, triplets=triplets, pbc=False
        ),
        to_unit="radian",
    )
    np.testing.assert_allclose(
        bond_angles, np.broadcast_to(bond_angles[0], bond_angles.shape), atol=1e-12
    )
    path = tmp_path / "torsional-samples.npz"
    samples.save(path)
    reopened = enm.TorsionalSamples.load(path)
    np.testing.assert_array_equal(reopened.dihedral_quartets, quartets)
    np.testing.assert_array_equal(reopened.mode_amplitudes_nm, amplitudes)
    assert msm.get(reopened.molecular_system, n_structures=True) == 4
    assert reopened.attribution == samples.attribution

    prolines = set(
        msm.select(system, selection='group_name=="PRO" and atom_name=="CA"')
    )
    ring = next(quartet for quartet in phi if quartet[2] in prolines)
    with pytest.raises(enm.ArgumentError, match="acyclic rotation bonds"):
        enm.torsional_modes(model, ring)


def test_finite_torsional_directions_and_geometry_reopen_with_units(tmp_path):
    puw = enm.pyunitwizard
    path = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    model = enm.AnisotropicNetworkModel(path, pbc=False)
    system = model.molecular_system
    phi = msm.chemical_states.get_dihedral_quartets(system, phi=True)
    modes = enm.torsional_modes(model, np.asarray(phi)[[7, 10]])
    samples = enm.sample_torsional_directions(
        model, modes, [[1, 0], [-4, 0], [1, -1]], "15 degrees"
    )
    increments = samples.requested_angles_rad - modes.reference_angles_rad
    np.testing.assert_allclose(np.max(np.abs(increments), axis=1), np.deg2rad(15))
    np.testing.assert_allclose(increments[0], -increments[1], atol=1e-14)
    assert np.count_nonzero(samples.mode_amplitudes_nm[2]) == 2
    archive = tmp_path / "finite.npz"
    samples.save(archive)
    with puw.context(
        standard_units=["angstrom", "ps", "K", "radian", "kJ/mol", "kJ/mol/nm", "1/ps"]
    ):
        reopened = enm.load_result(archive)
        np.testing.assert_array_equal(
            reopened.realized_angles_rad, samples.realized_angles_rad
        )
        assert reopened.parameters["max_torsion_change_rad"] == pytest.approx(
            np.deg2rad(15)
        )
    report = enm.screen_sampled_geometry(reopened, reference_system=system)
    assert report["attempted"] == 3
    assert report["counts"]["bond_strain"] == 0
    assert max(abs(row["limiting_bond"]["change_nm"]) for row in report["rows"]) < 1e-12
    moved = msm.copy(system)
    xyz = puw.get_value(msm.get(system, coordinates=True), to_unit="nm")
    msm.set(moved, coordinates=puw.quantity(xyz + 1e-4, "nm"))
    with pytest.raises(enm.ArgumentError, match="reference coordinates"):
        enm.screen_sampled_geometry(samples, reference_system=moved)
    for coefficients, angle in (
        ([[0, 0]], "15 degrees"),
        ([[1, 0]], "180 degrees"),
        ([[1, 0]], "15 nm"),
        (None, "15 degrees"),
    ):
        with pytest.raises(enm.ArgumentError):
            enm.sample_torsional_directions(model, modes, coefficients, angle)


def test_torsional_axes_respect_disulfide_loops_and_chain_boundaries():
    data = files("molsysmt").joinpath("data/pdb")
    model = enm.AnisotropicNetworkModel(str(data.joinpath("5xjh.pdb")), pbc=False)
    system = model.molecular_system
    phi = {q[2]: q for q in msm.chemical_states.get_dihedral_quartets(system, phi=True)}
    outside = msm.select(system, selection='group_id == 200 and atom_name == "CA"')[0]
    inside = msm.select(system, selection='group_id == 280 and atom_name == "CA"')[0]
    assert len(enm.torsional_modes(model, phi[outside]).eigenvalues) == 1
    with pytest.raises(enm.ArgumentError, match="acyclic rotation bonds"):
        enm.torsional_modes(model, phi[inside])

    model = enm.AnisotropicNetworkModel(str(data.joinpath("1k4c.pdb")), pbc=False)
    system = model.molecular_system
    chain_a_carbon = msm.select(
        system,
        selection='chain_id == "A" and group_type == "amino acid" and atom_name == "C"',
    )[-1]
    chain_b_group = msm.select(
        system,
        element="group",
        selection='chain_id == "B" and group_type == "amino acid"',
    )[0]
    chain_b_atoms = [
        msm.select(
            system,
            selection=f'group_index == {chain_b_group} and atom_name == "{name}"',
        )[0]
        for name in ("N", "CA", "C")
    ]
    with pytest.raises(enm.ArgumentError, match="covalently bonded quartets"):
        enm.torsional_modes(model, [chain_a_carbon, *chain_b_atoms])


def test_torsional_mass_metric_and_physical_frequencies_on_181l(tmp_path):
    from scipy.linalg import eigh

    puw = enm.pyunitwizard
    path = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    model = enm.AnisotropicNetworkModel(path, pbc=False)
    system = model.molecular_system
    quartets = np.asarray(msm.chemical_states.get_dihedral_quartets(system, phi=True))[
        [7, 10, 17]
    ]
    masses = np.linspace(91.0, 144.0, model.n_nodes)
    weights = masses / masses.mean()
    spectrum = enm.torsional_modes(
        model, quartets, masses=puw.quantity(masses, "g/mol")
    )
    archive = tmp_path / "weighted-torsions.npz"
    spectrum.save(archive)
    spectrum = enm.load_result(archive)
    cartesian = spectrum.cartesian_modes
    np.testing.assert_allclose(
        cartesian.T @ (np.repeat(weights, 3)[:, None] * cartesian),
        np.eye(3),
        atol=1e-12,
    )
    j = spectrum.jacobian_nm_per_rad
    xyz = model._coordinates()
    center = np.average(xyz, axis=0, weights=weights)
    momentum = cartesian.T.reshape(3, len(xyz), 3) * weights[None, :, None]
    np.testing.assert_allclose(momentum.sum(axis=1), 0.0, atol=1e-12)
    np.testing.assert_allclose(
        np.cross(xyz - center, momentum).sum(axis=1), 0.0, atol=1e-12
    )
    metric = j.T @ (np.repeat(weights, 3)[:, None] * j)
    operator = j.T @ model.get_force_constant_matrix() @ j
    values = eigh(operator, metric, eigvals_only=True)
    np.testing.assert_allclose(spectrum.torsional_metric, metric, atol=1e-12)
    np.testing.assert_allclose(spectrum.eigenvalues, values, atol=1e-12)

    heavy = enm.torsional_modes(
        model, quartets, masses=puw.quantity(4 * masses, "g/mol")
    )
    stiffness = "2 kJ/mol/nm**2"
    frequencies = puw.get_value(spectrum.frequencies(stiffness), to_unit="Hz")
    np.testing.assert_allclose(
        frequencies, np.sqrt(values * 2e24 / masses.mean()) / (2 * np.pi), rtol=1e-12
    )
    np.testing.assert_allclose(
        puw.get_value(heavy.frequencies(stiffness), to_unit="Hz"),
        frequencies / 2,
        rtol=1e-12,
    )
    samples = enm.sample_torsional_modes(
        model, spectrum, puw.quantity([[1e-4, -2e-4, 3e-4]], "nm")
    )
    assert samples.tangent_rms_error_nm[0] < 1e-8
    assert samples.parameters["metric"] == "relative nodal masses"
    assert (
        samples.parameters["alignment_metric"] == "Cartesian Euclidean on modeled atoms"
    )


def test_torsion_uses_structure_disulfides_and_detects_changed_chemistry(tmp_path):
    source = msm.convert(str(files("molsysmt").joinpath("data/pdb/5xjh.pdb")))
    sulfurs = [
        msm.select(source, selection=f'group_id == {i} and atom_name == "SG"')[0]
        for i in (273, 289)
    ]
    ca = msm.select(source, selection='group_id == 280 and atom_name == "CA"')[0]
    quartet = next(
        q
        for q in msm.chemical_states.get_dihedral_quartets(source, phi=True)
        if q[2] == ca
    )
    bonds = source.chemical_states.get_bonds()[["atom1_index", "atom2_index"]].to_numpy(
        dtype=int
    )
    (bridge,) = np.flatnonzero((np.sort(bonds, axis=1) == np.sort(sulfurs)).all(axis=1))
    other = source.chemical_states.append_state()
    source.chemical_states.add_bonds(bonds, chemical_state=other)
    source.chemical_states.remove_bonds([int(bridge)], chemical_state=0)
    msm.set(source, structure_chemical_state_index=[other])
    model = enm.AnisotropicNetworkModel(source, pbc=False)
    with pytest.raises(enm.ArgumentError, match="acyclic"):
        enm.torsional_modes(model, quartet)

    # Swap the two bond graphs. Only the assigned state now permits rotation.
    source.chemical_states.add_bonds([sulfurs], chemical_state=0)
    source.chemical_states.remove_bonds([int(bridge)], chemical_state=other)
    model = enm.AnisotropicNetworkModel(source, pbc=False)
    modes = enm.torsional_modes(model, quartet)
    amplitude = enm.pyunitwizard.quantity([[0], [0.20]], "nm")
    samples = enm.sample_torsional_modes(model, modes, amplitude)
    assert samples.parameters["chemical_state_index"] == other
    np.testing.assert_allclose(
        samples.requested_angles_rad, samples.realized_angles_rad, atol=1e-10
    )
    xyz = enm.pyunitwizard.get_value(
        msm.get(samples.molecular_system, coordinates=True), to_unit="nm"
    )
    i, j = np.delete(bonds, bridge, axis=0).T
    lengths = np.linalg.norm(xyz[:, i] - xyz[:, j], axis=-1)
    np.testing.assert_allclose(lengths[0], lengths[1], atol=1e-12)
    path = tmp_path / "torsions.npz"
    samples.save(path)
    assert enm.TorsionalSamples.load(path).parameters == samples.parameters
    model.molecular_system.chemical_states.add_bonds([sulfurs], chemical_state=other)
    with pytest.raises(enm.ArgumentError, match="covalent state"):
        enm.sample_torsional_modes(model, modes, amplitude)
