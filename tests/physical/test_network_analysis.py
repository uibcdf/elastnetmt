"""Analytic, independently assembled controls for the public numerical API."""

import json
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import molsysmt as msm
import numpy as np
import pytest
from molsysmt.native import MolSys, Structures
from pyunitwizard.record import QuantityRecord, RecordError
from scipy.spatial.distance import pdist

from elastnetmt import (
    AnisotropicNetworkModel,
    ArgumentError,
    ConformationalPath,
    DegenerateNetworkError,
    GaussianNetworkModel,
    GeneralizedAnisotropicNetworkModel,
    HarmonicTerm,
    InvalidSpectrumError,
    InversePowerSpring,
    ModeShiftScan,
    PerturbationResponse,
    SecondaryStructureSpring,
    SequenceSpring,
    SubsystemResponse,
    TensorialNetworkModel,
    attribution,
    crystal_environment,
    rigid_blocks,
    scan_pockets,
    scan_residues,
    scan_rotamers,
)
from elastnetmt import (
    pyunitwizard as puw,
)


def system(coordinates, box=None):
    coordinates = np.asarray(coordinates, dtype=float)
    source = MolSys(n_atoms=len(coordinates))
    source.structures = Structures(
        coordinates=puw.quantity(coordinates[None], "nm"),
        box=None
        if box is None
        else puw.quantity(np.asarray(box, dtype=float)[None], "nm"),
    )
    return source


def peptide_system(coordinates, links, *, group_ids=None, chains=None):
    builder = msm.MolSysBuilder()
    for group in range(len(coordinates)):
        atoms = [
            builder.add_atom(atom_name=name, atom_type=element)
            for name, element in (("N", "N"), ("CA", "C"), ("C", "C"))
        ]
        group_id = None if group_ids is None else group_ids[group]
        builder.add_group(atoms, group_id=group_id, group_name="ALA")
        builder.add_bond(atoms[0], atoms[1])
        builder.add_bond(atoms[1], atoms[2])
    if chains is not None:
        for chain_id, groups in chains.items():
            builder.add_chain(groups, chain_id=chain_id)
    for previous, following in links:
        builder.add_bond(3 * previous + 2, 3 * following)
    source = builder.build()
    offsets = np.array([[-0.035, 0.01, 0], [0, 0, 0], [0.04, -0.01, 0]])
    xyz = (coordinates[:, None, :] + offsets).reshape(1, -1, 3)
    source.structures = Structures(coordinates=puw.quantity(xyz, "nm"))
    return source


def tetrahedron():
    return np.array([[0, 0, 0], [0.31, 0, 0], [0.01, 0.36, 0], [0.03, 0.05, 0.41]])


@pytest.fixture
def partial_peptide():
    source = peptide_system(
        np.insert(tetrahedron(), 1, [0.12, 0.18, 0.16], axis=0),
        [(0, 1), (1, 2), (2, 3)],
        group_ids=["10", "10A", "10B", "11", "12"],
        chains={"A": list(range(5))},
    )
    return source, 'atom_name == "CA" and group_index != 1'


def test_ed_enm_uses_peptide_paths_with_omissions_breaks_and_multiple_chains(
    partial_peptide,
):
    from elastnetmt import EDENMSpring

    source, selection = partial_peptide
    model = GaussianNetworkModel(
        source, selection=selection, cutoff="all", spring=EDENMSpring(), pbc=False
    )
    operator = model.get_force_constant_matrix()
    assert -operator[0, 1] == pytest.approx(60 / 2**2)
    assert -operator[0, 2] == pytest.approx(60 / 3**2)
    xyz = model._coordinates()
    assert -operator[2, 3] == pytest.approx(
        (0.6 / np.linalg.norm(xyz[3] - xyz[2])) ** 6
    )

    across_chains = peptide_system(
        tetrahedron(), [(0, 1), (1, 2), (2, 3)], chains={"A": [0, 1], "B": [2, 3]}
    )
    separate = GaussianNetworkModel(
        across_chains, cutoff="all", spring=EDENMSpring(), pbc=False
    )
    operator = separate.get_force_constant_matrix()
    xyz = separate._coordinates()
    assert -operator[0, 1] == pytest.approx(60)
    assert -operator[1, 2] == pytest.approx(
        (0.6 / np.linalg.norm(xyz[2] - xyz[1])) ** 6
    )
    assert -operator[2, 3] == pytest.approx(60)


def test_periodic_hessian_invariant_to_lattice_translation(monkeypatch):
    xyz = tetrahedron()
    box = np.array([[2, 0, 0], [0.2, 2, 0], [0.1, 0.2, 2]])
    shifted = xyz.copy()
    shifted[1] += box[1]
    options = dict(selection="all", cutoff=".7 nm")
    ref = AnisotropicNetworkModel(system(xyz, box), **options)
    image = AnisotropicNetworkModel(system(shifted, box), **options)
    np.testing.assert_array_equal(image.contacts, ref.contacts)
    np.testing.assert_allclose(
        image.get_force_constant_matrix(), ref.get_force_constant_matrix(), atol=1e-14
    )
    np.testing.assert_allclose(
        image.get_eigenvalues(), ref.get_eigenvalues(), atol=1e-14
    )
    assert image.n_zero_modes == 6
    with monkeypatch.context() as patch:
        patch.setattr(msm.structure, "get_vectors", None, raising=False)
        legacy = AnisotropicNetworkModel(system(shifted, box), **options)
        np.testing.assert_allclose(
            legacy.get_force_constant_matrix(), ref.hessian_matrix, atol=1e-14
        )
    isolated = AnisotropicNetworkModel(system(shifted, box), pbc=False, **options)
    assert not np.array_equal(isolated.contacts, ref.contacts)


@pytest.mark.parametrize(
    "partner, endpoint_msf, relative_msf",
    [
        ((-1, 0, 0), 7 / 8, 2),  # A leaf attached only to node 0.
        ((0, 1, 0), 5 / 16, 1),  # A second two-spring path from 0 to 2.
    ],
)
def test_mobile_partner_separates_gnm_centering_from_internal_response(
    partner, endpoint_msf, relative_msf
):
    """A pendant node shifts the zero-mean reference even at the far endpoint."""
    xyz = np.array([(0, 0, 0), (1, 0, 0), (1, 1, 0), partner], dtype=float)
    source = msm.convert(puw.quantity(xyz[None], "nm"), to_form="molsysmt.MolSys")
    receptor = [0, 1, 2]
    full = GaussianNetworkModel(source, selection="all", cutoff="1.1 nm", pbc=False)
    isolated = GaussianNetworkModel(
        source, selection="atom_index < 3", cutoff="1.1 nm", pbc=False
    )
    relaxed = full.reduce(receptor)

    assert isolated.get_fluctuations()[2] == pytest.approx(5 / 9)
    assert full.get_fluctuations()[2] == pytest.approx(endpoint_msf)
    assert isolated.get_relative_fluctuations()[0, 2] == pytest.approx(2)
    assert full.get_relative_fluctuations()[0, 2] == pytest.approx(relative_msf)

    # Compare on a shared translation-free receptor subspace.
    center = np.eye(3) - np.ones((3, 3)) / 3
    common = center @ full.get_covariance(receptor) @ center
    np.testing.assert_allclose(common, relaxed.get_covariance(), atol=1e-13)
    if relative_msf == 2:
        np.testing.assert_allclose(common, isolated.get_covariance(), atol=1e-13)


@pytest.mark.parametrize(
    "factory, components, nullity",
    [(GaussianNetworkModel, 1, 1), (AnisotropicNetworkModel, 3, 6)],
)
def test_subsystem_response_preserves_order_coordinates_and_prepared_spring_weights(
    factory, components, nullity
):
    xyz = np.random.default_rng(82).uniform(0, 0.5, (14, 3))

    def spring(distances, pairs):
        return len(pairs) * (1 + puw.get_value(distances, to_unit="nm"))

    options = {"cutoff": ".95 nm", "pbc": False}
    model = factory(system(xyz), selection="all", spring=spring, **options)
    retained = np.array([11, 4, 2, 9, 1, 6, 7])
    sources = np.array([4, 0, 3])
    receivers = np.array([5, 3, 1, 0])
    result = model.compare_subsystem_response(
        retained, sources=sources, receivers=receivers, n_modes=4
    )
    assert isinstance(result, SubsystemResponse)
    assert model._eigenvalues is None and model._contact_matrix is None
    np.testing.assert_array_equal(result.retained_atoms, retained)

    full = model.get_force_constant_matrix()
    kept = (retained[:, None] * components + np.arange(components)).ravel()
    removed = np.flatnonzero(~np.isin(np.arange(len(full)), kept))
    coupling = full[np.ix_(kept, removed)]
    relaxed = full[np.ix_(kept, kept)] - coupling @ np.linalg.solve(
        full[np.ix_(removed, removed)], coupling.T
    )

    def fixed_spring(distances, pairs):
        return (
            len(xyz) * (len(xyz) - 1) / 2 * (1 + puw.get_value(distances, to_unit="nm"))
        )

    isolated = factory(
        system(xyz[retained]), selection="all", spring=fixed_spring, **options
    ).get_force_constant_matrix()
    for context, matrix in zip(
        ("full", "relaxed", "isolated"), (full, relaxed, isolated), strict=True
    ):
        response = result.responses[context]
        assert response.metadata["response_context"] == context
        assert response.metadata["retained_atoms"] == retained.tolist()
        assert response.n_modes == len(response.metadata["residuals"]) == 4
        np.testing.assert_array_equal(response.source_atoms, retained[sources])
        np.testing.assert_array_equal(response.receiver_atoms, retained[receivers])
        values, vectors = np.linalg.eigh(matrix)
        assert (
            values[nullity + 3] < response.metadata["separator"] < values[nullity + 4]
        )
        factors = vectors[:, nullity : nullity + 4] / np.sqrt(
            values[nullity : nullity + 4]
        )
        if context == "full":
            factors = factors[kept]
        fluctuation = (factors**2).sum(axis=1).reshape(-1, components).sum(axis=1)
        np.testing.assert_allclose(result.fluctuations[context], fluctuation)
        cov = (factors @ factors.T).reshape(
            len(retained), components, len(retained), components
        )
        raw = (cov**2).sum(axis=(1, 3)) / components
        np.testing.assert_allclose(response.raw, raw[np.ix_(sources, receivers)])
        np.testing.assert_allclose(
            response.matrix,
            raw[np.ix_(sources, receivers)] / raw[sources, sources, None],
        )

    references = {item.get("doi") for item in result.attribution["references"]}
    assert {
        "10.1371/journal.pcbi.1000544",
        "10.1016/0024-3795(68)90050-5",
    } <= references


def test_complete_truncated_relaxed_and_mass_weighted_chain():
    xyz = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0]])
    model = GaussianNetworkModel(system(xyz), selection="all", cutoff="1.1 nm")
    expected_laplacian = np.array([[1, -1, 0], [-1, 2, -1], [0, -1, 1]])
    expected = np.linalg.pinv(expected_laplacian)
    np.testing.assert_allclose(model.get_covariance(), expected)
    np.testing.assert_allclose(
        model.get_covariance([2], receivers=[0]), expected[2:, :1]
    )
    diagonal = expected.diagonal()
    scale = np.sqrt(diagonal)
    np.testing.assert_allclose(
        model.get_cross_correlations(), expected / (scale[:, None] * scale)
    )
    np.testing.assert_allclose(
        model.get_relative_fluctuations(),
        diagonal[:, None] + diagonal - 2 * expected,
        atol=1e-14,
    )
    np.testing.assert_allclose(
        model.get_fluctuations(n_modes=1), [0.5, 0, 0.5], atol=1e-15
    )
    np.testing.assert_allclose(model.respond_to_force([1], sources=2), expected[:, 2])
    relaxed = model.reduce([2, 0])
    np.testing.assert_allclose(
        relaxed.get_force_constant_matrix(), [[0.5, -0.5], [-0.5, 0.5]]
    )
    np.testing.assert_allclose(relaxed.get_covariance(), [[0.5, -0.5], [-0.5, 0.5]])
    singleton = model.reduce([0])
    np.testing.assert_allclose(singleton.get_covariance(), [[0]], atol=1e-15)
    response = singleton.perturbation_response()
    np.testing.assert_array_equal(response.raw, [[0]])
    assert np.isnan(response.matrix).all()
    assert np.isnan(response.effectiveness).all()
    assert np.isnan(response.sensitivity).all()
    weighted = model.reduce([2, 0], masses=[2, 4, 1])
    np.testing.assert_allclose(weighted.mass_matrix, [[2, 1], [1, 3]])
    values = weighted.get_eigenvalues(include_null_modes=True)
    np.testing.assert_allclose(values, [0, 0.7], atol=1e-15)


def test_directional_response_and_anm_descriptors():
    model = AnisotropicNetworkModel(
        system(tetrahedron()), selection="all", cutoff="all"
    )
    covariance = np.linalg.pinv(model.get_force_constant_matrix(), hermitian=True)
    response = model.perturbation_response(sources=[3, 0], receivers=[1, 0, 3])
    raw = np.array(
        [
            [
                np.square(covariance[i * 3 : i * 3 + 3, j * 3 : j * 3 + 3]).sum() / 3
                for j in [1, 0, 3]
            ]
            for i in [3, 0]
        ]
    )
    np.testing.assert_allclose(response.raw, raw)
    np.testing.assert_allclose(response.matrix[[0, 1], [2, 1]], [1, 1])
    np.testing.assert_allclose(
        response.raw_sensitivity, [raw[:, 0].mean(), raw[0, 1], raw[1, 2]]
    )
    unnormalized = model.perturbation_response(
        sources=[3, 0], receivers=[1, 0, 3], normalize=False
    )
    np.testing.assert_allclose(unnormalized.sensitivity, response.raw_sensitivity)
    amplitudes = np.sqrt(raw)
    np.testing.assert_allclose(
        response.dfi(), amplitudes.sum(axis=0) / amplitudes.sum()
    )
    np.testing.assert_allclose(
        response.dci(functional_atoms=[3]), amplitudes[0] / amplitudes.mean(axis=0)
    )
    np.testing.assert_allclose(
        model.respond_to_force([[1, 0, 0]], sources=2).ravel(), covariance[:, 6]
    )
    np.testing.assert_allclose(
        model.get_distance_fluctuations([[0, 1]]),
        [covariance[0, 0] + covariance[3, 3] - 2 * covariance[0, 3]],
    )
    traces = np.trace(covariance.reshape(4, 3, 4, 3), axis1=1, axis2=3)
    axis = np.array([3, 1, 0])
    traces = traces[np.ix_(axis, axis)]
    diagonal = traces.diagonal()
    scale = np.sqrt(diagonal)
    np.testing.assert_allclose(
        model.get_cross_correlations(axis), traces / (scale[:, None] * scale)
    )
    np.testing.assert_allclose(
        model.get_relative_fluctuations(axis),
        diagonal[:, None] + diagonal - 2 * traces,
        atol=1e-14,
    )


def test_parameter_free_and_generalized_terms_are_rigid_invariant():
    xyz = tetrahedron()
    power = GaussianNetworkModel.parameter_free(system(xyz), selection="all")
    expected = (0.1 / np.linalg.norm(xyz[0] - xyz[2])) ** 2
    assert power.get_force_constant_matrix()[0, 2] == pytest.approx(-expected)
    law = InversePowerSpring(exponent=2, reference_distance="1 angstrom")
    regular = AnisotropicNetworkModel(
        system(xyz), selection="all", cutoff="all", spring=law
    )
    terms = [
        HarmonicTerm("distance", (0, 1), 2),
        HarmonicTerm("angle", (0, 1, 2), 0.2),
        HarmonicTerm("torsion", (0, 1, 2, 3), 0.3),
        HarmonicTerm("curvature", (0, 1, 2), 0.4),
    ]
    options = dict(selection="all", cutoff="all", spring=law, terms=terms)
    model = GeneralizedAnisotropicNetworkModel(system(xyz), **options)
    delta = model.get_force_constant_matrix() - regular.get_force_constant_matrix()
    assert np.linalg.eigvalsh(delta).min() > -1e-10
    assert np.linalg.matrix_rank(delta, tol=1e-10) == 4
    for unit in np.eye(3):
        np.testing.assert_allclose(delta @ np.tile(unit, len(xyz)), 0, atol=1e-10)
        np.testing.assert_allclose(delta @ np.cross(unit, xyz).ravel(), 0, atol=1e-10)
    blocks = rigid_blocks(model, {"one": [0], "two": [1], "three": [2], "four": [3]})
    np.testing.assert_allclose(
        blocks.get_eigenvalues(), model.get_eigenvalues(), rtol=1e-10
    )
    np.testing.assert_allclose(
        blocks.get_covariance(), model.get_covariance(), atol=1e-9
    )


def bond_angle(points):
    first, second = points[[0, 2]] - points[1]
    return np.arctan2(np.linalg.norm(np.cross(first, second)), first @ second)


def dihedral_angle(points):
    middle = points[2] - points[1]
    middle /= np.linalg.norm(middle)
    first, second = points[0] - points[1], points[3] - points[2]
    first -= (first @ middle) * middle
    second -= (second @ middle) * middle
    return np.arctan2(np.cross(middle, first) @ second, first @ second)


def test_contact_bending_and_backbone_twist_match_the_tensorial_energy():
    xyz = np.array(
        [
            [-0.35, 0, 0],
            [0, 0, 0],
            [0, 0.31, 0],
            [0.09, 0.25, 0.32],
            [-0.11, 0.07, 0.28],
        ]
    )
    cutoff = 0.4
    distance = np.linalg.norm(xyz[:, None] - xyz[None, :], axis=-1)
    angles = [
        (i, k, j)
        for k in range(len(xyz))
        for i, j in combinations(
            np.flatnonzero((distance[k] > 0) & (distance[k] < cutoff)), 2
        )
    ]
    assert (0, 1, 2) in angles and distance[0, 2] > cutoff
    twist = (0, 1, 2, 3)
    bending, twisting = 0.016, 0.007
    terms = [HarmonicTerm("angle", axis, bending) for axis in angles]
    terms.append(HarmonicTerm("torsion", twist, twisting))
    source = system(xyz)
    options = dict(selection="all", cutoff=".4 nm", pbc=False)
    base = AnisotropicNetworkModel(source, **options).get_force_constant_matrix()
    model = GeneralizedAnisotropicNetworkModel(source, terms=terms, **options)
    with attribution():
        correction = model.get_force_constant_matrix() - base
    assert "10.1002/prot.24153" in {
        ref.get("doi") for ref in model.last_attribution["references"]
    }

    with puw.context(standard_units=["angstrom"]):
        tensorial = TensorialNetworkModel(
            peptide_system(xyz, [(0, 1), (1, 2), (2, 3)]),
            bending_ratio="1.6 angstrom**2",
            twist_ratio="0.007 nm**2",
            cutoff="4 angstrom",
            spring=1.7,
        )
        hessian = tensorial.get_force_constant_matrix()
    assert tensorial.n_bending_terms == len(angles)
    np.testing.assert_array_equal(tensorial.twist_quartets, [twist])
    np.testing.assert_allclose(hessian, 1.7 * (base + correction), atol=1e-13)

    rest_angles = np.array([bond_angle(xyz[list(axis)]) for axis in angles])
    rest_twist = dihedral_angle(xyz[list(twist)])

    def energy(points):
        changes = (
            np.array([bond_angle(points[list(axis)]) for axis in angles]) - rest_angles
        )
        difference = dihedral_angle(points[list(twist)]) - rest_twist
        wrapped = np.arctan2(np.sin(difference), np.cos(difference))
        return 0.5 * (bending * (changes @ changes) + twisting * wrapped**2)

    step = 1e-5
    for direction in np.random.default_rng(41).normal(size=(4, *xyz.shape)):
        numerical = (
            energy(xyz + step * direction) + energy(xyz - step * direction)
        ) / step**2
        np.testing.assert_allclose(
            direction.ravel() @ correction @ direction.ravel(), numerical, rtol=2e-7
        )


def test_tensorial_zero_ratios_reproduce_anm_with_a_ca_only_input(network_pdb):
    options = dict(cutoff="all", spring=1.25, pbc=False)
    anm = AnisotropicNetworkModel(network_pdb, **options)
    zero = "0 angstrom**2"
    tensorial = TensorialNetworkModel(
        network_pdb, bending_ratio=zero, twist_ratio=zero, **options
    )
    np.testing.assert_array_equal(
        tensorial.get_force_constant_matrix(), anm.get_force_constant_matrix()
    )
    np.testing.assert_array_equal(
        tensorial.get_eigenvalues(include_rigid_modes=True),
        anm.get_eigenvalues(include_rigid_modes=True),
    )
    assert tensorial.n_bending_terms == 0 and tensorial.twist_quartets.shape == (0, 4)
    for reference in (anm, tensorial):
        reference.calculate_contacts(cutoff=".65 nm")
        with pytest.raises(DegenerateNetworkError, match="7 zero modes"):
            reference.get_eigenvalues()
    with pytest.raises(ArgumentError, match="peptide bonds"):
        TensorialNetworkModel(
            network_pdb, bending_ratio=zero, twist_ratio="1 angstrom**2"
        )
    for ratio in (1, "1 angstrom", "-1 angstrom**2", puw.quantity([1, 2], "nm**2")):
        with pytest.raises(ArgumentError, match="squared-length"):
            TensorialNetworkModel(network_pdb, bending_ratio=ratio, twist_ratio=zero)


def test_tensorial_and_sequence_springs_respect_assigned_segments(tmp_path):
    xyz = np.random.default_rng(623).uniform(-0.3, 0.3, (10, 3))
    source = peptide_system(
        xyz,
        [(0, 1), (1, 2), (2, 3), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9)],
        group_ids=["10", "10A", "10B", "11", "12", "13", "14", "15", "10", "11"],
        chains={"A": list(range(8)), "B": [8, 9]},
    )
    model = TensorialNetworkModel(
        source,
        bending_ratio="1 angstrom**2",
        twist_ratio="2 angstrom**2",
        cutoff="all",
    )
    np.testing.assert_array_equal(model.twist_quartets, [[0, 1, 2, 3], [4, 5, 6, 7]])
    assert model.n_bending_terms == 10 * 36
    with attribution():
        response = model.perturbation_response([1], [5])
    assert model.n_zero_modes == 6
    assert "10.1002/prot.24153" in {
        item.get("doi") for item in response.attribution["references"]
    }
    tensorial = response.metadata["tensorial"]
    assert tensorial["bending_ratio"] == {"value": pytest.approx(0.01), "unit": "nm**2"}
    assert tensorial["twist_ratio"] == {"value": pytest.approx(0.02), "unit": "nm**2"}
    assert tensorial["twist_quartets"] == [[0, 1, 2, 3], [4, 5, 6, 7]]
    archive = tmp_path / "tensorial-response.npz"
    response.save(archive)
    assert PerturbationResponse.load(archive).metadata == response.metadata

    with pytest.raises(ArgumentError, match="one Cα node"):
        model.calculate_contacts(selection="all")
    np.testing.assert_array_equal(model.twist_quartets, [[0, 1, 2, 3], [4, 5, 6, 7]])
    model.calculate_contacts(selection='atom_name == "CA" and atom_index != 4')
    np.testing.assert_array_equal(model.twist_quartets, [[3, 4, 5, 6]])
    assert model.n_bending_terms == 9 * 28
    assert model.hessian_matrix is None

    gnm = GaussianNetworkModel(
        source, cutoff="all", spring=SequenceSpring(max_separation=2), pbc=False
    )
    kirchhoff = gnm.get_force_constant_matrix()
    np.testing.assert_array_equal(kirchhoff[0, [1, 2, 3]], [-10, -10, -1])
    np.testing.assert_array_equal(kirchhoff[[3, 7, 8], [4, 8, 9]], [-1, -1, -10])
    assert np.count_nonzero(gnm.get_eigenvalues() == 0) == 1


def test_tensorial_twist_rejects_an_undefined_plane_after_rotation():
    xyz = np.array([[-0.32, 0, 0], [0, 0, 0], [0.41, 0, 0], [0.14, 0.19, -0.22]])
    rotation, _ = np.linalg.qr(np.random.default_rng(451).normal(size=(3, 3)))
    source = peptide_system(xyz @ rotation, [(0, 1), (1, 2), (2, 3)])
    model = TensorialNetworkModel(
        source, bending_ratio="1 angstrom**2", twist_ratio="1 angstrom**2", cutoff="all"
    )
    with pytest.raises(InvalidSpectrumError, match="two defined bond planes"):
        model.get_force_constant_matrix()


@pytest.mark.parametrize("end", [-0.41, 0.41])
def test_linear_angles_restrain_both_transverse_directions(end):
    xyz = np.array([[-0.32, 0, 0], [0, 0, 0], [end, 0, 0], [0.14, 0.19, -0.22]])
    rotation, _ = np.linalg.qr(np.random.default_rng(451).normal(size=(3, 3)))
    xyz = xyz @ rotation
    source = system(xyz)
    weight = 0.018
    options = dict(selection="all", cutoff="all", pbc=False)
    base = AnisotropicNetworkModel(source, **options).get_force_constant_matrix()
    angular = GeneralizedAnisotropicNetworkModel(
        source, terms=[HarmonicTerm("angle", (0, 1, 2), weight)], **options
    )
    correction = angular.get_force_constant_matrix() - base
    np.testing.assert_allclose(correction, correction.T, atol=1e-14)
    assert np.linalg.eigvalsh(correction).min() > -1e-13
    assert np.linalg.matrix_rank(correction, tol=1e-12) == 2
    assert len(angular.get_eigenvalues()) == 6 and angular.n_zero_modes == 6
    for axis in np.eye(3):
        np.testing.assert_allclose(correction @ np.tile(axis, len(xyz)), 0, atol=1e-13)
        np.testing.assert_allclose(
            correction @ np.cross(axis, xyz).ravel(), 0, atol=1e-13
        )

    step = 1e-6
    reference = bond_angle(xyz[:3])
    for direction in rotation[1:]:
        moved = xyz.copy()
        moved[0] += step * direction
        numerical = weight * ((bond_angle(moved[:3]) - reference) / step) ** 2
        np.testing.assert_allclose(
            direction @ correction[:3, :3] @ direction, numerical, rtol=5e-8
        )


def test_generalized_backbone_terms_follow_assigned_peptide_segments():
    points = np.vstack((tetrahedron(), [[0.4, 0.3, 0.5], [0.7, 0.2, 0.35]]))
    source = peptide_system(
        points,
        [(0, 1), (1, 2), (2, 3), (4, 5)],
        chains={"A": [0, 1, 2, 3, 4], "B": [5]},
    )
    terms = [
        HarmonicTerm("angle", (0, 1, 2), backbone=True),
        HarmonicTerm("torsion", (0, 1, 2, 3), backbone=True),
        HarmonicTerm("curvature", (1, 2, 3), backbone=True),
    ]
    guarded = GeneralizedAnisotropicNetworkModel(source, cutoff="all", terms=terms)
    explicit = GeneralizedAnisotropicNetworkModel(
        source,
        cutoff="all",
        terms=[HarmonicTerm(term.kind, term.nodes) for term in terms],
    )
    np.testing.assert_array_equal(
        guarded.get_force_constant_matrix(), explicit.get_force_constant_matrix()
    )
    assert all(term["backbone"] for term in guarded._model_metadata()["internal_terms"])
    with pytest.raises(ArgumentError, match="assigned N-to-C peptide links"):
        GeneralizedAnisotropicNetworkModel(
            source,
            cutoff="all",
            terms=[HarmonicTerm("angle", (2, 3, 4), backbone=True)],
        )
    with pytest.raises(ArgumentError, match="one chain"):
        GeneralizedAnisotropicNetworkModel(
            source,
            cutoff="all",
            terms=[HarmonicTerm("curvature", (3, 4, 5), backbone=True)],
        )


def test_apop_adds_internal_springs_and_matches_modes(network_pdb):
    model = GaussianNetworkModel(network_pdb, cutoff="4.1 angstroms", pbc=False)
    # Ensure the reference graph is connected while the pocket endpoints are separated.
    model.calculate_contacts(cutoff="6.5 angstroms")
    first, last = 0, model.n_nodes - 1
    assert not model.contacts[first, last]
    result = scan_pockets(
        model,
        {"long": [first, last], "short": [0, 1]},
        hydrophobicity={"long": 2, "short": 1},
        reference_modes=2,
    )
    assert result.percent_shifts.shape == (2, 2)
    assert len(set(result.match_indices[0])) == 2
    np.testing.assert_allclose(result.hydrophobic_z, [1, -1])
    singleton = scan_pockets(model, {"one": [0]}, reference_modes=2)
    np.testing.assert_allclose(singleton.score, [0], atol=1e-15)


@pytest.mark.parametrize("solver", ["shift-invert", "lanczos"])
def test_sparse_apop_matches_dense_independent_mode_shifts(solver):
    coords = np.random.default_rng(108).uniform(0, 1, (48, 3))

    def spring(distances, pairs):
        return 0.6 + puw.get_value(distances, to_unit="nm") + pairs[:, 1] * 0.001

    model = GaussianNetworkModel(
        system(coords), selection="all", cutoff="0.6 nm", spring=spring, pbc=False
    )
    pockets = {"a": [3, 17, 38], "b": [0, 1, 11, 31], "c": [2, 3, 19, 27]}
    options = dict(reference_modes=5, candidate_modes=9, matching="independent")
    sparse = scan_pockets(model, pockets, sparse=True, solver=solver, **options)
    assert model._contact_matrix is None and model.kirchhoff_matrix is None
    if solver == "lanczos":
        assert sparse.parameters["solver"] == "Rust unshifted Lanczos"
        assert sparse.parameters["candidate_inverse_applications"] == 0
        refs = {item.get("doi") for item in sparse.attribution["references"]}
        assert "10.1137/S0895479898334605" in refs
        assert "10.1137/S0895479888151111" not in refs
        with pytest.raises(ArgumentError, match="sparse=True"):
            scan_pockets(model, pockets, solver="lanczos", **options)
    else:
        assert sparse.parameters["solver"] == "Faer sparse shift-invert"
    assert sparse.parameters["candidate_operator_applications"] > 0
    assert sparse.parameters["matching"] == "independent"
    dense = scan_pockets(model, pockets, **options)
    np.testing.assert_array_equal(sparse.match_indices, dense.match_indices)
    np.testing.assert_allclose(sparse.percent_shifts, dense.percent_shifts, atol=2e-8)
    np.testing.assert_allclose(sparse.score, dense.score, atol=2e-8)


def test_sparse_apop_reuses_only_the_symbolic_factor_for_the_same_pattern():
    points = np.column_stack((0.2 * np.arange(24), np.zeros((24, 2))))

    def spring(distances, pairs):
        return 2.0 + 0.1 * pairs[:, 1]

    model = GaussianNetworkModel(
        system(points), selection="all", cutoff=".29 nm", spring=spring, pbc=False
    )
    pockets = {
        "existing_left": [0, 1],
        "existing_right": [2, 3],
        "added_left": [0, 2],
        "added_right": [1, 3],
        "reordered": [3, 1],
    }
    options = dict(reference_modes=3, candidate_modes=5, pocket_spring=0.5)
    sparse = scan_pockets(model, pockets, sparse=True, **options)
    assert sparse.parameters["candidate_symbolic_reuses"] == 2
    assert sparse.parameters["candidate_inverse_applications"] > 0
    assert model.kirchhoff_matrix is None
    dense = scan_pockets(model, pockets, **options)
    np.testing.assert_array_equal(sparse.match_indices, dense.match_indices)
    np.testing.assert_allclose(sparse.percent_shifts, dense.percent_shifts, atol=3e-8)


def test_apop_compares_the_requested_pocket_structure_in_a_pdb(network_pdb, tmp_path):
    atoms = [
        line
        for line in Path(network_pdb).read_text().splitlines()
        if line.startswith("ATOM")
    ]
    translated = [
        line[:30] + f"{float(line[30:38]) + 10:8.3f}" + line[38:] for line in atoms
    ]
    source = str(tmp_path / "ensemble.pdb")
    Path(source).write_text(
        "\n".join(
            [
                "MODEL        1",
                *atoms,
                "ENDMDL",
                "MODEL        2",
                *translated,
                "ENDMDL",
                "END",
                "",
            ]
        )
    )
    model = GaussianNetworkModel(source, cutoff=".65 nm", structure_index=1, pbc=False)
    context = SimpleNamespace(structure_index=1)
    pocket = SimpleNamespace(
        molecular_system=source,
        atom_indices=[1, 3],
        topography=SimpleNamespace(input_context=context),
        local_hydrophobic_density_score=2.5,
    )
    opts = dict(reference_modes=2, candidate_modes=3, sparse=True)
    scan = scan_pockets(model, {"attached": pocket}, **opts)
    assert scan.atom_indices_for("attached") == (1, 3)
    np.testing.assert_array_equal(scan.hydrophobicity, [2.5])
    assert (
        scan.parameters["hydrophobic_descriptor"] == "local_hydrophobic_density_score"
    )
    context.structure_index = 0
    with pytest.raises(ArgumentError, match="reference structure"):
        scan_pockets(model, {"attached": pocket}, **opts)


def test_pocket_scan_reopens_with_source_atoms_and_original_attribution(
    network_pdb, tmp_path
):
    model = GaussianNetworkModel(
        network_pdb,
        selection="atom_index >= 1",
        cutoff=".65 nm",
        spring=InversePowerSpring(),
        pbc=False,
    )
    with attribution():
        scan = scan_pockets(
            model,
            {"distal": [4, 1], "local": [0, 2]},
            hydrophobicity={"distal": 1.7, "local": 0.4},
            reference_modes=2,
            candidate_modes=3,
            sparse=True,
        )
    path = tmp_path / "scan.npz"
    scan.save(path)
    with pytest.raises(FileExistsError):
        scan.save(path)
    saved = ModeShiftScan.load(path)
    assert saved.ranking == scan.ranking
    assert saved.metadata == scan.metadata
    assert saved.attribution == scan.attribution
    assert saved.parameters == scan.parameters
    assert saved.metadata["spectrum"] == "partial"
    assert saved.metadata["n_zero_modes"] == 1
    assert model.kirchhoff_matrix is None
    assert saved.atom_indices_for("distal") == (5, 2)
    with pytest.raises(ArgumentError, match="retained reference modes"):
        saved.perturbation_response("distal")
    np.testing.assert_array_equal(saved.percent_shifts, scan.percent_shifts)
    np.testing.assert_array_equal(saved.hydrophobicity, [1.7, 0.4])
    np.testing.assert_array_equal(saved.score, scan.score)

    viewer = pytest.importorskip("molsysviewer")
    from molsysviewer_elastnetmt.adapters import render_response, render_scan_target

    view = viewer.View(debug_js=True)
    view.load(network_pdb)
    assert list(render_scan_target(view, saved, target="distal").atom_indices) == [2, 5]
    assert list(render_scan_target(view, saved, target="local").atom_indices) == [1, 3]
    overlay = render_scan_target(view, saved, target="local", representation=None)
    assert overlay.representation is None
    receivers = render_response(view, scan.perturbation_response("local"))
    assert list(receivers.atom_indices) == list(range(1, 8))
    overlay = render_scan_target(view, saved, target="local", representation=None)
    assert overlay.representation is None and list(overlay.atom_indices) == [1, 3]

    moved = msm.convert(network_pdb, to_form="molsysmt.MolSys")
    msm.set(moved, coordinates=msm.get(moved, coordinates=True) + puw.quantity(".1 nm"))
    wrong_view = viewer.View(debug_js=True)
    wrong_view.load(moved)
    with pytest.raises(ArgumentError, match="geometry"):
        render_scan_target(wrong_view, saved)


@pytest.mark.parametrize("sparse", [False, True])
def test_pocket_response_uses_original_window_on_the_mapped_node_axis(
    network_pdb, tmp_path, monkeypatch, sparse
):
    from elastnetmt import _rust

    options = dict(
        selection="atom_index >= 1",
        cutoff=".65 nm",
        spring=InversePowerSpring(),
        pbc=False,
    )
    model = GaussianNetworkModel(network_pdb, **options)
    check = GaussianNetworkModel(network_pdb, **options)
    expected = check.perturbation_response([4, 1], [2, 0], n_modes=2)
    scan = scan_pockets(
        model, {"distal": [4, 1]}, reference_modes=2, candidate_modes=3, sparse=sparse
    )
    model.calculate_contacts(selection="atom_index >= 2")

    def unexpected_solve(*args, **kwargs):
        pytest.fail("a pocket response must reuse the scan reference modes")

    monkeypatch.setattr(_rust, "sparse_low_modes", unexpected_solve)
    monkeypatch.setattr(GaussianNetworkModel, "_solve", unexpected_solve)
    response = scan.perturbation_response(receivers=[2, 0])
    assert response.n_modes == scan.parameters["reference_modes"] == 2
    assert response.total_modes == 6
    assert (
        response.metadata["coordinate_digest_nm"]
        == scan.metadata["coordinate_digest_nm"]
    )
    assert response.metadata["pocket_target"] == "distal"
    np.testing.assert_array_equal(response.source_atoms, [5, 2])
    np.testing.assert_array_equal(response.receiver_atoms, [3, 1])
    np.testing.assert_allclose(response.raw, expected.raw, rtol=1e-7)
    np.testing.assert_allclose(response.matrix, expected.matrix, rtol=1e-7)
    path = tmp_path / "pocket-prs.npz"
    response.save(path)
    saved = PerturbationResponse.load(path)
    assert saved.metadata == response.metadata
    assert saved.attribution == response.attribution


def test_essa_uses_group_identity_across_chains(tmp_path):
    coords = tetrahedron() * 10
    lines = []
    for index, (x, y, z) in enumerate(coords):
        chain = "A" if index < 2 else "B"
        for number, name, offset in [(1, "CA", 0), (2, "CB", 0.5 + 0.1 * index)]:
            lines.append(
                f"ATOM  {index * 2 + number:5d} {name:^4s} ALA {chain}{index % 2 + 1:4d}    "
                f"{x + offset:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{10:6.2f}           C  \n"
            )
    path = tmp_path / "residues.pdb"
    path.write_text("".join(lines) + "END\n")
    model = GaussianNetworkModel(str(path), cutoff="all", pbc=False)
    result = scan_residues(model, [2, 0], reference_modes=2)
    assert result.targets == (2, 0)
    assert (result.mean_shift_percent > 0).all()

    pockets = {"both_chains": [0, 2, 1], "chain_b": [2], "unscored": [1, 3]}
    summary = result.aggregate_essa(pockets)
    assert summary["both_chains"] == {
        "mean_shift_percent": pytest.approx(np.mean(result.mean_shift_percent)),
        "mean_residue_z": pytest.approx(np.mean(result.score)),
        "scored_group_indices": [0, 2],
        "missing_group_indices": [1],
    }
    assert summary["chain_b"]["mean_shift_percent"] == result.mean_shift_percent[0]
    assert summary["unscored"] == {
        "mean_shift_percent": None,
        "mean_residue_z": None,
        "scored_group_indices": [],
        "missing_group_indices": [1, 3],
    }
    archive = tmp_path / "essa.npz"
    result.save(archive)
    assert ModeShiftScan.load(archive).aggregate_essa(pockets) == summary
    with pytest.raises(ArgumentError, match="distinct nonnegative group indices"):
        result.aggregate_essa({"duplicate": [0, 0]})


def test_sparse_essa_matches_dense_and_preserves_group_order(monkeypatch):
    from elastnetmt import _rust

    points = np.random.default_rng(63).uniform(0.05, 0.92, (15, 3))
    source = peptide_system(points, [])
    model = GaussianNetworkModel(
        source, cutoff=".6 nm", spring=InversePowerSpring(), pbc=False
    )
    options = dict(reference_modes=4, candidate_modes=7)

    def unexpected(*args, **kwargs):
        pytest.fail("sparse ESSA must use augmented springs without dense relaxation")

    with monkeypatch.context() as patch:
        patch.setattr(_rust, "edge_operator", unexpected)
        patch.setattr(_rust, "relax", unexpected)
        patch.setattr(_rust, "eigh", unexpected)
        result = scan_residues(model, [10, 3, 1], sparse=True, **options)
    assert model.kirchhoff_matrix is None
    assert result.targets == (10, 3, 1)
    assert result.parameters["candidate_solver"] == "Rust sparse Schur shift-invert"
    assert any(
        paper.get("doi") == "10.1016/0024-3795(68)90050-5"
        for paper in result.attribution["references"]
    )
    expected = scan_residues(model, [10, 3, 1], **options)
    np.testing.assert_array_equal(result.match_indices, expected.match_indices)
    np.testing.assert_allclose(
        result.percent_shifts, expected.percent_shifts, atol=2e-8
    )
    np.testing.assert_allclose(result.score, expected.score, atol=2e-8)


def test_sparse_anm_essa_on_181l_matches_dense():
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    model = AnisotropicNetworkModel(source, cutoff="15 angstrom", pbc=False)
    nodes = [137, 52, 125, 70]
    sparse = scan_residues(model, nodes, sparse=True, eigen_tolerance=1e-10)
    assert model.hessian_matrix is None
    assert sparse.targets == tuple(nodes)
    assert sparse.parameters["candidate_solver"] == "Rust sparse Schur shift-invert"
    dense = scan_residues(model, nodes)
    assert sparse.ranking == dense.ranking
    np.testing.assert_array_equal(sparse.match_indices, dense.match_indices)
    np.testing.assert_allclose(sparse.percent_shifts, dense.percent_shifts, atol=2e-8)


def test_sparse_anm_relaxes_a_singular_181l_environment_against_pseudoinverse():
    source = msm.convert(msm.systems["T4 lysozyme L99A"]["181l.pdb"])
    ca = msm.select(source, 'group_type == "amino acid" and atom_name == "CA"')
    extra = msm.select(
        source,
        '(group_id == "35" and atom_name == "NZ") or (group_id == "25" and atom_name == "CB")',
    )
    assert len(extra) == 2
    selection = np.union1d(ca, extra)
    model = AnisotropicNetworkModel(
        msm.extract(source, selection=selection),
        selection="all",
        cutoff="8 angstrom",
        pbc=False,
    )
    nodes = np.flatnonzero(np.isin(selection, ca))[::-1]
    environment_nodes = np.flatnonzero(np.isin(selection, extra))
    sparse = model.get_relaxed_modes(nodes, 10, eigen_tolerance=1e-10)
    assert model.hessian_matrix is None
    assert sparse.diagnostics.environment_nullity == 1
    assert sparse.n_zero_modes == 6

    matrix = model.get_force_constant_matrix()
    retained = (3 * nodes[:, None] + np.arange(3)).ravel()
    environment = (3 * environment_nodes[:, None] + np.arange(3)).ravel()
    cross = matrix[np.ix_(retained, environment)]
    correction = (
        cross
        @ np.linalg.pinv(matrix[np.ix_(environment, environment)], hermitian=True)
        @ cross.T
    )
    assert np.linalg.norm(correction, 2) > 1.0
    w, vectors = np.linalg.eigh(matrix[np.ix_(retained, retained)] - correction)
    np.testing.assert_allclose(sparse.get_eigenvalues(), w[6:16], atol=1e-10)
    fluctuations = (
        np.sum(vectors[:, 6:16] ** 2 / w[6:16], axis=1).reshape(-1, 3).sum(axis=1)
    )
    np.testing.assert_allclose(sparse.get_fluctuations(), fluctuations, atol=3e-9)


def test_sparse_essa_credits_a_projected_environment_after_a_cholesky_candidate(
    monkeypatch,
):
    from elastnetmt import _rust

    source = msm.convert(msm.systems["T4 lysozyme L99A"]["181l.pdb"])
    ca = msm.select(source, 'group_type == "amino acid" and atom_name == "CA"')
    nz = msm.select(source, 'group_id == "35" and atom_name == "NZ"')[0]

    def spring(distances, pairs):
        weaken = (pairs == nz).any(axis=1) & (~np.isin(pairs, ca)).all(axis=1)
        return np.where(weaken, 0.0, 1.0)

    model = AnisotropicNetworkModel(
        source, cutoff="8 angstrom", pbc=False, spring=spring
    )
    solve = _rust.sparse_schur_modes
    environ = []

    def observed(*args, **kwargs):
        result = solve(*args, **kwargs)
        environ.append(result["environment_solver"])
        return result

    monkeypatch.setattr(_rust, "sparse_schur_modes", observed)
    nodes = 'group_id in ["25", "35"]'
    with attribution():
        sparse = scan_residues(model, nodes, sparse=True)
    assert environ == ["cholesky", "positive-eigenspace"]
    assert any(
        paper.get("doi") == "10.1137/0126013"
        for paper in sparse.attribution["references"]
    )
    dense = scan_residues(model, nodes)
    np.testing.assert_allclose(sparse.percent_shifts, dense.percent_shifts, atol=2e-8)


def test_essa2_aligns_prepared_rotamers_with_repeated_residue_ids():
    source = peptide_system(
        tetrahedron(),
        [],
        group_ids=["1", "2", "1", "2"],
        chains={"A": [0, 1], "B": [2, 3]},
    )
    cutoff = 0.43
    n_modes = 2
    reference = GaussianNetworkModel(source, cutoff="0.43 nm", pbc=False)
    retained = np.asarray(msm.select(source, 'atom_name == "CA"'))
    xyz = puw.get_value(
        msm.get(source, element="atom", coordinates=True), to_unit="nm"
    )[0]

    def laplacian(coords):
        distances = np.linalg.norm(coords[:, None] - coords[None], axis=-1)
        adjacency = (distances <= cutoff) & (distances > 0)
        return np.diag(adjacency.sum(axis=1)) - adjacency

    def fluctuations(operator):
        values, vectors = np.linalg.eigh(operator)
        return (vectors[:, 1 : n_modes + 1] ** 2 / values[1 : n_modes + 1]).sum(axis=1)

    targets = {("A", "1"): 0, ("B", "1"): 2}
    variants = {}
    expected = []
    for target, group in targets.items():
        extra = msm.select(source, f'group_index == {group} and atom_name != "CA"')
        keep = np.union1d(retained, extra)
        candidate_system = msm.extract(source, selection=keep)
        atom_map = np.full(len(xyz), -1, dtype=int)
        atom_map[keep] = np.arange(len(keep))
        mapping = {
            "schema": "molsysmt.atom_map@1",
            "n_source_atoms": len(xyz),
            "n_output_atoms": len(keep),
            "source_to_output_atom_indices": atom_map,
            "output_to_source_atom_indices": keep,
        }
        selected, environment = atom_map[retained], atom_map[extra]
        profiles = []
        variants[target] = []
        for shift in (0.0, 0.08) if group == 0 else (0.0,):
            coords = xyz[keep].copy()
            coords[environment, 1] += shift
            msm.set(
                candidate_system,
                element="atom",
                coordinates=puw.quantity(coords[None], "nm"),
            )
            augmented = GaussianNetworkModel(
                candidate_system, selection="all", cutoff="0.43 nm", pbc=False
            )
            candidate = augmented.reduce(selected[::-1])
            variants[target].append((candidate, mapping))
            operator = laplacian(coords)
            core = operator[np.ix_(selected, selected)]
            coupling = operator[np.ix_(selected, environment)]
            relaxed = core - coupling @ np.linalg.solve(
                operator[np.ix_(environment, environment)], coupling.T
            )
            profiles.append(fluctuations(relaxed))
        expected.append(np.mean(profiles, axis=0))

    result = scan_rotamers(reference, variants, n_modes=n_modes)
    baseline = fluctuations(laplacian(xyz[retained]))
    expected_changes = (baseline - expected).mean(axis=1)
    assert result.targets == tuple(targets)
    assert result.rotamer_counts == (2, 1)
    assert result.n_modes == n_modes
    np.testing.assert_array_equal(result.atom_indices, retained)
    np.testing.assert_allclose(result.reference_fluctuations, baseline, atol=1e-13)
    np.testing.assert_allclose(result.mean_fluctuations, expected, atol=1e-13)
    np.testing.assert_allclose(result.mean_changes, expected_changes, atol=1e-13)
    np.testing.assert_allclose(
        result.scores,
        (expected_changes - expected_changes.mean()) / expected_changes.std(),
        atol=1e-13,
    )
    unperturbed = scan_rotamers(reference, {("A", "1"): [reference]}, n_modes=n_modes)
    np.testing.assert_array_equal(unperturbed.scores, [0])
    unmapped, _ = variants[("A", "1")][0]
    with pytest.raises(ArgumentError):
        scan_rotamers(reference, {("A", "1"): [unmapped]}, n_modes=n_modes)


def test_real_ackredit_reuses_bibliography_in_each_response():
    ackredit = pytest.importorskip("ackredit")
    model = GaussianNetworkModel(system(tetrahedron()), selection="all", cutoff="all")
    with ackredit.session("network workflow"), attribution():
        first = model.perturbation_response([0])
        second = model.perturbation_response([1])
        for response in (first, second):
            payload = response.attribution["ackredit"]
            assert payload["schema"] == "ackredit.attribution@1"
            assert len(payload["items"]) == 2
        assert len(ackredit.get_attribution().to_dict()["items"]) == 2


@pytest.mark.skipif(
    not hasattr(msm.pbc, "get_crystal_neighbors"),
    reason="MolSysMT lacks crystal neighbors",
)
@pytest.mark.parametrize(
    "shell,copies,sites,contacts", [(1, 5, 138, 794), (2, 6, 144, 816)]
)
def test_crystal_environment_181l_maps_copies_and_adds_fixed_contacts(
    shell, copies, sites, contacts, tmp_path
):
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    model = GaussianNetworkModel(source, cutoff="12 angstrom", pbc=False)
    isolated = model.get_force_constant_matrix()
    result = crystal_environment(model, lattice_shell=shell)
    mapping = result.crystal
    assert mapping["lattice_shell"] == shell
    assert mapping["structure_index"] == 0
    assert mapping["source_atom_indices"] == model.atom_indices.tolist()
    assert len(mapping["copies"]) == copies
    assert len(result.environment_atom_indices) == sites
    assert result.last_attribution["operation"] == "crystal_environment"
    archive = tmp_path / "crystal-response.npz"
    result.perturbation_response(sources=[0]).save(archive)
    assert PerturbationResponse.load(archive).metadata["crystal"] == mapping
    records = msm.pbc.get_crystal_neighbors(
        source, "12 angstrom", selection='atom_name == "CA"', lattice_shell=shell
    )
    coordinates = puw.get_value(
        msm.get(result.molecular_system, coordinates=True), to_unit="nm"
    )[0]
    mapped = []
    for copy, record in zip(mapping["copies"], records, strict=True):
        assert copy["operation_id"] == record["operation_id"]
        assert copy["lattice_shift"] == list(record["lattice_shift"])
        np.testing.assert_array_equal(
            copy["source_atom_indices"], record["atom_indices"]
        )
        mapped.extend(copy["environment_atom_indices"])
        np.testing.assert_allclose(
            coordinates[copy["environment_atom_indices"]],
            puw.get_value(record["coordinates"], to_unit="nm"),
            atol=1e-12,
            rtol=0,
        )
    np.testing.assert_array_equal(mapped, result.environment_atom_indices)
    xyz = coordinates[result.atom_indices]
    distances = np.linalg.norm(xyz[:, None] - coordinates[mapped], axis=2)
    per_node = (distances <= 1.2).sum(axis=1)
    assert per_node.sum() == contacts
    np.testing.assert_array_equal(result.operator, isolated + np.diag(per_node))
    np.testing.assert_array_equal(model.get_force_constant_matrix(), isolated)


@pytest.mark.skipif(
    not hasattr(msm.pbc, "get_crystal_neighbors"),
    reason="MolSysMT lacks crystal neighbors",
)
def test_crystal_environment_preserves_anm_geometry_and_rejects_stale_nodes():
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    model = AnisotropicNetworkModel(source, cutoff="12 angstrom", pbc=False)
    result = crystal_environment(model, retain_environment=True)
    xyz = puw.get_value(
        msm.get(result.molecular_system, coordinates=True), to_unit="nm"
    )[0]
    vectors = xyz[result.environment_atom_indices] - xyz[result.atom_indices, None]
    lengths = np.linalg.norm(vectors, axis=2)
    unit = vectors / lengths[:, :, None]
    unit[lengths > 1.2] = 0
    isolated = model.get_force_constant_matrix()
    expected = isolated.copy()
    for node, directions in enumerate(unit):
        block = slice(3 * node, 3 * node + 3)
        expected[block, block] += directions.T @ directions
    np.testing.assert_allclose(result.operator, expected, atol=1e-12, rtol=0)
    relaxed = crystal_environment(model, environment_motion="relaxed")
    assert relaxed.crystal == result.crystal
    for operator, relative_change in (
        (relaxed.operator, 0.23821),
        (result.operator, 0.28500),
    ):
        change = np.linalg.norm(operator - isolated) / np.linalg.norm(isolated)
        assert change == pytest.approx(relative_change, abs=5e-6)
    for difference in (relaxed.operator - isolated, result.operator - relaxed.operator):
        assert np.linalg.eigvalsh(difference)[0] >= -1e-12
    positions = msm.get(model.molecular_system, coordinates=True)
    msm.set(model.molecular_system, coordinates=positions + puw.quantity(0.1, "nm"))
    with pytest.raises(ArgumentError, match="unchanged node coordinates"):
        crystal_environment(model)


def test_crystal_environment_requires_isolated_finite_model_and_provider(monkeypatch):
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    with pytest.raises(ArgumentError, match="lattice_shell"):
        crystal_environment(None, lattice_shell=-1)
    with pytest.raises(ArgumentError, match="isolated"):
        crystal_environment(GaussianNetworkModel(source, pbc=True))
    with pytest.raises(ArgumentError, match="finite cutoff"):
        crystal_environment(GaussianNetworkModel(source, cutoff="all", pbc=False))
    finite = GaussianNetworkModel(source, cutoff="1 angstrom", pbc=False)
    if hasattr(msm.pbc, "get_crystal_neighbors"):
        with pytest.raises(ArgumentError, match="at least one crystal contact"):
            crystal_environment(finite, lattice_shell=0)
        with pytest.raises(ArgumentError, match="PDB source"):
            crystal_environment(
                GaussianNetworkModel(finite.molecular_system, pbc=False)
            )
    monkeypatch.delattr(msm.pbc, "get_crystal_neighbors", raising=False)
    with pytest.raises(ArgumentError, match="get_crystal_neighbors"):
        crystal_environment(finite)


def test_membrane_variants_and_explicit_environment():
    from elastnetmt import ImplicitMembraneANM, explicit_environment

    xyz = tetrahedron()
    source = system(xyz)
    conventional = AnisotropicNetworkModel(source, selection="all", cutoff="all")
    both = puw.quantity([-1, 1], "nm")
    unit = ImplicitMembraneANM(
        source, slab=both, scale=1, selection="all", cutoff="all"
    )
    scaled = ImplicitMembraneANM(
        source, slab=both, scale=4, selection="all", cutoff="all"
    )
    np.testing.assert_allclose(
        unit.get_force_constant_matrix(),
        conventional.get_force_constant_matrix(),
        atol=1e-14,
    )
    hessian = scaled.get_force_constant_matrix()
    assert hessian[0, 3] == pytest.approx(-4)
    assert np.linalg.eigvalsh(hessian).min() >= -1e-12
    assert np.all(scaled.get_eigenvalues() > 0)
    gnm = GaussianNetworkModel(source, selection="all", cutoff="all")
    relaxed = explicit_environment(gnm, system([[0.25, 0.24, 0.22]]))
    expected = GaussianNetworkModel(
        system(np.vstack([xyz, [0.25, 0.24, 0.22]])), selection="all", cutoff="all"
    )
    np.testing.assert_allclose(
        relaxed.get_force_constant_matrix(), expected.reduce(list(range(4))).operator
    )


@pytest.mark.parametrize(
    "factory,components,zero_modes",
    [(GaussianNetworkModel, 1, 1), (AnisotropicNetworkModel, 3, 6)],
)
def test_explicit_environment_matches_least_squares_energy(
    factory, components, zero_modes
):
    from elastnetmt import explicit_environment

    xyz = tetrahedron()
    environment = np.array([[0.25, 0.24, 0.22], [0.31, 0.37, 0.28], [0.5, 0.16, 0.36]])
    spring = 1.3
    source = factory(
        system(xyz), selection="all", cutoff="all", pbc=False, spring=spring
    )
    result = explicit_environment(source, system(environment))
    environment_fixed = explicit_environment(
        source,
        system(environment),
        environment_motion="fixed",
        masses=np.arange(1.0, len(xyz) + len(environment) + 1),
        retain_environment=True,
    )

    full = np.vstack((xyz, environment))
    i, j = np.triu_indices(len(full), 1)
    identity = np.eye(len(full))
    incidence = identity[i] - identity[j]
    jacobian = incidence
    if components == 3:
        directions = full[i] - full[j]
        directions /= np.linalg.norm(directions, axis=1, keepdims=True)
        jacobian = (incidence[:, :, None] * directions[:, None, :]).reshape(len(i), -1)
    retained = len(xyz) * components
    protein, surrounding = jacobian[:, :retained], jacobian[:, retained:]
    minimum = (
        protein - surrounding @ np.linalg.lstsq(surrounding, protein, rcond=None)[0]
    )
    expected = spring * (minimum.T @ minimum)
    fixed = spring * (protein.T @ protein)
    isolated = source.get_force_constant_matrix()
    np.testing.assert_allclose(
        isolated, spring * (protein[j < len(xyz)].T @ protein[j < len(xyz)]), atol=2e-13
    )
    assert np.linalg.eigvalsh(fixed - expected).min() >= -2e-13
    assert np.linalg.eigvalsh(expected - isolated).min() >= -2e-13
    np.testing.assert_allclose(
        environment_fixed.get_force_constant_matrix(), fixed, atol=2e-13
    )
    np.testing.assert_array_equal(
        environment_fixed.mass_matrix,
        np.diag(np.repeat(np.arange(1.0, len(xyz) + 1), components)),
    )
    np.testing.assert_array_equal(
        environment_fixed._lift_environment(np.ones((2, len(xyz), components))),
        np.zeros((2, len(environment), components)),
    )
    assert np.all(environment_fixed.get_eigenvalues(include_null_modes=True) > 0)
    assert (
        environment_fixed._model_metadata()["relaxation"]["environment_motion"]
        == "fixed"
    )

    np.testing.assert_array_equal(result.atom_indices, np.arange(len(xyz)))
    np.testing.assert_allclose(result.get_force_constant_matrix(), expected, atol=2e-13)
    eigenvalues = result.get_eigenvalues(include_null_modes=True)
    assert np.count_nonzero(eigenvalues == 0) == zero_modes
    np.testing.assert_allclose(eigenvalues, np.linalg.eigvalsh(expected), atol=2e-13)


def test_explicit_environment_uses_radii_for_new_atom_types():
    from elastnetmt import TypedRadiusSpring, explicit_environment

    protein = peptide_system(tetrahedron(), [])
    spring = TypedRadiusSpring({"P": "0.7 nm"}, default_radius="0.2 nm")
    source = GaussianNetworkModel(
        protein, cutoff=spring.candidate_cutoff, pbc=False, spring=spring
    )
    builder = msm.MolSysBuilder()
    builder.add_atom(atom_name="P", atom_type="P")
    phosphate = builder.build()
    phosphate.structures = Structures(
        coordinates=puw.quantity([[[0.0, 0.0, 0.75]]], "nm")
    )
    surroundings = explicit_environment(source, phosphate, environment_motion="fixed")
    difference = (
        surroundings.get_force_constant_matrix() - source.get_force_constant_matrix()
    )
    assert difference[0, 0] == pytest.approx(1.0)


@pytest.mark.parametrize(
    "factory,components",
    [(GaussianNetworkModel, 1), (AnisotropicNetworkModel, 3)],
)
def test_explicit_environment_preserves_source_secondary_structure(
    partial_peptide,
    factory,
    components,
):
    from elastnetmt import explicit_environment

    source, selection = partial_peptide
    spring = SecondaryStructureSpring(
        assignments=["H"] * 5,
        base_scale=1.7,
        helix_factor=4,
        peptide_factor=7,
        helix_distance="0.33 nm",
    )
    model = factory(source, selection=selection, spring=spring, cutoff="all", pbc=False)
    surroundings = np.array([[0.25, 0.24, 0.22], [0.31, 0.37, 0.28], [0.5, 0.16, 0.36]])
    environment = peptide_system(
        surroundings,
        [(0, 1), (1, 2)],
        group_ids=["10", "11", "12"],
        chains={"A": [0, 1, 2]},
    )
    masses = np.arange(1, 8, dtype=float)
    reduced = explicit_environment(
        model,
        environment,
        environment_selection='atom_name == "CA"',
        masses=puw.quantity(masses, "dalton"),
    )

    coordinates = np.vstack((tetrahedron(), surroundings))
    a, b = np.triu_indices(len(coordinates), 1)
    incidence = np.eye(len(coordinates))[a] - np.eye(len(coordinates))[b]
    jacobian = incidence
    if components == 3:
        delta = coordinates[a] - coordinates[b]
        direction = delta / np.linalg.norm(delta, axis=1)[:, None]
        jacobian = (incidence[:, :, None] * direction[:, None, :]).reshape(len(a), -1)
    weights = np.full(len(a), 1.7)
    weights[(a == 0) & (b == 1)] *= 4  # Helix crosses the unselected group.
    weights[(a == 1) & (b == 2)] *= 7  # Explicit peptide bond in the source.
    weighted = jacobian * np.sqrt(weights)[:, None]
    retained = 4 * components
    protein, surrounding = weighted[:, :retained], weighted[:, retained:]
    response = np.linalg.lstsq(surrounding, protein, rcond=None)[0]
    minimum = protein - surrounding @ response
    np.testing.assert_allclose(
        reduced.get_force_constant_matrix(), minimum.T @ minimum, atol=3e-13
    )
    dof_masses = np.repeat(masses, components)
    expected_mass = np.diag(dof_masses[:retained]) + response.T @ (
        dof_masses[retained:, None] * response
    )
    np.testing.assert_allclose(reduced.mass_matrix, expected_mass, atol=3e-13)
    np.testing.assert_array_equal(reduced.atom_indices, np.arange(4))
    np.testing.assert_allclose(
        puw.get_value(
            msm.get(reduced.molecular_system, coordinates=True), to_unit="nm"
        )[0],
        coordinates,
    )
    assert reduced.spring_parameters["source_topology"] == {
        "structure_index": 0,
        "atom_indices": model.atom_indices.tolist() + [None] * 3,
        "spring_group_indices": [0, 2, 3, 4, None, None, None],
    }
    assert reduced.spring_parameters["dssp_codes"] == ["H"] * 5


def test_multi_atom_rigid_blocks_span_the_internal_distance_constraints():
    xyz = np.random.default_rng(821).uniform(-0.4, 0.4, (9, 3))
    model = AnisotropicNetworkModel(
        system(xyz), selection="all", cutoff="all", pbc=False
    )
    blocks = {"first": [0, 2, 4, 5], "second": [1, 3, 6, 8], "single": [7]}
    result = rigid_blocks(model, blocks)
    constraints = []
    for members in blocks.values():
        for i, j in zip(*np.triu_indices(len(members), 1), strict=True):
            a, b = members[i], members[j]
            row = np.zeros_like(xyz)
            row[a], row[b] = xyz[a] - xyz[b], xyz[b] - xyz[a]
            constraints.append(row.ravel())
    constraints = np.stack(constraints)
    _, singular, axes = np.linalg.svd(constraints, full_matrices=True)
    allowed = axes[np.count_nonzero(singular > 1e-12) :].T
    projector = allowed @ allowed.T
    np.testing.assert_allclose(result.basis @ result.basis.T, projector, atol=1e-13)
    full = model.get_force_constant_matrix()
    reduced = result.get_force_constant_matrix()
    np.testing.assert_allclose(
        result.basis @ reduced @ result.basis.T,
        projector @ full @ projector,
        atol=1e-13,
    )
    assert np.count_nonzero(result.get_eigenvalues(include_null_modes=True) == 0) == 6


def test_adaptive_path_and_seeded_sampling_preserve_the_full_node_axis():
    from elastnetmt import adaptive_anm, compare_modes, sample_conformations

    xyz = tetrahedron()
    target = xyz.copy()
    target[3, 2] += 0.065
    model = AnisotropicNetworkModel(system(xyz), selection="all", cutoff="all")
    path = adaptive_anm(
        model,
        system(target),
        target_selection="all",
        n_modes=6,
        step_size=".015 nm",
        tolerance=".002 nm",
        max_steps=30,
    )
    rmsd = puw.get_value(path.rmsd_to_target, to_unit="nm")
    assert path.converged and len(rmsd) > 2
    assert np.all(np.diff(rmsd) < 0)
    assert msm.get(path.molecular_system, n_structures=True) == len(rmsd)
    result = compare_modes(model, model, n_modes=3)
    np.testing.assert_allclose(result.principal_cosines, 1, atol=1e-14)
    kwargs = dict(
        generations=2,
        samples_per_parent=2,
        max_parents=4,
        cluster_radius=".0001 nm",
        amplitude=".02 nm",
        seed=52,
    )
    one = sample_conformations(model, **kwargs)
    two = sample_conformations(model, **kwargs)
    np.testing.assert_array_equal(one.parents, two.parents)
    assert set(one.parents[one.generations == 2]) == {1, 2}
    np.testing.assert_array_equal(
        puw.get_value(msm.get(one.molecular_system, coordinates=True), to_unit="nm"),
        puw.get_value(msm.get(two.molecular_system, coordinates=True), to_unit="nm"),
    )


def test_mode_comparison_archive_retains_both_models_and_the_ordered_atom_map(tmp_path):
    from elastnetmt import ModeComparison, compare_modes

    xyz = tetrahedron()
    model = AnisotropicNetworkModel(system(xyz), selection="all", cutoff="all")
    member = AnisotropicNetworkModel(
        system(xyz[[3, 2, 1, 0]]), selection="all", cutoff="8 angstrom"
    )
    with puw.context(standard_units=["angstroms", "ps", "kJ/mol"]):
        result = compare_modes(
            model, member, nodes=[3, 0, 1, 2], other_nodes=[0, 3, 2, 1], n_modes=3
        )
        path = tmp_path / "mode-comparison.npz"
        result.save(path)
        restored = ModeComparison.load(path)
    np.testing.assert_array_equal(restored.first_atoms, [3, 0, 1, 2])
    np.testing.assert_array_equal(restored.second_atoms, [0, 3, 2, 1])
    np.testing.assert_array_equal(restored.overlaps, result.overlaps)
    np.testing.assert_array_equal(restored.principal_cosines, result.principal_cosines)
    assert restored.rmsip == result.rmsip
    assert restored.parameters == result.parameters
    assert restored.parameters["reference"]["model"]["cutoff"] == {"kind": "all_pairs"}
    assert restored.parameters["member"]["model"]["cutoff"]["unit"] == "nm"
    assert restored.parameters["reference"]["n_modes"] == 3
    assert restored.attribution == result.attribution


@pytest.mark.parametrize(
    ("max_steps", "reason"), [(1, "maximum_steps"), (30, "converged")]
)
def test_adaptive_path_archive_preserves_molecular_axes_and_rmsd(
    tmp_path, max_steps, reason
):
    from elastnetmt import adaptive_anm

    xyz = tetrahedron()
    source_xyz = np.vstack([xyz, [0.1, 0.1, 0.1]])
    source = system(source_xyz)
    msm.append_structures(
        source, puw.quantity([source_xyz + 0.25], "nm"), in_place=True
    )
    model = AnisotropicNetworkModel(
        source, selection="atom_index < 4", structure_index=1, cutoff="all", pbc=False
    )
    target_xyz = xyz.copy()
    target_xyz[3, 2] += 0.065
    target = system(np.vstack([[1, 1, 1], xyz]))
    msm.append_structures(
        target, puw.quantity([np.vstack([[1, 1, 1], target_xyz])], "nm"), in_place=True
    )
    result = adaptive_anm(
        model,
        target,
        target_selection=[1, 2, 3, 4],
        target_structure_index=1,
        n_modes=6,
        step_size=".015 nm",
        tolerance=".002 nm",
        max_steps=max_steps,
    )
    archive = tmp_path / "adaptive-path.npz"
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        result.save(archive)
        restored = ConformationalPath.load(archive)
    assert restored.reason == result.reason == reason
    assert restored.converged == (reason == "converged")
    assert restored.parameters == result.parameters
    assert restored.attribution == result.attribution
    assert restored.parameters["source_structure_index"] == 1
    assert restored.parameters["target_structure_index"] == 1
    np.testing.assert_array_equal(restored.source_atoms, [0, 1, 2, 3])
    np.testing.assert_array_equal(restored.target_atoms, [1, 2, 3, 4])
    np.testing.assert_array_equal(restored.structure_indices, result.structure_indices)

    path_xyz = puw.get_value(
        msm.get(restored.molecular_system, coordinates=True), to_unit="nm"
    )
    aligned = puw.get_value(restored.aligned_target_coordinates, to_unit="nm")
    rmsd = puw.get_value(restored.rmsd_to_target, to_unit="nm")
    np.testing.assert_allclose(
        path_xyz,
        puw.get_value(msm.get(result.molecular_system, coordinates=True), to_unit="nm"),
        atol=1e-14,
    )
    np.testing.assert_allclose(
        rmsd, np.sqrt(np.mean(np.sum((path_xyz - aligned) ** 2, axis=-1), axis=1))
    )
    with pytest.raises(FileExistsError):
        result.save(archive)

    if not restored.converged:
        return
    with np.load(archive, allow_pickle=False) as file:
        arrays = dict(file)
    data = json.loads(arrays.pop("metadata").item())
    field = "conformational_path.rmsd_to_target"
    bad = tmp_path / "tampered.npz"
    data["rmsd_to_target"] = QuantityRecord.from_quantity(
        puw.quantity(rmsd + 0.01, "nm"), field=field, unit="nm"
    ).to_dict()
    np.savez(bad, metadata=json.dumps(data), **arrays)
    with pytest.raises(ArgumentError, match="consistent with the coordinates"):
        ConformationalPath.load(bad)
    data["rmsd_to_target"] = QuantityRecord.from_quantity(
        puw.quantity(rmsd, "ps"), field=field, unit="ps"
    ).to_dict()
    np.savez(bad, metadata=json.dumps(data), **arrays)
    with pytest.raises(RecordError):
        ConformationalPath.load(bad)


@pytest.mark.parametrize(
    ("strategy", "sides"),
    [("alternating", [0, 1, 0, 1, 0, 1]), ("both_ways", [0, 0, 0, 1, 1, 1])],
)
def test_bidirectional_adaptive_paths_rebuild_both_branches(tmp_path, strategy, sides):
    from elastnetmt import adaptive_anm

    xyz = tetrahedron()
    endpoint = xyz.copy()
    endpoint[1, 0] += 0.14
    endpoint[3, 2] += 0.10
    # Explicit correspondence from nodes in the source to a reordered target.
    target_order = [2, 0, 3, 1]
    target_axis = np.argsort(target_order)
    model = AnisotropicNetworkModel(system(xyz), selection="all", cutoff="all")
    target = system(endpoint[target_order])
    path = adaptive_anm(
        model,
        target,
        strategy=strategy,
        target_selection=target_axis,
        max_steps=6,
        n_modes=6,
        step_size="0.005 nm",
        tolerance="0.002 nm",
    )
    assert path.reason == "maximum_steps" and not path.converged
    assert path.join_structure_index == 4
    assert path.parameters["branch_attempts"] == [[side, "accepted"] for side in sides]
    assert path.parameters["spectral_solves"] == 6

    archive = tmp_path / "bidirectional.npz"
    path.save(archive)
    with puw.context(standard_units=["angstroms", "ps", "radians", "kJ/mol"]):
        loaded = ConformationalPath.load(archive)
    coords = puw.get_value(
        msm.get(loaded.molecular_system, coordinates=True), to_unit="nm"
    )
    gaps = puw.get_value(loaded.rmsd_between_branches, to_unit="nm")
    recorded_target = puw.get_value(loaded.aligned_target_coordinates, to_unit="nm")
    np.testing.assert_array_equal(loaded.target_atoms, target_axis)
    np.testing.assert_array_equal(coords[0], xyz)
    np.testing.assert_array_equal(coords[-1], recorded_target)
    np.testing.assert_allclose(pdist(recorded_target), pdist(endpoint), atol=1e-13)
    assert np.all(np.diff(gaps) < 0)
    assert puw.get_value(loaded.join_rmsd, to_unit="nm") > 0.005
    assert loaded.attribution == path.attribution
    assert {"doi:10.1371/journal.pcbi.1000360", "ref:prody:adaptive:cfbbacc6"} <= {
        entry["id"] for entry in loaded.attribution["references"]
    }
    with np.load(archive, allow_pickle=False) as file:
        arrays = dict(file)
    metadata = json.loads(arrays.pop("metadata").item())
    metadata["parameters"]["branch_attempts"][0][0] = 1
    tampered = tmp_path / "branch-order.npz"
    np.savez(tampered, metadata=json.dumps(metadata), **arrays)
    with pytest.raises(ArgumentError, match="recorded order and outcomes"):
        ConformationalPath.load(tampered)


def test_sparse_conformational_workflows_on_181l(monkeypatch):
    from elastnetmt import adaptive_anm, sample_conformations

    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    model = AnisotropicNetworkModel(source, cutoff="8 angstrom", pbc=False)
    n_modes = 5
    reference_modes = model.get_modes()[:n_modes].reshape(n_modes, -1)
    sparse_modes = model.get_low_modes(n_modes).get_modes().reshape(n_modes, -1)
    np.testing.assert_allclose(
        np.linalg.svd(reference_modes @ sparse_modes.T, compute_uv=False),
        1,
        atol=1e-12,
    )

    def coordinates(molecular_system):
        return puw.get_value(msm.get(molecular_system, coordinates=True), to_unit="nm")

    source_coordinates = coordinates(model.molecular_system).copy()
    initial = source_coordinates[0, model.atom_indices]
    soft_mode = reference_modes[0]
    direction = np.sign(soft_mode[np.argmax(np.abs(soft_mode))])
    endpoint = system(
        initial + direction * 0.036 * np.sqrt(model.n_nodes) * soft_mode.reshape(-1, 3)
    )
    path_options = dict(
        target_selection="all",
        n_modes=n_modes,
        step_size="0.10 angstrom",
        tolerance="0.008 angstrom",
        max_steps=6,
    )
    dense = adaptive_anm(model, endpoint, **path_options)

    def reject_dense(self):
        pytest.fail("Sparse reassembly invoked a complete eigendecomposition.")

    monkeypatch.setattr(AnisotropicNetworkModel, "_solve", reject_dense)
    path = adaptive_anm(model, endpoint, sparse=True, **path_options)
    rmsd = puw.get_value(path.rmsd_to_target, to_unit="nm")
    assert dense.converged and path.converged
    assert np.all(np.diff(rmsd) < 0)
    np.testing.assert_allclose(
        rmsd, puw.get_value(dense.rmsd_to_target, to_unit="nm"), atol=1e-12
    )
    np.testing.assert_allclose(
        coordinates(path.molecular_system),
        coordinates(dense.molecular_system),
        atol=1e-12,
    )
    np.testing.assert_array_equal(path.source_atoms, model.atom_indices)
    assert path.parameters["spectral_solves"] == len(rmsd) - 1 == 4

    options = dict(
        sparse=True,
        n_modes=n_modes,
        generations=2,
        samples_per_parent=2,
        max_parents=2,
        cluster_radius=".001 nm",
        amplitude=".02 nm",
        seed=52,
    )
    one = sample_conformations(model, **options)
    two = sample_conformations(model, **options)
    xyz = coordinates(one.molecular_system)
    np.testing.assert_array_equal(one.atom_indices, model.atom_indices)
    np.testing.assert_array_equal(one.generations, [0, 1, 1, 2, 2])
    np.testing.assert_array_equal(one.parents, two.parents)
    np.testing.assert_array_equal(xyz, coordinates(two.molecular_system))
    displacement = xyz[1:] - xyz[one.parents[1:]]
    np.testing.assert_allclose(
        np.sqrt(np.mean(np.sum(displacement**2, axis=-1), axis=-1)), 0.02, atol=1e-13
    )
    assert one.parameters["spectral_solves"] == 3
    for result in (one, path):
        assert result.parameters["spectral_solver"] == "Faer sparse shift-invert"
        assert result.parameters["factor_orderings"]
        assert "10.1007/BF02219773" in {
            ref.get("doi") for ref in result.attribution["references"]
        }

    unchanged = adaptive_anm(model, system(initial), sparse=True, **path_options)
    assert unchanged.converged
    assert unchanged.parameters["spectral_solves"] == 0
    assert unchanged.parameters["spectral_solver"] is None
    assert "10.1007/BF02219773" not in {
        ref.get("doi") for ref in unchanged.attribution["references"]
    }
    np.testing.assert_array_equal(
        coordinates(model.molecular_system), source_coordinates
    )


def test_sparse_conformational_sampling_validates_its_window_and_budget():
    from elastnetmt import sample_conformations

    points = np.random.default_rng(82).uniform(0, 0.5, (40, 3))
    model = AnisotropicNetworkModel(
        system(points), selection="all", cutoff="0.5 nm", pbc=False
    )
    with pytest.raises(ArgumentError, match="positive number of modes"):
        sample_conformations(model, sparse=True, n_modes="all")
    with pytest.raises(InvalidSpectrumError):
        sample_conformations(model, sparse=True, max_iterations=1)


@pytest.mark.parametrize(
    "spring",
    [
        SecondaryStructureSpring(assignments=["H"] * 5, helix_distance="0.33 nm"),
        SequenceSpring(max_separation=2),
    ],
    ids=["secondary_structure", "peptide_path"],
)
def test_conformational_reassembly_keeps_the_source_peptide_graph(
    partial_peptide,
    spring,
    monkeypatch,
):
    from elastnetmt import adaptive_anm, dynamics, sample_conformations

    source, selection = partial_peptide
    coordinates = msm.get(source, coordinates=True)
    msm.append_structures(source, coordinates + puw.quantity("0.11 nm"), in_place=True)
    model = AnisotropicNetworkModel(
        source,
        selection=selection,
        structure_index=1,
        cutoff="all",
        pbc=False,
        spring=spring,
    )
    reference_coordinates = puw.get_value(
        msm.get(model.molecular_system, selection=model.atom_indices, coordinates=True)[
            0
        ],
        to_unit="nm",
    )
    observed_weights = []
    solve = dynamics._mode_columns

    def compare_with_full_model(rebuilt, n_modes, **options):
        moved = msm.extract(model.molecular_system)
        msm.set(
            moved,
            element="atom",
            selection=model.atom_indices,
            coordinates=msm.get(rebuilt.molecular_system, coordinates=True),
        )
        expected = AnisotropicNetworkModel(
            moved, selection=selection, cutoff="all", pbc=False, spring=spring
        )
        matrix = rebuilt.get_force_constant_matrix()
        np.testing.assert_allclose(
            matrix, expected.get_force_constant_matrix(), atol=1e-13
        )
        observed_weights.append(-np.trace(matrix[:3, 3:6]))
        return solve(rebuilt, n_modes, **options)

    monkeypatch.setattr(dynamics, "_mode_columns", compare_with_full_model)
    endpoint = reference_coordinates.copy()
    endpoint[1, 0] += 0.09
    path = adaptive_anm(
        model,
        system(endpoint),
        target_selection="all",
        n_modes=6,
        step_size="0.014 nm",
        tolerance="0.002 nm",
        max_steps=30,
    )
    assert path.converged
    assert len(observed_weights) > 2
    if isinstance(spring, SecondaryStructureSpring):
        assert observed_weights[0] == pytest.approx(6)
        assert observed_weights[-1] == pytest.approx(1)
    else:
        np.testing.assert_allclose(observed_weights, 10)

    observed_weights.clear()
    ensemble = sample_conformations(
        model,
        generations=2,
        samples_per_parent=2,
        max_parents=4,
        amplitude="0.02 nm",
        cluster_radius="0.0001 nm",
        seed=52,
    )
    assert len(observed_weights) == 3
    assert set(ensemble.parents[ensemble.generations == 2]) == {1, 2}
    for result in (path, ensemble):
        assert result.parameters["source_frame"] == 1
        assert result.parameters["spring"]["source_topology"] == {
            "structure_index": 1,
            "atom_indices": model.atom_indices.tolist(),
            "spring_group_indices": [0, 2, 3, 4],
        }
        frames = puw.get_value(
            msm.get(result.molecular_system, coordinates=True), to_unit="nm"
        )
        np.testing.assert_array_equal(frames[0], reference_coordinates)


def test_sample_all_atom_conformer_uses_molsysmt_minimization():
    pytest.importorskip("openmm")
    pytest.importorskip("lindelint")
    from elastnetmt import sample_conformations

    source = msm.systems["alanine dipeptide"]["alanine_dipeptide.h5msm"]
    model = AnisotropicNetworkModel(
        source, selection='atom_type != "H"', cutoff="all", pbc=False
    )
    settings = dict(
        output_selection="all",
        n_modes=3,
        generations=1,
        samples_per_parent=1,
        amplitude="0.02 nm",
        seed=765,
    )
    interpolated = sample_conformations(model, **settings)
    refined = sample_conformations(
        model, refine="molsysmt", refinement_platform="Reference", **settings
    )
    numerical = [
        puw.get_value(msm.get(result.molecular_system, coordinates=True), to_unit="nm")
        for result in (interpolated, refined)
    ]
    assert (
        numerical[0].shape
        == numerical[1].shape
        == (2, msm.get(source, n_atoms=True), 3)
    )
    np.testing.assert_array_equal(numerical[0][0], numerical[1][0])
    extra = np.setdiff1d(refined.atom_indices, model.atom_indices)
    assert np.max(np.abs(numerical[0][0, extra] - numerical[0][1, extra])) > 1e-4
    assert np.max(np.abs(numerical[0][1] - numerical[1][1])) > 1e-4
    assert refined.parameters["refinement"] == "molsysmt"


def test_sample_batches_displacements_and_holds_unanchored_chain_fixed(monkeypatch):
    provider = pytest.importorskip("lindelint")
    from elastnetmt import sample_conformations

    source = msm.systems["TcTIM"]["1tcd.pdb"]
    model = AnisotropicNetworkModel(
        source,
        selection='chain_id == "B" and atom_name == "CA"',
        cutoff="12 angstrom",
        pbc=False,
    )
    original = provider.Interpolator
    widths = []

    def instrumented(nodes, fields, **kwargs):
        widths.append(fields.shape[1])
        return original(nodes, fields, **kwargs)

    monkeypatch.setattr(provider, "Interpolator", instrumented)
    result = sample_conformations(
        model,
        generations=1,
        samples_per_parent=3,
        max_parents=3,
        cluster_radius="0.0001 nm",
        output_selection="all",
        interpolation_scope="chain",
        sparse=True,
    )
    assert widths == [9]
    assert result.parameters["interpolation_scope"] == "chain"
    assert result.parameters["interpolation_engine"] == "vectorized"
    assert any(
        item["id"].startswith("software:lindelint:")
        for item in result.attribution["references"]
    )
    coordinates = puw.get_value(
        msm.get(result.molecular_system, coordinates=True), to_unit="nm"
    )
    other = msm.select(result.molecular_system, selection='chain_id == "A"')
    np.testing.assert_array_equal(
        coordinates[:, other],
        np.broadcast_to(coordinates[0, other], coordinates[:, other].shape),
    )
    anchors = result.parameters["node_indices_on_output"]
    shifts = coordinates[1:, anchors] - coordinates[0, anchors]
    np.testing.assert_allclose(
        np.sqrt(np.sum(shifts**2, axis=(1, 2)) / len(anchors)), 0.1
    )


def test_saved_response_can_be_reopened_and_rendered_without_recomputing(
    network_pdb, tmp_path
):
    from elastnetmt import PerturbationResponse

    model = AnisotropicNetworkModel(network_pdb, pbc=False)
    response = model.perturbation_response(sources=[2], receivers=[4, 1, 0])
    path = tmp_path / "response.npz"
    response.save(path)
    with pytest.raises(FileExistsError):
        response.save(path)
    saved = PerturbationResponse.load(path)
    np.testing.assert_array_equal(saved.raw, response.raw)
    assert saved.metadata == response.metadata
    assert saved.attribution == response.attribution
    assert saved.metadata["boundary"] == "isolated"
    assert saved.metadata["solver"] == "NumPy LAPACK"
    assert saved.metadata["node_map"]["atom_index"] == list(range(model.n_nodes))

    viewer = pytest.importorskip("molsysviewer")
    from molsysviewer_elastnetmt.adapters import render_response

    view = viewer.View(debug_js=True)
    view.load(network_pdb)
    region = render_response(view, saved, source_atom=2)
    assert list(region.atom_indices) == [0, 1, 4]


def test_thermal_covariance_and_peptide_spring_follow_explicit_units_and_bonds():
    from elastnetmt import SequenceSpring

    builder = msm.MolSysBuilder()
    for atom_name in ["CA", "C", "N", "CA", "C", "CA", "N"]:
        builder.add_atom(
            atom_name=atom_name, atom_type="N" if atom_name == "N" else "C"
        )
    builder.add_group([0, 1], group_name="ALA")
    builder.add_group([2, 3, 4], group_name="ALA")
    builder.add_group([5, 6], group_name="GLY")
    builder.add_bond(1, 2)
    source = builder.build()
    xyz = [
        [0, 0, 0],
        [0.05, 0, 0],
        [0.13, 0, 0],
        [0.17, 0, 0],
        [0.21, 0, 0],
        [0.31, 0, 0],
        [0.27, 0, 0],
    ]
    source.structures = Structures(coordinates=puw.quantity([xyz], "nm"))
    model = GaussianNetworkModel(source, cutoff="all", spring=SequenceSpring())
    matrix = model.get_force_constant_matrix()
    np.testing.assert_allclose(matrix, [[11, -10, -1], [-10, 11, -1], [-1, -1, 2]])
    covariance = model.thermal_covariance("300 K", "2 kJ/(mol*nm**2)")
    np.testing.assert_allclose(
        puw.get_value(covariance, to_unit="nm**2"),
        np.linalg.pinv(matrix) * 0.00831446261815324 * 150,
    )

    # Keep the geometry but put the peptide spring between the other two nodes.
    alternate = source.chemical_states.append_state()
    source.chemical_states.add_bonds([[4, 6]], chemical_state=alternate)
    msm.set(source, structure_chemical_state_index=[alternate])
    changed = GaussianNetworkModel(source, cutoff="all", spring=SequenceSpring())
    np.testing.assert_allclose(
        changed.get_force_constant_matrix(), [[2, -1, -1], [-1, 11, -10], [-1, -10, 11]]
    )
    assert changed._model_metadata()["source_chemical_state_index"] == alternate


def test_secondary_structure_spring_uses_full_peptide_paths():
    source = peptide_system(
        np.array(
            [
                [0, 0, 0],
                [0.42, 0, 0],
                [0, 0.7, 0],
                [0.701, 0, 0],
                [0.42, 0, 0.38],
                [0, 0.38, 0.1],
                [1, 0, 0],
                [1, 0, 0.3],
                [1, 0, 0.59],
                [1, 0.6, 0],
                [1, 0.601, 0.01],
            ]
        ),
        # The last bond spans chains and must not join their helices.
        [(0, 1), (1, 2), (2, 3), (6, 7), (7, 8), (9, 10), (0, 5)],
        group_ids=["10", "10A", "10B", "11", "12", "10", "14", "15", "16", "11", "12"],
        chains={"A": [0, 1, 2, 3, 4, 6, 7, 8], "B": [5, 9, 10]},
    )
    spring = SecondaryStructureSpring(
        assignments=["H"] * 6 + ["E"] * 5,
        base_scale=2,
        peptide_factor=11,
        helix_factor=5,
        sheet_factor=7,
    )
    model = GaussianNetworkModel(source, cutoff="all", spring=spring)
    matrix = model.get_force_constant_matrix()
    assert matrix[0, 1] == -22  # Assigned peptide link longer than 4 Å.
    assert matrix[0, 2] == -10  # Same helix at exactly 7 Å.
    assert matrix[0, 3] == -2  # Just beyond the helical distance.
    assert matrix[1, 4] == -2  # A break within a chain of H labels.
    assert matrix[0, 5] == -2  # Interchain contact closer than 4 Å.
    assert matrix[6, 8] == -2  # Same beta strand.
    assert matrix[6, 9] == -14  # Distinct strands at exactly 6 Å.
    assert matrix[6, 10] == -2  # Just beyond the interstrand distance.
    np.testing.assert_array_equal(matrix.sum(axis=1), 0)

    nodes = model.atom_indices.copy()
    model.calculate_contacts(selection=f"atom_index in {nodes[[0, 2, 6, 9]].tolist()}")
    subset = model.get_force_constant_matrix()
    assert subset[0, 1] == -10  # The unselected insertion group connects the helix.
    assert subset[2, 3] == -14
    assert len(model.spring_parameters["group_indices"]) == len(nodes)

    alternate = SecondaryStructureSpring(
        assignments=spring.assignments,
        helix_distance="0.7 nm",
        sheet_distance="0.6 nm",
        base_scale=2,
        peptide_factor=11,
        helix_factor=5,
        sheet_factor=7,
    )
    with puw.context(standard_units=["angstrom", "ps", "kJ/mol", "K"]):
        all_atoms = GaussianNetworkModel(
            source, selection="all", cutoff="all", spring=alternate
        )
        weights = all_atoms.get_force_constant_matrix()
    np.testing.assert_array_equal(weights[nodes[0], nodes[1:]], matrix[0, 1:])
    assert weights[nodes[0], nodes[1] - 1] == -2  # Cα–N uses the base scale.


@pytest.mark.parametrize(("code", "span"), [("G", 3), ("H", 4), ("I", 5)])
def test_secondary_structure_spring_helix_spans(code, span):
    source = peptide_system(
        np.column_stack((0.1 * np.arange(7), np.zeros((7, 2)))),
        list(zip(range(6), range(1, 7))),
    )
    spring = SecondaryStructureSpring(assignments={i: code for i in range(7)})
    model = GaussianNetworkModel(source, cutoff="all", spring=spring)
    matrix = model.get_force_constant_matrix()
    assert matrix[0, span] == -6
    assert matrix[0, span + 1] == -1
    model.spring = SecondaryStructureSpring(assignments={0: code, span: code})
    model.calculate_contacts()
    assert model.get_force_constant_matrix()[0, span] == -1
    assert model.get_force_constant_matrix()[0, 1] == -10


def test_secondary_structure_spring_provider_is_selected_only_for_automatic_assignment(
    monkeypatch,
):
    source = peptide_system(tetrahedron(), [(0, 1), (1, 2), (2, 3)])
    monkeypatch.delattr(msm.structure, "get_secondary_structure", raising=False)
    spring = SecondaryStructureSpring(assignments=["H"] * 4)
    model = GaussianNetworkModel(source, cutoff="all", spring=spring)
    previous = model.get_force_constant_matrix()
    parameters = model.spring_parameters
    model.spring = SecondaryStructureSpring()
    with pytest.raises(ArgumentError, match="MolSysMT with get_secondary_structure"):
        model.calculate_contacts(cutoff="8 angstrom")
    np.testing.assert_array_equal(model.get_force_constant_matrix(), previous)
    assert model.spring_parameters == parameters

    model.spring = SecondaryStructureSpring(assignments={True: "H"})
    with pytest.raises(ArgumentError, match="group indices"):
        model.calculate_contacts()
    model.spring = SecondaryStructureSpring(assignments={0: "C"})
    with pytest.raises(ArgumentError, match="full DSSP codes"):
        model.calculate_contacts()


def test_secondary_structure_spring_dssp_sparse_and_attribution(tmp_path):
    mdtraj = pytest.importorskip("mdtraj")
    ackredit = pytest.importorskip("ackredit")
    if not hasattr(msm.structure, "get_secondary_structure"):
        pytest.skip("MolSysMT source must provide full DSSP assignments")
    source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
    software_id = f"software:mdtraj:{mdtraj.__version__}"
    with ackredit.session("181L"), attribution():
        model = AnisotropicNetworkModel(
            source, cutoff="8 angstrom", pbc=False, spring=SecondaryStructureSpring()
        )
        parameters = model.spring_parameters
        assert len(parameters["dssp_codes"]) == model.n_nodes == 162
        assert {"H", "G", "E"}.issubset(parameters["dssp_codes"])
        assert parameters["assignment_source"]["engine_version"] == mdtraj.__version__
        dense = model.get_eigenvalues()
        low = model.get_low_modes(10)
        np.testing.assert_allclose(low.get_eigenvalues(), dense[:10], rtol=1e-9)
        subspace = low.get_modes().reshape(10, -1)
        reference = model.get_modes()[:10].reshape(10, -1)
        np.testing.assert_allclose(
            np.linalg.svd(subspace @ reference.T, compute_uv=False), 1, atol=1e-11
        )
        assert low.n_zero_modes == model.n_zero_modes == 6
        for _ in range(2):
            response = low.perturbation_response()
            uses = {
                use["item_id"]: use["roles"]
                for use in response.attribution["ackredit"]["uses"]
            }
            assert uses["ref:prody:gamma:cfbbacc6"] == ["reference_implementation"]
            assert uses["doi:10.1371/journal.pcbi.1000816"] == ["scientific_background"]
            assert uses["doi:10.1002/bip.360221211"] == ["scientific_criterion"]
            assert uses[software_id] == ["executed_software"]
        assert software_id in {
            item["id"] for item in ackredit.get_attribution().to_dict()["items"]
        }

    model.spring = SecondaryStructureSpring(
        assignments=dict(zip(parameters["group_indices"], parameters["dssp_codes"])),
        helix_factor=1,
    )
    model.calculate_contacts()
    assert low.spring_parameters == parameters
    assert model.spring_parameters["assignment_source"] == {"kind": "supplied"}
    model.get_force_constant_matrix()
    assert software_id not in {
        item["id"] for item in model.last_attribution["references"]
    }
    path = tmp_path / "secondary-structure.npz"
    response.save(path)
    saved = PerturbationResponse.load(path)
    assert saved.metadata["spring"] == parameters
    assert saved.attribution == response.attribution


def test_displacement_projection_matches_observed_length_units():
    model = AnisotropicNetworkModel(
        system(tetrahedron()), selection="all", cutoff="all"
    )
    mode = model.get_modes()[0]
    inputs = puw.quantity(np.stack([2 * mode, -3 * mode]), "angstrom")
    result = model.project_displacement(inputs, n_modes=1)
    np.testing.assert_allclose(result.overlaps[:, 0], [1, -1])
    np.testing.assert_allclose(
        puw.get_value(result.amplitudes, to_unit="nm")[:, 0], [0.2, -0.3]
    )


def test_saved_response_preserves_missing_node_labels_from_coordinate_only_system(
    tmp_path,
):
    from elastnetmt import PerturbationResponse

    model = GaussianNetworkModel(system(tetrahedron()), selection="all", cutoff="all")
    result = model.perturbation_response()
    path = tmp_path / "coordinate_only.npz"
    result.save(path)
    loaded = PerturbationResponse.load(path)
    assert loaded.metadata["node_map"]["atom_name"] in (None, [None] * 4)
    assert loaded.metadata["node_map"]["atom_index"] == [0, 1, 2, 3]
    np.testing.assert_array_equal(loaded.matrix, result.matrix)
