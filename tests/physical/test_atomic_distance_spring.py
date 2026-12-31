"""Analytical contact projection, mixed resolution and model provenance."""

from itertools import combinations

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

COORDINATES = np.array(
    [
        [0.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
        [6.0, 0.0, 0.0],
        [7.0, 0.0, 0.0],
        [5.0, 1.0, 0.0],
        [2.0, 2.0, 1.0],
        [4.0, 2.0, 1.0],
        [2.0, 2.0, 2.0],
        [3.0, 1.0, 3.0],
    ]
)
NODES = (0, 3, 5, 6, 8)
OWNERS = ((0, 1), (3, 4), (5,), (6,), (8,))
LIGAND = "atom_index in [5, 6]"
RESPEC = "doi:10.1021/acs.jpcb.7b10325"


@pytest.fixture
def complex_system():
    builder = msm.MolSysBuilder()
    for group_name, names in [
        ("ALA", ("CA", "CB", "H")),
        ("ALA", ("CA", "CB")),
        ("LIG", ("C1", "C2", "C3")),
        ("MN", ("MN",)),
    ]:
        atoms = [builder.add_atom(atom_name=name, atom_type=name[0]) for name in names]
        builder.add_group(atoms, group_name=group_name)
    model = builder.build()
    moved = COORDINATES.copy()
    moved[1] += [0.0, 2.0, 0.0]
    model.structures.append(
        coordinates=enm.pyunitwizard.quantity([COORDINATES, moved], "angstrom"),
        box=enm.pyunitwizard.quantity(
            np.repeat((np.eye(3) * 10)[None], 2, axis=0), "angstrom"
        ),
    )
    return model


def _model(system, constructor=enm.GaussianNetworkModel, *, model_options=None, **law):
    options = {
        "selection": f"atom_index in {list(NODES)}",
        "cutoff": "all",
        "pbc": False,
        **(model_options or {}),
    }
    spring = enm.AtomicDistanceSpring(
        **{
            "cutoff": "5 angstrom",
            "decay_length": "3 angstrom",
            "exponent": 2.0,
            "atomistic_selection": LIGAND,
            **law,
        }
    )
    return constructor(system, **options, spring=spring)


def _direct(coordinates, *, periodic=False):
    weights = np.zeros((len(OWNERS), len(OWNERS)))
    for i, j in combinations(range(len(OWNERS)), 2):
        for a in OWNERS[i]:
            for b in OWNERS[j]:
                difference = coordinates[a] - coordinates[b]
                if periodic:
                    difference -= 10 * np.rint(difference / 10)
                distance_sq = difference @ difference
                if distance_sq <= 25:
                    weights[i, j] += np.exp(-distance_sq / 9)
    return weights + weights.T


def test_mixed_atomic_distances_produce_the_full_laplacian_and_hessian(complex_system):
    with enm.pyunitwizard.context(standard_units=["pm", "ns", "kcal/mol"]):
        gnm = _model(complex_system)
        anm = _model(complex_system, enm.AnisotropicNetworkModel)
    expected = _direct(COORDINATES)
    np.testing.assert_allclose(gnm.contact_weights, expected)
    np.testing.assert_allclose(anm.contact_weights, expected)
    np.testing.assert_array_equal(gnm.atom_indices, NODES)
    np.testing.assert_allclose(
        gnm.get_force_constant_matrix(), np.diag(expected.sum(axis=1)) - expected
    )
    # The two ATP-like atoms are in one group, each with its own node.
    assert expected[2, 3] == pytest.approx(np.exp(-4 / 9))
    assert expected[0, 1] > 0
    hessian = np.zeros((len(NODES) * 3,) * 2)
    for i, j in combinations(range(len(NODES)), 2):
        direction = COORDINATES[NODES[i]] - COORDINATES[NODES[j]]
        unit = direction / np.linalg.norm(direction)
        response = np.zeros((len(NODES), 3))
        response[i] = unit
        response[j] = -unit
        hessian += expected[i, j] * np.outer(response.ravel(), response.ravel())
    np.testing.assert_allclose(anm.get_force_constant_matrix(), hessian)
    np.testing.assert_allclose(
        anm.get_eigenvalues(include_rigid_modes=True),
        np.maximum(np.linalg.eigvalsh(hessian), 0),
        atol=1e-12,
    )
    assert anm.n_zero_modes == 6
    settings = anm.spring_parameters
    assert settings["contributing_atom_indices"] == [0, 1, 3, 4, 5, 6, 8]
    assert settings["atomistic_atom_indices"] == [5, 6]


def test_mixed_atomic_distances_use_selected_structure_and_periodic_policy(
    complex_system,
):
    model = _model(complex_system, model_options={"structure_index": 1, "pbc": True})
    moved = COORDINATES.copy()
    moved[1] += [0, 2, 0]
    np.testing.assert_allclose(model.contact_weights, _direct(moved, periodic=True))
    result = enm.spanning_tree_statistics(model, paths=[[0, 1]])
    assert result.structure_index == 1
    assert result.parameters["model"]["boundary"] == "periodic"


def test_all_atomistic_nodes_match_the_single_pair_distance_kernel(complex_system):
    selection = "atom_index in [5, 6, 7]"
    options = dict(selection=selection, pbc=False)
    mixed = _model(
        complex_system,
        model_options={**options, "cutoff": "all"},
        atomistic_selection=selection,
    )
    single = enm.GaussianNetworkModel(
        complex_system,
        **options,
        cutoff="5 angstrom",
        spring=enm.MultiscaleSpring(("3 angstrom",), (1.0,), exponent=2),
    )
    np.testing.assert_allclose(mixed.contact_weights, single.contact_weights)


@pytest.mark.parametrize(
    "changes",
    [
        {"model_options": {"cutoff": "5 angstrom"}},
        {"atomistic_selection": None},
        {"atomistic_selection": "atom_index in [5, 6, 7]"},
        {"atomistic_selection": "atom_index == 5"},
        {"atomistic_selection": "atom_index == 99"},
        {"selection": "atom_index != 5"},
        {"selection": "atom_index in [5, 6]"},
        {"decay_length": "0 nm"},
        {"cutoff": "0 nm"},
        {"scale": True},
        {"exponent": -2},
    ],
)
def test_invalid_atomic_assignments_and_lengths(complex_system, changes):
    with pytest.raises(enm.ArgumentError):
        _model(complex_system, **changes)


def test_atomic_distance_credit_and_archive(complex_system, tmp_path, monkeypatch):
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("mixed model"), enm.attribution():
        model = _model(complex_system)
        with ackredit.capture("two calculations") as workflow:
            result = enm.spanning_tree_statistics(model, paths=[[0, 1]])
            model.get_fluctuations()
        assert (
            sum(
                item["id"] == RESPEC for item in workflow.attribution.to_dict()["items"]
            )
            == 1
        )
        uses = [
            use
            for use in result.attribution["ackredit"]["uses"]
            if use["item_id"] == RESPEC
        ]
        assert uses[0]["roles"] == ["scientific_background"]
        file = tmp_path / "ligand.npz"
        result.save(file)
        with ackredit.capture("read archive") as reader:
            reopened = enm.load_result(file)
        assert not reader.attribution.to_dict()["uses"]
        assert reopened.attribution == result.attribution
        assert reopened.parameters["model"]["spring"] == model.spring_parameters

    from elastnetmt import _ackredit

    def broken(name):
        raise ImportError(name)

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: True)
    monkeypatch.setattr(_ackredit, "import_module", broken)
    with enm.attribution():
        offline = enm.spanning_tree_statistics(model, paths=[[0, 1]])
    assert "ackredit" not in offline.attribution
    assert RESPEC in {use["item_id"] for use in offline.attribution["uses"]}
    np.testing.assert_array_equal(offline.path_probabilities, result.path_probabilities)
