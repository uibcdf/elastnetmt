"""Independent Hessian, Gaussian partition, and archival controls."""

import json
from itertools import combinations

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm

XYZ = np.array(
    [
        [0.0, 0.0, 0.0],
        [0.38, 0.03, 0.0],
        [0.15, 0.50, 0.17],
        [0.22, 0.17, 0.61],
        [0.75, 0.34, 0.08],
        [0.94, 0.92, 0.65],
    ]
)
WORK_DOI = "doi:10.1371/journal.pcbi.1004678"
HINSEN_DOI = "doi:10.1016/S0301-0104(00)00222-6"


def _model(xyz=XYZ, cutoff="13 angstrom", spring=None):
    builder = msm.MolSysBuilder()
    for _ in xyz:
        atom = builder.add_atom(atom_name="CA", atom_type="C")
        builder.add_group([atom], group_name="ALA")
    source = builder.build()
    source.structures.append(coordinates=enm.pyunitwizard.quantity(xyz[None], "nm"))
    return enm.AnisotropicNetworkModel(
        source,
        cutoff=cutoff,
        pbc=False,
        spring=enm.HinsenSpring() if spring is None else spring,
    )


def _direct(weights):
    matrix = np.zeros((3 * len(XYZ), 3 * len(XYZ)))
    for (i, j), weight in weights.items():
        unit = XYZ[i] - XYZ[j]
        unit /= np.linalg.norm(unit)
        jacobian = np.zeros_like(XYZ)
        jacobian[i], jacobian[j] = unit, -unit
        matrix += weight * np.outer(jacobian.ravel(), jacobian.ravel())
    return matrix


def _spring(distance):
    return 860000.0 * distance - 239000.0 if distance < 0.4 else 128.0 / distance**6


def _partition(matrix, count, cutoff):
    values, modes = np.linalg.eigh(matrix)
    vectors = modes[:, 6 : 6 + count].T.reshape(count, len(XYZ), 3)
    intensity = np.zeros((len(XYZ), count))
    neighbors = np.zeros(len(XYZ), dtype=int)
    for i, j in combinations(range(len(XYZ)), 2):
        if np.linalg.norm(XYZ[i] - XYZ[j]) < cutoff:
            epsilon = 418.4 * np.sum((vectors[:, i] - vectors[:, j]) ** 2, axis=1)
            intensity[i] += epsilon
            intensity[j] += epsilon
            neighbors[[i, j]] += 1
    partition = np.prod((2 * np.pi / intensity) ** 0.5, axis=1)
    return partition, values[6 : 6 + count], intensity, neighbors


def test_site_restraint_equations_with_independent_hessians():
    model = _model()
    sites = [[0, 1, 5], [0, 2, 5]]
    distances = {
        key: np.linalg.norm(XYZ[key[0]] - XYZ[key[1]])
        for key in combinations(range(len(XYZ)), 2)
    }
    initial = {pair: _spring(d) for pair, d in distances.items() if d <= 1.3}
    edited = initial.copy()
    for site in sites:
        for pair in combinations(site, 2):
            edited[pair] = edited.get(pair, 0.0) + 50 * _spring(distances[pair])
    hessian = _direct(initial)
    np.testing.assert_allclose(model.get_force_constant_matrix(), hessian, atol=1e-10)

    count = 5
    left, a, ei, neighbors = _partition(hessian, count, 1.1)
    right, b, ej, _ = _partition(_direct(edited), count, 1.1)
    with enm.pyunitwizard.context(standard_units=["angstrom", "fs", "kcal/mol"]):
        result = enm.site_restraint_work(model, sites, n_modes=count)
    np.testing.assert_array_equal(result.neighbor_counts, neighbors)
    np.testing.assert_allclose(result.reference_intensities, ei, rtol=1e-10)
    np.testing.assert_allclose(result.variant_intensities, ej, rtol=1e-10)
    np.testing.assert_allclose(result.reference_eigenvalues, a)
    np.testing.assert_allclose(result.variant_eigenvalues, b)
    np.testing.assert_allclose(result.work_rt, np.log(left / right), atol=1e-10)
    assert result.spectral_work == pytest.approx(
        0.5 * 0.00831446261815324 * 300 * sum(np.log(b / a))
    )
    assert result.supported.all()
    assert distances[0, 5] > 1.3
    row = next(
        x
        for x in result.parameters["site_restraints"]["contact_weights"]
        if x[:2] == [0, 5]
    )
    assert row[2] == 0.0 and row[3] == pytest.approx(100 * _spring(distances[0, 5]))
    assert model.contact_weights[0, 5] == 0
    np.testing.assert_allclose(model.get_force_constant_matrix(), hessian, atol=1e-10)


def test_undefined_local_work_distinct_from_zero_and_temperature_scale():
    model = _model()
    reference = enm.compare_configurational_work(model, model, n_modes=3)
    np.testing.assert_array_equal(reference.work, 0)
    exit_cutoff = enm.compare_configurational_work(
        model, model, n_modes=3, neighborhood_cutoff="1 angstrom"
    )
    assert not exit_cutoff.supported.any()
    assert np.isnan(exit_cutoff.work).all()
    assert exit_cutoff.spectral_work == 0
    cold = enm.site_restraint_work(model, [[0, 1]], n_modes=3, temperature="150 K")
    hot = enm.site_restraint_work(model, [[0, 1]], n_modes=3, temperature="300 K")
    np.testing.assert_allclose(cold.work_rt, hot.work_rt)
    np.testing.assert_allclose(cold.work, hot.work / 2)
    assert hot.spectral_work == pytest.approx(cold.spectral_work * 2)


def test_hinsen_curvature_near_thresholds():
    field = enm.HinsenSpring()
    distances = np.array([0.29, 0.38, 0.399, 0.40, 0.80, 2.50])
    np.testing.assert_allclose(
        field.weights(distances), [_spring(x) for x in distances]
    )
    with pytest.raises(enm.ArgumentError):
        field.weights(np.array([0.27]))


def test_changed_coordinates_and_repeated_modes_are_rejected():
    changed = XYZ.copy()
    changed[0, 0] += 0.1
    first = _model()
    with pytest.raises(enm.ArgumentError, match="coordinates"):
        enm.compare_configurational_work(first, _model(changed), n_modes=3)
    regular = _model(
        0.3 * np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]), spring=1
    )
    with pytest.raises(enm.ArgumentError, match="distinct positive eigenvalues"):
        enm.compare_configurational_work(regular, regular, n_modes="all")


@pytest.mark.parametrize(
    "sites", [[], [None], [[0]], [[0, True]], [[0, 7]], [[0, 1], [1, 0]]]
)
def test_invalid_sites(sites):
    with pytest.raises(enm.ArgumentError):
        enm.site_restraint_work(_model(), sites, n_modes=3)


def test_provenance_and_detached_read(tmp_path, monkeypatch):
    ackredit = pytest.importorskip("ackredit")
    model = _model()
    output = tmp_path / "work.npz"
    with ackredit.session("binding work"), enm.attribution():
        with ackredit.capture("run") as receipt:
            result = enm.site_restraint_work(
                model, ["atom_index in [0, 1, 2]"], n_modes=3
            )
            model.get_fluctuations()
        assert {WORK_DOI, HINSEN_DOI} <= {
            item["id"] for item in receipt.attribution.to_dict()["items"]
        }
        assert {WORK_DOI, HINSEN_DOI} <= {
            use["item_id"] for use in result.attribution["ackredit"]["uses"]
        }
        result.save(output)

        def forbidden(*args, **kwargs):
            raise AssertionError("archive reader executed a solve")

        monkeypatch.setattr(enm.AnisotropicNetworkModel, "_solve", forbidden)
        with ackredit.capture("reopen") as reader:
            restored = enm.load_result(output)
        assert not reader.attribution.to_dict()["uses"]
        np.testing.assert_array_equal(restored.work, result.work)
        assert restored.parameters == result.parameters
        assert restored.attribution == result.attribution

    with np.load(output, allow_pickle=False) as archive:
        arrays = dict(archive)
    metadata = json.loads(arrays["metadata"].item())
    metadata["parameters"]["site_restraints"]["contact_weights"][0][3] *= 2
    corrupt = tmp_path / "corrupt.npz"
    np.savez(corrupt, **{**arrays, "metadata": np.array(json.dumps(metadata))})
    with pytest.raises(enm.ArgumentError, match="unchanged"):
        enm.load_result(corrupt)


@pytest.mark.parametrize("installed", [False, True])
def test_credit_with_missing_provider(tmp_path, monkeypatch, installed):
    from elastnetmt import _ackredit

    def unavailable(name):
        raise ImportError(name)

    monkeypatch.setattr(_ackredit, "is_installed", lambda name: installed)
    monkeypatch.setattr(_ackredit, "import_module", unavailable)
    with enm.attribution():
        result = enm.site_restraint_work(_model(), [[0, 1]], n_modes=3)
    assert "ackredit" not in result.attribution
    assert WORK_DOI in {use["item_id"] for use in result.attribution["uses"]}
    path = tmp_path / "offline.npz"
    result.save(path)
    np.testing.assert_array_equal(enm.load_result(path).work, result.work)
