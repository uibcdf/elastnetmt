"""Independent site profiles and transfer guards."""

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw


def _model(kind=enm.AnisotropicNetworkModel, *, multiplier=1, spring=1.0):
    xyz = np.random.default_rng(7).normal(size=(1, 9, 3))
    source = msm.convert(puw.quantity(xyz, "nm"), to_form="molsysmt.MolSys")
    msm.set(
        source,
        b_factor=puw.quantity(
            multiplier * np.arange(1, 10, dtype=float)[None, :], "nm**2"
        ),
    )
    return kind(source, selection="all", cutoff="all", pbc=False, spring=spring)


def test_site_traces_fit_and_transfer(tmp_path):
    model = _model()
    nodes = [7, 3, 6, 5]
    fit = enm.compare_b_factors(model, nodes)
    assert model._eigenvalues is None
    inverse = np.linalg.pinv(model.get_force_constant_matrix(), hermitian=True)
    traces = inverse.diagonal().reshape(-1, 3).sum(axis=1)[nodes]
    observed = 100.0 * (np.array(nodes) + 1)
    scale = np.dot(traces, observed) / np.dot(traces, traces)
    np.testing.assert_allclose(fit.fluctuations, traces)
    np.testing.assert_allclose(fit.observed_angstrom2, observed)
    np.testing.assert_allclose(fit.parameters["scale_angstrom2"], scale)
    np.testing.assert_allclose(fit.correlation, np.corrcoef(observed, traces)[0, 1])
    assert fit.structure_index == 0
    path = tmp_path / "scale.npz"
    fit.save(path)
    assert list(enm.load_result(path).rows()) == list(fit.rows())
    other = enm.compare_b_factors(_model(multiplier=2), nodes, scale_from=path)
    np.testing.assert_allclose(
        puw.get_value(other.predicted, to_unit="angstrom**2"), traces * scale
    )
    np.testing.assert_allclose(
        puw.get_value(other.rmse, to_unit="angstrom**2"),
        np.mean((traces * scale - 2 * observed) ** 2) ** 0.5,
    )
    third = enm.compare_b_factors(model, scale_from=other)
    assert third.parameters["scale_source_digest"] == fit.parameters["digest"]
    fit.fluctuations[0] += 1
    with pytest.raises(enm.ArgumentError):
        enm.compare_b_factors(model, scale_from=fit)
    with pytest.raises(enm.ArgumentError):
        fit.save(tmp_path / "bad.npz")


def test_scalar_and_group_observations(reference_pdb):
    model = enm.GaussianNetworkModel(reference_pdb, pbc=False, cutoff="8 angstrom")
    fit = enm.compare_b_factors(model)
    np.testing.assert_allclose(fit.fluctuations, model.get_b_factors())
    scale, r = model.fit_to_experimental_b_factors()
    np.testing.assert_allclose(
        [fit.parameters["scale_angstrom2"], fit.correlation], [scale, r]
    )
    subset = [7, 1, 13, 2]
    mean = enm.compare_b_factors(
        model, subset, observation="group_heavy_mean", n_modes=4
    )
    system = model.molecular_system
    groups = msm.get(system, element="atom", group_index=True)
    for row in mean.rows():
        group = groups[row["atom_index"]]
        values = msm.get(
            system,
            element="atom",
            selection=f'group_index=={group} and atom_type not in ["H","D"]',
            b_factor=True,
        )
        raw = puw.get_value(values, to_unit="angstrom**2")
        np.testing.assert_allclose(row["observed_angstrom2"], raw.mean())
        assert row["atom_count"] == raw.size
    assert model.scaling_factor == scale
    with pytest.raises(enm.ArgumentError):
        enm.compare_b_factors(model, n_modes=4, scale_from=mean)


def test_transfer_rejects_incompatible_inputs():
    model = _model()
    fit = enm.compare_b_factors(model)
    for kwargs in (
        dict(n_modes=3, scale_from=fit),
        dict(nodes=[1]),
        dict(observation="mass"),
        dict(scale_from=1.0),
        dict(nodes=[1, 1]),
    ):
        with pytest.raises(enm.ArgumentError):
            enm.compare_b_factors(model, **kwargs)
    with pytest.raises(enm.ArgumentError):
        enm.compare_b_factors(_model(spring=2.0), scale_from=fit)
    with pytest.raises(enm.UndefinedCorrelationError):
        enm.compare_b_factors(_model(multiplier=0))
    with pytest.raises(enm.ArgumentError):
        enm.compare_b_factors(model, dense_memory_mib=1e-5)


def test_selection_group_duplication_and_changed_structure(reference_pdb, tmp_path):
    model = enm.GaussianNetworkModel(
        reference_pdb, selection='atom_name in ["CA","N"]', pbc=False
    )
    with pytest.raises(enm.ArgumentError, match="one representative"):
        enm.compare_b_factors(model, observation="group_heavy_mean")
    small = _model()
    fit = enm.compare_b_factors(small)
    path = tmp_path / "original.npz"
    fit.save(path)
    with np.load(path, allow_pickle=False) as raw:
        fields = dict(raw)
    fields["observed_angstrom2"][0] += 0.5
    changed = tmp_path / "changed.npz"
    np.savez_compressed(changed, **fields)
    with pytest.raises(enm.ArgumentError):
        enm.load_result(changed)
    fit.parameters["scale_angstrom2"] *= 2
    fit.parameters["digest"] = fit._digest()
    with pytest.raises(enm.ArgumentError, match="least-squares scale"):
        fit.save(tmp_path / "bad-scale.npz")
    system = small.molecular_system
    xyz = msm.get(system, coordinates=True)
    msm.set(system, coordinates=xyz * 1.01)
    with pytest.raises(enm.ArgumentError, match="unchanged molecular structure"):
        enm.compare_b_factors(small)


def test_missing_b_factors_are_not_zero_filled():
    coords = np.random.default_rng(4).normal(size=(1, 7, 3))
    system = msm.convert(puw.quantity(coords, "nm"), to_form="molsysmt.MolSys")
    model = enm.AnisotropicNetworkModel(
        system, selection="all", pbc=False, cutoff="all"
    )
    with pytest.raises(enm.ArgumentError):
        enm.compare_b_factors(model)


def test_single_prediction_needs_no_target_b_factors_and_keeps_training_source(
    tmp_path,
):
    fit = enm.compare_b_factors(_model(), n_modes=3)
    path = tmp_path / "fit.npz"
    fit.save(path)
    source = msm.convert(
        puw.quantity(np.random.default_rng(14).normal(size=(1, 10, 3)), "nm"),
        to_form="molsysmt.MolSys",
    )
    model = enm.AnisotropicNetworkModel(
        source, selection="all", cutoff="all", pbc=False
    )
    predicted = enm.predict_b_factors(model, path, nodes=[4])
    assert model._eigenvalues is None and predicted.parameters["n_modes"] == 3
    values, vectors = np.linalg.eigh(model.get_force_constant_matrix())
    trace = np.sum(vectors[12:15, 6:9] ** 2 / values[6:9])
    np.testing.assert_allclose(predicted.fluctuations, [trace])
    assert predicted.parameters["scale_source_digest"] == fit.parameters["digest"]
    out = tmp_path / "target.npz"
    predicted.save(out)
    assert list(enm.load_result(out).rows()) == list(predicted.rows())
    with pytest.raises(enm.ArgumentError):
        enm.predict_b_factors(model, predicted)
    predicted.fluctuations[0] += 1
    with pytest.raises(enm.ArgumentError):
        predicted.save(tmp_path / "damaged.npz")


def test_weighted_degree_is_local_and_attributed(reference_pdb):
    model = enm.GaussianNetworkModel(
        reference_pdb, pbc=False, cutoff="8 angstrom", spring=2.0
    )
    fit = enm.compare_b_factors(model, predictor="inverse_degree")
    assert (
        model._eigenvalues is None and fit.parameters["model"]["spectrum"] == "unused"
    )
    np.testing.assert_allclose(
        fit.fluctuations, 1 / model.get_force_constant_matrix().diagonal()
    )
    assert any(
        r["item_id"] == "doi:10.1073/pnas.032522499"
        and r["roles"] == ["scientific_background"]
        for r in fit.attribution["uses"]
    )
    pred = enm.predict_b_factors(model, fit, nodes=[1, 3])
    np.testing.assert_array_equal(pred.fluctuations, fit.fluctuations[[1, 3]])
    for settings in (
        dict(predictor="inverse_degree", n_modes=2),
        dict(scale_from=fit),
        dict(predictor="unknown"),
    ):
        with pytest.raises(enm.ArgumentError):
            enm.compare_b_factors(model, **settings)


def test_constant_degree_retains_error_and_undefined_pearson(tmp_path):
    model = _model()
    local = enm.compare_b_factors(model, predictor="inverse_degree")
    assert local.correlation is None
    np.testing.assert_allclose(local.fluctuations, 1 / 8)
    assert local.parameters["scale_angstrom2"] == pytest.approx(4000)
    path = tmp_path / "constant.npz"
    local.save(path)
    transferred = enm.compare_b_factors(
        model, [0, 8], predictor="inverse_degree", scale_from=path
    )
    assert transferred.correlation is None
    assert puw.get_value(transferred.rmse, to_unit="angstrom**2") == pytest.approx(400)
    paired = enm.compare_b_factor_errors(path, enm.compare_b_factors(model))
    assert paired["reference"]["pearson"] is None
    assert paired["reference"]["mae_angstrom2"] == pytest.approx(2000 / 9)


def test_compare_errors_original_axes_and_guard_mismatches(tmp_path):
    model = _model()
    fit = enm.compare_b_factors(model)
    other = enm.compare_b_factors(model, nodes=list(range(8, -1, -1)), n_modes=5)
    path = tmp_path / "other.npz"
    other.save(path)
    diff = enm.compare_b_factor_errors(fit, path)
    ref = puw.get_value(fit.predicted, to_unit="angstrom**2") - fit.observed_angstrom2
    alt = (
        puw.get_value(other.predicted, to_unit="angstrom**2")[::-1]
        - fit.observed_angstrom2
    )
    np.testing.assert_allclose(diff["variant_errors_angstrom2"], alt)
    np.testing.assert_allclose(diff["reference"]["bias_angstrom2"], ref.mean())
    np.testing.assert_allclose(diff["variant"]["mae_angstrom2"], abs(alt).mean())
    assert diff["improved"] == np.sum(abs(alt) < abs(ref))
    assert enm.compare_b_factor_errors(fit, fit)["tied"] == 9
    with pytest.raises(enm.ArgumentError):
        enm.compare_b_factor_errors(fit, enm.compare_b_factors(_model(multiplier=2)))
    with pytest.raises(enm.ArgumentError):
        enm.compare_b_factor_errors(fit, enm.compare_b_factors(model, nodes=[1, 2]))
