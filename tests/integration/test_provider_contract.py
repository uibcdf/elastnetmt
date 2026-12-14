"""Small receiving checks for the molecular snapshot and viewer providers."""

from functools import wraps
from inspect import signature
from types import SimpleNamespace

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm
from elastnetmt._private.mechanics import force_group_energy, integration_endpoint


def _test_context():
    openmm = pytest.importorskip("openmm")
    system = openmm.System()
    system.addParticle(12.0)
    for group, energy in ((0, "3"), (31, "7")):
        force = openmm.CustomExternalForce(energy)
        force.setForceGroup(group)
        force.addParticle(0, [])
        system.addForce(force)
    context = openmm.Context(
        system,
        openmm.VerletIntegrator(0.001),
        openmm.Platform.getPlatformByName("Reference"),
    )
    msm.set(context, coordinates=enm.pyunitwizard.quantity(np.zeros((1, 1, 3)), "nm"))
    return context


def test_dynamics_continuation_and_force_groups_match_legacy_provider(monkeypatch):
    context = _test_context()
    dynamics = getattr(msm, "molecular_dynamics", None)
    advance = getattr(dynamics, "run_steps", None)
    energy = msm.molecular_mechanics.get_potential_energy
    blocks, groups = [], []
    if advance is not None:

        def observe_steps(context, steps, **options):
            blocks.append((steps, options.get("random_seed")))
            return advance(context, steps, **options)

        monkeypatch.setattr(dynamics, "run_steps", observe_steps)
    grouped = "force_groups" in signature(energy).parameters
    if grouped:

        @wraps(energy)
        def observe_energy(context, **options):
            groups.append(options["force_groups"])
            return energy(context, **options)

        monkeypatch.setattr(
            msm.molecular_mechanics, "get_potential_energy", observe_energy
        )
    integration_endpoint(context, 4, temperature=300, velocity_seed=37)
    continued = integration_endpoint(context, 3)
    assert context.getStepCount() == 7
    assert continued[2] == pytest.approx(10)
    assert force_group_energy(context, 31) == pytest.approx(7)
    assert blocks == ([(4, 37), (3, None)] if advance is not None else [])
    assert groups == ([[31]] if grouped else [])

    monkeypatch.setattr(msm, "molecular_dynamics", None, raising=False)
    monkeypatch.setattr(
        msm.molecular_mechanics, "get_potential_energy", lambda context: None
    )
    reference = _test_context()
    integration_endpoint(reference, 0, temperature=300, velocity_seed=37)
    assert reference.getStepCount() == 0
    expected = integration_endpoint(reference, 7)
    for actual, target in zip(continued, expected, strict=True):
        np.testing.assert_allclose(actual, target, rtol=0, atol=1e-12)
    assert force_group_energy(reference, 31) == pytest.approx(7)


@pytest.mark.parametrize("failure", ["exception", "incomplete"])
def test_dynamics_never_replay_a_partial_advance(monkeypatch, failure):
    context = _test_context()

    def partial(context, steps):
        context.getIntegrator().step(steps - 1)
        if failure == "exception":
            raise RuntimeError("partial advance")
        return {"report": {"steps_completed": steps - 1}}

    monkeypatch.setattr(
        msm, "molecular_dynamics", SimpleNamespace(run_steps=partial), raising=False
    )
    error = RuntimeError if failure == "exception" else enm.InternalAlgorithmError
    with pytest.raises(error, match="partial advance|completed 4 of 5"):
        integration_endpoint(context, 5)
    assert context.getStepCount() == 4


def test_molsysmt_reopens_sampled_structures(network_pdb, tmp_path):
    model = enm.AnisotropicNetworkModel(network_pdb, pbc=False)
    samples = enm.sample_modes(model, 0, "[-0.2, 0.2] angstrom")
    path = tmp_path / "samples.npz"
    samples.save(path)
    reopened = enm.ModeSamples.load(path)
    np.testing.assert_array_equal(reopened.atom_indices, samples.atom_indices)
    np.testing.assert_array_equal(
        reopened.node_indices_on_output, samples.node_indices_on_output
    )
    expected, observed = [
        enm.pyunitwizard.get_value(
            msm.get(item.molecular_system, coordinates=True), to_unit="nm"
        )
        for item in (samples, reopened)
    ]
    assert expected.shape == (2, model.n_nodes, 3)
    assert not np.array_equal(expected[0], expected[1])
    np.testing.assert_allclose(observed, expected, atol=1e-7, rtol=0)


def test_viewer_observes_changes_only_while_enabled(network_pdb):
    viewer = pytest.importorskip("molsysviewer")
    from molsysviewer_elastnetmt import on_disable, on_enable
    from molsysviewer_elastnetmt.runtime import ensure_runtime

    view = viewer.MolSysView(debug_js=True)
    source = msm.convert(network_pdb, to_form="molsysmt.MolSys")
    on_enable(view)
    runtime = ensure_runtime(view)
    before = runtime.revision
    view.load(source)
    assert runtime.revision > before
    on_disable(view)
    after = runtime.revision
    view.load(msm.copy(source), mode="replace")
    assert runtime.revision == after
