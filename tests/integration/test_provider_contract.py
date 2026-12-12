"""Small receiving checks for the molecular snapshot and viewer providers."""

import molsysmt as msm
import numpy as np
import pytest

import elastnetmt as enm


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
