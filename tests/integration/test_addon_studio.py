"""Exercise scientific Studio actions with the real viewer and bundled 181L."""

import asyncio
import json
from base64 import b64encode
from importlib.resources import files
from threading import Event

import numpy as np
import pytest


def test_181l_studio_response_roundtrip_and_signed_mode_path(tmp_path):
    import molsysmt as msm

    import elastnetmt as enm
    from elastnetmt import pyunitwizard as puw

    msv = pytest.importorskip("molsysviewer")
    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.MolSysView(debug_js=True)
    source = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    view.load(source)
    view.addons.enable("elastnetmt")
    runtime = view.addons.elastnetmt

    widgets = {}
    for kind in ("model", "modes", "response", "sampling", "results", "compare"):
        widget = view.addons.resolve_panel_widget("elastnetmt", kind)
        messages = []
        widget.send = messages.append
        widgets[kind] = widget, messages

    def act(panel, action, **payload):
        widget, messages = widgets[panel]
        messages.clear()
        widget.handle_action(view, action, payload)
        state = messages[-1]["state"]
        assert state["status"] != "error", state
        return state

    try:
        act("model", "solve", solver="shift-invert", mode_count=12)
        model_key = runtime.current_model
        act("model", "solve", solver="shift-invert", mode_count=12)
        assert runtime.current_model == model_key
        run = runtime.results[runtime.current_model].data
        assert len(run.eigenvalues) == 12
        act("modes", "draw", mode_index=1)
        assert view.shapes.get("elastnetmt:draw") is not None
        vectors = next(
            message["options"]["vectors"]
            for message in reversed(view._shape_history)
            if message["op"] == "add_displacement_vectors"
        )
        np.testing.assert_allclose(np.linalg.norm(vectors) / np.sqrt(162), 3.0)
        contacts = "elastnetmt:contacts"
        assert act("modes", "contacts")["toggles"]["contacts"]
        reference = view.shapes.get(contacts).reference
        assert not act("modes", "contacts")["toggles"]["contacts"]
        assert not view.shapes.get(contacts).info()["visible"]
        assert contacts not in runtime.visible_overlays
        assert act("modes", "contacts")["toggles"]["contacts"]
        assert view.shapes.get(contacts).reference == reference
        act("modes", "contacts")
        actions = view.addons.context_action_specs()
        contact_action = next(
            action for action in actions if action["id"] == "show-contact-network"
        )
        assert {"structure", "shape"} <= set(contact_action["target_kinds"])
        assert view.addons.handle_context_action(
            "elastnetmt",
            "show-contact-network",
            {"kind": "shape", "tag": "elastnetmt:draw"},
        )
        assert view.shapes.get(contacts).reference == reference
        assert view.shapes.get(contacts).info()["visible"]

        act("response", "calculate", sources="group_id == 99")
        result = next(reversed(runtime.results.values()))
        expected = run.spectrum.perturbation_response(sources="group_id == 99")
        np.testing.assert_allclose(result.data.matrix, expected.matrix)
        assert result.data.attribution["references"]
        act("response", "plot")
        plots = next(
            message["cards"]
            for message in view.build_popup_scene_snapshot("canvas")
            if message["op"] == "set_result_plots"
        )
        plot = next(card for card in plots if card["tag"] == "elastnetmt-prs")
        service = view.addons.manager.result_plots
        assert len(plot["points"]) == min(162, getattr(service, "max_points", 128))
        source_point = next(point for point in plot["points"] if point["key"] == "768")
        assert "group_id 99" in source_point["label"]
        assert "group_index" in source_point["label"]
        if hasattr(service, "max_points"):
            assert plot["x_label"] == "Receiver residue (chain:group_id)"
            assert source_point["x_tick"] == "A:99"
        act("results", "pick", key=result.key)
        act("results", "save")
        download = next(
            message
            for message in widgets["results"][1]
            if message["type"] == "download"
        )
        act("results", "load", name=download["name"], data=download["data"])
        reopened = next(reversed(runtime.results.values()))
        np.testing.assert_array_equal(reopened.data.matrix, result.data.matrix)
        assert reopened.data.attribution == result.data.attribution
        act("results", "show")

        state = act(
            "sampling", "sample", modes="0,1", coefficients="0.5,-0.25", count=3
        )
        sampling_result = next(reversed(runtime.results.values()))
        samples = sampling_result.data
        np.testing.assert_allclose(
            puw.get_value(samples.coefficients, to_unit="angstroms")[-1], [0.5, -0.25]
        )
        directions = run.spectrum.get_modes()[:2]
        expected = (
            directions
            / np.sqrt(np.mean(np.sum(directions**2, axis=2), axis=1))[:, None, None]
        )
        np.testing.assert_allclose(samples.mode_directions, expected)
        child = view.addons.manager.presentations.get(state["presentation"])
        assert child.player.n_structures == 3
        view.addons.manager.presentations.close(state["presentation"])

        act("results", "pick", key=sampling_result.key)
        act("results", "save")
        download = next(
            message
            for message in widgets["results"][1]
            if message["type"] == "download"
        )
        fresh = msv.MolSysView()
        try:
            fresh.addons.enable("elastnetmt")
            panel = fresh.addons.resolve_panel_widget("elastnetmt", "results")
            messages = []
            panel.send = messages.append
            panel.handle_action(fresh, "load", download)
            summary = messages[-1]["state"]["summary"]
            assert summary["Molecular input"] == "Detached"
            assert summary["Structures"] == 3
            assert summary["Selected modes"] == "0, 1"
            assert summary["Method"] == "explicit"
            assert json.loads(summary["Parameters"])["coverage"] == "geometric"
            restored = next(reversed(fresh.addons.elastnetmt.results.values()))
            assert restored.data.parameters == samples.parameters
            assert restored.data.attribution == samples.attribution
            np.testing.assert_array_equal(
                restored.data.atom_indices, samples.atom_indices
            )
            np.testing.assert_array_equal(
                restored.data.node_indices_on_output, samples.node_indices_on_output
            )
            np.testing.assert_array_equal(
                restored.data.coefficients_nm, samples.coefficients_nm
            )
            panel.handle_action(fresh, "show", {})
            presentation = messages[-1]["state"]["presentation"]
            replay = fresh.addons.manager.presentations.get(presentation)
            assert replay.player.n_structures == 3
            np.testing.assert_array_equal(
                puw.get_value(msm.get(replay.molsys, coordinates=True), to_unit="nm"),
                puw.get_value(
                    msm.get(samples.molecular_system, coordinates=True), to_unit="nm"
                ),
            )
            fresh.addons.manager.presentations.close(presentation)

            fresh.load(source)
            panel.handle_action(fresh, "refresh", {})
            assert messages[-1]["state"]["summary"]["Molecular input"] == "Matched"
            other = msm.copy(fresh.molsys)
            state_index = other.chemical_states.append_state()
            msm.set(other, structure_chemical_state_index=[state_index])
            fresh.load(other, mode="replace", chemical_state=state_index)
            panel.handle_action(fresh, "refresh", {})
            assert messages[-1]["state"]["summary"]["Molecular input"] == "Detached"

            alternate = enm.sample_modes(
                enm.AnisotropicNetworkModel(other, pbc=False),
                0,
                "[0, 0.2] angstrom",
                sparse=True,
            )
            filename = tmp_path / "native-sampling.npz"
            alternate.save(filename)
            panel.handle_action(
                fresh,
                "load",
                {
                    "name": filename.name,
                    "data": b64encode(filename.read_bytes()).decode(),
                },
            )
            assert messages[-1]["state"]["summary"]["Molecular input"] == "Unbound"
            panel.handle_action(fresh, "show", {})
            presentation = messages[-1]["state"]["presentation"]
            replay = fresh.addons.manager.presentations.get(presentation)
            assert replay.chemical_state_index == state_index
            assert replay.player.n_structures == 2
            fresh.addons.manager.presentations.close(presentation)
        finally:
            fresh.close()

        act("model", "solve", kind="gnm", solver="dense")
        state = act("modes", "draw", mode_index=0)
        assert "Signed scalar mode" in state["message"]
        assert view.regions.get("elastnetmt:draw") is not None
        state = act(
            "sampling", "scalar", modes="0,1", scalar_coefficients="1,-0.5", count=3
        )
        scalar = next(reversed(runtime.results.values()))
        assert scalar.data.fields.shape == (3, 162)
        child = view.addons.manager.presentations.get(state["presentation"])
        assert child.player.n_structures == 1
        view.addons.manager.presentations.close(state["presentation"])
        nodes = runtime.results[runtime.current_model].data.model.atom_indices.tolist()
        act(
            "compare",
            "pockets",
            count=3,
            pockets=json.dumps({"A": [0, 1, 2, 3], "B": [4, 5, 6, 7]}),
        )
        scan = next(reversed(runtime.results.values()))
        assert set(scan.data.atom_indices_for("A")) == set(nodes[:4])
        act("compare", "draw_scan", key="0")
        assert view.regions.get("elastnetmt:scan") is not None
        act("model", "solve", kind="gnm", solver="dense", cutoff="13 angstroms")
        state = act("compare", "spectra", count=3)
        assert state["summary"]["Shared nodes"] == 162
        assert len(state["rows"]) == 3

        view.load(source)
        assert runtime.current_model is None
        assert view.shapes.get("elastnetmt:draw") is None
        assert reopened.key in runtime.results
    finally:
        view.close()
        msv.addons.clear()


@pytest.mark.parametrize("prepared_maps", [True, False], ids=["prepared", "vectorized"])
def test_studio_sampling_reuses_fixed_geometry_maps(monkeypatch, prepared_maps):
    import molsysmt as msm

    import elastnetmt as enm
    from elastnetmt._private import interpolation

    lindelint = pytest.importorskip("lindelint")
    msv = pytest.importorskip("molsysviewer")
    if prepared_maps and not hasattr(lindelint, "PreparedMap"):
        pytest.skip("LinDelInt does not provide PreparedMap")
    if not prepared_maps:
        monkeypatch.delattr(lindelint, "PreparedMap", raising=False)

    builds = []
    build = interpolation._prepare_interpolation_map

    def counted(*args, **kwargs):
        prepared = build(*args, **kwargs)
        builds.append(prepared)
        return prepared

    monkeypatch.setattr(interpolation, "_prepare_interpolation_map", counted)
    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.MolSysView()
    source = str(files("molsysmt").joinpath("data/pdb/181l.pdb"))
    try:
        view.load(source)
        view.addons.enable("elastnetmt")
        runtime = view.addons.elastnetmt
        model_panel = view.addons.resolve_panel_widget("elastnetmt", "model")
        model_panel.handle_action(
            view, "solve", {"solver": "shift-invert", "mode_count": 6}
        )
        run = runtime.results[runtime.current_model].data
        panel = view.addons.resolve_panel_widget("elastnetmt", "sampling")
        messages = []
        panel.send = messages.append
        panel.handle_action(view, "preview", {"modes": "0", "coefficients": "0.4"})
        expected_label = (
            "LinDelInt prepared map" if prepared_maps else "LinDelInt (vectorized)"
        )
        assert messages[-1]["state"]["summary"]["Interpolation"] == expected_label
        cache = runtime._mode_interpolation_cache

        panel.handle_action(
            view,
            "sample",
            {
                "design": "traverse",
                "modes": "2,5",
                "coefficients": "-1,0.25",
                "count": 3,
            },
        )
        assert messages[-1]["state"]["summary"]["Interpolation"] == expected_label
        assert runtime._mode_interpolation_cache is cache
        assert len(builds) == int(prepared_maps)
        result = next(reversed(runtime.results.values())).data
        baseline = enm.traverse_modes(
            run.model,
            (2, 5),
            weights=[-1, 0.25],
            direction="positive",
            steps_per_direction=2,
            spectrum=run.spectrum,
        )
        actual_xyz = msm.get(result.molecular_system, coordinates=True)
        expected_xyz = msm.get(baseline.molecular_system, coordinates=True)
        np.testing.assert_array_equal(
            enm.pyunitwizard.get_value(actual_xyz, to_unit="nm"),
            enm.pyunitwizard.get_value(expected_xyz, to_unit="nm"),
        )
        assert result.attribution["references"] == baseline.attribution["references"]
        view.load(source)
        assert runtime._mode_interpolation_cache is None
    finally:
        view.close()
        msv.addons.clear()


def test_studio_prepared_181l_mechanics_round_trip():
    import molsysmt as msm

    from elastnetmt import pyunitwizard as puw

    pytest.importorskip("openmm")
    msv = pytest.importorskip("molsysviewer")
    data = msm.systems["T4 lysozyme L99A"]["t4_lysozyme_L99A.h5msm"]
    source = msm.convert(data, selection='molecule_type == "protein"')
    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.MolSysView()
    try:
        view.load(source)
        view.addons.enable("elastnetmt")
        runtime = view.addons.elastnetmt
        model = view.addons.resolve_panel_widget("elastnetmt", "model")
        model.handle_action(view, "solve", {"cutoff": "8 angstrom", "solver": "dense"})
        sampling = view.addons.resolve_panel_widget("elastnetmt", "sampling")
        sampling.handle_action(
            view,
            "sample",
            {
                "design": "traverse",
                "modes": "0,2",
                "coefficients": "1,-0.5",
                "count": 2,
                "path_rms": "0.2 angstrom",
                "reconstruction": "residue",
            },
        )
        geometric = next(reversed(runtime.results.values()))
        assert geometric.kind == "samples"
        panel = view.addons.resolve_panel_widget("elastnetmt", "results")
        messages = []
        panel.send = messages.append
        panel.handle_action(view, "minimize", {"prepared": False})
        assert messages[-1]["state"]["status"] == "error"
        assert next(reversed(runtime.results.values())).key == geometric.key
        panel.handle_action(
            view,
            "minimize",
            {
                "prepared": True,
                "max_iterations": 40,
                "force_tolerance": "60 kJ/mol/nm",
            },
        )
        status = messages[-1]["state"]
        assert status["status"] == "done", status
        summary = status["summary"]
        assert summary["Force field"] == "AMBER14"
        assert summary["Molecular input"] == "Matched"
        assert summary["Converged structures"] == "2 / 2"
        assert summary["Target RMS error"].endswith(" angstrom")
        assert summary["Force RMS"].endswith(" kJ/mol/nm")
        assert summary["Force-field energy"].endswith(" kJ/mol")
        assert summary["Restraint energy"].endswith(" kJ/mol")
        refined = next(reversed(runtime.results.values()))
        assert refined.data.parameters["max_iterations"] == 40
        assert refined.data.parameters["force_tolerance"]["value"] == 60

        panel.handle_action(view, "save", {})
        download = next(
            message for message in messages if message["type"] == "download"
        )
        panel.handle_action(view, "load", download)
        status = messages[-1]["state"]
        assert status["status"] == "done", status
        reopened = next(reversed(runtime.results.values()))
        assert reopened.kind == "refined"
        assert reopened.data.parameters == refined.data.parameters
        assert reopened.data.attribution == refined.data.attribution
        np.testing.assert_array_equal(reopened.data.atom_map, refined.data.atom_map)
        xyz = msm.get(refined.data.molecular_system, coordinates=True)
        restored_xyz = msm.get(reopened.data.molecular_system, coordinates=True)
        np.testing.assert_array_equal(
            puw.get_value(restored_xyz, to_unit="nm"), puw.get_value(xyz, to_unit="nm")
        )

        panel.handle_action(view, "dynamics", {"steps": 2})
        status = messages[-1]["state"]
        assert status["status"] == "done", status
        guided = next(reversed(runtime.results.values()))
        assert guided.kind == "guided"
        assert guided.fingerprint == geometric.fingerprint
        np.testing.assert_array_equal(guided.data.integration_steps, [0, 2])

        panel.handle_action(view, "pick", {"key": reopened.key})
        panel.handle_action(view, "umbrella", {"steps": 2})
        status = messages[-1]["state"]
        assert status["status"] == "done", status
        assert status["summary"]["Umbrella windows"] == 2
        assert status["summary"]["Samples per window"] == "1, 1"
        umbrella = next(reversed(runtime.results.values()))
        assert umbrella.kind == "umbrella"
        assert umbrella.fingerprint == geometric.fingerprint
        np.testing.assert_array_equal(umbrella.data.sample_counts, [1, 1])
    finally:
        view.close()
        msv.addons.clear()


def test_studio_discards_worker_completion_after_source_change(network_pdb):
    msv = pytest.importorskip("molsysviewer")
    from molsysviewer_elastnetmt.studio import dispatch

    async def exercise():
        msv.addons.discover(modules=["molsysviewer_elastnetmt"])
        view = msv.MolSysView()
        view.addons.enable("elastnetmt")
        view.load(str(network_pdb))
        release = Event()
        received = []
        retired = asyncio.Event()

        def work():
            if not release.wait(5):
                raise TimeoutError("Studio test worker was not released")
            return "obsolete result"

        def failed(error):
            received.append(error)
            retired.set()

        try:
            dispatch(view, work, received.append, failed)
            view.load(str(network_pdb))
            release.set()
            await asyncio.wait_for(retired.wait(), timeout=5)
            assert len(received) == 1
            assert "molecular input" in str(received[0])
            assert view.addons.elastnetmt._job is None
        finally:
            release.set()
            view.close()
            msv.addons.clear()

    asyncio.run(exercise())
