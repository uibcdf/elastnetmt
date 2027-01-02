"""Exercise scientific Studio actions with the real viewer and bundled 181L."""

import asyncio
import json
from base64 import b64encode
from importlib.resources import files
from threading import Event

import numpy as np
import pytest


def test_reopened_representatives_keep_diagnostics_and_molecular_view(
    representative_archive, tmp_path
):
    import elastnetmt as enm

    msv = pytest.importorskip("molsysviewer")
    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.View()
    try:
        view.addons.enable("elastnetmt")
        panel = view.addons.resolve_panel_widget("elastnetmt", "results")
        messages = []
        panel.send = messages.append

        def act(action, **payload):
            panel.handle_action(view, action, payload)
            state = messages[-1]["state"]
            assert state["status"] != "error", state
            return state

        saved = enm.SampledConformations.load(representative_archive)
        row = saved.parameters["dynamics"]["records"][0]
        row["minimization_report"].update(
            iterations=0,
            stop_reason="engine_returned",
            converged=None,
            force_rms=None,
            last_reported_constraint_error=None,
        )
        row.update(minimization_converged=False, minimization_force_rms=None)
        path = tmp_path / "mixed.npz"
        saved.save(path)
        state = act("load", name=path.name, data=b64encode(path.read_bytes()).decode())
        assert state["has_representatives"] and state["can_show"]
        assert state["summary"]["Structures"] == 3
        assert state["summary"]["Representatives"] == 2
        assert state["summary"]["Unmeasured"] == 1
        assert state["summary"]["Unconverged"] == 1
        assert state["summary"]["Budget exhausted"] == 1
        assert state["summary"]["Convergence policy"] == "Continue"
        assert state["has_generation_summary"]
        state = act("generations")
        assert state["columns"] == [
            "Generation",
            "Representatives",
            "Converged",
            "Unconverged",
            "Unmeasured",
            "Early returns",
            "Budget exhausted",
        ]
        assert [entry["cells"] for entry in state["rows"]] == [
            [1, 1, 0, 0, 1, 0, 0],
            [2, 1, 0, 1, 0, 0, 1],
        ]
        assert act("next_rows")["rows"] == state["rows"]
        assert not act("refresh")["inspecting_scientific"]
        state = act("representatives")
        assert state["inspecting_scientific"] and not state["next_rows"]
        assert "Gradient RMS (kJ/mol/nm)" in state["columns"]
        first, second = [entry["cells"] for entry in state["rows"]]
        assert first[:5] == [1, 1, 0, "Unmeasured", None]
        assert first[6:9] == [0, "Engine returned", None]
        assert second[:4] == [2, 2, 1, "Unconverged"]
        assert second[6:8] == [4, "Budget exhausted"]
        assert act("previous_rows")["rows"] == state["rows"]
        assert not act("refresh")["inspecting_scientific"]
        presentation = act("show")["presentation"]
        assert (
            view.addons.manager.presentations.get(presentation).player.n_structures == 3
        )
        view.addons.manager.presentations.close(presentation)
    finally:
        view.close()


def test_generation_table_pages_by_generation_and_handles_legacy_stops(
    representative_archive,
):
    from dataclasses import replace

    import elastnetmt as enm

    pytest.importorskip("molsysviewer")
    from molsysviewer_elastnetmt.panels.results import _numeric_table

    source = enm.load_result(representative_archive)
    # Two representatives per generation. Structure zero is never a result row.
    records = [
        dict(
            structure_index=i,
            minimization_converged=i % 2 == 0,
            minimization_force_rms={
                "value": 5.0 if i % 2 == 0 else 12.0,
                "unit": "kJ/mol/nm",
            },
            potential_energy={"value": -1.0, "unit": "kJ/mol"},
            minimization_stop={"iterations": 3, "stop_reason": "engine_returned"},
        )
        for i in range(1, 131)
    ]
    generations = np.r_[0, np.repeat(np.arange(1, 66), 2)]
    settings = dict(records=records, constraint_count=0, require_convergence=False)
    data = replace(
        source,
        parameters={"dynamics": settings},
        generations=generations,
        parents=np.r_[-1, np.repeat(np.maximum(0, 2 * np.arange(65) - 1), 2)],
    )
    first = _numeric_table("generational", data, 0, by_generation=True)
    assert len(first["rows"]) == 64 and first["next_rows"]
    last = _numeric_table("generational", data, 1, by_generation=True)
    assert last["previous_rows"] and not last["next_rows"]
    assert last["rows"] == [{"cells": [65, 2, 1, 1, 0, 1, 0]}]
    details = _numeric_table("generational", data, 2)
    assert details["rows"][0]["cells"][-2:] == [3, "Engine returned"]
    assert "Force RMS (kJ/mol/nm)" in details["columns"]
    del settings["require_convergence"]
    for row in records:
        del row["minimization_stop"]
    last = _numeric_table("generational", data, 1, by_generation=True)
    assert last["rows"][0]["cells"] == [65, 2, 1, 1, 0, "Not recorded", "Not recorded"]
    assert "Stop" not in _numeric_table("generational", data, 0)["columns"]


def test_automatic_dense_studio_recipe_reopens_the_requested_window():
    import molsysmt as msm

    msv = pytest.importorskip("molsysviewer")
    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.View()
    try:
        view.load(msm.systems["Trp-Cage"]["1l2y.pdb"])
        view.addons.enable("elastnetmt")
        runtime = view.addons.elastnetmt

        def act(panel_name, action, **payload):
            panel = view.addons.resolve_panel_widget("elastnetmt", panel_name)
            messages = []
            panel.send = messages.append
            panel.handle_action(view, action, payload)
            assert messages[-1]["state"]["status"] != "error", messages[-1]["state"]

        act("model", "solve", solver="auto", mode_count=3)
        run = runtime.results[runtime.current_model].data
        assert run.recipe["solved_with"] == "dense"
        assert run.summary["n_modes"] == 3 < run.summary["total_modes"]
        assert run.spectrum.perturbation_response().n_modes == 3
        for recipe, expected in (
            (run.recipe, 3),
            (
                {k: v for k, v in run.recipe.items() if k != "spectrum_scope"},
                run.summary["total_modes"],
            ),
        ):
            act(
                "results",
                "load",
                name="model.json",
                data=b64encode(json.dumps(recipe).encode()).decode(),
            )
            act("results", "show")
            rebuilt = runtime.results[runtime.current_model].data
            assert len(rebuilt.eigenvalues) == expected
            np.testing.assert_allclose(rebuilt.eigenvalues[:3], run.eigenvalues)
    finally:
        view.close()


def test_results_open_native_scientific_archives_and_page_numeric_axes(tmp_path):
    import molsysmt as msm

    import elastnetmt as enm

    msv = pytest.importorskip("molsysviewer")
    system = msm.systems["Trp-Cage"]["1l2y.pdb"]
    model = enm.AnisotropicNetworkModel(system, pbc=False)
    ids = model.atom_indices.tolist()
    atom_map = dict(zip(ids, ids))
    response = enm.directional_response(model, [[1.0, 0.0, 0.0]], n_modes=5)
    empirical = enm.compare_empirical_dynamics(
        model, system, atom_map=atom_map, n_modes=5
    )
    domains = enm.dynamic_domains(model, 2, n_modes=5)
    target = enm.pyunitwizard.quantity(np.ones((model.n_nodes, 3)), "nm")
    fit = enm.fit_directional_response(model, target, n_modes=5)
    contacts = enm.fit_contact_forces(model, target, n_modes=5)
    masses = enm.pyunitwizard.quantity(np.full(model.n_nodes, 110.0), "dalton")
    frequencies = enm.vibrational_modes(model, masses, "2 kJ/mol/nm**2", n_modes=3)
    spring_fit = enm.fit_heterogeneous_springs(
        model, model.get_distance_fluctuations(model._network.edges), max_iterations=1
    )
    law = enm.compare_spring_laws(
        {
            "uniform": model,
            "inverse": enm.AnisotropicNetworkModel(
                system, pbc=False, spring=enm.InversePowerSpring()
            ),
        },
        {"observation": system},
        atom_maps={"observation": atom_map},
        n_modes=5,
    )
    quartet = msm.chemical_states.get_dihedral_quartets(
        model.molecular_system, phi=True
    )[1]
    modes = enm.torsional_modes(model, quartet)
    samples = enm.sample_torsional_modes(
        model, modes, enm.pyunitwizard.quantity([[0], [0.01]], "nm")
    )
    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.View()
    try:
        view.addons.enable("elastnetmt")
        panel = view.addons.resolve_panel_widget("elastnetmt", "results")
        messages = []
        panel.send = messages.append

        def act(action, **payload):
            panel.handle_action(view, action, payload)
            state = messages[-1]["state"]
            assert state["status"] != "error", state
            return state

        for result, kind in (
            (empirical, "empirical"),
            (domains, "domains"),
            (fit, "directional_fit"),
            (contacts, "contact_fit"),
            (frequencies, "frequencies"),
            (spring_fit, "spring_fit"),
            (modes, "torsional_modes"),
            (law, "spring_laws"),
            (response, "directional"),
            (samples, "torsional"),
        ):
            path = tmp_path / f"{kind}.npz"
            result.save(path)
            state = act(
                "load", name=path.name, data=b64encode(path.read_bytes()).decode()
            )
            assert state["result_kind"] == kind
            state = act("show")
            if kind == "torsional":
                assert state["can_minimize"]
                assert (
                    view.addons.manager.presentations.get(
                        state["presentation"]
                    ).player.n_structures
                    == 2
                )
            else:
                assert state["rows"] and state["columns"]
            if kind == "directional":
                assert len(state["rows"]) == 64
                assert act("next_rows")["rows"][0]["cells"][:3] == [ids[3], 0, ids[4]]
                assert act("previous_rows")["rows"][0]["cells"][:3] == [
                    ids[0],
                    0,
                    ids[0],
                ]
    finally:
        view.close()


def test_results_receive_calibration_and_partner_archives(tmp_path):
    import molsysmt as msm

    import elastnetmt as enm

    msv = pytest.importorskip("molsysviewer")
    puw = enm.pyunitwizard
    xyz = np.random.default_rng(7).normal(size=(1, 8, 3))
    system = msm.convert(puw.quantity(xyz, "nm"), to_form="molsysmt.MolSys")
    msm.set(system, b_factor=puw.quantity(np.arange(1.0, 9.0)[None, :], "angstrom**2"))
    model = enm.GaussianNetworkModel(system, selection="all", cutoff="all", pbc=False)
    b_model = enm.AnisotropicNetworkModel(
        system, selection="all", cutoff="all", pbc=False
    )
    comparison = enm.compare_b_factors(b_model, [5, 1, 7])
    prediction = enm.predict_b_factors(b_model, comparison, nodes=[2])
    partner = enm.compare_partner_representations(
        model,
        [0, 1, 2, 3],
        [4, 5, 6, 7],
        reduced_partner=[4, 5],
        footprint=[0, 1, 2],
        match_effective_stiffness=True,
        sources=[1, 3],
        receivers=[0, 1, 3],
    )
    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.View()
    try:
        view.addons.enable("elastnetmt")
        panel = view.addons.resolve_panel_widget("elastnetmt", "results")
        messages = []
        panel.send = messages.append

        def act(action, **payload):
            panel.handle_action(view, action, payload)
            return messages[-1]["state"]

        def reopen(result):
            path = tmp_path / f"{type(result).__name__}.npz"
            result.save(path)
            return act(
                "load", name=path.name, data=b64encode(path.read_bytes()).decode()
            )

        state = reopen(comparison)
        assert state["result_kind"] == "b_factor_comparison", state
        assert state["summary"]["Calibration source"] == "Fitted on these observations"
        assert float(state["summary"]["Pearson correlation"]) == pytest.approx(
            comparison.correlation, rel=1e-5
        )
        assert float(state["summary"]["RMSE (Å²)"]) == pytest.approx(
            puw.get_value(comparison.rmse, to_unit="angstrom**2"), rel=1e-5
        )
        state = act("show")
        assert "Observed B factor (Å²)" in state["columns"]
        assert [row["cells"][0] for row in state["rows"]] == [5, 1, 7]
        assert float(state["rows"][0]["cells"][2]) == pytest.approx(6.0)

        state = reopen(prediction)
        assert state["summary"]["Calibration source"] == comparison.parameters["digest"]
        assert "RMSE (Å²)" not in state["summary"]
        state = act("show")
        assert state["columns"] == ["Atom index", "Predicted B factor (Å²)"]
        assert state["rows"][0]["cells"][0] == 2

        state = reopen(partner)
        selected = state["selected_key"]
        assert state["summary"]["Relaxed receptor stiffness matched"] == "Yes"
        assert state["summary"]["Common pairs"] == int(partner.paired_counts.sum())
        state = act("show")
        assert "Explicit Δ sensitivity (normalized)" in state["columns"]
        assert [row["cells"][:2] for row in state["rows"]] == [
            [int(atom), int(count)]
            for atom, count in zip(
                partner.receiver_atoms, partner.paired_counts, strict=True
            )
        ]

        state = reopen(partner.explicit)
        assert state["status"] == "error"
        assert (
            "PartnerResponse" in state["error"]
            and "elastnetmt.load_result" in state["error"]
        )
        state = act("show")
        assert state["selected_key"] == selected
        assert state["result_kind"] == "partner_representations"
    finally:
        view.close()


def test_detached_communication_covariance_and_genomic_results(tmp_path):
    import molsysmt as msm

    import elastnetmt as enm

    msv = pytest.importorskip("molsysviewer")
    model = enm.GaussianNetworkModel(
        msm.systems["Trp-Cage"]["1l2y.pdb"], cutoff="10 angstrom", pbc=False
    )
    passage = enm.passage_times(model, [3], [0, 5])
    trees = enm.spanning_tree_statistics(model, paths=[[0, 2], [0, 1, 2]])
    anm = enm.AnisotropicNetworkModel(
        msm.systems["Trp-Cage"]["1l2y.pdb"],
        cutoff="25 angstrom",
        pbc=False,
        spring=enm.HinsenSpring(),
    )
    work = enm.site_restraint_work(anm, [[0, 1, 2]], n_modes=3)
    auto = enm.find_spanning_tree_paths(model, 0, 2, max_path_nodes=4)
    matched = enm.compare_spanning_tree_paths(auto, auto)
    empty = enm.find_spanning_tree_paths(
        model,
        *np.argwhere(np.triu(~model.contacts.astype(bool), 1))[0],
        max_path_nodes=2,
    )
    entropy = enm.entropy_transfer(model, [[3, 5]], [0.1, 1.0])
    covariance = enm.prs_from_covariance(
        enm.pyunitwizard.quantity(np.eye(6), "nm**2"),
        atom_indices=[3, 5],
        layout="node-major",
        alignment="fixed Cartesian",
    )
    bins = [("chr22", 0, 1000), ("chr22", 1000, 2000)]
    genomic = enm.hic_gnm([[0, 1], [1, 0]], bins, assembly="demo").analyze()
    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.View()
    try:
        view.addons.enable("elastnetmt")
        panel = view.addons.resolve_panel_widget("elastnetmt", "results")
        messages = []
        panel.send = messages.append
        for order, (result, kind, column) in enumerate(
            (
                (passage, "passage_times", "Commute (steps)"),
                (trees, "spanning_trees", "Tree probability"),
                (work, "configurational_work", "Local work (kJ/mol)"),
                (matched, "tree_path_comparison", "Δ probability"),
                (empty, "spanning_trees", "Tree probability"),
                (entropy, "entropy_transfer", "Net (nat)"),
                (covariance, "covariance_response", "Raw (nm⁴)"),
                (genomic, "hic_gnm", "Source interval"),
            )
        ):
            path = tmp_path / f"{order}-{kind}.npz"
            result.save(path)
            panel.handle_action(
                view,
                "load",
                {"name": path.name, "data": b64encode(path.read_bytes()).decode()},
            )
            state = messages[-1]["state"]
            assert state["status"] != "error", state
            assert state["result_kind"] == kind
            panel.handle_action(view, "show", {})
            state = messages[-1]["state"]
            assert state["status"] != "error", state
            assert column in state["columns"] and state["rows"]
            if result is matched:
                assert state["summary"]["Shared"] == len(auto.path_nodes)
                cells = state["rows"][0]["cells"]
                assert cells[0] == "Shared"
                assert cells[1] == cells[2] == " → ".join(map(str, auto.path_atoms[0]))
                assert float(cells[5]) == 0
            if result is empty:
                assert state["summary"]["Paths found"] == 0
                assert state["rows"][0]["cells"][0] == "Contact"
            if result is work:
                assert state["summary"]["Positive modes"] == 3
                assert state["summary"]["Supported nodes"] == int(work.supported.sum())
                atom, count, value = state["rows"][0]["cells"]
                assert atom == work.node_atoms[0] and count == work.neighbor_counts[0]
                assert float(value) == pytest.approx(work.work[0], rel=1e-5)
            if result is trees:
                first = state["rows"][0]["cells"]
                assert first[:2] == ["Path", " → ".join(map(str, trees.path_atoms[0]))]
                assert float(first[3]) == pytest.approx(
                    trees.path_probabilities[0], rel=1e-5
                )
                assert float(first[4]) == pytest.approx(
                    trees.conditional_path_probabilities[0], rel=1e-5
                )
                assert state["rows"][2]["cells"][0] == "Contact"
    finally:
        view.close()


def test_181l_studio_response_roundtrip_and_signed_mode_path(tmp_path):
    import molsysmt as msm

    import elastnetmt as enm
    from elastnetmt import pyunitwizard as puw

    msv = pytest.importorskip("molsysviewer")
    from molsysviewer_elastnetmt.studio import add_result

    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.View(debug_js=True)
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
        assert act("modes", "pick", key="1")["expanded_key"] == 1
        assert act("modes", "pick", key="1")["expanded_key"] is None
        assert view.shapes.get("elastnetmt:draw") is None
        state = act("modes", "toggle_mode", key="1")
        assert state["rows"][1]["action"]["label"] == "Hide"
        assert state["rows"][1]["visible"]
        assert state["expanded_key"] is None
        state = act("modes", "toggle_mode", key="1")
        assert state["rows"][1]["action"]["label"] == "Show"
        assert not state["rows"][1]["visible"]
        assert not view.shapes.get("elastnetmt:draw").info()["visible"]
        act("modes", "toggle_mode", key="1")
        assert view.shapes.get("elastnetmt:draw") is not None
        vectors = next(
            message["options"]["vectors"]
            for message in reversed(view._shape_history)
            if message["op"] == "add_displacement_vectors"
        )
        np.testing.assert_allclose(np.linalg.norm(vectors) / np.sqrt(162), 3.0)
        act("modes", "pick", key="1")
        act(
            "modes",
            "settings",
            arrow_rms="4",
            reverse_arrows=True,
            arrow_scheme="solid",
            arrow_color="#3355cc",
            color_groups=True,
            group_palette="blue-white-red",
        )
        mode = act("modes", "refresh")
        assert mode["selected_key"] == 1
        assert mode["fields"]["arrow_rms"] == pytest.approx(4)
        assert mode["fields"]["reverse_arrows"]
        reversed_arrows = next(
            message["options"]
            for message in reversed(view._shape_history)
            if message["op"] == "add_displacement_vectors"
        )
        assert reversed_arrows["palette"] == [0x3355CC, 0x3355CC]
        np.testing.assert_allclose(
            reversed_arrows["vectors"], np.asarray(vectors) * (-4 / 3)
        )
        assert act("modes", "pick", key="2")["fields"]["arrow_rms"] == 3
        assert act("modes", "pick", key="1")["fields"]["arrow_rms"] == 4
        colors = view.regions.get("elastnetmt:mode-colors")
        assert colors.visible
        assert 162 < len(colors.atom_indices) < msm.get(view.molsys, n_atoms=True)
        act("modes", "toggle_mode", key="1")
        assert not colors.visible
        act("modes", "toggle_mode", key="1")
        coordinates = msm.get(view.molsys, coordinates=True)
        original = view.molsys
        swing = act("modes", "swing", arrow_rms="0.3", reverse_arrows=True)
        child = view.addons.manager.presentations.get(swing["presentation"])
        assert child.player.n_structures == 32 and child.player.is_playing
        assert view.player.n_structures == 1 and runtime.current_model == model_key
        np.testing.assert_array_equal(
            puw.get_value(msm.get(view.molsys, coordinates=True), to_unit="nm"),
            puw.get_value(coordinates, to_unit="nm"),
        )
        samples = next(reversed(runtime.results.values())).data
        coefficients = puw.get_value(samples.coefficients, to_unit="angstrom")
        np.testing.assert_allclose(coefficients[[0, 8, 24], 0], [0, -0.3, 0.3])
        state = act("modes", "swing_canvas")
        assert child.closed
        assert state["swing_active"] and state["rows"][1]["visible"]
        assert view.player.n_structures == 33 and view.player.index == 1
        assert runtime.current_model == model_key
        state = act("modes", "stop_swing")
        assert not state["swing_active"]
        assert view.molsys is original and view.player.index == 0
        assert view.player.n_structures == 1 and runtime.current_model == model_key
        assert view.shapes.get("elastnetmt:draw").info()["visible"]
        swing = act("modes", "swing", arrow_rms="0.3")
        child = view.addons.manager.presentations.get(swing["presentation"])
        act("modes", "stop_swing")
        assert child.closed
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

        act("modes", "overlay_settings", contact_radius="0.45", contact_color="#ff8877")
        links = next(
            item["options"]
            for item in reversed(view._shape_history)
            if item["op"] == "add_network_links"
        )
        np.testing.assert_allclose(links["radii"], 0.45)
        assert set(links["colors"]) == {0xFF8877}

        whole_representation = view.whole.representation
        ellipsoids = "elastnetmt:ellipsoids"
        assert act("modes", "ellipsoids")["toggles"]["ellipsoids"]
        ellipsoid = view.shapes.get(ellipsoids)
        glyphs = next(
            item["options"]
            for item in reversed(view._shape_history)
            if item["op"] == "add_anisotropy_ellipsoids"
        )
        assert np.median(np.asarray(glyphs["eigenvalues"])[:, 0]) == pytest.approx(1)
        assert not act("modes", "ellipsoids")["toggles"]["ellipsoids"]
        assert not ellipsoid.info()["visible"]
        act("modes", "overlay_settings", ellipsoid_scale="2")
        assert act("modes", "ellipsoids")["toggles"]["ellipsoids"]
        glyphs = next(
            item["options"]
            for item in reversed(view._shape_history)
            if item["op"] == "add_anisotropy_ellipsoids"
        )
        assert glyphs["scale"] == 2

        state = act("modes", "fluctuations")
        assert state["toggles"]["fluctuations"]
        assert "Mean-square motion from 12 positive modes" in state["message"]
        fluctuation_colors = view.regions.get("elastnetmt:fluctuations")
        assert fluctuation_colors.visible and fluctuation_colors.representation is None
        assert not act("modes", "fluctuations")["toggles"]["fluctuations"]
        assert not fluctuation_colors.enabled
        assert act("modes", "fluctuations")["toggles"]["fluctuations"]
        assert view.regions.get("elastnetmt:fluctuations") is fluctuation_colors
        assert view.whole.visible and view.whole.representation == whole_representation

        for quantity, label, expected_values in (
            ("eigenvalue", "Eigenvalue (model units)", run.eigenvalues),
            (
                "frequency",
                "Frequency (cycles per model time unit)",
                np.sqrt(run.eigenvalues) / (2 * np.pi),
            ),
        ):
            act("modes", "spectrum_plot", spectrum_quantity=quantity)
            spectrum = next(
                card
                for message in view.build_popup_scene_snapshot("canvas")
                if message["op"] == "set_result_plots"
                for card in message["cards"]
                if card["tag"] == "elastnetmt-spectrum"
            )
            assert spectrum["y_label"] == label
            np.testing.assert_allclose(
                [point["value"] for point in spectrum["points"]], expected_values
            )

        for overlay in ("ellipsoids", "fluctuations"):
            act("modes", overlay)

        view.selections.add_selection("Site 99", "group_id == 99")
        options = act("response", "refresh")["options"]["source_input"]
        assert {"value": "saved:Site 99", "label": "Site 99"} in options
        state = act("response", "calculate", sources="saved:Site 99")
        assert state["receiver_range"] == "1–64 of 162 receivers"
        assert "A:99" in state["summary"]["Profile"]
        state = act("response", "next_page")
        assert state["receiver_range"] == "65–128 of 162 receivers"
        assert state["previous_page"]
        state = act("response", "previous_page")
        assert state["receiver_range"] == "1–64 of 162 receivers"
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
            "sampling",
            "sample",
            modes="0,1",
            coefficients="0.5,-0.25",
            count=3,
            reconstruction="radial",
            interpolation_scope="component",
        )
        sampling_result = next(reversed(runtime.results.values()))
        samples = sampling_result.data
        assert samples.parameters["interpolation_engine"] == "scipy_rbf_linear"
        assert samples.parameters["interpolation_scope"] == "component"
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
        fresh = msv.View()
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
            assert messages[-1]["state"]["parameters"]["Coverage"] == "geometric"
            assert messages[-1]["state"]["references"]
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

        target = msm.extract(samples.molecular_system, structure_indices=2)
        adaptive = enm.adaptive_anm(
            run.model,
            target,
            target_selection=samples.node_indices_on_output.tolist(),
            n_modes=2,
            max_steps=3,
            sparse=True,
        )
        adaptive_result = add_result(
            view, "adaptive", "Adaptive ANM path", adaptive, run.recipe
        )
        state = act("results", "pick", key=adaptive_result.key)
        assert state["summary"]["Path converged"] == (
            "Yes" if adaptive.converged else "No"
        )
        state = act("results", "show")
        child = view.addons.manager.presentations.get(state["presentation"])
        assert child.player.n_structures == state["summary"]["Structures"]
        view.addons.manager.presentations.close(state["presentation"])

        state = act(
            "sampling",
            "sample",
            design="generational",
            modes="0,1",
            weights="1,-0.5",
            path_rms="0.35 angstrom",
        )
        generations = next(reversed(runtime.results.values())).data
        assert generations.parameters["relative_coefficients"] == [[1, -0.5], [-1, 0.5]]
        assert generations.parameters["samples_per_parent"] == 2
        child = view.addons.manager.presentations.get(state["presentation"])
        assert 2 <= child.player.n_structures <= 7
        view.addons.manager.presentations.close(state["presentation"])
        act("results", "pick", key=next(reversed(runtime.results)))
        state = act("results", "representatives")
        assert state["columns"] == ["Structure", "Generation", "Parent"]
        assert len(state["rows"]) == len(generations.parents) - 1
        assert not state["has_generation_summary"]
        assert "Converged" not in state["summary"]

        act("model", "solve", kind="gnm", solver="dense")
        first_gnm = runtime.current_model
        state = act("modes", "draw", mode_index=0)
        assert "Signed scalar mode" in state["message"]
        assert state["can_swing"] is False
        assert view.regions.get("elastnetmt:draw").visible
        act("modes", "toggle_mode", key="0")
        assert not view.regions.get("elastnetmt:draw").visible
        act("modes", "toggle_mode", key="0")
        assert view.regions.get("elastnetmt:draw").visible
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
        choices = act("compare", "refresh", comparison="spectra")["options"]
        assert choices["reference_result"][0]["value"] == runtime.current_model
        state = act(
            "compare",
            "spectra",
            count=3,
            reference_result=first_gnm,
            member_result=runtime.current_model,
        )
        assert state["summary"]["Shared nodes"] == 162
        assert len(state["rows"]) == 3

        state = act("response", "calculate", sources="all")
        assert state["summary"]["Profile"] == "Mean sensitivity"
        assert state["receiver_range"] == "1–64 of 162 receivers"
        assert state["source_range"] == "1–64 of 162 sources"
        state = act("response", "next_sources")
        assert state["source_range"] == "65–128 of 162 sources"
        chosen = state["options"]["profile_source"][0]
        state = act("response", "select_source", profile_source=chosen["value"])
        assert state["summary"]["Profile"] == chosen["label"]
        assert state["receiver_range"] == "1–64 of 162 receivers"

        view.load(source)
        assert runtime.current_model is None
        assert view.shapes.get("elastnetmt:draw") is None
        assert reopened.key in runtime.results
    finally:
        view.close()
        msv.addons.clear()


def test_181l_compare_validates_response_sources_and_pages_receivers():
    from copy import deepcopy

    import molsysmt as msm

    msv = pytest.importorskip("molsysviewer")
    from molsysviewer_elastnetmt.studio import add_result, source_fingerprint

    msv.addons.discover(modules=["molsysviewer_elastnetmt"])
    view = msv.View(debug_js=True)
    view.load(str(files("molsysmt").joinpath("data/pdb/181l.pdb")))
    view.addons.enable("elastnetmt")
    runtime = view.addons.elastnetmt
    messages = []
    panels = {
        kind: view.addons.resolve_panel_widget("elastnetmt", kind)
        for kind in ("model", "response", "compare", "results")
    }
    for panel in panels.values():
        panel.send = messages.append

    def act(kind, action, *, status="done", **payload):
        messages.clear()
        panels[kind].handle_action(view, action, payload)
        state = messages[-1]["state"]
        assert state["status"] == status, state
        return state

    try:
        act("model", "solve", cutoff="12 angstrom", mode_count=12)
        first_model = runtime.current_model
        act("response", "calculate", sources='group_id == "99"')
        reference = next(reversed(runtime.results.values()))
        act("model", "solve", cutoff="11 angstrom", mode_count=8)
        second_model = runtime.current_model
        act("response", "calculate", sources='group_id == "99"')
        member = next(reversed(runtime.results.values()))
        pair = {"reference_result": reference.key, "member_result": member.key}
        state = act("compare", "robustness", **pair)
        assert state["summary"]["Measure"] == "Self-response ratio"
        assert state["summary"]["Reference modes"].startswith("12 of ")
        assert state["summary"]["Comparison modes"].startswith("8 of ")
        assert state["receiver_range"] == "1–64 of 162 receivers"
        region = view.regions.get("elastnetmt:prs-robustness")
        assert region.visible and region.representation is None
        state = act("compare", "next_receivers")
        assert "A:99 · CA 768" in [row["cells"][0] for row in state["rows"]]
        state = act("compare", "next_receivers")
        assert state["receiver_range"] == "129–162 of 162 receivers"
        expected = member.data.sensitivity[-1] - reference.data.sensitivity[-1]
        assert state["rows"][-1]["cells"][1] == f"{expected:.5g}"
        assert not state["next_receivers"]

        act("response", "calculate", sources='group_id == "99"', normalize=False)
        raw = next(reversed(runtime.results.values()))
        state = act("compare", "refresh", comparison="robustness", measure="normalized")
        assert raw.key not in {
            entry["value"] for entry in state["options"]["member_result"]
        }
        state = act(
            "compare", "robustness", **{**pair, "member_result": raw.key}, measure="raw"
        )
        assert state["summary"]["Measure"] == "Mean-square response"
        expected_raw = raw.data.raw_sensitivity[0] - reference.data.raw_sensitivity[0]
        assert state["rows"][0]["cells"][1] == f"{expected_raw:.5g}"

        raw_comparison = next(reversed(runtime.results.values()))
        assert raw_comparison.kind == "prs_robustness"
        act("results", "pick", key=raw_comparison.key)
        act("results", "save")
        archive = next(message for message in messages if message["type"] == "download")
        state = act("results", "load", **archive)
        reopened = next(reversed(runtime.results.values()))
        assert state["summary"]["Molecular input"] == "Matched"
        assert state["summary"]["Measure"] == "Mean-square response"
        np.testing.assert_array_equal(reopened.data.deltas, raw_comparison.data.deltas)
        assert reopened.data.parameters == raw_comparison.data.parameters
        assert reopened.data.input_attribution == raw_comparison.data.input_attribution
        act("results", "show")
        assert view.regions.get("elastnetmt:prs-robustness") is region

        act(
            "compare",
            "spectra",
            reference_result=first_model,
            member_result=second_model,
        )
        modes = next(reversed(runtime.results.values()))
        assert modes.kind == "mode_comparison"
        act("results", "pick", key=modes.key)
        act("results", "save")
        archive = next(message for message in messages if message["type"] == "download")
        with msv.View() as fresh:
            fresh.addons.enable("elastnetmt")
            results = fresh.addons.resolve_panel_widget("elastnetmt", "results")
            results.send = messages.append
            results.handle_action(fresh, "load", archive)
            state = messages[-1]["state"]
            assert state["status"] == "done"
            assert (
                state["summary"]["Molecular input"] == "Detached" and state["can_show"]
            )
            restored = next(reversed(fresh.addons.elastnetmt.results.values()))
            assert (
                restored.data.parameters["studio_models"]
                == modes.data.parameters["studio_models"]
            )
            np.testing.assert_array_equal(restored.data.overlaps, modes.data.overlaps)
            results.handle_action(fresh, "show", {})
            state = messages[-1]["state"]
            assert state["inspecting_comparison"] and len(state["rows"]) == 5

        # Older archives can identify the source through ordered geometry and labels.
        native = add_result(
            view, "response", "Native archive", member.data, {"structure_index": 0}
        )
        act(
            "compare",
            "robustness",
            **{**pair, "member_result": native.key},
            measure="normalized",
        )
        relabelled = msm.copy(view.molsys)
        groups = msm.get(relabelled, element="group", n_groups=True)
        msm.set(
            relabelled, element="group", group_id=[f"other-{i}" for i in range(groups)]
        )
        other = deepcopy(member.data)
        other.metadata["node_map"]["group_id"] = [
            f"other-{i}" for i in other.metadata["node_map"]["group_index"]
        ]
        for source in ({"source": source_fingerprint(relabelled, 0)}, {}):
            unrelated = add_result(
                view,
                "response",
                "Unrelated source",
                other,
                {"structure_index": 0, **source},
            )
            state = act(
                "compare",
                "robustness",
                **{**pair, "member_result": unrelated.key},
                status="error",
            )
            assert (
                "molecular input" in state["error"]
                or "identifiers matching" in state["error"]
            )
        assert view.regions.get("elastnetmt:prs-robustness") is region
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
    view = msv.View()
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
    view = msv.View()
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
        view = msv.View()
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
