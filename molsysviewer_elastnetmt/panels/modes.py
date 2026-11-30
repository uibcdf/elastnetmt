from __future__ import annotations

from typing import Any

import molsysmt as msm
import numpy as np

from elastnetmt import pyunitwizard as puw
from elastnetmt._private.arguments import invalid

from ..adapters.anisotropy import build_local_anisotropy_eigendecomposition
from ..adapters.response import _paint_receivers
from ..runtime import (
    DEFAULT_ARROW_AMPLITUDE,
    ensure_runtime,
    record_event,
    set_overlay_visibility,
    update_overlay_parameters,
)
from ..studio import active_model
from .studio import StudioPanel, panel_script

_CONTACTS_TAG = "elastnetmt:contacts"

_ESM = panel_script(
    """
<form data-action="draw">
  <label>Positive mode index <input name="mode_index" type="number" min="0" value="0" required></label>
  <label>Arrow length (RMS)
    <input name="amplitude" value="__ARROW_AMPLITUDE__" aria-describedby="enm-arrow-help" required>
  </label>
  <small id="enm-arrow-help">Larger values make the arrows longer. A negative value reverses
  them. Click Show mode to apply the change. This controls the drawing scale.</small>
  <button type="submit" data-primary>Show mode</button>
  <div>
    <button type="submit" value="spectrum_plot">Plot spectrum</button>
    <button type="submit" value="fluctuations">Fluctuations</button>
    <button type="submit" value="ellipsoids">Anisotropy</button>
    <button type="submit" value="contacts" data-toggle="contacts" aria-pressed="false" formnovalidate>Contacts</button>
  </div>
  <small>Mode indices are zero-based. Select an eigenvalue row to draw its mode.</small>
  <small>Right-click the molecule or a drawn layer and open Add-ons for canvas shortcuts.
  Minimize Studio if it covers the molecule.</small>
</form>
""".replace("__ARROW_AMPLITUDE__", DEFAULT_ARROW_AMPLITUDE)
)


class ElastNetMTModesPanel(StudioPanel):
    _esm: str = _ESM

    def on_mount(self, view: Any) -> None:
        super().on_mount(view)
        runtime = ensure_runtime(view)
        self.push_state(self._build_state(runtime, view))

    def handle_action(self, view: Any, action_id: str, payload: dict) -> None:
        runtime = ensure_runtime(view)

        if action_id == "set_mode_index":
            idx = payload.get("mode_index")
            if isinstance(idx, int) and idx >= 0:
                runtime.active_mode_index = idx
                record_event(view, "panel_set_mode_index", mode_index=idx)
                self.push_state(self._build_state(runtime, view))

        elif action_id == "show_mode_vectors":
            idx = payload.get("mode_index", runtime.active_mode_index)
            self.push_state({**self._build_state(runtime, view), "status": "rendering"})
            try:
                n_vectors = self._run_show_vectors(view, runtime, idx)
                record_event(
                    view, "panel_show_mode_vectors", mode_index=idx, n_vectors=n_vectors
                )
                self.push_state({**self._build_state(runtime, view), "status": "done"})
            except Exception as exc:
                self.push_state(
                    {
                        **self._build_state(runtime, view),
                        "status": "error",
                        "error": str(exc),
                    }
                )
        else:
            super().handle_action(view, action_id, payload)

    def _run_show_vectors(self, view: Any, runtime: Any, mode_index: int) -> int:
        from ..adapters.modes import render_mode_vectors

        _, _, vectors = render_mode_vectors(
            view,
            selection=runtime.selection,
            cutoff=runtime.cutoff,
            mode_index=mode_index,
        )
        runtime.active_mode_index = mode_index
        return int(vectors.shape[0])

    def _build_state(self, runtime: Any, view: Any) -> dict:
        n_modes = self._get_n_modes(runtime, view)
        return {
            "mode_index": runtime.active_mode_index,
            "n_modes": n_modes,
            "model_kind": runtime.model_kind,
            "status": "idle",
            "error": None,
        }

    @staticmethod
    def _get_n_modes(runtime: Any, view: Any) -> int | None:
        if runtime.current_model is not None:
            return len(runtime.results[runtime.current_model].data.eigenvalues)
        return None

    def act(self, view, action_id, payload):
        runtime = ensure_runtime(view)
        if action_id == "refresh" and runtime.current_model is None:
            self.report(
                message="Calculate a spectrum in Model first.",
                toggles={"contacts": _contacts_are_visible(view)},
                summary={},
                rows=[],
                columns=[],
            )
            return
        if action_id not in (
            "refresh",
            "draw",
            "fluctuations",
            "ellipsoids",
            "contacts",
            "spectrum_plot",
        ):
            return
        run = active_model(view)
        index = run.recipe["structure_index"]
        mode = runtime.active_mode_index
        if action_id == "draw":
            mode = int(payload.get("key", payload.get("mode_index", mode)))
        summary = run.summary
        message = "Select a positive mode to inspect it."
        if action_id == "spectrum_plot":
            model_key = runtime.current_model

            def inspect(event):
                if runtime.current_model != model_key:
                    return {
                        "message": "Activate the model that produced this spectrum."
                    }
                self.act(view, "draw", {**payload, "key": event["key"]})

            view.addons.manager.result_plots.show(
                "elastnetmt",
                [
                    {"key": str(i), "label": f"Mode {i}", "value": value}
                    for i, value in enumerate(summary["eigenvalues"])
                ],
                inspect,
                title="Positive spectrum",
                tag="elastnetmt-spectrum",
            )
        elif action_id != "refresh":
            message = render_mode_overlay(
                view,
                run,
                action_id,
                mode=mode,
                amplitude=payload.get("amplitude"),
                toggle_contacts=True,
            )
        self.report(
            message=message,
            toggles={"contacts": _contacts_are_visible(view)},
            fields={
                "mode_index": runtime.active_mode_index,
                "amplitude": runtime.arrow_amplitude,
            },
            table_action="draw",
            columns=["Mode", "Eigenvalue"],
            rows=[
                {"key": i, "cells": [i, f"{value:.6g}"]}
                for i, value in enumerate(summary["eigenvalues"])
            ],
            focus_key=mode if "key" in payload else None,
            summary={
                "Structure": index,
                "Solver": summary["solver"],
                "Null modes": run.nullity,
                "Positive modes": f"{summary['n_modes']} / {summary['total_modes']}",
                "Eigenvalue units": "Normalized model units",
            },
        )


def _contacts_are_visible(view):
    shape = view.shapes.get(_CONTACTS_TAG)
    return bool(shape is not None and shape.info()["visible"])


def render_mode_overlay(
    view, run, action_id, *, mode, amplitude=None, toggle_contacts=False
):
    runtime = ensure_runtime(view)
    structure_index = run.recipe["structure_index"]
    tag = f"elastnetmt:{action_id}"
    shape = view.shapes.get(tag)
    amplitude = runtime.arrow_amplitude if amplitude is None else amplitude
    if action_id == "draw" and not 0 <= mode < len(run.eigenvalues):
        invalid("mode_index", f"a mode index in 0–{len(run.eigenvalues) - 1}")
    if action_id == "contacts" and shape is not None:
        if toggle_contacts and shape.info()["visible"]:
            view.shapes.hide(tag)
            set_overlay_visibility(runtime, tag, False)
            return "Contacts hidden."
        settings = runtime.overlay_parameters.get(tag, {})
        if settings.get("result") == runtime.current_model:
            view.set_structure(structure_index)
            view.shapes.show(tag)
            set_overlay_visibility(runtime, tag, True)
            return "Contacts shown."
    view.set_structure(structure_index)
    atoms = run.model.atom_indices.tolist()
    with view.attributed_to("elastnetmt"), view.shapes.derived_from([structure_index]):
        if shape is not None:
            view.shapes.delete(tag)
        message = _draw(
            view, run, atoms, structure_index, mode, action_id, tag, amplitude
        )
    if action_id == "draw":
        runtime.active_mode_index = mode
        if run.recipe["kind"] != "gnm":
            runtime.arrow_amplitude = amplitude
    set_overlay_visibility(runtime, tag, True)
    update_overlay_parameters(
        runtime,
        tag,
        kind=action_id,
        mode_index=mode,
        structure_index=structure_index,
        result=runtime.current_model,
        amplitude=amplitude if action_id == "draw" else None,
    )
    return message


def _draw(view, run, atoms, structure_index, mode, action_id, tag, amplitude):
    if action_id == "contacts":
        edges = run.model._network.edges
        if run.recipe["kind"] in ("vsa", "rtb"):
            invalid("model", "the unreduced parent network for contact links")
        pairs = np.asarray(atoms)[edges].tolist()
        view.shapes.add_links(atom_pairs=pairs, radius="0.2 angstrom", tag=tag)
        return f"{len(pairs)} contact links"
    if action_id == "fluctuations":
        values = run.spectrum.get_fluctuations()
        _paint_receivers(view, np.asarray(atoms), values, "viridis", tag)
        return f"Fluctuations {min(values):.4g} to {max(values):.4g} in normalized model units"
    if action_id == "ellipsoids":
        if run.recipe["kind"] == "gnm":
            invalid("model", "a Cartesian model for anisotropy")
        count = min(len(run.eigenvalues), 20)
        values, vectors = build_local_anisotropy_eigendecomposition(run.spectrum, count)
        coordinates = msm.get(
            view.molsys,
            element="atom",
            selection=atoms,
            structure_indices=structure_index,
            coordinates=True,
        )
        view.shapes.add_anisotropy_ellipsoids(
            centers=coordinates[0],
            eigenvalues=values,
            eigenvectors=vectors,
            tag=tag,
        )
        return f"Anisotropy from {count} positive modes"
    if run.recipe["kind"] == "gnm" and run.spectrum is run.model:
        vector = run.model.get_eigenvectors()[:, mode + run.nullity]
    else:
        vector = run.spectrum.get_modes()[mode]
    if vector.ndim == 1:
        limit = float(np.max(np.abs(vector)))
        _paint_receivers(
            view,
            np.asarray(atoms),
            vector,
            ["#2166ac", "#f7f7f7", "#b2182b"],
            tag,
            [-limit, limit],
        )
        return f"Signed scalar mode {mode}, scale ±{limit:.4g}"
    amplitude = puw.quantity(amplitude)
    rms = np.sqrt(np.mean(np.sum(vector**2, axis=1)))
    magnitude = float(puw.get_value(amplitude, to_unit="angstroms"))
    if not np.isfinite(magnitude) or magnitude == 0:
        invalid("amplitude", "a finite nonzero signed length")
    view.shapes.add_displacement_vectors(
        origins=None,
        atom_indices=atoms,
        vectors=puw.quantity(vector / rms * magnitude, "angstroms"),
        tag=tag,
    )
    direction = " in reverse" if magnitude < 0 else ""
    return f"Mode {mode} shown{direction} with {abs(magnitude):g} Å RMS arrow length."
