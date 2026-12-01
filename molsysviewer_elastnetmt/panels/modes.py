from __future__ import annotations

import re
from dataclasses import dataclass, replace
from typing import Any

import molsysmt as msm
import numpy as np

import elastnetmt as enm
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
from ..studio import active_model, add_result
from .sampling import prepare_ensemble
from .studio import StudioPanel, panel_script
from .swing import CanvasSwing

_MODE_TAG = "elastnetmt:draw"
_GROUP_COLOR_TAG = "elastnetmt:mode-colors"
_OVERLAY_LABELS = {
    "contacts": "Contacts",
    "ellipsoids": "Anisotropy",
    "fluctuations": "Fluctuations",
}
_SWING_STEPS = 32
_SWING_FPS = 16
_GROUP_PALETTES = {
    "blue-white-red": ["#2166ac", "#f7f7f7", "#b2182b"],
    "viridis": "viridis",
    "plasma": "plasma",
    "cividis": "cividis",
}

_MODE_CSS = """
:has(> div > .enm-modes), :has(> .enm-modes) { min-height: 0; flex: 1 1 0; }
.enm-studio.enm-modes, .enm-modes :is(form,.enm-mode-content) {
  display: flex; flex-direction: column; flex: 1 1 0; min-height: 0; gap: 8px;
}
.enm-modes :is(.enm-toolbar,details,[role=status]) { flex: 0 0 auto; }
.enm-modes [data-table] { flex: 1 1 auto; min-height: 4rem; max-height: none; }
.enm-modes thead th { position: sticky; top: 0; z-index: 1; background: #29292e; }
.enm-modes .enm-row-controls { display: flex; align-items: center; gap: 5px; }
.enm-modes .enm-row-controls > [data-choose] { flex: 1; }
.enm-modes .enm-row-controls > [data-row-action] { flex: none; min-width: 4em; }
.enm-modes [data-shown] {
  display: inline-block; width: 7px; height: 7px; margin-inline-end: 6px;
  border-radius: 50%; background: rgba(244,244,245,.28);
}
.enm-modes [data-shown="true"] { background: #34d399; box-shadow: 0 0 8px rgba(52,211,153,.5); }
.enm-modes input[type=color] { padding: 2px 4px; }
"""

_ESM = panel_script(
    """
<form data-action="settings">
  <section class="enm-mode-content" data-when="has_spectrum=true">
    <div class="enm-toolbar">
      <h3>Modes</h3>
      <button type="submit" value="spectrum_plot" formnovalidate>Plot spectrum</button>
      <button type="submit" value="contacts" data-toggle="contacts" aria-pressed="false"
        data-off-label="Show contacts" data-on-label="Hide contacts" data-when="can_draw_contacts=true"
        formnovalidate>Show contacts</button>
      <button type="submit" value="fluctuations" data-toggle="fluctuations" aria-pressed="false"
        data-off-label="Show fluctuations" data-on-label="Hide fluctuations" formnovalidate>Show fluctuations</button>
      <button type="submit" value="ellipsoids" data-toggle="ellipsoids" aria-pressed="false"
        data-off-label="Show anisotropy" data-on-label="Hide anisotropy" data-when="cartesian=true"
        formnovalidate>Show anisotropy</button>
      <button type="submit" value="stop_swing" data-when="swing_pending=true" formnovalidate>Stop swing</button>
    </div>
    <details>
      <summary>Spectrum details</summary>
      {{summary}}
      <label data-when="can_plot_frequency=true">Plot quantity
        <select name="spectrum_quantity" data-change-action="spectrum_settings">
          <option value="eigenvalue">Eigenvalue</option>
          <option value="frequency">Vibrational frequency</option>
        </select>
      </label>
      <p class="enm-note" data-when="can_plot_frequency=true;spectrum_quantity=frequency">
        Frequency assumes equal unit masses. Its time unit comes from the normalized ANM.
      </p>
      <small>Mode indices start at zero. Right-click the molecule or an overlay for Add-ons shortcuts.</small>
    </details>
    <details>
      <summary>Overlay settings</summary>
      <div class="enm-fields">
        <label data-when="can_draw_contacts=true">Contact link radius (Å)
          <input name="contact_radius" type="number" min="0.01" step="any" data-change-action="overlay_settings">
        </label>
        <label data-when="can_draw_contacts=true">Contact link color
          <input name="contact_color" type="color" data-change-action="overlay_settings">
        </label>
        <label data-when="cartesian=true">Anisotropy ellipsoid scale
          <input name="ellipsoid_scale" type="number" min="0.01" step="any" data-change-action="overlay_settings">
        </label>
      </div>
      <p class="enm-note" data-when="cartesian=true">
        Ellipsoid axes show the direction and relative size of predicted displacements from up to 20 low modes.
      </p>
      <p class="enm-note">
        Fluctuations color groups by predicted mean-square motion over the solved positive modes,
        from low (purple) to high (yellow). Each group averages its network nodes.
      </p>
    </details>
    {{table}}
    <div hidden>
      <div class="enm-inspector" data-inspector>
        <div class="enm-fields" data-when="cartesian=true">
          <label>Arrow length (Å RMS)
            <input name="arrow_rms" type="number" min="0.01" step="any" required data-change-action="settings">
          </label>
          <label>Arrow colors
            <select name="arrow_scheme" data-change-action="settings">
              <option value="viridis">Viridis by magnitude</option>
              <option value="plasma">Plasma by magnitude</option>
              <option value="cividis">Cividis by magnitude</option>
              <option value="solid">Solid color</option>
            </select>
          </label>
          <label data-when="arrow_scheme=solid">Arrow color
            <input type="color" name="arrow_color" data-change-action="settings">
          </label>
        </div>
        <div class="enm-actions" data-when="cartesian=true">
          <label class="enm-check">
            <input type="checkbox" name="reverse_arrows" data-change-action="settings"> Reverse arrows
          </label>
          <label class="enm-check">
            <input type="checkbox" name="color_groups" data-change-action="settings"> Color protein groups
          </label>
          <label data-when="color_groups=true">
            Group palette
            <select name="group_palette" data-change-action="settings">
              <option value="blue-white-red">Blue–white–red</option>
              <option value="viridis">Viridis</option>
              <option value="plasma">Plasma</option>
              <option value="cividis">Cividis</option>
            </select>
          </label>
        </div>
        <div class="enm-actions" data-when="can_swing=true">
          <button type="submit" value="swing" data-when="swing_ready=false">Swing</button>
          <button type="submit" value="swing_canvas" data-when="swing_ready=true;swing_active=false" formnovalidate>Play on this canvas</button>
          <div data-open-result data-open-action="swing_opened" data-close-action="swing_closed"></div>
        </div>
        <p class="enm-note" data-when="cartesian=false">Signed scalar mode colored from blue to red.</p>
      </div>
    </div>
  </section>
  {{status}}
</form>
""",
    panel_class="enm-modes",
)


@dataclass(frozen=True)
class _ModeDisplay:
    amplitude: str = DEFAULT_ARROW_AMPLITUDE
    scheme: str = "viridis"
    color: str = "#fbbf72"
    color_groups: bool = False
    group_palette: str = "blue-white-red"

    @property
    def palette(self):
        return [self.color, self.color] if self.scheme == "solid" else self.scheme

    @property
    def rms(self):
        return float(puw.get_value(puw.quantity(self.amplitude), to_unit="angstrom"))

    def updated(self, payload):
        amplitude = payload.get("amplitude", self.amplitude)
        if "arrow_rms" in payload:
            try:
                length = float(payload["arrow_rms"])
            except (TypeError, ValueError):
                invalid("amplitude", "a finite arrow length of at least 0.01 Å")
            if not np.isfinite(length) or length < 0.01:
                invalid("amplitude", "a finite arrow length of at least 0.01 Å")
            amplitude = (
                f"{-length if payload.get('reverse_arrows') else length} angstrom"
            )
        scheme = payload.get("arrow_scheme", self.scheme)
        color = payload.get("arrow_color", self.color)
        if scheme not in ("viridis", "plasma", "cividis", "solid"):
            invalid("arrow_scheme", "an available arrow palette")
        if (
            not isinstance(color, str)
            or re.fullmatch(r"#[0-9a-fA-F]{6}", color) is None
        ):
            invalid("arrow_color", "a hex RGB color")
        group_palette = payload.get("group_palette", self.group_palette)
        if group_palette not in _GROUP_PALETTES:
            invalid("group_palette", "an available group palette")
        return replace(
            self,
            amplitude=amplitude,
            scheme=scheme,
            color=color,
            color_groups=payload.get("color_groups", self.color_groups),
            group_palette=group_palette,
        )


@dataclass(frozen=True)
class _OverlayStyle:
    contact_radius: float = 0.2
    contact_color: str = "#4499ff"
    ellipsoid_scale: float = 1.0

    def updated(self, payload):
        numbers = {}
        for key in ("contact_radius", "ellipsoid_scale"):
            if key not in payload:
                continue
            try:
                value = float(payload[key])
            except (TypeError, ValueError):
                invalid(key, "a finite number of at least 0.01")
            if not np.isfinite(value) or value < 0.01:
                invalid(key, "a finite number of at least 0.01")
            numbers[key] = value
        color = payload.get("contact_color", self.contact_color)
        if (
            not isinstance(color, str)
            or re.fullmatch(r"#[0-9a-fA-F]{6}", color) is None
        ):
            invalid("contact_color", "a hex RGB color")
        return replace(self, contact_color=color, **numbers)

    def for_overlay(self, action):
        if action == "contacts":
            return {"radius": self.contact_radius, "color": self.contact_color}
        if action == "ellipsoids":
            return {"scale": self.ellipsoid_scale}
        return {}


class ElastNetMTModesPanel(StudioPanel):
    _esm: str = _ESM
    _css = StudioPanel._css + _MODE_CSS
    _model_key = None
    _expanded_mode = None
    _swing_mode = None
    _swing = None
    _swing_result = None
    _canvas_swing = None
    _external_swing = False
    _overlay_style = _OverlayStyle()
    _spectrum_quantity = "eigenvalue"

    def on_mount(self, view: Any) -> None:
        super().on_mount(view)
        runtime = ensure_runtime(view)
        self.push_state(self._build_state(runtime, view))

    def on_unmount(self, view):
        super().on_unmount(view)
        self._release_swing(view)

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
        if action_id in ("swing_opened", "swing_closed"):
            if self._swing is None or payload.get("id") != self._swing["presentation"]:
                return
            if action_id == "swing_closed":
                self._release_swing(view)
            else:
                self._external_swing = True
            action_id = "refresh"
        message = None
        if action_id == "stop_swing":
            self._release_swing(view)
            action_id = "refresh"
            message = "Swing stopped."
        if self._model_key != runtime.current_model or not hasattr(self, "_displays"):
            self._model_key = runtime.current_model
            self._expanded_mode = None
            self._displays = {}
            self._release_swing(view)
        if action_id == "refresh" and runtime.current_model is None:
            self.report(
                message="Calculate a spectrum in Model first.",
                has_spectrum=False,
                toggles={action: False for action in _OVERLAY_LABELS},
                summary={},
                rows=[],
                columns=[],
                presentation=None,
                swing_pending=False,
            )
            return
        if action_id not in (
            "refresh",
            "pick",
            "draw",
            "toggle_mode",
            "settings",
            "swing",
            "swing_canvas",
            "fluctuations",
            "ellipsoids",
            "contacts",
            "overlay_settings",
            "spectrum_settings",
            "spectrum_plot",
        ):
            return
        run = active_model(view)
        mode = (
            self._expanded_mode
            if self._expanded_mode is not None
            else runtime.active_mode_index
        )
        if action_id in ("pick", "draw", "toggle_mode", "settings", "swing"):
            mode = int(payload.get("key", payload.get("mode_index", mode)))
            if not 0 <= mode < len(run.eigenvalues):
                invalid("mode_index", f"a mode index in 0–{len(run.eigenvalues) - 1}")
        display = self._displays.get(mode, _ModeDisplay())
        if action_id == "pick":
            runtime.active_mode_index = mode
            self._expanded_mode = None if self._expanded_mode == mode else mode
        elif action_id == "toggle_mode" and _mode_is_visible(view, runtime, mode):
            shape = view.shapes.get(_MODE_TAG)
            if shape is not None:
                view.shapes.hide(_MODE_TAG)
            for tag in (_MODE_TAG, _GROUP_COLOR_TAG):
                region = view.regions.get(tag)
                if region is not None:
                    region.disable()
                set_overlay_visibility(runtime, tag, False)
            message = f"Mode {mode} hidden."
        elif action_id in ("draw", "settings", "toggle_mode"):
            previous = display
            display = display.updated(payload)
            if action_id != "settings" or _mode_is_visible(view, runtime, mode):
                message = render_mode_overlay(
                    view,
                    run,
                    "draw",
                    mode=mode,
                    amplitude=display.amplitude,
                    palette=display.palette,
                    group_palette=display.group_palette
                    if display.color_groups
                    else None,
                )
            self._displays[mode] = display
            discarded_swing = (
                self._swing_mode == mode and display.amplitude != previous.amplitude
            )
            if discarded_swing:
                self._release_swing(view)
            if action_id == "settings":
                # The form already reflects the edit. Older replies can arrive while
                # the user is choosing the next setting or entering a custom color.
                self.report(
                    message=message,
                    **(
                        {
                            "presentation": None,
                            "swing_ready": False,
                            "swing_pending": False,
                            "swing_active": False,
                        }
                        if discarded_swing
                        else {}
                    ),
                )
                return
        elif action_id == "swing":
            if not self._can_swing(run):
                invalid("model", "an isolated Cartesian model for Swing")
            self._swing_along(view, run, mode, display.updated(payload))
            return
        elif action_id == "swing_canvas":
            if (
                self._swing_result is None
                or self._external_swing
                or self._canvas_swing is not None
            ):
                invalid("swing", "a prepared swing with no active destination")
            self._canvas_swing = CanvasSwing.start(
                view,
                self._swing_result.data,
                self._swing_result.structure_index,
                _SWING_FPS,
            )
            self._close_external_swing(view)
            message = f"Mode {self._swing_mode} swing on this canvas."
        elif action_id in ("spectrum_settings", "spectrum_plot"):
            quantity = payload.get("spectrum_quantity", self._spectrum_quantity)
            if quantity not in ("eigenvalue", "frequency"):
                invalid("spectrum_quantity", "eigenvalue or frequency")
            self._spectrum_quantity = quantity
            if action_id == "spectrum_settings":
                return
            model_key = runtime.current_model

            def inspect(event):
                if runtime.current_model != model_key:
                    return {
                        "message": "Activate the model that produced this spectrum."
                    }
                self._expanded_mode = None
                self.act(view, "pick", {"key": event["key"]})

            plots = view.addons.manager.result_plots
            limit = getattr(plots, "max_points", 128)
            values = run.eigenvalues[:limit]
            title = "Positive spectrum"
            y_label = "Eigenvalue (model units)"
            if quantity == "frequency" and run.recipe["kind"] == "anm":
                values = np.sqrt(values) / (2 * np.pi)
                title = "Positive spectrum · ANM vibrational frequencies"
                y_label = "Frequency (cycles per model time unit)"
            if len(run.eigenvalues) > limit:
                title += f" · first {limit} of {len(run.eigenvalues)} modes"
            plots.show(
                "elastnetmt",
                [
                    {"key": str(i), "label": f"Mode {i}", "value": float(value)}
                    for i, value in enumerate(values)
                ],
                inspect,
                title=title,
                tag="elastnetmt-spectrum",
                y_label=y_label,
                x_label="Mode index",
            )
            view.set_panel_mode(panel="addons", expanded=False)
        elif action_id == "overlay_settings":
            previous = self._overlay_style
            self._overlay_style = previous.updated(payload)
            for action in ("contacts", "ellipsoids"):
                tag = f"elastnetmt:{action}"
                style = self._overlay_style.for_overlay(action)
                settings = runtime.overlay_parameters.get(tag, {})
                if (
                    settings.get("result") == runtime.current_model
                    and _overlay_is_visible(view, tag)
                    and style != previous.for_overlay(action)
                ):
                    message = render_mode_overlay(
                        view, run, action, mode=mode, style=style
                    )
            self.report(message=message)
            return
        elif action_id in _OVERLAY_LABELS:
            message = render_mode_overlay(
                view,
                run,
                action_id,
                mode=mode,
                style=self._overlay_style.for_overlay(action_id),
                toggle=True,
            )
        self._report_modes(
            view, run, message=message, focus=mode if "key" in payload else None
        )

    @staticmethod
    def _can_swing(run):
        return run.recipe["kind"] != "gnm" and run.recipe["boundary"] == "isolated"

    def _release_swing(self, view):
        if self._canvas_swing is not None:
            canvas = self._canvas_swing
            canvas.stop(view)
            self._canvas_swing = None
            if not view.closed and view.molsys is canvas.original:
                self._restore_overlays(view)
        self._close_external_swing(view)
        self._swing_mode = None
        self._swing_result = None

    def _restore_overlays(self, view):
        runtime = ensure_runtime(view)
        if runtime.current_model is None:
            return
        model = active_model(view)
        index, mode = view.player.index, runtime.active_mode_index
        with view.history.suspended():
            for tag in tuple(runtime.visible_overlays):
                options = runtime.overlay_parameters.get(tag, {})
                action = options.get("kind")
                if (
                    options.get("result") == runtime.current_model
                    and action in ("draw", "contacts", "ellipsoids")
                    and view.shapes.get(tag) is None
                ):
                    render_mode_overlay(
                        view,
                        model,
                        action,
                        mode=options["mode_index"],
                        amplitude=options.get("amplitude"),
                        palette=options.get("palette"),
                        group_palette=options.get("group_palette"),
                        style=options.get("style"),
                    )
        runtime.active_mode_index = mode
        if view.player.index != index:
            view.set_structure(index)

    def _close_external_swing(self, view):
        if self._swing is not None:
            presentation, self._swing = self._swing["presentation"], None
            view.addons.manager.presentations.close(presentation)
        self._external_swing = False

    def _swing_along(self, view, run, mode, display):
        amplitude = display.rms
        if not np.isfinite(amplitude) or not amplitude:
            invalid("amplitude", "a finite nonzero signed length")
        phases = np.arange(_SWING_STEPS) * (2 * np.pi / _SWING_STEPS)
        coefficients = puw.quantity(amplitude * np.sin(phases), "angstrom")
        runtime = ensure_runtime(view)
        cache = None
        if run.recipe["kind"] != "rtb":
            if runtime._mode_interpolation_cache is None:
                runtime._mode_interpolation_cache = enm.ModeInterpolationCache(
                    fallback=True
                )
            cache = runtime._mode_interpolation_cache

        def calculate():
            return enm.sample_modes(
                run.model,
                [mode],
                coefficients=coefficients,
                spectrum=run.spectrum,
                interpolation_cache=cache,
            )

        def receive(samples):
            if self._detached:
                return
            result = add_result(
                view,
                "samples",
                f"Swing · Mode {mode}",
                samples,
                run.recipe,
                require_binding=True,
            )
            presentation = prepare_ensemble(view, result, playback_fps=_SWING_FPS)
            self._release_swing(view)
            self._swing_mode, self._swing = mode, presentation
            self._swing_result = result
            self._displays[mode] = display
            self._report_modes(
                view,
                run,
                message=f"Mode {mode} swing ready · {abs(amplitude):g} Å peak nodal RMS.",
            )

        self.work(view, calculate, receive)

    def _report_modes(self, view, run, *, message=None, focus=None):
        runtime = ensure_runtime(view)
        summary = run.summary
        row_mode = (
            self._expanded_mode
            if self._expanded_mode is not None
            else runtime.active_mode_index
        )
        display = self._displays.get(row_mode, _ModeDisplay())
        arrow_rms = display.rms
        cartesian = run.recipe["kind"] != "gnm"
        swing_active = self._external_swing or self._canvas_swing is not None
        swing_ready = (
            self._swing_result is not None and self._expanded_mode == self._swing_mode
        )
        presentation = self._swing if swing_ready and not swing_active else None
        rows = []
        for i, value in enumerate(run.eigenvalues):
            active = _mode_is_visible(view, runtime, i)
            verb = "Hide" if active else "Show"
            subject = "arrows" if cartesian else "colors"
            rows.append(
                {
                    "key": i,
                    "cells": [i, f"{value:.6g}"],
                    "visible": active or (swing_active and self._swing_mode == i),
                    "action": {
                        "id": "toggle_mode",
                        "label": verb,
                        "name": f"{verb} mode {i} {subject}",
                        "active": active,
                    },
                }
            )
        self.report(
            message=message,
            has_spectrum=True,
            cartesian=cartesian,
            can_swing=self._can_swing(run),
            swing_ready=swing_ready,
            swing_pending=self._swing_result is not None,
            swing_active=swing_active,
            can_draw_contacts=run.recipe["kind"] not in ("vsa", "rtb"),
            can_plot_frequency=run.recipe["kind"] == "anm",
            toggles={
                action: _overlay_is_visible(view, f"elastnetmt:{action}")
                for action in _OVERLAY_LABELS
            },
            fields={
                "mode_index": runtime.active_mode_index,
                "amplitude": runtime.arrow_amplitude,
                "arrow_rms": abs(arrow_rms),
                "reverse_arrows": arrow_rms < 0,
                "arrow_scheme": display.scheme,
                "arrow_color": display.color,
                "color_groups": display.color_groups,
                "group_palette": display.group_palette,
                "spectrum_quantity": self._spectrum_quantity,
                "contact_radius": self._overlay_style.contact_radius,
                "contact_color": self._overlay_style.contact_color,
                "ellipsoid_scale": self._overlay_style.ellipsoid_scale,
            },
            table_action="pick",
            columns=["Mode", "Eigenvalue"],
            rows=rows,
            selected_key=runtime.active_mode_index,
            expanded_key=self._expanded_mode,
            focus_key=focus,
            summary={
                "Structure": run.recipe["structure_index"],
                "Solver": summary["solver"],
                "Null modes": run.nullity,
                "Positive modes": f"{summary['n_modes']} / {summary['total_modes']}",
                "Eigenvalue units": "Normalized model units",
            },
            **(presentation or {"presentation": None}),
        )


def _overlay_is_visible(view, tag):
    shape = view.shapes.get(tag)
    if shape is not None:
        return shape.info()["visible"]
    region = view.regions.get(tag)
    return region is not None and region.visible


def _mode_is_visible(view, runtime, mode):
    settings = runtime.overlay_parameters.get(_MODE_TAG, {})
    if (
        settings.get("result") != runtime.current_model
        or settings.get("mode_index") != mode
    ):
        return False
    shape = view.shapes.get(_MODE_TAG)
    if shape is not None and shape.info()["visible"]:
        return True
    return any(
        region is not None and region.visible
        for region in (view.regions.get(_MODE_TAG), view.regions.get(_GROUP_COLOR_TAG))
    )


def render_mode_overlay(
    view,
    run,
    action_id,
    *,
    mode,
    amplitude=None,
    palette=None,
    group_palette=None,
    style=None,
    toggle=False,
):
    runtime = ensure_runtime(view)
    structure_index = run.recipe["structure_index"]
    tag = f"elastnetmt:{action_id}"
    shape = view.shapes.get(tag)
    region = view.regions.get(tag)
    amplitude = runtime.arrow_amplitude if amplitude is None else amplitude
    if action_id == "draw" and not 0 <= mode < len(run.eigenvalues):
        invalid("mode_index", f"a mode index in 0–{len(run.eigenvalues) - 1}")
    settings = runtime.overlay_parameters.get(tag, {})
    same_result = settings.get("result") == runtime.current_model
    if style is None:
        style = settings.get("style", _OverlayStyle().for_overlay(action_id))
    if action_id in _OVERLAY_LABELS and (shape is not None or region is not None):
        label = _OVERLAY_LABELS[action_id]
        if toggle and _overlay_is_visible(view, tag):
            if shape is not None:
                view.shapes.hide(tag)
            else:
                region.disable()
            set_overlay_visibility(runtime, tag, False)
            return f"{label} hidden."
        if same_result and settings.get("style") == style:
            view.set_structure(structure_index)
            if shape is not None:
                view.shapes.show(tag)
            else:
                region.enable()
                if not region.visible:
                    region.show()
            set_overlay_visibility(runtime, tag, True)
            return settings["message"]
    view.set_structure(structure_index)
    atoms = run.model.atom_indices.tolist()
    with view.attributed_to("elastnetmt"), view.shapes.derived_from([structure_index]):
        if shape is not None:
            view.shapes.delete(tag)
        if region is not None and (
            action_id == "fluctuations"
            or (action_id == "draw" and run.recipe["kind"] != "gnm")
        ):
            view.regions.delete(tag)
        message = _draw(
            view,
            run,
            atoms,
            structure_index,
            mode,
            action_id,
            tag,
            amplitude,
            palette,
            group_palette,
            style,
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
        style=style,
        message=message,
        **({"palette": palette} if palette is not None else {}),
        **({"group_palette": group_palette} if group_palette is not None else {}),
    )
    return message


def _draw(
    view,
    run,
    atoms,
    structure_index,
    mode,
    action_id,
    tag,
    amplitude,
    palette,
    group_palette,
    style,
):
    if action_id == "contacts":
        edges = run.model._network.edges
        if run.recipe["kind"] in ("vsa", "rtb"):
            invalid("model", "the unreduced parent network for contact links")
        pairs = np.asarray(atoms)[edges].tolist()
        view.shapes.add_links(
            atom_pairs=pairs,
            radius=puw.quantity(style["radius"], "angstrom"),
            color=int(style["color"][1:], 16),
            tag=tag,
        )
        return f"{len(pairs)} contact links shown."
    if action_id == "fluctuations":
        values = run.spectrum.get_fluctuations()
        groups = msm.get(view.molsys, element="atom", selection=atoms, group_index=True)
        by_group = {}
        for group, value in zip(groups, values, strict=True):
            by_group.setdefault(group, []).append(value)
        ordered = sorted(by_group)
        group_values = [float(np.mean(by_group[group])) for group in ordered]
        group_atoms = msm.select(view.molsys, selection=f"group_index in {ordered}")
        region = view.regions.add(atom_indices=list(group_atoms), tag=tag)
        region.set_color_by_values(group_values, element="group", palette="viridis")
        return (
            f"Mean-square motion from {len(run.eigenvalues)} positive modes. "
            f"Purple {min(group_values):.4g} to yellow {max(group_values):.4g} (model units)."
        )
    if action_id == "ellipsoids":
        if run.recipe["kind"] == "gnm":
            invalid("model", "a Cartesian model for anisotropy")
        count = min(len(run.eigenvalues), 20)
        values, vectors = build_local_anisotropy_eigendecomposition(run.spectrum, count)
        radii = np.sqrt(np.maximum(values, 0.0))
        largest = radii[:, 0]
        # Set the typical major semiaxis to 1 Å before applying the display scale.
        positive = largest[largest > 0]
        if positive.size:
            radii /= np.median(positive)
        coordinates = msm.get(
            view.molsys,
            element="atom",
            selection=atoms,
            structure_indices=structure_index,
            coordinates=True,
        )
        view.shapes.add_anisotropy_ellipsoids(
            centers=coordinates[0],
            eigenvalues=radii.tolist(),
            eigenvectors=vectors,
            scale=style["scale"],
            alpha=0.65,
            tag=tag,
        )
        return f"Anisotropy from {count} positive modes shown."
    if run.recipe["kind"] == "gnm" and run.spectrum is run.model:
        vector = run.model.get_eigenvectors()[:, mode + run.nullity]
    else:
        vector = run.spectrum.get_modes()[mode]
    if vector.ndim == 1:
        _clear_group_colors(view)
        limit = float(np.max(np.abs(vector)))
        region = _paint_receivers(
            view,
            np.asarray(atoms),
            vector,
            ["#2166ac", "#f7f7f7", "#b2182b"],
            tag,
            [-limit, limit],
        )
        if not region.enabled:
            region.enable()
        if not region.visible:
            region.show()
        return f"Signed scalar mode {mode}, scale ±{limit:.4g}"
    amplitude = puw.quantity(amplitude)
    rms = np.sqrt(np.mean(np.sum(vector**2, axis=1)))
    magnitude = float(puw.get_value(amplitude, to_unit="angstroms"))
    if not np.isfinite(magnitude) or magnitude == 0:
        invalid("amplitude", "a finite nonzero signed length")
    displacements = vector / rms * magnitude
    view.shapes.add_displacement_vectors(
        origins=None,
        atom_indices=atoms,
        vectors=puw.quantity(displacements, "angstroms"),
        palette=palette,
        radius_scale=0.15 / abs(magnitude),
        tag=tag,
    )
    if group_palette is None:
        _clear_group_colors(view)
    else:
        _color_groups(view, atoms, displacements, group_palette, run, mode)
    direction = " in reverse" if magnitude < 0 else ""
    return f"Mode {mode} shown{direction} with {abs(magnitude):g} Å RMS arrow length."


def _clear_group_colors(view):
    runtime = ensure_runtime(view)
    region = view.regions.get(_GROUP_COLOR_TAG)
    if region is not None:
        view.regions.delete(_GROUP_COLOR_TAG)
    set_overlay_visibility(runtime, _GROUP_COLOR_TAG, False)
    runtime.overlay_parameters.pop(_GROUP_COLOR_TAG, None)


def _color_groups(view, atoms, displacements, palette, run, mode):
    system = view.molsys
    protein = set(
        msm.select(system, selection='molecule_type == "protein"', element="group")
    )
    groups = msm.get(system, element="atom", selection=atoms, group_index=True)
    squared = np.einsum("ij,ij->i", displacements, displacements)
    by_group = {}
    for group, value in zip(groups, squared, strict=True):
        if group in protein:
            by_group.setdefault(group, []).append(value)
    _clear_group_colors(view)
    if not by_group:
        return
    ordered = sorted(by_group)
    values = [float(np.sqrt(np.mean(by_group[group]))) for group in ordered]
    atoms = msm.select(system, selection=f"group_index in {ordered}")
    region = view.regions.add(atom_indices=list(atoms), tag=_GROUP_COLOR_TAG)
    region.set_color_by_values(
        values,
        element="group",
        palette=_GROUP_PALETTES[palette],
        value_range=[0.0, max(max(values), np.finfo(float).eps)],
    )
    runtime = ensure_runtime(view)
    set_overlay_visibility(runtime, _GROUP_COLOR_TAG, True)
    update_overlay_parameters(
        runtime,
        _GROUP_COLOR_TAG,
        kind="mode-colors",
        mode_index=mode,
        structure_index=run.recipe["structure_index"],
        result=runtime.current_model,
        palette=palette,
    )
