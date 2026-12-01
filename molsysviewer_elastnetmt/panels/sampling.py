"""Bounded conformational paths generated from native ElastNetMT models."""

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt._private.arguments import invalid

from ..adapters.response import _paint_receivers
from ..runtime import ensure_runtime
from ..studio import active_model, add_result, nodes_for_selection
from .studio import StudioPanel, panel_script


def prepare_ensemble(view, result, *, sample_index=0, playback_fps=None):
    host = view.addons.manager.presentations

    def initialize(child):
        system = result.data.molecular_system
        states, reference = msm.get(
            system,
            structure_chemical_state_index=True,
            reference_chemical_state_index=True,
        )
        associations = set(states) if states is not None else set()
        chemical_state = "reference"
        if len(associations) == 1:
            state = associations.pop()
            if state is not None and state != reference:
                chemical_state = int(state)
        child.load(system, chemical_state=chemical_state)
        if result.kind == "scalar":
            data = result.data
            if not 0 <= sample_index < len(data.fields):
                invalid("sample_index", f"a field index in 0–{len(data.fields) - 1}")
            mapped = np.flatnonzero(data.mapped)
            bound = max(
                float(np.max(np.abs(data.fields[:, mapped]))), np.finfo(float).eps
            )
            _paint_receivers(
                child,
                mapped,
                data.fields[sample_index, mapped],
                ["#2166ac", "#f7f7f7", "#b2182b"],
                "elastnetmt:scalar-field",
                [-bound, bound],
            )
        if playback_fps is not None:
            child.play(fps=playback_fps, mode="loop")
        elif child.player.n_structures > 1:
            child.movie.add_structure_sweep(duration_ms=3000)

    handle = host.prepare(initialize, title=result.label)
    return {"presentation": handle, "destinations": list(host.destinations)}


class ElastNetMTSamplingPanel(StudioPanel):
    _esm = panel_script("""
<form data-action="sample">
  <section class="enm-card" data-when="sampling_kind=cartesian">
    <label>Task
      <select name="design">
        <option value="path">Path to a signed endpoint</option>
        <option value="traverse">Ordered mode traversal</option>
        <option value="gaussian">Gaussian ensemble</option>
        <option value="uniform">Uniform ensemble</option>
        <option value="generational">Two generations with RMSD clustering</option>
        <option value="fit">Fit to an aligned structure</option>
        <option value="adaptive">Adaptive path to another structure</option>
        <option value="force" data-action="force">Directional force response</option>
      </select>
    </label>
    <div class="enm-fields">
      <label data-when="design=path traverse gaussian uniform generational fit">
        Modes <input name="modes" value="0" required>
      </label>
      <label data-when="design=path uniform">
        Signed coefficients (Å) <input name="signed_coefficients" value="1" required>
      </label>
      <label data-when="design=traverse generational">
        Relative weights <input name="weights" value="1" required>
      </label>
      <label data-when="design=path traverse gaussian uniform adaptive force">
        Structures <input name="count" type="number" min="2" max="32" value="9" required>
      </label>
      <label data-when="design=gaussian">
        Mean nodal RMS <input name="mean_rms" value="1 angstrom">
      </label>
      <label data-when="design=traverse generational">
        Endpoint nodal RMS <input name="path_rms" value="1 angstrom">
      </label>
      <label data-when="design=fit adaptive">
        Target structure index <input name="target_index" type="number" min="0" value="1">
      </label>
      <label data-when="design=force">
        Force direction (x, y, z) <input name="force" value="1, 0, 0">
      </label>
      <label data-when="design=force">
        Signed amplitude (Å) <input name="force_amplitude" type="number" step="any" value="1">
      </label>
    </div>
    <small data-when="design=path traverse uniform generational">Enter one to three comma-separated modes and matching values.</small>
    <small data-when="design=generational">Each generation tries both signs of the mode mixture and keeps RMSD cluster representatives.</small>
    <small data-when="design=force">Select one residue in the viewer to apply the force.</small>
    <details data-when="design=path traverse gaussian uniform fit force">
      <summary>Advanced options</summary>
      <div class="enm-fields">
        <label data-when="design=path traverse gaussian uniform fit force;model_kind=anm generalized tensorial membrane vsa">Reconstruction
          <select name="reconstruction">
            <option value="">Model default</option>
            <option value="residue">Residue translation</option>
            <option value="lindelint">LinDelInt</option>
            <option value="radial">Radial (SciPy)</option>
          </select>
        </label>
        <label data-when="design=path traverse gaussian uniform fit force;model_kind=anm generalized tensorial membrane vsa;reconstruction=lindelint radial">Interpolation scope
          <select name="interpolation_scope">
            <option value="">Task default</option>
            <option value="component">By component</option>
            <option value="chain">By chain</option>
            <option value="global">All anchors</option>
          </select>
        </label>
        <label data-when="design=gaussian uniform">Random seed <input name="seed" type="number" min="0" value="0"></label>
      </div>
    </details>
    <div class="enm-actions">
      <button type="submit" value="design" data-primary>Generate structures</button>
      <button type="submit" value="preview" data-when="design=path">Preview endpoint</button>
    </div>
  </section>
  <section class="enm-card" data-when="sampling_kind=scalar">
    <div class="enm-fields">
      <label>Modes <input name="scalar_modes" value="0" required></label>
      <label>Dimensionless coefficients <input name="scalar_coefficients" value="1" required></label>
      <label>Fields <input name="field_count" type="number" min="2" max="32" value="9" required></label>
    </div>
    <div class="enm-actions">
      <button type="submit" value="scalar" data-primary>Sample scalar fields</button>
    </div>
  </section>
  {{status}}
  <section class="enm-section" data-when="has_sample=true">
    <div class="enm-toolbar"><h3 data-state-text="sample_title"></h3></div>
    {{summary}}
    <div data-open-result></div>
  </section>
</form>
""")
    _handle = None

    def on_unmount(self, view):
        super().on_unmount(view)
        if self._handle is not None:
            host = view.addons.manager.presentations
            if any(
                item["id"] == self._handle and item["state"] == "prepared"
                for item in host.records()
            ):
                host.close(self._handle)
            self._handle = None

    def act(self, view, action_id, payload):
        runtime = ensure_runtime(view)
        if action_id == "refresh":
            model = runtime.results.get(runtime.current_model)
            kind = model.data.recipe["kind"] if model is not None else None
            self.report(
                model_kind=kind,
                sampling_kind=("scalar" if kind == "gnm" else "cartesian")
                if kind
                else None,
                message=None if kind else "Calculate a spectrum in Model first.",
            )
            return
        if action_id not in ("sample", "force", "preview", "scalar"):
            return
        if runtime._job is not None:
            invalid("calculation", "waiting for the current ElastNetMT calculation")
        run = active_model(view)
        if run.recipe["kind"] == "gnm" and action_id != "scalar":
            invalid("model", "a Cartesian model for generating structures")
        count_field = "field_count" if action_id == "scalar" else "count"
        count = (
            2
            if action_id == "preview"
            else int(payload.get(count_field, payload.get("count", 9)))
        )
        if count < 2 or count > 32:
            invalid("count", "two to 32 structures")
        reconstruction = payload.get("reconstruction") or None
        scope = payload.get("interpolation_scope")
        projection_options = {"interpolation_scope": scope} if scope else {}

        if action_id == "scalar":
            selection = payload.get("scalar_modes", payload.get("modes", "0"))
            modes = [int(value.strip()) for value in selection.split(",")]
            scales = [
                float(value.strip())
                for value in payload.get("scalar_coefficients", "1").split(",")
            ]
            if len(modes) != len(scales):
                invalid("modal_coefficients", "one dimensionless coefficient per mode")
            table = np.linspace(0, 1, count)[:, None] * scales

            def operation():
                return enm.sample_scalar_modes(
                    run.model, modes, table, spectrum=run.spectrum
                )

            kind, label = "scalar", "GNM scalar fields"
        elif action_id == "force":
            nodes = nodes_for_selection(view, run, "active")
            if len(nodes) != 1:
                invalid("selection", "a single source node for a directional force")
            vector = [
                float(value.strip())
                for value in payload.get("force", "1,0,0").split(",")
            ]
            amplitudes = enm.pyunitwizard.quantity(
                np.linspace(0, float(payload.get("force_amplitude", 1)), count),
                "angstroms",
            )

            def operation():
                return enm.sample_force_response(
                    run.model,
                    [vector],
                    sources=nodes,
                    amplitudes=amplitudes,
                    n_modes=len(run.eigenvalues),
                    reconstruction=reconstruction,
                    max_structures=32,
                    spectrum=run.spectrum,
                    **projection_options,
                )

            kind, label = "force", "Directional force path"
        else:
            design = payload.get("design", "path") if action_id == "sample" else "path"
            modes = [
                int(value.strip()) for value in payload.get("modes", "0").split(",")
            ]
            if design != "adaptive" and any(
                i < 0 or i >= len(run.eigenvalues) for i in modes
            ):
                invalid("modes", "indices in the solved spectrum")
            if design in ("path", "traverse", "uniform", "generational"):
                coefficient_field = (
                    "weights"
                    if design in ("traverse", "generational")
                    else "signed_coefficients"
                )
                text = payload.get(coefficient_field, payload.get("coefficients", "1"))
                coefficients = [float(value.strip()) for value in text.split(",")]
                if len(modes) != len(coefficients):
                    invalid("coefficients", "one value per selected mode")
            if design == "path":
                settings = {
                    "coefficients": enm.pyunitwizard.quantity(
                        np.linspace(0, 1, count)[:, None] * coefficients, "angstroms"
                    )
                }
            elif design == "traverse":
                settings = {
                    "weights": coefficients,
                    "amplitude": payload.get("path_rms", "1 angstrom"),
                    "direction": "positive",
                    "steps_per_direction": count - 1,
                }
            elif design == "gaussian":
                settings = {
                    "distribution": "gaussian",
                    "n_samples": count,
                    "seed": int(payload.get("seed", 0)),
                    "mean_rms": payload.get("mean_rms", "1 angstrom"),
                }
            elif design == "uniform":
                signed_bounds = np.sort(
                    np.stack((np.zeros(len(modes)), coefficients), axis=1)
                )
                settings = {
                    "bounds": enm.pyunitwizard.quantity(signed_bounds, "angstroms"),
                    "n_samples": count,
                    "seed": int(payload.get("seed", 0)),
                }
            elif design in ("fit", "adaptive"):
                target_index = int(payload.get("target_index", 1))
                if target_index == run.recipe["structure_index"]:
                    invalid(
                        "target_index", "a structure distinct from the model reference"
                    )
                target = msm.extract(view.molsys, structure_indices=target_index)
                if design == "fit":
                    start = msm.get(
                        run.model.molecular_system,
                        element="atom",
                        selection=run.model.atom_indices,
                        coordinates=True,
                    )
                    end = msm.get(
                        target,
                        element="atom",
                        selection=run.model.atom_indices,
                        coordinates=True,
                    )
                    settings = {"target_displacement": (end - start)[0]}
                else:
                    settings = {
                        "target": target,
                        "target_selection": run.recipe["selection"],
                        "max_steps": count - 1,
                        "n_modes": min(12, len(run.eigenvalues)),
                        "sparse": run.recipe["solved_with"] != "dense",
                    }
            elif design == "generational":
                settings = {
                    "mode_indices": modes,
                    "max_parents": 4,
                    "amplitude": payload.get("path_rms", "1 angstrom"),
                    "relative_coefficients": [
                        coefficients,
                        [-value for value in coefficients],
                    ],
                    "sparse": run.recipe["solved_with"] != "dense",
                }
            else:
                invalid("design", "a supported sampling method")

            if (
                design in ("path", "traverse", "gaussian", "uniform")
                and run.recipe["kind"] != "rtb"
                and reconstruction in (None, "lindelint")
            ):
                if runtime._mode_interpolation_cache is None:
                    runtime._mode_interpolation_cache = enm.ModeInterpolationCache(
                        fallback=True
                    )
                settings["interpolation_cache"] = runtime._mode_interpolation_cache

            def operation():
                if design == "generational":
                    return enm.sample_conformations(run.model, **settings)
                if design == "adaptive":
                    return enm.adaptive_anm(run.model, **settings)
                sample = {
                    "traverse": enm.traverse_modes,
                    "fit": enm.fit_mode_samples,
                }.get(
                    design,
                    enm.sample_modes,
                )
                return sample(
                    run.model,
                    modes,
                    reconstruction=reconstruction,
                    max_structures=32,
                    spectrum=run.spectrum,
                    **projection_options,
                    **settings,
                )

            kind = {"generational": "generational", "adaptive": "adaptive"}.get(
                design, "samples"
            )
            label = {
                "path": "Mode path",
                "traverse": "Ordered traversal",
                "gaussian": "Gaussian ensemble",
                "uniform": "Uniform ensemble",
                "fit": "Fitted mode mixture",
                "generational": "Generational ensemble",
                "adaptive": "Adaptive ANM path",
            }[design]
            if action_id == "preview":
                label = "Mode endpoint preview"

        def receive(samples):
            result = add_result(
                view, kind, label, samples, run.recipe, require_binding=True
            )
            if self._detached:
                return
            if self._mounted:
                self.on_unmount(view)
                self.on_mount(view)
            presentation = prepare_ensemble(
                view, result, sample_index=count - 1 if kind == "scalar" else 0
            )
            self._handle = presentation["presentation"]
            summary = {
                "Structures": msm.get(samples.molecular_system, n_structures=True)
            }
            engine = samples.parameters.get("interpolation_engine")
            if engine is not None:
                summary["Interpolation"] = {
                    "prepared_map": "LinDelInt prepared map",
                    "scipy_rbf_linear": "Radial (SciPy)",
                }.get(engine, f"LinDelInt ({engine})")
            if hasattr(samples, "nodal_rms"):
                rms = enm.pyunitwizard.get_value(samples.nodal_rms, to_unit="angstroms")
                summary["Maximum nodal RMS"] = f"{max(rms):.4g} Å"
            if kind == "scalar":
                summary["Fields"] = len(samples.fields)
                summary["Field units"] = "Dimensionless"
            self.report(
                **presentation,
                has_sample=True,
                sample_title=label,
                message=(
                    "Open the reference colored by the final scalar field."
                    if kind == "scalar"
                    else "Open the independent result to inspect the structures."
                ),
                summary=summary,
            )

        self.work(view, operation, receive)
