"""Inspect, save and reopen portable Studio results."""

import json
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt._private.arguments import invalid

from ..adapters.response import (
    render_prs_robustness,
    render_response,
    render_scan_target,
)
from ..runtime import ensure_runtime, set_overlay_visibility, update_overlay_parameters
from ..studio import (
    add_result,
    build_model,
    check_binding,
    copy_source,
    make_request,
    matches_binding,
)
from .sampling import prepare_ensemble
from .studio import StudioPanel, panel_script, uploaded_bytes

_LOADERS = {
    "elastnetmt.prs@1": ("response", enm.PerturbationResponse),
    "elastnetmt.mode_comparison@1": ("mode_comparison", enm.ModeComparison),
    "elastnetmt.prs_robustness@1": ("prs_robustness", enm.PRSRobustness),
    "elastnetmt.mode_samples@1": ("samples", enm.ModeSamples),
    "elastnetmt.scalar_mode_samples@1": ("scalar", enm.ScalarModeSamples),
    "elastnetmt.fitted_mode_samples@1": ("samples", enm.ModeSamples),
    "elastnetmt.force_response_samples@1": ("force", enm.ForceResponseSamples),
    "elastnetmt.force_response_with_environment@1": ("force", enm.ForceResponseSamples),
    "elastnetmt.force_response_rtb@1": ("force", enm.ForceResponseSamples),
    "elastnetmt.mode_shift_scan@1": ("scan", enm.ModeShiftScan),
    "elastnetmt.sampled_conformations@1": ("generational", enm.SampledConformations),
    "elastnetmt.conformational_path@1": ("adaptive", enm.ConformationalPath),
    "elastnetmt.conformational_path@2": ("adaptive", enm.ConformationalPath),
    "elastnetmt.refined_mode_path@1": ("refined", enm.RefinedModePath),
    "elastnetmt.refined_cartesian_path@1": ("refined", enm.RefinedModePath),
    "elastnetmt.refined_mode_samples@1": ("refined", enm.RefinedModePath),
    "elastnetmt.refined_force_response_samples@1": ("refined", enm.RefinedModePath),
    "elastnetmt.guided_mode_path@1": ("guided", enm.GuidedModePath),
    "elastnetmt.guided_cartesian_path@1": ("guided", enm.GuidedModePath),
    "elastnetmt.umbrella_samples@1": ("umbrella", enm.UmbrellaSamples),
    "elastnetmt.umbrella_cartesian_samples@1": ("umbrella", enm.UmbrellaSamples),
}


def _parameter_text(value):
    if isinstance(value, dict):
        if "value" in value and "unit" in value:
            return f"{value['value']} {value['unit']}"
        return " · ".join(
            f"{key.replace('_', ' ')}: {_parameter_text(item)}"
            for key, item in value.items()
            if item is not None
        )
    if isinstance(value, (list, tuple)):
        return ", ".join(map(_parameter_text, value))
    return str(value)


class ElastNetMTResultsPanel(StudioPanel):
    _esm = panel_script("""
<form data-action="show">
  <div class="enm-toolbar">
    <h3>Saved results</h3>
    <button type="submit" value="refresh" data-when="inspecting_comparison=true">Back to results</button>
    <details>
      <summary>Open archive</summary>
      <label>Model recipe or scientific archive <input type="file" accept=".json,.npz"></label>
      <button type="button" data-load-file>Open file</button>
    </details>
  </div>
  {{status}}
  {{table}}
  <div hidden>
    <section class="enm-inspector" data-inspector>
      {{summary}}
      <label data-when="result_kind=scalar">Field index
        <input name="sample_index" type="number" min="0" value="0">
      </label>
      <div class="enm-actions">
        <button type="submit" value="show" data-primary data-enable="can_show=true"
          data-label-when="result_kind=model|Activate spectrum|Show result">Show result</button>
        <button type="submit" value="save">Download result</button>
      </div>
      <div data-open-result></div>
      <details>
        <summary>Scientific metadata</summary>
        <dl data-parameters></dl>
        <ul data-references></ul>
      </details>
      <details data-when="result_kind=samples force adaptive refined">
        <summary>Atomistic mechanics</summary>
        <div class="enm-fields" data-when="result_kind=samples force adaptive">
          <label class="enm-check"><input type="checkbox" name="prepared"> Confirm prepared topology</label>
          <label>Force field <input name="forcefield" placeholder="AMBER14"></label>
          <label>Restraint strength <input name="restraint" value="5000 kJ/mol/nm^2"></label>
          <label>Force RMS tolerance <input name="force_tolerance" value="10 kJ/mol/nm"></label>
          <label>Iterations per structure
            <input name="max_iterations" type="number" min="1" max="500" value="500">
          </label>
        </div>
        <button type="submit" value="minimize" data-when="result_kind=samples force adaptive">Restrained minimization</button>
        <div class="enm-actions" data-when="result_kind=refined">
          <label>Steps per interval or window
            <input name="steps" type="number" min="1" max="1000" value="20">
          </label>
          <button type="submit" value="dynamics">Guided dynamics</button>
          <button type="submit" value="umbrella">Fixed umbrella windows</button>
        </div>
      </details>
    </section>
  </div>
</form>
""")
    _selected = None
    _handle = None

    def on_unmount(self, view):
        super().on_unmount(view)
        self.release_presentation(view)

    def release_presentation(self, view):
        if self._handle is None:
            return
        host = view.addons.manager.presentations
        if any(
            item["id"] == self._handle and item["state"] == "prepared"
            for item in host.records()
        ):
            host.close(self._handle)
        self._handle = None

    def act(self, view, action_id, payload):
        runtime = ensure_runtime(view)
        if action_id == "load":
            self.load(view, payload)
            return
        if action_id == "pick":
            self.release_presentation(view)
            self._selected = payload["key"]
        if self._selected not in runtime.results:
            self._selected = next(reversed(runtime.results), None)
        selected = runtime.results.get(self._selected)
        if action_id in ("refresh", "pick"):
            self.show_history(view)
        elif selected is None:
            invalid("result", "a result selected in the table")
        elif action_id == "save":
            if selected.kind in ("model", "recipe"):
                data = (
                    selected.data.recipe if selected.kind == "model" else selected.data
                )
                self.download(
                    "elastnetmt-model.json",
                    json.dumps(data, indent=2).encode(),
                    "application/json",
                )
            else:
                self.download_result(selected.data, f"elastnetmt-{selected.kind}.npz")
            self.show_history(view, message="Result ready for download.")
        elif action_id == "show":
            self.use_result(
                view, selected, sample_index=int(payload.get("sample_index", 0))
            )
        elif action_id in ("minimize", "dynamics", "umbrella"):
            self.mechanics(view, selected, action_id, payload)

    def mechanics(self, view, result, action, payload):
        data = result.data
        if not hasattr(data, "molecular_system"):
            invalid("result", "a molecular path or ensemble")
        size = msm.get(
            data.molecular_system,
            n_structures=True,
            n_atoms=True,
            output_type="dictionary",
        )
        if size["n_structures"] > 16 or size["n_atoms"] > 5000:
            invalid(
                "result",
                "up to 16 structures and 5000 atoms for a Studio mechanics run",
            )
        if action == "minimize":
            if (
                result.kind not in ("samples", "force", "adaptive")
                or payload.get("prepared") is not True
            ):
                invalid("result", "a geometric path with prepared topology confirmed")
            ordered = result.kind == "adaptive" or (
                result.kind == "samples" and data.parameters.get("design") == "traverse"
            )
            max_iterations = int(payload.get("max_iterations", 500))
            if not 1 <= max_iterations <= 500:
                invalid("max_iterations", "one to 500 iterations per structure")
            initialization = "previous" if ordered else "residue"
            if (
                result.kind == "force"
                and data.parameters.get("reconstruction") == "rigid_blocks"
            ):
                initialization = "rigid_blocks"

            def operation():
                return enm.refine_mode_path(
                    data,
                    independent=not ordered,
                    initialization=initialization,
                    forcefield=payload.get("forcefield") or None,
                    restraint_strength=payload.get("restraint", "5000 kJ/mol/nm^2"),
                    force_tolerance=payload.get("force_tolerance", "10 kJ/mol/nm"),
                    refinement_platform="Reference",
                    max_iterations=max_iterations,
                )

            kind, label = "refined", "Restrained minimization"
        else:
            if result.kind != "refined":
                invalid("result", "a refined ordered path for atomistic sampling")
            steps = int(payload.get("steps", 20))
            if not 1 <= steps <= 1000:
                invalid("steps", "one to 1000 steps per interval or window")
            if action == "dynamics":

                def operation():
                    return enm.drive_mode_path(
                        data,
                        steps_per_interval=steps,
                        steps_per_update=steps,
                        max_structures=32,
                        platform="Reference",
                    )

                kind, label = "guided", "Guided dynamics"
            else:

                def operation():
                    return enm.sample_umbrella(
                        data,
                        equilibration_steps=steps,
                        production_steps=steps,
                        sample_stride=max(1, steps),
                        max_structures=32,
                        platform="Reference",
                    )

                kind, label = "umbrella", "Fixed umbrella windows"

        def receive(output):
            source_binding = {
                "source": result.fingerprint,
                "structure_index": result.structure_index,
            }
            created = add_result(view, kind, label, output, source_binding)
            self._selected = created.key
            self.show_history(
                view,
                message=f"{label} complete. Open the result to inspect its structures.",
            )

        self.work(view, operation, receive)

    def show_history(self, view, *, message=None, **extra):
        runtime = ensure_runtime(view)
        selected = runtime.results.get(self._selected)
        if selected is None:
            self.report(
                message="Results will appear here after the first calculation.",
                summary={},
                rows=[],
                columns=[],
                selected_key=None,
                presentation=None,
            )
            return
        data = selected.data
        if selected.kind == "model":
            metadata = data.recipe
        elif selected.kind == "recipe":
            metadata = data
        else:
            metadata = getattr(data, "metadata", getattr(data, "parameters", {}))
        attribution = metadata.get("attribution") or getattr(data, "attribution", None)
        diagnostic = {}
        matched = selected.fingerprint is None or matches_binding(view, selected)
        if selected.fingerprint is not None:
            diagnostic["Molecular input"] = "Matched" if matched else "Detached"
        if hasattr(data, "molecular_system"):
            diagnostic.setdefault("Molecular input", "Unbound")
            diagnostic["Structures"] = msm.get(data.molecular_system, n_structures=True)
        if hasattr(data, "mode_indices"):
            diagnostic["Selected modes"] = ", ".join(map(str, data.mode_indices))
        can_show = matched or hasattr(data, "molecular_system")
        if selected.kind == "mode_comparison":
            diagnostic["Mapped nodes"] = len(data.first_atoms)
            diagnostic["Subspace RMSIP"] = f"{data.rmsip:.5f}"
            diagnostic["Reference and comparison modes"] = " × ".join(
                map(str, data.overlaps.shape)
            )
            can_show = True
        elif selected.kind == "prs_robustness":
            diagnostic["Measure"] = (
                "Self-response ratio"
                if data.measure == "normalized"
                else "Mean-square response"
            )
            diagnostic["Sources"] = len(data.source_atoms)
            diagnostic["Receivers"] = len(data.reference_atoms)
            diagnostic["Configurations"] = len(data.configurations) - len(
                data.unavailable_configurations
            )
            can_show = (
                view.molsys is not None
                and matched
                and selected.structure_index is not None
            )
        for key, label, unit in (
            ("force_field_energy", "Force-field energy", "kJ/mol"),
            ("restraint_energy", "Restraint energy", "kJ/mol"),
            ("force_rms", "Force RMS", "kJ/mol/nm"),
            ("target_rms_error", "Target RMS error", "angstrom"),
        ):
            quantity = getattr(data, key, None)
            if quantity is not None:
                values = enm.pyunitwizard.get_value(quantity, to_unit=unit)
                diagnostic[label] = f"{values.min():.4g} to {values.max():.4g} {unit}"
        if selected.kind == "adaptive":
            diagnostic["Path converged"] = "Yes" if data.converged else "No"
        elif hasattr(data, "converged"):
            diagnostic["Converged structures"] = (
                f"{int(data.converged.sum())} / {len(data.converged)}"
            )
        mechanics = metadata.get("source_refinement", metadata)
        if mechanics.get("forcefield") is not None:
            diagnostic["Force field"] = mechanics["forcefield"]
        if hasattr(data, "window_structure_indices"):
            diagnostic["Umbrella windows"] = len(data.window_structure_indices)
            diagnostic["Samples per window"] = ", ".join(map(str, data.sample_counts))
        self.report(
            message=message or f"Selected {selected.label}.",
            result_kind=selected.kind,
            can_show=can_show,
            summary={
                "Structure": selected.structure_index,
                "Method": metadata.get("type")
                or metadata.get("kind")
                or metadata.get("design")
                or metadata.get("operation")
                or (attribution or {}).get("operation"),
                **diagnostic,
            },
            parameters={
                key.replace("_", " ").capitalize(): _parameter_text(metadata[key])
                for key in (
                    "solver",
                    "cutoff",
                    "boundary",
                    "spring",
                    "reconstruction",
                    "interpolation_scope",
                    "interpolation_engine",
                    "interpolation_settings",
                    "unit",
                    "coverage",
                    "proposal_counts",
                    "source_chemical_state_index",
                    "platform",
                    "restraint_strength",
                    "force_tolerance",
                    "max_iterations",
                    "reaction_coordinate",
                )
                if metadata.get(key) is not None
            },
            references=[
                {key: item[key] for key in ("title", "doi", "version") if key in item}
                for item in (attribution or {}).get("references", [])
                if item.get("title")
            ],
            selected_key=selected.key,
            **{
                "presentation": None,
                "table_action": "pick",
                "columns": ["Result", "Kind"],
                "rows": [
                    {"key": item.key, "cells": [item.label, item.kind]}
                    for item in list(reversed(runtime.results.values()))[:128]
                ],
                "focus_key": selected.key,
                "inspecting_comparison": False,
                **extra,
            },
        )

    def use_result(self, view, result, *, sample_index=0):
        runtime = ensure_runtime(view)
        if result.kind == "model":
            check_binding(view, result)
            runtime.current_model = result.key
            runtime.active_mode_index = 0
            self.show_history(
                view, message="Spectrum activated. Open Modes, Response or Sampling."
            )
        elif result.kind == "recipe":
            check_binding(view, result)
            system = copy_source(view)
            request = make_request(
                view, {**result.data, "solver": result.data["solved_with"]}
            )

            def receive(run):
                if run.recipe["atom_indices"] != result.data["atom_indices"]:
                    invalid("recipe", "the reproduced map of the original model nodes")
                created = add_result(
                    view,
                    "model",
                    f"{run.recipe['kind'].upper()} spectrum",
                    run,
                    run.recipe,
                )
                runtime.current_model = self._selected = created.key
                self.show_history(
                    view, message="Spectrum rebuilt from the saved recipe."
                )

            self.work(view, lambda: build_model(system, request), receive)
        elif result.kind == "mode_comparison":
            overlaps = result.data.overlaps
            rows, columns = (min(size, 20) for size in overlaps.shape)
            self.show_history(
                view,
                message=f"Signed overlaps. Showing {rows} of {overlaps.shape[0]} reference modes and "
                f"{columns} of {overlaps.shape[1]} comparison modes.",
                inspecting_comparison=True,
                columns=["Reference mode", *map(str, range(columns))],
                rows=[
                    {
                        "cells": [
                            i,
                            *(
                                f"{value:.4f}" if np.isfinite(value) else None
                                for value in row
                            ),
                        ]
                    }
                    for i, row in enumerate(overlaps[:rows, :columns])
                ],
                focus_key=None,
                table_action=None,
            )
        elif result.kind in ("response", "scan", "prs_robustness"):
            check_binding(view, result)
            index = result.structure_index
            if view.molsys is None or index is None:
                invalid("result", "a loaded reference structure for this result")
            if result.kind != "prs_robustness":
                view.set_structure(index)
            tag = f"elastnetmt:{result.kind.replace('_', '-')}"
            with view.attributed_to("elastnetmt"):
                if result.kind == "response":
                    source_atoms = result.data.source_atoms
                    render_response(
                        view,
                        result.data,
                        frame=index,
                        tag=tag,
                        source_atom=int(source_atoms[0])
                        if len(source_atoms) == 1
                        else None,
                        value_range=result.data.metadata.get("studio_color_extent"),
                    )
                elif result.kind == "scan":
                    render_scan_target(view, result.data, frame=index, tag=tag)
                else:
                    render_prs_robustness(
                        view,
                        result.data,
                        structure_index=index,
                        tag=tag,
                        representation=None,
                    )
                    view.set_structure(index)
            set_overlay_visibility(runtime, tag, True)
            update_overlay_parameters(
                runtime, tag, kind=result.kind, structure_index=index, result=result.key
            )
            self.show_history(
                view, message="Saved result drawn on the reference structure."
            )
        else:
            self.release_presentation(view)
            presentation = prepare_ensemble(view, result, sample_index=sample_index)
            self._handle = presentation["presentation"]
            self.show_history(view, **presentation)

    def load(self, view, payload):
        raw = uploaded_bytes(payload)
        if Path(payload["name"]).suffix.lower() == ".json":
            data = json.loads(raw)
            if (
                not isinstance(data, dict)
                or data.get("schema") != "elastnetmt.studio.model@1"
            ):
                invalid("file", "an ElastNetMT Studio model recipe")
            recipe = {
                "source": data["source"],
                "structure_index": int(data["structure_index"]),
            }
            result = add_result(view, "recipe", "Saved model recipe", data, recipe)
        else:
            with ZipFile(BytesIO(raw)) as archive:
                if (
                    sum(item.file_size for item in archive.infolist())
                    > 192 * 1024 * 1024
                ):
                    invalid("file", "an archive with at most 192 MiB of numerical data")
            with np.load(BytesIO(raw), allow_pickle=False) as archive:
                schema = json.loads(archive["metadata"].item())["schema"]
            if schema not in _LOADERS:
                invalid("file", "a supported ElastNetMT numeric archive")
            kind, writer = _LOADERS[schema]
            with TemporaryDirectory(prefix="elastnetmt-result-") as scratch:
                path = Path(scratch, "result.npz")
                path.write_bytes(raw)
                data = writer.load(path)
            recipe = (
                {
                    "source": data.metadata.get("studio_source"),
                    "structure_index": int(data.metadata["source_frame"]),
                }
                if kind in ("response", "scan")
                else None
            )
            parameters = getattr(data, "parameters", {})
            if kind == "prs_robustness" and "source_frame" in data.reference_metadata:
                recipe = {
                    "structure_index": int(data.reference_metadata["source_frame"])
                }
            if "studio_source" in parameters:
                binding = parameters["studio_source"]
                if not isinstance(binding, dict):
                    invalid("file", "a Studio molecular input binding")
                fingerprint = binding.get("fingerprint")
                index = binding.get("structure_index")
                if (
                    not isinstance(fingerprint, str)
                    or len(fingerprint) != 64
                    or any(char not in "0123456789abcdef" for char in fingerprint)
                    or type(index) is not int
                    or index < 0
                ):
                    invalid("file", "a Studio source fingerprint and structure index")
                recipe = {"source": fingerprint, "structure_index": index}
            result = add_result(view, kind, f"Saved {kind}", data, recipe)
        self._selected = result.key
        self.show_history(
            view, message="Result reopened with its original scientific data."
        )
