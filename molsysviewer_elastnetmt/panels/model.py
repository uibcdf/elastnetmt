from __future__ import annotations

import json
from typing import Any

import molsysmt as msm

from ..runtime import ensure_runtime, record_event
from ..studio import (
    add_result,
    build_model,
    copy_source,
    make_request,
    source_fingerprint,
)
from .studio import StudioPanel, panel_script

_ESM = panel_script("""
<form data-action="solve">
  <section class="enm-card">
  <label>Network
    <select name="kind">
      <option value="anm">Anisotropic network (ANM)</option>
      <option value="gnm">Gaussian network (GNM)</option>
      <option value="vsa">Relaxed subsystem (VSA)</option>
      <option value="rtb">Rigid blocks (RTB)</option>
      <option value="generalized">Generalized ANM</option>
      <option value="tensorial">Tensorial ANM</option>
      <option value="membrane">Implicit membrane ANM</option>
    </select>
  </label>
  <label>Nodes <input name="selection" value='atom_name == "CA"' required></label>
  <div class="enm-fields">
    <label>Reference structure <input type="number" name="structure_index" min="0" value="0" required></label>
    <label>Cutoff <input name="cutoff" value="12 angstroms" required></label>
  </div>
  <details>
    <summary>Advanced options</summary>
    <div class="enm-fields">
    <label>Solver
      <select name="solver">
        <option value="auto">Automatic</option>
        <option value="dense">Complete spectrum</option>
        <option value="shift-invert">Certified low modes (shift-invert)</option>
        <option value="lanczos">Certified low modes (Lanczos)</option>
      </select>
    </label>
    <label>Requested low modes <input type="number" name="mode_count" min="1" value="12" required></label>
    <label class="enm-check"><input type="checkbox" name="pbc"> Use periodic box</label>
    <label>Spring law
      <select name="spring_law">
        <option value="">Uniform</option><option value="inverse_power">Inverse distance squared</option>
        <option value="sequence">Strengthen peptide neighbors</option>
        <option value="secondary_structure">Secondary-structure weights</option>
      </select>
    </label>
    </div>
    <label data-when="kind=vsa">Retained nodes
      <input name="retained" placeholder='chain_id == "A"'>
    </label>
    <label data-when="kind=rtb">Rigid blocks by model node index (JSON)
      <textarea name="blocks" placeholder="[[0, 1, 2], [3, 4, 5]]" rows="2"></textarea>
    </label>
    <label data-when="kind=generalized">Harmonic terms (JSON)
      <textarea name="terms" placeholder='[{"kind":"angle","nodes":[0,1,2],"weight":1.0}]' rows="2"></textarea>
    </label>
    <div class="enm-fields" data-when="kind=tensorial">
      <label>Bending ratio <input name="bending_ratio" value="0.1 nm^2"></label>
      <label>Twist ratio <input name="twist_ratio" value="0.1 nm^2"></label>
    </div>
    <label data-when="kind=membrane">Oriented membrane slab along z <input name="slab" placeholder="[-1.5, 1.5] nm"></label>
    <label>Additional model options (JSON) <textarea name="options" rows="2">{}</textarea></label>
  </details>
  <details>
    <summary>Selection examples</summary>
    <small><code>atom_name == "CA"</code> selects Cα atoms.
    Use <code>active</code> for the current selection or <code>saved:NAME</code> for a saved selection.</small>
  </details>
  <div class="enm-actions">
    <button type="submit" value="solve" data-primary data-enable="loaded=true">Calculate spectrum</button>
    <button type="submit" value="preview" data-enable="loaded=true">Preview nodes</button>
    {{status}}
  </div>
  </section>
  {{summary}}
</form>
""")


class ElastNetMTModelPanel(StudioPanel):
    _esm: str = _ESM

    def on_mount(self, view: Any) -> None:
        super().on_mount(view)
        runtime = ensure_runtime(view)
        self.push_state(self._build_state(runtime))

    def handle_action(self, view: Any, action_id: str, payload: dict) -> None:
        runtime = ensure_runtime(view)

        if action_id == "set_model_kind":
            kind = payload.get("model_kind", runtime.model_kind)
            if kind in ("gnm", "anm"):
                runtime.model_kind = kind
                record_event(view, "panel_set_model_kind", model_kind=kind)
                self.push_state(self._build_state(runtime))

        elif action_id == "set_cutoff":
            cutoff = payload.get("cutoff", runtime.cutoff)
            if isinstance(cutoff, str) and cutoff.strip():
                runtime.cutoff = cutoff.strip()
                record_event(view, "panel_set_cutoff", cutoff=runtime.cutoff)
                self.push_state(self._build_state(runtime))

        elif action_id == "compute":
            self.push_state({**self._build_state(runtime), "status": "computing"})
            try:
                n_nodes = self._run_compute(view, runtime)
                record_event(
                    view,
                    "panel_compute",
                    model_kind=runtime.model_kind,
                    n_nodes=n_nodes,
                )
                self.push_state(
                    {**self._build_state(runtime), "status": "done", "n_nodes": n_nodes}
                )
            except Exception as exc:
                self.push_state(
                    {**self._build_state(runtime), "status": "error", "error": str(exc)}
                )
        else:
            super().handle_action(view, action_id, payload)

    def act(self, view, action_id, payload):
        runtime = ensure_runtime(view)
        if action_id == "refresh":
            if runtime.current_model is not None:
                self.show_result(
                    runtime.results[runtime.current_model], refresh_fields=True
                )
            else:
                self.report(
                    message="Choose nodes and calculate a spectrum."
                    if view.molsys is not None
                    else "Load a molecular system to start.",
                    fields={"structure_index": view.player.index}
                    if view.molsys is not None
                    else {},
                    loaded=view.molsys is not None,
                )
            return
        if action_id not in ("preview", "solve"):
            return
        options = payload.get("options")
        if isinstance(options, str):
            options = json.loads(options or "{}")
        options = {} if options is None else dict(options)
        for field in ("retained", "bending_ratio", "twist_ratio", "slab"):
            if payload.get(field):
                options.setdefault(field, payload[field])
        for field in ("blocks", "terms"):
            if payload.get(field):
                options.setdefault(field, json.loads(payload[field]))
        if payload.get("spring_law"):
            options.setdefault("spring", {"kind": payload["spring_law"]})
        payload = {**payload, "options": options}
        request = make_request(view, payload)

        if action_id == "preview":
            indices = msm.select(
                view.molsys,
                selection=request["selection"],
                structure_indices=request["structure_index"],
            )
            self.report(
                summary={
                    "Selected nodes": len(indices),
                    "Structure index": request["structure_index"],
                    "Cutoff": request["cutoff"],
                }
            )
            if len(indices):
                view.zoom(selection=list(indices))
            return

        if runtime.current_model is not None:
            current = runtime.results[runtime.current_model]
            if all(
                current.data.recipe.get(key) == value for key, value in request.items()
            ):
                self.show_result(current)
                return
        system = copy_source(view)

        def receive(run):
            if (
                source_fingerprint(view.molsys, request["structure_index"])
                != request["source"]
            ):
                self.report(
                    status="error",
                    message="The molecular input changed during calculation.",
                )
                return
            result = add_result(
                view, "model", f"{request['kind'].upper()} spectrum", run, run.recipe
            )
            runtime.current_model = result.key
            runtime.model_kind = request["kind"]
            runtime.cutoff = request["cutoff"]
            runtime.selection = request["selection"]
            runtime.active_mode_index = 0
            self.show_result(result)

        self.work(view, lambda: build_model(system, request), receive)

    def show_result(self, result, *, refresh_fields=False):
        summary = result.data.summary
        recipe = result.data.recipe
        fields = {}
        if refresh_fields:
            fields = {
                key: recipe[key]
                for key in (
                    "kind",
                    "structure_index",
                    "cutoff",
                    "selection",
                    "solver",
                    "mode_count",
                    "pbc",
                )
            }
            fields["options"] = json.dumps(recipe["options"])
        self.report(
            fields=fields,
            loaded=True,
            message="Spectrum ready. Open Modes or Response to use it.",
            summary={
                "Network": result.label,
                "Structure": summary["structure_index"],
                "Nodes": summary["n_nodes"],
                "Boundary": summary["boundary"],
                "Cutoff": result.data.recipe["cutoff"],
                "Solver": summary["solver"],
                "Null modes": summary["nullity"],
                "Positive modes": f"{summary['n_modes']} / {summary['total_modes']}",
                "Maximum residual": summary["residual"],
                "Calculation time": f"{summary['wall_seconds']:.3f} s",
            },
        )

    def _run_compute(self, view: Any, runtime: Any) -> int:
        from ..adapters.contacts import get_or_build_contact_model
        from ..adapters.modes import get_or_build_anm_model

        if runtime.model_kind == "gnm":
            model = get_or_build_contact_model(
                view,
                selection=runtime.selection,
                cutoff=runtime.cutoff,
            )
        else:
            model = get_or_build_anm_model(
                view,
                selection=runtime.selection,
                cutoff=runtime.cutoff,
            )

        atom_indices = getattr(model, "atom_indices", None)
        return len(atom_indices) if atom_indices is not None else 0

    @staticmethod
    def _build_state(runtime: Any) -> dict:
        return {
            "model_kind": runtime.model_kind,
            "cutoff": runtime.cutoff,
            "status": "idle",
            "error": None,
            "n_nodes": None,
        }
