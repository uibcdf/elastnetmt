"""Mapped pocket, residue and mechanical-context comparisons."""

import json

import numpy as np

import elastnetmt as enm
from elastnetmt._private.arguments import invalid

from ..adapters.response import (
    _check_mapped_input,
    render_prs_robustness,
    render_response,
    render_scan_target,
)
from ..runtime import ensure_runtime, set_overlay_visibility, update_overlay_parameters
from ..studio import active_model, add_result, check_binding, nodes_for_selection
from .response import _node_labels, _residue_label
from .studio import StudioPanel, panel_script

_RECEIVER_PAGE_SIZE = 64
_PRS_MEASURES = {"normalized": "Self-response ratio", "raw": "Mean-square response"}


def _result_label(item):
    if item.kind == "model":
        recipe = item.data.recipe
        return (
            f"{item.label} · {recipe['cutoff']} · {len(item.data.eigenvalues)} modes"
            f" · structure {item.structure_index}"
        )
    data = item.data
    atoms = data.source_atoms
    first = _residue_label(*_node_labels(data)[int(atoms[0])][:3])
    if len(atoms) > 1:
        first += f" + {len(atoms) - 1}"
    measure = "normalized" if data.normalized else "raw"
    cutoff = data.metadata.get("cutoff")
    network = ""
    if isinstance(cutoff, dict):
        if isinstance(cutoff.get("value"), (int, float)) and "unit" in cutoff:
            network = f" · {cutoff['value']:g} {cutoff['unit']} cutoff"
        elif cutoff.get("kind") == "all_pairs":
            network = " · all pairs"
    return (
        f"{item.label} · {first} · {data.n_modes} modes · {measure}"
        f"{network} · structure {item.structure_index}"
    )


def _check_response_source(view, item):
    if item.fingerprint is not None:
        check_binding(view, item)
        return
    if item.structure_index is None:
        invalid("result", "the reference structure index of each response")
    _check_mapped_input(view, item.data.metadata, item.structure_index)


def _comparison_pair(runtime, kind, payload):
    keys = (payload.get("reference_result"), payload.get("member_result"))
    if all(key is None for key in keys):
        return [item for item in runtime.results.values() if item.kind == kind][-2:]
    pair = [runtime.results.get(key) for key in keys]
    if keys[0] == keys[1] or any(item is None or item.kind != kind for item in pair):
        invalid("result", f"two distinct {kind} results")
    return pair


class ElastNetMTComparePanel(StudioPanel):
    _esm = panel_script("""
<form data-action="contexts">
  <section class="enm-card">
    <label>Analysis
      <select name="comparison" data-change-action="refresh">
        <option value="contexts">Full, relaxed and isolated subsystem</option>
        <option value="spectra">Mode and subspace overlap</option>
        <option value="robustness">Perturbation responses</option>
        <option value="residues">Residue scan (ESSA)</option>
        <option value="topography">Attached TopoMT pockets (APOP)</option>
        <option value="pockets">Named pockets (APOP)</option>
      </select>
    </label>
    <div class="enm-fields" data-when="comparison=spectra robustness">
      <label>Reference
        <select name="reference_result" required><option value="">Choose a result</option></select>
      </label>
      <label>Comparison result
        <select name="member_result" required><option value="">Choose a result</option></select>
      </label>
    </div>
    <label data-when="comparison=robustness">Compare response as
      <select name="measure" data-change-action="refresh">
        <option value="normalized">Self-response ratio</option>
        <option value="raw">Mean-square response</option>
      </select>
    </label>
    <label data-when="comparison=contexts residues">Subsystem or residues
      <input name="selection" value="active" required>
    </label>
    <label data-when="comparison=pockets">Pocket names and node selections (JSON)
      <textarea name="pockets" rows="2" placeholder='{"Pocket A": "group_index in [5, 6, 8]"}' required></textarea>
    </label>
    <label data-when="comparison=topography pockets">APOP settings
      <select name="apop_preset" data-change-action="refresh">
        <option value="custom">Custom</option>
        <option value="reference">Reference program · 5 / 9</option>
        <option value="published">Published window · 5 / 15</option>
        <option value="elastnetmt">ElastNetMT · 5 / 15</option>
      </select>
    </label>
    <label data-when="comparison=contexts spectra residues topography pockets">Positive modes
      <input name="count" type="number" min="1" max="20" value="5" required>
    </label>
    <div class="enm-actions">
      <button type="submit" value="contexts" data-primary data-when="comparison=contexts" data-enable="has_model=true">Compare contexts</button>
      <button type="submit" value="spectra" data-primary data-when="comparison=spectra" data-enable="has_pair=true">Compare spectra</button>
      <button type="submit" value="robustness" data-primary data-when="comparison=robustness" data-enable="has_pair=true">Compare responses</button>
      <button type="submit" value="residues" data-primary data-when="comparison=residues" data-enable="has_model=true">Scan residues</button>
      <button type="submit" value="topography" data-primary data-when="comparison=topography" data-enable="has_gnm=true;has_topography=true">Rank pockets</button>
      <button type="submit" value="pockets" data-primary data-when="comparison=pockets" data-enable="has_gnm=true">Rank pockets</button>
      {{status}}
    </div>
  </section>
  {{summary}}
  {{table}}
  <div class="enm-actions" data-when="comparison=robustness;has_response_comparison=true">
    <button type="submit" value="previous_receivers" data-enable="previous_receivers=true" formnovalidate>Previous</button>
    <span class="enm-note" data-state-text="receiver_range"></span>
    <button type="submit" value="next_receivers" data-enable="next_receivers=true" formnovalidate>Next</button>
  </div>
</form>
""")
    _scan = None
    _task = "contexts"
    _measure = "normalized"
    _response_comparison = None
    _receiver_page = 0

    def act(self, view, action_id, payload):
        runtime = ensure_runtime(view)
        if action_id == "refresh":
            task = payload.get("comparison", self._task)
            measure = payload.get("measure", self._measure)
            changed = (task, measure) != (self._task, self._measure)
            self._task, self._measure = task, measure
            if changed:
                self._response_comparison = None
            kind = {"spectra": "model", "robustness": "response"}.get(task)
            choices = [
                {"value": item.key, "label": _result_label(item)}
                for item in reversed(runtime.results.values())
                if item.kind == kind
                and (kind != "response" or measure == "raw" or item.data.normalized)
            ][:128]
            result = runtime.results.get(runtime.current_model)
            is_gnm = result is not None and result.data.recipe["kind"] == "gnm"
            has_topography = (
                view.addons.is_enabled("topomt")
                and getattr(view.addons.topomt, "topography", None) is not None
            )
            message = None
            if kind and len(choices) < 2:
                if kind == "response" and measure == "normalized":
                    message = "Choose two normalized PRS results or select mean-square response."
                else:
                    message = f"Calculate or open two {kind} results to compare."
            elif task in ("pockets", "topography") and not is_gnm:
                message = "Activate a GNM spectrum to rank pockets."
            elif task == "topography" and not has_topography:
                message = "Attach a TopoMT pocket result to this view."
            elif kind is None and result is None:
                message = "Calculate a spectrum in Model first."
            self.report(
                message=message,
                has_model=result is not None,
                has_gnm=is_gnm,
                has_topography=has_topography,
                has_pair=len(choices) >= 2,
                fields={"comparison": task, "measure": measure},
                options={"reference_result": choices, "member_result": choices},
                **(
                    {"summary": {}, "rows": [], "has_response_comparison": False}
                    if changed
                    else {}
                ),
            )
            return
        if action_id in ("previous_receivers", "next_receivers"):
            if self._response_comparison is None:
                return
            _, _, comparison, _ = self._response_comparison
            count = len(comparison.reference_atoms)
            step = -1 if action_id == "previous_receivers" else 1
            self._receiver_page = max(
                0, min(self._receiver_page + step, (count - 1) // _RECEIVER_PAGE_SIZE)
            )
            self.show_response_comparison()
            return
        if action_id == "draw_scan":
            result = runtime.results[self._scan]
            check_binding(view, result)
            target = result.data.targets[int(payload["key"])]
            tag = "elastnetmt:scan"
            view.set_structure(result.structure_index)
            with view.attributed_to("elastnetmt"):
                render_scan_target(
                    view,
                    result.data,
                    target=target,
                    frame=result.structure_index,
                    tag=tag,
                )
            self.track(runtime, result, tag)
            self.show_scan(result, focus=payload["key"])
            return
        if action_id == "draw_context":
            result = runtime.results.get(payload["key"])
            if result is None or result.kind != "response":
                invalid("result", "a saved mapped response from this comparison")
            self.draw_context(view, result)
            return
        if action_id == "robustness":
            self._task = action_id
            self.compare_responses(view, payload)
            return
        if action_id == "spectra":
            self._task = action_id
            self.compare_spectra(view, int(payload.get("count", 5)), payload)
            return
        if action_id not in ("contexts", "residues", "pockets", "topography"):
            return
        self._task = action_id
        run = active_model(view)
        count = int(payload.get("count", 5))
        if not 1 <= count <= 20:
            invalid("count", "between one and 20 positive modes")
        sparse = run.recipe["solved_with"] != "dense"

        if action_id == "contexts":
            nodes = nodes_for_selection(view, run, payload.get("selection", "active"))
            if len(nodes) > 500:
                invalid("selection", "at most 500 subsystem nodes in Studio")

            def receive_contexts(value):
                if self._task == "contexts" and not self._detached:
                    self.show_contexts(view, run, value)

            self.work(
                view,
                lambda: run.model.compare_subsystem_response(nodes, n_modes=count),
                receive_contexts,
            )
            return
        if action_id == "residues":
            nodes = nodes_for_selection(view, run, payload.get("selection", "active"))
            if len(nodes) > 24:
                invalid("selection", "up to 24 residues per Studio scan")

            def operation():
                return enm.scan_residues(
                    run.model,
                    nodes,
                    reference_modes=count,
                    candidate_modes=count + 5,
                    sparse=sparse,
                )

            label = "ESSA residue scan"
        else:
            if action_id == "topography":
                if not view.addons.is_enabled("topomt"):
                    invalid(
                        "pockets", "an enabled TopoMT add-on with attached topography"
                    )
                pockets = view.addons.topomt.topography
            else:
                pockets = json.loads(payload.get("pockets") or "{}")
            if (
                pockets is None
                or not hasattr(pockets, "items")
                or not 1 <= len(list(pockets.items())) <= 24
            ):
                invalid("pockets", "one to 24 named pockets")

            def operation():
                preset = payload.get("apop_preset", "custom")
                return enm.scan_pockets(
                    run.model,
                    pockets,
                    reference_modes=count,
                    candidate_modes=count + 5,
                    sparse=sparse,
                    apop_preset=None if preset == "custom" else preset,
                )

            label = "APOP pocket scan"

        def receive(scan):
            scan.metadata["studio_source"] = run.recipe["source"]
            result = add_result(view, "scan", label, scan, run.recipe)
            if self._task == action_id and not self._detached:
                self._scan = result.key
                self.show_scan(result)

        self.work(view, operation, receive)

    def show_contexts(self, view, run, comparison):
        finite = np.concatenate(
            [item.sensitivity for item in comparison.responses.values()]
        )
        finite = finite[np.isfinite(finite)]
        extent = [float(finite.min()), float(finite.max())] if len(finite) else None
        rows = []
        for context, response in comparison.responses.items():
            response.metadata["studio_source"] = run.recipe["source"]
            response.metadata["studio_color_extent"] = extent
            result = add_result(
                view,
                "response",
                f"{context.title()} subsystem response",
                response,
                run.recipe,
            )
            rows.append(
                {
                    "key": result.key,
                    "cells": [
                        context.title(),
                        len(response.receiver_atoms),
                        response.n_modes,
                    ],
                }
            )
        self.report(
            rows=rows,
            columns=["Context", "Receivers", "Modes"],
            table_action="draw_context",
            message="Select a context to color sensitivity using a common scale.",
            summary={"Color extent": extent, "Normalization": "Self-response ratio"},
        )

    def draw_context(self, view, result):
        check_binding(view, result)
        tag = "elastnetmt:context"
        view.set_structure(result.structure_index)
        with view.attributed_to("elastnetmt"):
            render_response(
                view,
                result.data,
                frame=result.structure_index,
                tag=tag,
                value_range=result.data.metadata.get("studio_color_extent"),
            )
        self.track(ensure_runtime(view), result, tag)
        self.report(message=f"Showing {result.label.lower()}.", selected_key=result.key)

    def compare_responses(self, view, payload):
        runtime = ensure_runtime(view)
        measure = payload.get("measure", self._measure)
        if measure not in _PRS_MEASURES:
            invalid("measure", "a self-response ratio or mean-square response")
        self._measure = measure
        pair = _comparison_pair(runtime, "response", payload)
        if len(pair) < 2:
            invalid("response", "two saved PRS results on a common atom axis")
        reference, member = pair
        for item in pair:
            _check_response_source(view, item)
        if measure == "normalized" and not all(item.data.normalized for item in pair):
            invalid(
                "measure",
                "two normalized PRS results or the mean-square response option",
            )
        for axis in ("source_atoms", "receiver_atoms"):
            if set(getattr(reference.data, axis)) != set(getattr(member.data, axis)):
                invalid(
                    "response",
                    "identical sets of source and receiver atoms for both results",
                )
        if measure == "raw":
            metadata = [item.data.metadata for item in pair]
            model_type, units = metadata[0].get("type"), metadata[0].get("units")
            if (
                not model_type
                or not units
                or (model_type, units)
                != (metadata[1].get("type"), metadata[1].get("units"))
            ):
                invalid(
                    "measure",
                    "mean-square responses with the same model type and units",
                )

        def operation():
            return enm.summarize_prs_robustness(
                {"Studio": reference.data}, {"Studio": member.data}, measure=measure
            )

        def receive(summary):
            result = add_result(
                view,
                "prs_robustness",
                "PRS sensitivity comparison",
                summary,
                {
                    "source": reference.fingerprint,
                    "structure_index": reference.structure_index,
                },
            )
            if self._detached or (self._task, self._measure) != ("robustness", measure):
                return
            for item in pair:
                _check_response_source(view, item)
            tag = "elastnetmt:prs-robustness"
            view.set_structure(reference.structure_index)
            values = summary.median_delta
            bound = float(np.max(np.abs(values[np.isfinite(values)]), initial=0)) or 1.0
            with view.attributed_to("elastnetmt"):
                render_prs_robustness(
                    view,
                    summary,
                    structure_index=reference.structure_index,
                    tag=tag,
                    value_range=[-bound, bound],
                    representation=None,
                )
            self.track(runtime, result, tag)
            self._response_comparison = reference, member, summary, bound
            self._receiver_page = 0
            self.show_response_comparison()

        self.work(view, operation, receive)

    def show_response_comparison(self):
        reference, member, comparison, bound = self._response_comparison
        start = self._receiver_page * _RECEIVER_PAGE_SIZE
        count = len(comparison.reference_atoms)
        stop = min(start + _RECEIVER_PAGE_SIZE, count)
        names = _node_labels(reference.data)
        rows = []
        for atom, change in zip(
            comparison.reference_atoms[start:stop],
            comparison.median_delta[start:stop],
            strict=True,
        ):
            chain, group, index, atom_name = names[int(atom)]
            receiver = (
                f"{_residue_label(chain, group, index)} · {atom_name or 'atom'} {atom}"
            )
            rows.append(
                {"cells": [receiver, f"{change:.5g}" if np.isfinite(change) else None]}
            )
        self.report(
            message="Red means greater sensitivity in the comparison result. Blue means lower sensitivity.",
            summary={
                "Reference": _result_label(reference),
                "Comparison result": _result_label(member),
                "Reference modes": f"{reference.data.n_modes} of {reference.data.total_modes}",
                "Comparison modes": f"{member.data.n_modes} of {member.data.total_modes}",
                "Measure": _PRS_MEASURES[comparison.measure],
                "Units": "Model units"
                if comparison.measure == "raw"
                else "Dimensionless",
                "Color extent": f"−{bound:.4g} to +{bound:.4g}",
                "Sources": len(comparison.source_atoms),
            },
            rows=rows,
            columns=["Receiver", "Sensitivity change"],
            table_action=None,
            has_response_comparison=True,
            previous_receivers=start > 0,
            next_receivers=stop < count,
            receiver_range=f"{start + 1}–{stop} of {count} receivers",
        )

    def compare_spectra(self, view, count, payload):
        runtime = ensure_runtime(view)
        pair = _comparison_pair(runtime, "model", payload)
        if len(pair) != 2 or pair[0].fingerprint != pair[1].fingerprint:
            invalid("model", "two calculated models on one reference structure")
        first, second = pair
        check_binding(view, first)
        left, right = first.data, second.data
        atoms, left_nodes, right_nodes = np.intersect1d(
            left.model.atom_indices,
            right.model.atom_indices,
            return_indices=True,
        )
        count = min(count, len(left.eigenvalues), len(right.eigenvalues))
        if not len(atoms) or not 1 <= count <= 20:
            invalid("model", "a common atom axis and one to 20 solved positive modes")

        def operation():
            return enm.compare_modes(
                left.spectrum,
                right.spectrum,
                nodes=left_nodes,
                other_nodes=right_nodes,
                n_modes=count,
            )

        def receive(value):
            value.parameters["studio_models"] = {
                "reference": left.recipe,
                "member": right.recipe,
            }
            add_result(
                view, "mode_comparison", "Mode and subspace overlap", value, left.recipe
            )
            if self._task != "spectra" or self._detached:
                return
            self.report(
                message="Absolute mode overlaps on the common atom axis.",
                summary={
                    "Reference": _result_label(first),
                    "Comparison result": _result_label(second),
                    "Modes compared": count,
                    "Shared nodes": len(atoms),
                    "Subspace RMSIP": f"{value.rmsip:.5f}",
                },
                columns=["Reference index"] + [str(i) for i in range(count)],
                rows=[
                    {"cells": [i, *(f"{abs(v):.4f}" for v in row)]}
                    for i, row in enumerate(value.overlaps)
                ],
            )

        self.work(view, operation, receive)

    @staticmethod
    def track(runtime, result, tag):
        set_overlay_visibility(runtime, tag, True)
        update_overlay_parameters(
            runtime, tag, structure_index=result.structure_index, result=result.key
        )

    def show_scan(self, result, focus=None):
        scan = result.data
        self.report(
            message="Select a ranked site to locate it in the viewer.",
            summary={"Analysis": result.label, "Structure": result.structure_index},
            rows=[
                {
                    "key": scan.targets.index(target),
                    "cells": [target, f"{scan.score[scan.targets.index(target)]:.4g}"],
                }
                for target in scan.ranking
            ],
            columns=["Target", "Score"],
            table_action="draw_scan",
            focus_key=focus,
            selected_key=focus,
        )
