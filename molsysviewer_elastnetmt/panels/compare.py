"""Mapped pocket, residue and mechanical-context comparisons."""

import json

import numpy as np

import elastnetmt as enm
from elastnetmt._private.arguments import invalid

from ..adapters.response import (
    render_prs_robustness,
    render_response,
    render_scan_target,
)
from ..runtime import ensure_runtime, set_overlay_visibility, update_overlay_parameters
from ..studio import active_model, add_result, check_binding, nodes_for_selection
from .studio import StudioPanel, panel_script


class ElastNetMTComparePanel(StudioPanel):
    _esm = panel_script("""
<form data-action="contexts">
  <label>Subsystem or interface <input name="selection" value="active" required></label>
  <label>Positive modes per calculation <input name="count" type="number" min="1" max="20" value="5" required></label>
  <button type="submit" data-primary>Compare full, relaxed and isolated</button>
  <details>
    <summary>Pocket and residue scans</summary>
    <button type="submit" value="residues">Scan selected residues (ESSA)</button>
    <button type="submit" value="topography">Rank attached TopoMT pockets (APOP)</button>
    <label>Named pockets as node selections <textarea name="pockets" rows="2"
      placeholder='{"Pocket A": "group_index in [5, 6, 8]"}'></textarea></label>
    <button type="submit" value="pockets">Rank named pockets (APOP)</button>
  </details>
  <button type="submit" value="robustness">Compare the latest two mapped PRS results</button>
  <button type="submit" value="spectra">Compare the latest two spectra</button>
</form>
""")
    _scan = None

    def act(self, view, action_id, payload):
        if action_id == "refresh":
            self.report(
                message="Open a model and choose a molecular subsystem, scan or PRS comparison."
            )
            return
        runtime = ensure_runtime(view)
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
            self.compare_responses(view)
            return
        if action_id == "spectra":
            self.compare_spectra(view, int(payload.get("count", 5)))
            return
        if action_id not in ("contexts", "residues", "pockets", "topography"):
            return
        run = active_model(view)
        count = int(payload.get("count", 5))
        if not 1 <= count <= 20:
            invalid("count", "between one and 20 positive modes")
        sparse = run.recipe["solved_with"] != "dense"

        if action_id == "contexts":
            nodes = nodes_for_selection(view, run, payload.get("selection", "active"))
            if len(nodes) > 500:
                invalid("selection", "at most 500 subsystem nodes in Studio")
            self.work(
                view,
                lambda: run.model.compare_subsystem_response(nodes, n_modes=count),
                lambda value: self.show_contexts(view, run, value),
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
                return enm.scan_pockets(
                    run.model,
                    pockets,
                    reference_modes=count,
                    candidate_modes=count + 5,
                    sparse=sparse,
                )

            label = "APOP pocket scan"

        def receive(scan):
            scan.metadata["studio_source"] = run.recipe["source"]
            result = add_result(view, "scan", label, scan, run.recipe)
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
        self.report(message=f"Showing {result.label.lower()}.")

    def compare_responses(self, view):
        runtime = ensure_runtime(view)
        pair = [item for item in runtime.results.values() if item.kind == "response"][
            -2:
        ]
        if len(pair) < 2:
            invalid("response", "two saved PRS results on a common atom axis")
        reference, member = pair
        check_binding(view, reference)

        def operation():
            return enm.summarize_prs_robustness(
                {"Studio": reference.data}, {"Studio": member.data}
            )

        def receive(summary):
            if self._detached:
                return
            check_binding(view, reference)
            tag = "elastnetmt:prs-robustness"
            view.set_structure(reference.structure_index)
            with view.attributed_to("elastnetmt"):
                render_prs_robustness(
                    view, summary, structure_index=reference.structure_index, tag=tag
                )
            self.track(runtime, reference, tag)
            rows = [
                {"cells": [row["reference_atom"], row["median_delta"]]}
                for row in summary.rows()
            ]
            self.report(
                message="Shown on the reference structure. Positive means greater member sensitivity.",
                summary={
                    "Reference": reference.label,
                    "Member": member.label,
                    "Metric": "Change in normalized response",
                },
                rows=rows[:128],
                columns=["Receiver atom", "Sensitivity change"],
            )

        self.work(view, operation, receive)

    def compare_spectra(self, view, count):
        runtime = ensure_runtime(view)
        pair = [item for item in runtime.results.values() if item.kind == "model"][-2:]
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
            self.report(
                message="Absolute mode overlaps on the common atom axis.",
                summary={
                    "Reference": first.label,
                    "Member": second.label,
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
        )
