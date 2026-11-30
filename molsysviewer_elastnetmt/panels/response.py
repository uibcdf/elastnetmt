"""Perturbation response on a selected and solved elastic network."""

import numpy as np

from elastnetmt._private.arguments import invalid

from ..adapters.response import render_response
from ..runtime import ensure_runtime, set_overlay_visibility, update_overlay_parameters
from ..studio import active_model, add_result, check_binding, nodes_for_selection
from .studio import StudioPanel, panel_script


def _node_labels(response):
    labels = response.metadata["node_map"]
    atoms = labels["atom_index"]
    axes = [
        labels.get(name) or [None] * len(atoms)
        for name in ("chain_id", "group_id", "group_index", "atom_name")
    ]
    return dict(zip(atoms, zip(*axes, strict=True), strict=True))


def _residue_label(chain, group, index):
    name = (
        str(group) if group is not None else f"#{index}" if index is not None else "?"
    )
    return f"{chain}:{name}" if chain else name


class ElastNetMTResponsePanel(StudioPanel):
    _esm = panel_script("""
<form data-action="calculate">
  <label>Sources <input name="sources" value="active" required></label>
  <label>Receivers <input name="receivers" value="all" required></label>
  <small>Pick a residue in the viewer for <code>active</code>, or enter a MolSysMT selection.
  <code>all</code> explicitly requests every node.</small>
  <label><span>Normalize each source by its self-response <input name="normalize" type="checkbox" checked></span></label>
  <button type="submit" data-primary>Calculate PRS</button>
  <div>
    <button type="submit" value="next_page">Next receivers</button>
    <button type="submit" value="plot">Plot receiver profile</button>
  </div>
</form>
""")
    _key = None
    _page = 0
    _source = None

    def act(self, view, action_id, payload):
        runtime = ensure_runtime(view)
        if action_id == "calculate":
            run = active_model(view)
            selection = payload.get("sources", "active")
            sources = (
                None
                if selection == "all"
                else nodes_for_selection(view, run, selection)
            )
            receivers = nodes_for_selection(
                view, run, payload.get("receivers", "all"), receivers=True
            )
            size = (run.model.n_nodes if sources is None else len(sources)) * (
                run.model.n_nodes if receivers is None else len(receivers)
            )
            if size > 1_000_000:
                invalid(
                    "response", "at most one million source–receiver pairs in Studio"
                )
            normalize = payload.get("normalize", True)

            def calculate():
                response = run.spectrum.perturbation_response(
                    sources=sources,
                    receivers=receivers,
                    normalize=normalize,
                )
                response.metadata["studio_source"] = run.recipe["source"]
                return response

            def receive(response):
                result = add_result(
                    view, "response", "Perturbation response", response, run.recipe
                )
                self._key, self._page, self._source = result.key, 0, None
                if not self._detached:
                    self.show_response(view, result, draw=True)

            self.work(view, calculate, receive)
            return

        if action_id not in ("refresh", "pick", "next_page", "plot"):
            return
        if self._key not in runtime.results:
            result = next(
                (
                    item
                    for item in reversed(runtime.results.values())
                    if item.kind == "response"
                ),
                None,
            )
            self._key = result.key if result else None
        if self._key is None:
            self.report(
                message="Calculate a spectrum, then choose a perturbation source."
            )
            return
        result = runtime.results[self._key]
        if action_id == "pick":
            key = payload["key"]
            if key.startswith("source:"):
                self._source, self._page = int(key.split(":")[1]), 0
                self.show_response(view, result, draw=True, focus=key)
                return
            check_binding(view, result)
            atom = int(key.split(":")[1])
            if atom in result.data.receiver_atoms:
                view.zoom(selection=[atom])
        elif action_id == "next_page":
            self._page = (self._page + 1) % max(
                1, (len(result.data.receiver_atoms) + 63) // 64
            )
        elif action_id == "plot":
            self.plot(view, result)
        self.show_response(view, result)

    def profile(self, response):
        source = self._source
        if source is None and len(response.source_atoms) == 1:
            source = int(response.source_atoms[0])
        if source is None:
            return source, response.sensitivity
        row = int(np.flatnonzero(response.source_atoms == source)[0])
        return source, response.matrix[row]

    def show_response(self, view, result, *, draw=False, focus=None):
        response = result.data
        source, values = self.profile(response)
        finite = values[np.isfinite(values)]
        index = result.structure_index
        if draw:
            check_binding(view, result)
            view.set_structure(index)
            tag = "elastnetmt:response"
            with view.attributed_to("elastnetmt"):
                render_response(
                    view, response, source_atom=source, frame=index, tag=tag
                )
            runtime = ensure_runtime(view)
            set_overlay_visibility(runtime, tag, True)
            update_overlay_parameters(
                runtime, tag, kind="response", structure_index=index, result=result.key
            )
        names = _node_labels(response)

        def label(atom):
            chain, group, index, _ = names[int(atom)]
            return f"{_residue_label(chain, group, index)} · atom {atom}"

        start = self._page * 64
        receivers = [
            {
                "key": f"receiver:{atom}",
                "cells": [
                    label(atom),
                    "Receiver",
                    f"{value:.5g}" if np.isfinite(value) else None,
                ],
            }
            for atom, value in zip(
                response.receiver_atoms[start : start + 64],
                values[start : start + 64],
                strict=True,
            )
        ]
        sources = [
            {"key": f"source:{atom}", "cells": [label(atom), "Source", None]}
            for atom in response.source_atoms[:64]
        ]
        self.report(
            summary={
                "Structure": index,
                "Sources": len(response.source_atoms),
                "Receivers": len(response.receiver_atoms),
                "Modes": f"{response.n_modes} / {response.total_modes}",
                "Normalization": "Self-response ratio"
                if response.normalized
                else "Mean squared response in model units",
                "Profile": "Mean sensitivity" if source is None else label(source),
                "Color extent": f"{finite.min():.4g} to {finite.max():.4g}"
                if len(finite)
                else None,
            },
            message="Select a source to color its response or a receiver to focus the canvas.",
            table_action="pick",
            columns=["Node", "Axis", "Response"],
            rows=sources + receivers,
            focus_key=focus,
        )

    def plot(self, view, result):
        response = result.data
        _, values = self.profile(response)
        plots = view.addons.manager.result_plots
        axis_labels = hasattr(plots, "max_points")
        limit = getattr(plots, "max_points", 128)
        start = (self._page * 64 // limit) * limit
        stop = min(start + limit, len(values))
        names = _node_labels(response)
        rows = []
        keys = {}
        for atom, value in zip(
            response.receiver_atoms[start:stop], values[start:stop], strict=True
        ):
            if not np.isfinite(value):
                continue
            chain, group, group_index, atom_name = names[int(atom)]
            residue = _residue_label(chain, group, group_index)
            label = (
                f"{residue} · {atom_name or 'Atom'} {atom}"
                f" · group_index {group_index if group_index is not None else '—'}"
                f" · group_id {group if group is not None else '—'}"
            )
            row = {"key": str(atom), "label": label, "value": float(value)}
            if axis_labels:
                row["x_tick"] = residue
            rows.append(row)
            keys[str(atom)] = int(atom)
        if not rows:
            invalid("response", "at least one finite receiver value to plot")

        def inspect(event):
            check_binding(view, result)
            view.zoom(selection=[keys[event["key"]]])

        title = "PRS receiver profile"
        if stop - start < len(values):
            title += f" · {start + 1}–{stop} of {len(values)}"
        plots.show(
            "elastnetmt",
            rows,
            inspect,
            title=title,
            y_label="Self-response ratio"
            if response.normalized
            else "Mean-square response",
            tag="elastnetmt-prs",
            **({"x_label": "Receiver residue (chain:group_id)"} if axis_labels else {}),
        )
