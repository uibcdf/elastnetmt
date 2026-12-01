"""Perturbation response on a selected and solved elastic network."""

import numpy as np

from elastnetmt._private.arguments import invalid

from ..adapters.response import render_response
from ..runtime import ensure_runtime, set_overlay_visibility, update_overlay_parameters
from ..studio import active_model, add_result, check_binding, nodes_for_selection
from .studio import StudioPanel, panel_script

_PAGE_SIZE = 64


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
  <section class="enm-card">
    <label>Sources
      <select name="source_input" data-submit-as="sources" data-change-action="refresh">
        <option value="active">Active selection</option>
        <option value="all">All model nodes</option>
        <option value="custom">MolSysMT expression</option>
      </select>
    </label>
    <p class="enm-note" data-when="source_input=active" data-state-text="source_hint"></p>
    <label data-when="source_input=custom">Source expression
      <input name="sources" placeholder='group_id == 99' required>
    </label>
    <details>
      <summary>Receivers and normalization</summary>
      <label>Receiver selection <input name="receivers" value="all" required></label>
      <label class="enm-check"><input name="normalize" type="checkbox" checked> Normalize by source self-response</label>
    </details>
    <div class="enm-actions">
      <button type="submit" data-primary data-enable="has_model=true">Calculate PRS</button>
      {{status}}
    </div>
  </section>
  <section class="enm-section" data-when="has_response=true">
    <div class="enm-toolbar">
      <h3>Receiver profile</h3>
      <button type="submit" value="plot" formnovalidate>Show plot on canvas</button>
    </div>
    <div data-when="multiple_sources=true">
      <label>Profile
        <select name="profile_source" data-change-action="select_source">
          <option value="mean">Mean sensitivity</option>
        </select>
      </label>
      <div class="enm-actions" data-when="multiple_source_pages=true">
        <button type="submit" value="previous_sources" data-enable="previous_sources=true" formnovalidate>Previous sources</button>
        <span class="enm-note" data-state-text="source_range"></span>
        <button type="submit" value="next_sources" data-enable="next_sources=true" formnovalidate>Next sources</button>
      </div>
    </div>
    {{table}}
    <div class="enm-actions">
      <button type="submit" value="previous_page" data-enable="previous_page=true" formnovalidate>Previous</button>
      <span class="enm-note" data-state-text="receiver_range"></span>
      <button type="submit" value="next_page" data-enable="next_page=true" formnovalidate>Next</button>
    </div>
    <details>
      <summary>Response details</summary>
      {{summary}}
    </details>
  </section>
</form>
""")
    _key = None
    _page = 0
    _source_page = 0
    _source = None
    _receiver = None

    @staticmethod
    def source_controls(view, runtime):
        hint = "Pick a residue on the molecule."
        event = view.get_last_active_selection_event() or {}
        if runtime.current_model is not None and event.get("atom_indices"):
            run = active_model(view)
            nodes = nodes_for_selection(view, run, "active", allow_empty=True)
            if len(nodes):
                labels = run.model.node_map()
                first = nodes[0]
                chain, group, index = (
                    labels[key][first] if labels.get(key) is not None else None
                    for key in ("chain_id", "group_id", "group_index")
                )
                hint = _residue_label(chain, group, index)
                if len(nodes) > 1:
                    hint += f" and {len(nodes) - 1} more nodes"
                else:
                    hint += " · 1 model node"
            else:
                hint = "The active selection contains no residues on this network."
        return {
            "has_model": runtime.current_model is not None,
            "source_hint": hint,
            "options": {
                "source_input": [
                    {"value": f"saved:{tag}", "label": tag}
                    for tag in view.selections.tags()
                ]
            },
        }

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
                self._key, self._page, self._source_page = result.key, 0, 0
                self._source = None
                self._receiver = None
                if not self._detached:
                    self.show_response(view, result, draw=True)

            self.work(view, calculate, receive)
            return

        if action_id not in (
            "refresh",
            "pick",
            "select_source",
            "previous_page",
            "next_page",
            "previous_sources",
            "next_sources",
            "plot",
        ):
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
            self._page, self._source_page = 0, 0
            self._source, self._receiver = None, None
        if self._key is None:
            self.report(
                message="Choose a perturbation source."
                if runtime.current_model is not None
                else "Calculate a spectrum in Model first.",
                has_response=False,
                **self.source_controls(view, runtime),
            )
            return
        result = runtime.results[self._key]
        if action_id == "select_source":
            choice = payload.get("profile_source", "mean")
            source = None if choice == "mean" else int(choice)
            if source is not None and source not in result.data.source_atoms:
                invalid("source", "an atom in the calculated sources")
            self._source, self._page, self._receiver = source, 0, None
            self.show_response(view, result, draw=True)
            return
        if action_id == "pick":
            key = payload["key"]
            check_binding(view, result)
            atom = int(key.split(":")[1])
            if atom in result.data.receiver_atoms:
                view.zoom(selection=[atom])
                self._receiver = atom
        elif action_id in ("previous_page", "next_page"):
            step = -1 if action_id == "previous_page" else 1
            self._page = max(
                0,
                min(
                    self._page + step,
                    (len(result.data.receiver_atoms) - 1) // _PAGE_SIZE,
                ),
            )
        elif action_id in ("previous_sources", "next_sources"):
            step = -1 if action_id == "previous_sources" else 1
            self._source_page = max(
                0,
                min(
                    self._source_page + step,
                    (len(result.data.source_atoms) - 1) // _PAGE_SIZE,
                ),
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

    def show_response(self, view, result, *, draw=False):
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

        start = self._page * _PAGE_SIZE
        stop = min(start + _PAGE_SIZE, len(values))
        receivers = [
            {
                "key": f"receiver:{atom}",
                "cells": [
                    label(atom),
                    f"{value:.5g}" if np.isfinite(value) else None,
                ],
            }
            for atom, value in zip(
                response.receiver_atoms[start:stop],
                values[start:stop],
                strict=True,
            )
        ]
        source_count = len(response.source_atoms)
        source_start = self._source_page * _PAGE_SIZE
        source_stop = min(source_start + _PAGE_SIZE, source_count)
        page_sources = response.source_atoms[source_start:source_stop]
        source_options = [
            {"value": str(atom), "label": label(atom)} for atom in page_sources
        ]
        if source is not None and source not in page_sources:
            source_options.insert(0, {"value": str(source), "label": label(source)})
        controls = self.source_controls(view, ensure_runtime(view))
        controls["options"]["profile_source"] = source_options
        self.report(
            **controls,
            has_response=True,
            multiple_sources=source_count > 1,
            multiple_source_pages=source_count > _PAGE_SIZE,
            previous_sources=source_start > 0,
            next_sources=source_stop < source_count,
            source_range=f"{source_start + 1}–{source_stop} of {source_count} sources",
            previous_page=start > 0,
            next_page=stop < len(values),
            receiver_range=f"{start + 1}–{stop} of {len(values)} receivers",
            fields={"profile_source": "mean" if source is None else str(source)},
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
            message=f"Showing {label(source)}."
            if source is not None
            else "Showing mean sensitivity.",
            table_action="pick",
            columns=["Receiver", "Response"],
            rows=receivers,
            selected_key=f"receiver:{self._receiver}"
            if self._receiver is not None
            else None,
        )

    def plot(self, view, result):
        response = result.data
        _, values = self.profile(response)
        plots = view.addons.manager.result_plots
        axis_labels = hasattr(plots, "max_points")
        limit = getattr(plots, "max_points", 128)
        start = (self._page * _PAGE_SIZE // limit) * limit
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
            atom = keys[event["key"]]
            view.zoom(selection=[atom])
            self._receiver = atom
            self._page = (
                int(np.flatnonzero(response.receiver_atoms == atom)[0]) // _PAGE_SIZE
            )
            self.show_response(view, result)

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
        view.set_panel_mode(panel="addons", expanded=False)
