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

_KINDS = {
    enm.PerturbationResponse: "response",
    enm.ModeComparison: "mode_comparison",
    enm.PRSRobustness: "prs_robustness",
    enm.ModeSamples: "samples",
    enm.ScalarModeSamples: "scalar",
    enm.ForceResponseSamples: "force",
    enm.ModeShiftScan: "scan",
    enm.PassageTimes: "passage_times",
    enm.SpanningTreeStatistics: "spanning_trees",
    enm.SpanningTreePathComparison: "tree_path_comparison",
    enm.ConfigurationalWork: "configurational_work",
    enm.EntropyTransfer: "entropy_transfer",
    enm.SubfamilyDynamics: "subfamily_dynamics",
    enm.HiCAnalysis: "hic_gnm",
    enm.DensityRanking: "density_ranking",
    enm.PreparedMembrane: "prepared_membrane",
    enm.PocketRanking: "pocket_ranking",
    enm.SampledConformations: "generational",
    enm.ConformationalPath: "adaptive",
    enm.RefinedModePath: "refined",
    enm.GuidedModePath: "guided",
    enm.UmbrellaSamples: "umbrella",
    enm.DynamicDomains: "domains",
    enm.MechanicalBridgingScores: "mechanical_bridging",
    enm.EmpiricalComparison: "empirical",
    enm.SpringLawComparison: "spring_laws",
    enm.TorsionalSamples: "torsional",
    enm.DirectionalResponse: "directional",
    enm.DirectionalForceFit: "directional_fit",
    enm.ContactForceFit: "contact_fit",
    enm.VibrationalModes: "frequencies",
    enm.TorsionalModes: "torsional_modes",
    enm.HeterogeneousSpringFit: "spring_fit",
    enm.BFactorPrediction: "b_factor_prediction",
    enm.BFactorComparison: "b_factor_comparison",
    enm.PartnerRepresentationComparison: "partner_representations",
}
_B_FACTOR_KINDS = {"b_factor_prediction", "b_factor_comparison"}
_NUMERIC_KINDS = {
    *_B_FACTOR_KINDS,
    "partner_representations",
    "passage_times",
    "spanning_trees",
    "tree_path_comparison",
    "configurational_work",
    "entropy_transfer",
    "subfamily_dynamics",
    "hic_gnm",
    "density_ranking",
    "prepared_membrane",
    "covariance_response",
    "pocket_ranking",
    "contact_fit",
    "frequencies",
    "torsional_modes",
    "spring_fit",
    "domains",
    "mechanical_bridging",
    "empirical",
    "spring_laws",
    "directional",
    "directional_fit",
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


def _representative_table(data):
    """Keep the original structure out of the representative axis."""
    dynamics = data.parameters.get("dynamics")
    columns = ["Structure", "Generation", "Parent"]
    if dynamics:
        constrained = bool(dynamics.get("constraint_count"))
        columns.extend(
            [
                "Minimization",
                "Gradient RMS (kJ/mol/nm)" if constrained else "Force RMS (kJ/mol/nm)",
                "Final potential (kJ/mol)",
            ]
        )
        if constrained or (
            dynamics["records"] and "minimization_stop" in dynamics["records"][0]
        ):
            columns.extend(["Iterations", "Stop"])
        if constrained:
            columns.extend(["Raw relative error", "Projected relative error"])

    def values(i):
        index = i + 1
        cells = [index, int(data.generations[index]), int(data.parents[index])]
        if dynamics:
            row = dynamics["records"][i]
            report = row.get("minimization_report")
            force = row["minimization_force_rms"]
            cells.extend(
                [
                    "Unmeasured"
                    if force is None
                    else (
                        "Converged" if row["minimization_converged"] else "Unconverged"
                    ),
                    None if force is None else f"{force['value']:.6g}",
                    f"{row['potential_energy']['value']:.7g}",
                ]
            )
            stop = report or row.get("minimization_stop")
            if stop:
                cells.extend(
                    [
                        stop["iterations"],
                        "Budget exhausted"
                        if stop["stop_reason"] == "iteration_budget"
                        else "Engine returned",
                    ]
                )
            if report:
                error = report.get("last_reported_constraint_error")
                cells.extend(
                    [
                        None if error is None else f"{error:.4g}",
                        f"{report['final_constraint_error']:.4g}",
                    ]
                )
        return cells

    return columns, len(data.parents) - 1, values


def _generation_table(data):
    rows = data.minimization_by_generation
    if rows is None:
        invalid("result", "a generational ensemble with dynamics")
    fields = (
        "generation",
        "representatives",
        "converged",
        "unconverged",
        "unmeasured",
        "early_returns",
        "budget_exhausted",
    )

    def values(i):
        row = rows[i]
        return [row[key] if row[key] is not None else "Not recorded" for key in fields]

    return [key.replace("_", " ").capitalize() for key in fields], len(rows), values


def _probability(value, log_value):
    """Distinguish a missing map, a lost route and an underflowed probability."""
    if value is None:
        return "—"
    if value == 0 and np.isfinite(log_value):
        return f"exp({log_value:.6g})"
    return f"{value:.6g}"


def _numeric_table(kind, data, page, *, by_generation=False):
    """Read one page directly from the archive's labeled numerical axes."""
    if kind == "generational":
        columns, size, values = (
            _generation_table(data) if by_generation else _representative_table(data)
        )
    elif kind in _B_FACTOR_KINDS:
        measured = kind == "b_factor_comparison"
        scale = data.parameters["scale_angstrom2"]
        columns = ["Atom index", "Predicted B factor (Å²)"]
        if measured:
            columns.extend(["Observed B factor (Å²)", "Measured atoms"])
        size = len(data.atom_indices)

        def values(i):
            row = [int(data.atom_indices[i]), f"{scale * data.fluctuations[i]:.6g}"]
            if measured:
                row.extend(
                    [f"{data.observed_angstrom2[i]:.6g}", int(data.atom_counts[i])]
                )
            return row
    elif kind == "partner_representations":
        paired = data.paired_counts
        deltas = data.delta_sensitivity
        units = "normalized" if data.control.normalized else "model units"
        columns = ["Receiver atom", "Common sources"] + [
            f"{name.capitalize()} Δ sensitivity ({units})" for name in deltas
        ]
        size = len(data.receiver_atoms)

        def values(i):
            return [
                int(data.receiver_atoms[i]),
                int(paired[i]),
                *(
                    f"{delta[i]:+.6g}" if np.isfinite(delta[i]) else "—"
                    for delta in deltas.values()
                ),
            ]
    elif kind == "configurational_work":
        columns = ["Atom index", "Neighbors", "Local work (kJ/mol)"]
        size = len(data.node_atoms)
        work = data.work

        def values(i):
            return [
                int(data.node_atoms[i]),
                int(data.neighbor_counts[i]),
                f"{work[i]:+.6g}" if np.isfinite(work[i]) else "Undefined",
            ]
    elif kind == "tree_path_comparison":
        columns = [
            "Status",
            "Reference atoms",
            "Variant atoms",
            "Reference P",
            "Variant P",
            "Δ probability",
            "Log ratio",
        ]
        rows = list(data.rows())
        size = len(rows)

        def values(i):
            row = rows[i]
            return [
                row["status"].replace("_", " ").capitalize(),
                " → ".join(map(str, row["reference_path"] or ())) or "—",
                " → ".join(map(str, row["variant_path"] or ())) or "—",
                _probability(
                    row["reference_probability"], row["reference_log_probability"]
                ),
                _probability(
                    row["variant_probability"], row["variant_log_probability"]
                ),
                "—" if row["delta"] is None else f"{row['delta']:+.6g}",
                "—" if row["log_ratio"] is None else f"{row['log_ratio']:+.6g}",
            ]
    elif kind == "spanning_trees":
        columns = ["Kind", "Atom indices", "Weight", "Tree probability", "Given paths"]
        n_paths = len(data.path_log_probabilities)
        size = n_paths + len(data.weights)
        conditional = data.conditional_path_probabilities
        absolute = data.path_probabilities

        def values(i):
            if i < n_paths:
                atoms = data.node_atoms[data.parameters["paths"][i]]
                return [
                    "Path",
                    " → ".join(map(str, atoms)),
                    "—",
                    _probability(absolute[i], data.path_log_probabilities[i]),
                    f"{conditional[i]:.6g}",
                ]
            j = i - n_paths
            a, b = data.node_atoms[data.edge_nodes[j]]
            return [
                "Contact",
                f"{a} – {b}",
                f"{data.weights[j]:.6g}",
                f"{data.edge_probabilities[j]:.6g}",
                "—",
            ]
    elif kind == "passage_times":
        columns = [
            "Source atom",
            "Receiver atom",
            "First passage (steps)",
            "Commute (steps)",
        ]
        size = data.first_passage.size

        def values(i):
            row, col = np.unravel_index(i, data.first_passage.shape)
            return [
                int(data.source_atoms[row]),
                int(data.receiver_atoms[col]),
                f"{data.first_passage[row, col]:.6g}",
                f"{data.commute[row, col]:.6g}",
            ]
    elif kind == "prepared_membrane":
        columns = ["Environment site", "X (nm)", "Y (nm)", "Z (nm)"]
        positions = enm.pyunitwizard.get_value(
            msm.get(data.molecular_system, coordinates=True), to_unit="nm"
        )[0]
        size = len(positions)

        def values(i):
            return [i, *(f"{value:.6g}" for value in positions[i])]
    elif kind == "density_ranking":
        columns = ["Structure", "Map correlation", "Selection"]
        size = data.scores.size

        def values(i):
            return [
                int(data.structure_indices[i]),
                f"{data.scores[i]:.6g}",
                "Included"
                if data.accepted[i]
                else data.parameters["rejection_reasons"][i].replace("_", " "),
            ]
    elif kind == "hic_gnm":
        columns = [
            "Source interval",
            "Receiver interval",
            "Correlation",
            "First passage (steps)",
            "Commute (steps)",
        ]
        bins = [
            f"{chromosome}:{start:,}–{end:,}" for chromosome, start, end in data.bins
        ]
        size = data.first_passage.size

        def values(i):
            row, col = np.unravel_index(i, data.first_passage.shape)
            return [
                bins[data.source_bins[row]],
                bins[data.receiver_bins[col]],
                f"{data.correlations[row, col]:.5g}",
                f"{data.first_passage[row, col]:.6g}",
                f"{data.commute[row, col]:.6g}",
            ]
    elif kind == "subfamily_dynamics":
        columns = [
            "Group 1",
            "Group 2",
            "Pairs",
            "Overlap",
            "Angular distance (rad)",
            "Members compared",
        ]
        groups = tuple(data.parameters["groups"])
        cells = list(zip(*np.triu_indices(len(groups)), strict=True))
        size = len(cells)

        def values(i):
            a, b = cells[i]
            pairs = data.contributing_pairs(groups[a], groups[b])
            preview = ", ".join(f"{first} / {second}" for first, second in pairs[:12])
            if len(pairs) > 12:
                preview += f" (+{len(pairs) - 12})"
            return [
                groups[a],
                groups[b],
                int(data.counts[a, b]),
                f"{data.overlap[a, b]:.6g}",
                f"{data.angular_distance[a, b]:.6g}",
                preview,
            ]
    elif kind == "covariance_response":
        columns = [
            "Source atom",
            "Receiver atom",
            "Raw (nm⁴)",
            "Response (ratio)" if data.normalized else "Response (nm⁴)",
        ]
        size = data.raw.size

        def values(i):
            row, col = np.unravel_index(i, data.raw.shape)
            return [
                int(data.source_atoms[row]),
                int(data.receiver_atoms[col]),
                f"{data.raw[row, col]:.6g}",
                f"{data.matrix[row, col]:.6g}",
            ]
    elif kind == "entropy_transfer":
        columns = [
            "Source atom",
            "Receiver atom",
            f"Lag ({data.parameters['lag_unit']})",
            "Forward (nat)",
            "Reverse (nat)",
            "Net (nat)",
        ]
        size = data.forward.size

        def values(i):
            row, col = np.unravel_index(i, data.forward.shape)
            a, b = data.atom_pairs[row]
            forward, reverse = data.forward[row, col], data.reverse[row, col]
            return [
                int(a),
                int(b),
                f"{data.lags[col]:.6g}",
                f"{forward:.6g}",
                f"{reverse:.6g}",
                f"{forward - reverse:.6g}",
            ]
    elif kind == "pocket_ranking":
        columns = [
            "Pocket",
            "Max rank",
            "Median rank",
            "Maximum",
            "Median",
            "LHD z",
            "Coverage",
            "Screen",
        ]
        labels = tuple(data.pockets)
        by_max = {key: i for i, key in enumerate(data.by_maximum, 1)}
        by_med = {key: i for i, key in enumerate(data.by_median, 1)}
        size = len(labels)

        def values(i):
            label = labels[i]
            row = data.pockets[label]
            scores = [
                "—" if row[key] is None else f"{row[key]:.4g}"
                for key in ("maximum", "median", "lhd_z")
            ]
            return [
                label,
                by_max.get(label, "—"),
                by_med.get(label, "—"),
                *scores,
                f"{row['coverage']:.0%}",
                "Included" if row["eligible"] else row["reason"].replace("_", " "),
            ]
    elif kind == "mechanical_bridging":
        graph = data.parameters.get("axis") == "graph_node"
        columns = ["Node index"] if graph else ["Group index", "Atom index"]
        columns += ["Bridging score", "Disconnects"]
        size = len(data.atom_indices)
        scores, disconnects = data.scores, data.disconnects

        def values(i):
            labels = [int(data.atom_indices[i])]
            if not graph:
                labels.insert(0, int(data.group_indices[i]))
            return [
                *labels,
                f"{scores[i]:.6g}",
                "Yes" if disconnects[i] else "No",
            ]
    elif kind == "domains":
        columns = ["Atom index", "Domain"]
        size = len(data.atom_indices)

        def values(i):
            return [int(data.atom_indices[i]), int(data.membership[i])]
    elif kind == "empirical":
        columns = [
            "Reference atom",
            "Observed atom",
            "Model variance (normalized)",
            "Observed variance (nm²)",
        ]
        size = len(data.atom_indices)

        def values(i):
            return [
                int(data.atom_indices[i]),
                int(data.target_atom_indices[i]),
                f"{data.model_variance[i]:.6g}",
                f"{data.observed_variance_nm2[i]:.6g}",
            ]
    elif kind == "directional":
        columns = [
            "Source atom",
            "Force trial",
            "Receiver atom",
            "Response norm (normalized)",
        ]
        size = data.norms.size

        def values(i):
            s, t, r = np.unravel_index(i, data.norms.shape)
            return [
                int(data.source_atoms[s]),
                int(t),
                int(data.receiver_atoms[r]),
                f"{data.norms[s, t, r]:.6g}",
            ]
    elif kind == "directional_fit":
        columns = ["Source atom", "Rank", "Overlap", "Residual RMS (nm)"]
        size = len(data.source_atoms)

        def values(i):
            return [
                int(data.source_atoms[i]),
                int(data.rank[i]),
                f"{data.overlap[i]:.6g}",
                f"{data.residual_rms_nm[i]:.6g}",
            ]
    elif kind == "contact_fit":
        columns = [
            "Atom 1",
            "Atom 2",
            "Signed force (normalized)",
            "Overlap",
            "Residual RMS (nm)",
        ]
        size = len(data.source_atom_pairs)

        def values(i):
            return [
                *map(int, data.source_atom_pairs[i]),
                f"{data.signed_forces[i]:.6g}",
                f"{data.overlap[i]:.6g}",
                f"{data.residual_rms_nm[i]:.6g}",
            ]
    elif kind == "spring_fit":
        columns = [
            "Atom 1",
            "Atom 2",
            "Relative stiffness",
            "Target variance (normalized)",
            "Fitted variance (normalized)",
        ]
        size = len(data.weights)

        def values(i):
            return [
                *map(int, data.atom_pairs[i]),
                f"{data.weights[i]:.6g}",
                f"{data.target_variance[i]:.6g}",
                f"{data.fitted_variance[i]:.6g}",
            ]
    elif kind == "frequencies":
        columns = ["Mode", "Vibrational frequency (Hz)"]
        size = len(data.frequencies_hz)

        def values(i):
            return [i, f"{data.frequencies_hz[i]:.7g}"]
    elif kind == "torsional_modes":
        columns = ["Mode", "Projected eigenvalue (model units)"]
        size = len(data.eigenvalues)

        def values(i):
            return [i, f"{data.eigenvalues[i]:.7g}"]
    else:
        columns = [
            "Replicate",
            "Model",
            "Observable",
            "Score",
            "Mean difference",
            "Confidence interval",
        ]
        size = data.scores.size
        differences = data.mean_difference
        params = data.parameters

        def values(i):
            r, m, o = np.unravel_index(i, data.scores.shape)
            interval = data.interval
            limits = (
                "—"
                if interval is None
                else f"{interval[0, m, o]:.5g} to {interval[1, m, o]:.5g}"
            )
            return [
                params["replicates"][r],
                params["models"][m],
                params["observables"][o],
                f"{data.scores[r, m, o]:.5g}",
                f"{differences[m, o]:.5g}",
                limits,
            ]

    start = max(0, min(page, (size - 1) // 64)) * 64
    end = min(start + 64, size)
    return dict(
        columns=columns,
        rows=[{"cells": values(i)} for i in range(start, end)],
        page=start // 64,
        previous_rows=start > 0,
        next_rows=end < size,
        message=f"Rows {start + 1}–{end} of {size}." if size else "No rows.",
    )


class ElastNetMTResultsPanel(StudioPanel):
    _esm = panel_script("""
<form data-action="show">
  <div class="enm-toolbar">
    <h3>Saved results</h3>
    <button type="submit" value="refresh" data-when="inspecting_comparison=true">Back to results</button>
    <button type="submit" value="previous_rows" data-when="inspecting_scientific=true" data-enable="previous_rows=true">Previous rows</button>
    <button type="submit" value="next_rows" data-when="inspecting_scientific=true" data-enable="next_rows=true">Next rows</button>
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
        <button type="submit" value="representatives" data-when="has_representatives=true">Inspect representatives</button>
        <button type="submit" value="generations" data-when="has_generation_summary=true">Convergence by generation</button>
        <button type="submit" value="save">Download result</button>
      </div>
      <div data-open-result></div>
      <details>
        <summary>Scientific metadata</summary>
        <dl data-parameters></dl>
        <ul data-references></ul>
      </details>
      <details data-when="has_mechanics=true">
        <summary>Atomistic mechanics</summary>
        <div class="enm-fields" data-when="can_minimize=true">
          <label class="enm-check"><input type="checkbox" name="prepared"> Confirm prepared topology</label>
          <label>Force field <input name="forcefield" placeholder="AMBER14"></label>
          <label>Restraint strength <input name="restraint" value="5000 kJ/mol/nm^2"></label>
          <label>Force RMS tolerance <input name="force_tolerance" value="10 kJ/mol/nm"></label>
          <label>Iterations per structure
            <input name="max_iterations" type="number" min="1" max="500" value="500">
          </label>
        </div>
        <button type="submit" value="minimize" data-when="can_minimize=true">Restrained minimization</button>
        <div class="enm-actions" data-when="ordered_refinement=true">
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
    _page = 0
    _by_generation = False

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
        if action_id in ("previous_rows", "next_rows"):
            result = runtime.results.get(self._selected)
            if result is not None and (
                result.kind in _NUMERIC_KINDS or result.kind == "generational"
            ):
                self.show_numeric(
                    view,
                    result,
                    self._page + (1 if action_id == "next_rows" else -1),
                    by_generation=self._by_generation,
                )
            return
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
        elif action_id in ("representatives", "generations"):
            if selected.kind != "generational":
                invalid("result", "a generational ensemble")
            self.release_presentation(view)
            self.show_numeric(
                view, selected, 0, by_generation=action_id == "generations"
            )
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
                result.kind not in ("samples", "force", "adaptive", "torsional")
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
            if result.kind == "torsional":
                initialization = "proposal"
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
                has_representatives=False,
                has_generation_summary=False,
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
        if selected.kind in _NUMERIC_KINDS:
            can_show = True
            if selected.kind in _B_FACTOR_KINDS:
                diagnostic["Predictor"] = data.predictor.replace("_", " ")
                diagnostic["Observation scheme"] = data.parameters["observation"]
                diagnostic["Calibration scale (Å²)"] = (
                    f"{data.parameters['scale_angstrom2']:.6g}"
                )
                diagnostic["Calibration source"] = (
                    data.parameters["scale_source_digest"]
                    or "Fitted on these observations"
                )
                if selected.kind == "b_factor_comparison":
                    rmse = enm.pyunitwizard.get_value(data.rmse, to_unit="angstrom**2")
                    correlation = data.correlation
                    diagnostic["RMSE (Å²)"] = f"{rmse:.6g}"
                    diagnostic["Pearson correlation"] = (
                        "Undefined" if correlation is None else f"{correlation:.6g}"
                    )
            elif selected.kind == "partner_representations":
                diagnostic["Sources"] = len(data.source_atoms)
                diagnostic["Receivers"] = len(data.receiver_atoms)
                diagnostic["Direct interface weight matched"] = (
                    "Yes" if data.match_interface_weight else "No"
                )
                diagnostic["Relaxed receptor stiffness matched"] = (
                    "Yes" if data.match_effective_stiffness else "No"
                )
                diagnostic["Common pairs"] = int(data.paired_counts.sum())
                for row in data.rows():
                    name = row["representation"].capitalize()
                    diagnostic[f"{name} interface"] = (
                        f"{row['interface_edges']} edges · {row['interface_weight']:.6g} total weight"
                        f" · {row['coverage']:.1%} receptor coverage"
                    )
                    if row["effective_stiffness"] is not None:
                        diagnostic[f"{name} relaxed stiffness"] = (
                            f"{row['effective_stiffness']:.6g} model units"
                        )
            elif selected.kind == "empirical":
                diagnostic["Profile RMSE"] = f"{data.profile_rmse:.5g}"
                if data.rmsip is not None:
                    diagnostic["Subspace RMSIP"] = f"{data.rmsip:.5g}"
                    diagnostic["Captured variance"] = (
                        f"{data.parameters['captured_variance_fraction']:.2%}"
                    )
            elif selected.kind == "spanning_trees":
                diagnostic["Independent cycles"] = data.cycle_rank
                diagnostic["Tree entropy (nat)"] = f"{data.tree_entropy:.6g}"
                if data.path_search is not None:
                    diagnostic["Maximum nodes per path"] = data.path_search[
                        "max_path_nodes"
                    ]
                    diagnostic["Paths found"] = len(data.path_log_probabilities)
                coverage = data.covered_probability
                if coverage is not None:
                    diagnostic["Path coverage"] = (
                        f"{100 * coverage:.6g}%"
                        if coverage
                        else _probability(coverage, data.log_covered_probability)
                    )
                if data.conditional_path_entropy is not None:
                    diagnostic["Conditional path entropy (nat)"] = (
                        f"{data.conditional_path_entropy:.6g}"
                    )
            elif selected.kind == "configurational_work":
                diagnostic["Temperature (K)"] = f"{data.temperature_kelvin:.6g}"
                diagnostic["Positive modes"] = len(data.reference_eigenvalues)
                diagnostic["Supported nodes"] = int(data.supported.sum())
                diagnostic["Spectral work (kJ/mol)"] = f"{data.spectral_work:+.6g}"
            elif selected.kind == "tree_path_comparison":
                summary = data.summary()
                diagnostic["Maximum nodes per path"] = data.reference.path_search[
                    "max_path_nodes"
                ]
                for key in (
                    "shared",
                    "lost",
                    "gained",
                    "unmapped_reference",
                    "unmapped_variant",
                ):
                    diagnostic[key.replace("_", " ").capitalize()] = summary[key]
                for role in ("reference", "variant"):
                    side = getattr(data, role)
                    diagnostic[f"{role.capitalize()} coverage"] = _probability(
                        side.covered_probability, side.log_covered_probability
                    )
                    entropy = summary[role]["shared_conditional_entropy"]
                    if entropy is not None:
                        diagnostic[f"{role.capitalize()} shared entropy (nat)"] = (
                            f"{entropy:.6g}"
                        )
            elif selected.kind == "domains":
                diagnostic["Domains"] = len(data.blocks)
            elif selected.kind == "spring_laws":
                diagnostic["Baseline"] = data.parameters["baseline"]
                diagnostic["Independent replicates"] = len(
                    data.parameters["replicates"]
                )
        elif selected.kind == "mode_comparison":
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
        if selected.kind == "generational":
            diagnostic["Seed"] = data.seed
            diagnostic["Generations"] = int(data.generations[-1])
            diagnostic["Representatives"] = len(data.parents) - 1
            summary = data.minimization_summary
            if summary is not None:
                dynamics = metadata["dynamics"]
                diagnostic["Convergence policy"] = (
                    "Require convergence"
                    if dynamics.get("require_convergence")
                    else "Continue"
                )
                diagnostic["Force tolerance"] = _parameter_text(
                    dynamics["force_tolerance"]
                )
                diagnostic["Iteration budget"] = dynamics["minimization_iterations"]
                diagnostic["Converged"] = summary["converged"]
                diagnostic["Unconverged"] = summary["unconverged"]
                diagnostic["Unmeasured"] = summary["unmeasured"]
                if summary["budget_exhausted"] is not None:
                    diagnostic["Budget exhausted"] = summary["budget_exhausted"]
        elif selected.kind == "adaptive":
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
        can_minimize = selected.kind in ("samples", "force", "adaptive", "torsional")
        ordered_refinement = selected.kind == "refined" and data.is_ordered_path
        self.report(
            message=message or f"Selected {selected.label}.",
            has_mechanics=can_minimize or ordered_refinement,
            has_representatives=selected.kind == "generational"
            and len(data.parents) > 1,
            has_generation_summary=selected.kind == "generational"
            and len(data.parents) > 1
            and "dynamics" in metadata,
            can_minimize=can_minimize,
            ordered_refinement=ordered_refinement,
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
                "inspecting_scientific": False,
                **extra,
            },
        )

    def show_numeric(self, view, result, page, *, by_generation=False):
        table = _numeric_table(
            result.kind, result.data, page, by_generation=by_generation
        )
        self._by_generation = by_generation
        self._page = table.pop("page")
        self.show_history(
            view,
            inspecting_comparison=True,
            inspecting_scientific=True,
            table_action=None,
            focus_key=None,
            **table,
        )

    def use_result(self, view, result, *, sample_index=0):
        runtime = ensure_runtime(view)
        if result.kind in _NUMERIC_KINDS:
            self.show_numeric(view, result, 0)
        elif result.kind == "model":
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
            if "spectrum_scope" in result.data:
                request["spectrum_scope"] = result.data["spectrum_scope"]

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
            with TemporaryDirectory(prefix="elastnetmt-result-") as scratch:
                path = Path(scratch, "result.npz")
                path.write_bytes(raw)
                data = enm.load_result(path)
            kind = _KINDS.get(type(data))
            if kind is None:
                invalid(
                    "file",
                    f"a Studio-supported archive ({type(data).__name__} is available through elastnetmt.load_result)",
                )
            if kind == "response" and data.metadata.get("covariance_unit") == "nm**2":
                kind = "covariance_response"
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
