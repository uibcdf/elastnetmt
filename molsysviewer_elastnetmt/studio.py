"""Scientific requests and result bindings shared by the Studio panels."""

import json
from concurrent.futures import ThreadPoolExecutor
from contextvars import copy_context
from dataclasses import dataclass
from hashlib import sha256
from time import perf_counter
from uuid import uuid4

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt._private.arguments import invalid
from elastnetmt._private.network_analysis import coordinate_digest

from .runtime import ensure_runtime

_MODEL_TYPES = {
    "gnm": enm.GaussianNetworkModel,
    "anm": enm.AnisotropicNetworkModel,
    "generalized": enm.GeneralizedAnisotropicNetworkModel,
    "tensorial": enm.TensorialNetworkModel,
    "membrane": enm.ImplicitMembraneANM,
    "vsa": enm.AnisotropicNetworkModel,
    "rtb": enm.AnisotropicNetworkModel,
}
_COMPARISON_RESULT_KINDS = ("mode_comparison", "prs_robustness")


@dataclass
class ModelResult:
    recipe: dict
    model: object
    spectrum: object
    eigenvalues: np.ndarray
    nullity: int
    wall_seconds: float

    @property
    def summary(self):
        diagnostics = getattr(self.spectrum, "diagnostics", None)
        total = getattr(self.spectrum, "n_available_modes", len(self.eigenvalues))
        return {
            "kind": self.recipe["kind"],
            "structure_index": self.recipe["structure_index"],
            "n_nodes": int(self.model.n_nodes),
            "n_modes": len(self.eigenvalues),
            "total_modes": int(total),
            "nullity": self.nullity,
            "solver": getattr(self.spectrum, "solver_used", "Faer"),
            "residual": float(np.max(diagnostics.residuals)) if diagnostics else None,
            "eigenvalues": self.eigenvalues[:128].tolist(),
            "boundary": self.recipe["boundary"],
            "spring": self.recipe["spring_parameters"],
            "wall_seconds": self.wall_seconds,
        }


@dataclass
class Result:
    key: str
    kind: str
    label: str
    data: object
    structure_index: int | None = None
    fingerprint: str | None = None


def source_fingerprint(system, structure_index):
    """Hash public MolSysMT axis and geometry data in explicit units."""
    if system is None:
        invalid("structure_index", "a loaded molecular system")
    data = msm.get(
        system,
        element="atom",
        atom_id=True,
        atom_name=True,
        group_name=True,
        group_index=True,
        group_id=True,
        chain_id=True,
        output_type="dictionary",
    )
    if (msm.get(system, n_chemical_states=True) or 0) > 1:
        assigned = msm.get(
            system,
            structure_indices=structure_index,
            structure_chemical_state_index=True,
        )
        state = (
            int(assigned[0])
            if assigned is not None and isinstance(assigned[0], (int, np.integer))
            else None
        )
        data["chemical_state_index"] = state
        data["bonds"] = (
            None
            if state is None
            else msm.get(system, chemical_state=state, bonded_atom_pairs=True)
        )
    else:
        data["bonds"] = msm.get(system, bonded_atom_pairs=True)
    coordinates, box = msm.get(
        system, structure_indices=structure_index, coordinates=True, box=True
    )
    digest = sha256(
        json.dumps(
            data, default=lambda value: np.asarray(value).tolist(), sort_keys=True
        ).encode()
    )
    for quantity in (coordinates, box):
        digest.update(
            b"none"
            if quantity is None
            else coordinate_digest(
                enm.pyunitwizard.get_value(quantity, to_unit="nm")
            ).encode()
        )
    return digest.hexdigest()


def selection_from_view(view):
    event = view.get_last_active_selection_event() or {}
    atoms = event.get("atom_indices") or []
    if not atoms:
        invalid("selection", "one or more atoms selected in Studio")
    return atoms


def named_selection(view, selection):
    if isinstance(selection, str) and selection.startswith("saved:"):
        stored = view.selections.get(selection[len("saved:") :].strip())
        if stored is None or not stored.atom_indices:
            invalid("selection", "the name of a saved Studio selection with atoms")
        return f"atom_index in {stored.atom_indices}"
    return selection


def make_request(view, payload):
    kind = payload.get("kind", "anm")
    solver = payload.get("solver", "auto")
    if kind not in _MODEL_TYPES or solver not in (
        "auto",
        "dense",
        "shift-invert",
        "lanczos",
    ):
        invalid("model", "a supported model and eigensolver")
    index, count = (
        int(payload.get("structure_index", 0)),
        int(payload.get("mode_count", 12)),
    )
    if index < 0 or count < 1:
        invalid(
            "structure_index", "a nonnegative structure index and positive mode count"
        )
    if view.molsys is None:
        invalid("structure_index", "a loaded molecular system")
    selection = payload.get("selection") or 'atom_name == "CA"'
    if selection == "active":
        selection = f"atom_index in {selection_from_view(view)}"
    selection = named_selection(view, selection)
    options = payload.get("options", {})
    if not isinstance(options, dict):
        invalid("options", "a JSON object of model options")
    return {
        "kind": kind,
        "solver": solver,
        "selection": selection,
        "structure_index": index,
        "mode_count": count,
        "cutoff": payload.get("cutoff", "12 angstroms"),
        "pbc": payload.get("pbc", False),
        "options": options,
        "source": source_fingerprint(view.molsys, index),
    }


def build_model(system, request):
    start = perf_counter()
    kind = request["kind"]
    options = dict(request["options"])
    allowed = {
        "rtb": {"blocks"},
        "vsa": {"retained", "masses"},
        "generalized": {"terms"},
        "tensorial": {"bending_ratio", "twist_ratio"},
        "membrane": {"slab", "normal", "scale"},
    }
    if set(options) - (allowed.get(kind, set()) | {"spring"}):
        invalid("options", f"parameters applicable to {kind}")
    selection = msm.select(
        system,
        selection=request["selection"],
        structure_indices=request["structure_index"],
    )
    count = request["mode_count"]
    solver = request["solver"]
    sparse_supported = kind in ("gnm", "anm") and not (
        isinstance(request["cutoff"], str) and request["cutoff"].lower() == "all"
    )
    if solver == "auto" and not sparse_supported:
        solver = "dense"
    dimension = len(selection) if kind == "gnm" else 3 * len(selection)
    if solver == "dense" and dimension > 3000:
        invalid(
            "model", "a smaller dense operator or a certified low-mode solve in Studio"
        )
    if solver != "dense" and (
        len(selection) > 6000
        or (count > 128 and (solver != "auto" or dimension > 3000))
    ):
        invalid("model", "at most 6000 nodes and 128 low modes in Studio")
    spring = options.pop("spring", 1.0)
    if isinstance(spring, dict):
        fields = dict(spring)
        kind_of_spring = fields.pop("kind", "inverse_power")
        laws = {
            "inverse_power": enm.InversePowerSpring,
            "sequence": enm.SequenceSpring,
            "secondary_structure": enm.SecondaryStructureSpring,
        }
        if kind_of_spring not in laws:
            invalid("spring", "inverse_power, sequence or secondary_structure")
        spring = laws[kind_of_spring](**fields)
    partition = options.pop("blocks", None)
    retained = options.pop("retained", None)
    masses = options.pop("masses", None)
    if kind == "generalized":
        options["terms"] = [
            enm.HarmonicTerm(**term) for term in options.get("terms", ())
        ]
    model = _MODEL_TYPES[kind](
        system,
        cutoff=request["cutoff"],
        selection=request["selection"],
        structure_index=request["structure_index"],
        pbc=request["pbc"],
        spring=spring,
        **options,
    )
    if solver == "auto":
        solver = model.select_mode_solver(count)
        if solver != "dense" and count > 128:
            if dimension > 3000:
                invalid("model", "at most 128 low modes in Studio")
            solver = "dense"
        if solver == "dense" and dimension > 3000:
            invalid(
                "model", "a smaller dense operator or a partial mode window in Studio"
            )
    effective_spring = model.spring_parameters
    boundary = "periodic" if model._network.periodic else "isolated"
    if kind == "rtb":
        if not partition:
            invalid(
                "blocks", "ordered lists of model node positions for each rigid block"
            )
        model = enm.rigid_blocks(model, partition)
    elif kind == "vsa":
        if retained is None:
            invalid("retained", "the retained node positions or a MolSysMT selection")
        model = model.reduce(retained, masses=masses, retain_environment=True)

    if solver == "dense":
        values = (
            model.get_eigenvalues(include_null_modes=True)
            if kind in ("rtb", "vsa")
            else model.get_eigenvalues()
        )
        nullity = int(getattr(model, "n_zero_modes", np.count_nonzero(values == 0)))
        available = int(np.count_nonzero(values > 0))
        scope = request.get(
            "spectrum_scope",
            "complete" if request["solver"] == "dense" else "requested",
        )
        spectrum = (
            model.solve_modes(min(count, available))
            if scope == "requested" and available
            else model
        )
    else:
        spectrum = model.get_low_modes(count, solver=solver)
        nullity = int(spectrum.n_zero_modes)
    eigenvalues = spectrum.get_eigenvalues()
    eigenvalues = eigenvalues[eigenvalues > 0]
    if not len(eigenvalues):
        invalid("model", "a network with at least one positive mode")
    recipe = {
        "schema": "elastnetmt.studio.model@1",
        **request,
        "boundary": boundary,
        "spring_parameters": effective_spring,
        "solved_with": solver,
        "spectrum_scope": "requested"
        if isinstance(spectrum, enm.LowModeSpectrum)
        else "complete",
        "atom_indices": model.atom_indices.tolist(),
        "producer_version": enm.__version__,
        "attribution": getattr(
            spectrum, "attribution", getattr(model, "last_attribution", None)
        ),
    }
    return ModelResult(
        recipe, model, spectrum, eigenvalues, nullity, perf_counter() - start
    )


def active_model(view):
    runtime = ensure_runtime(view)
    if runtime.current_model is None:
        invalid("model", "a spectrum calculated in the Model panel")
    result = runtime.results[runtime.current_model]
    check_binding(view, result)
    return result.data


def copy_source(view):
    size = msm.get(
        view.molsys, n_atoms=True, n_structures=True, output_type="dictionary"
    )
    if size["n_atoms"] * size["n_structures"] > 2_000_000:
        invalid("model", "a view with at most two million atom–structure pairs")
    return msm.copy(view.molsys)


def matches_binding(view, result):
    """Check a saved binding against the current molecular input."""
    system = view.molsys
    index = result.structure_index
    if (
        result.fingerprint is None
        or system is None
        or index is None
        or not 0 <= index < msm.get(system, n_structures=True)
        or result.fingerprint != source_fingerprint(system, index)
    ):
        return False
    targets = getattr(result.data, "targets", result.data)
    parameters = getattr(targets, "parameters", {})
    if "source_chemical_state_index" in parameters:
        observed = msm.get(
            system, structure_indices=index, structure_chemical_state_index=True
        )
        return np.array_equal(observed, [parameters["source_chemical_state_index"]])
    return True


def check_binding(view, result):
    if result.fingerprint is not None and not matches_binding(view, result):
        invalid("result", "the original molecular input and structure for this result")


def add_result(view, kind, label, data, recipe=None, *, require_binding=False):
    runtime = ensure_runtime(view)
    key = uuid4().hex
    result = Result(
        key,
        kind,
        label,
        data,
        recipe.get("structure_index") if recipe else None,
        recipe.get("source") if recipe else None,
    )
    if require_binding:
        check_binding(view, result)
    if result.fingerprint is not None and (
        hasattr(data, "molecular_system") or kind in _COMPARISON_RESULT_KINDS
    ):
        data.parameters["studio_source"] = {
            "fingerprint": result.fingerprint,
            "structure_index": result.structure_index,
        }
    runtime.results[key] = result
    return result


def nodes_for_selection(view, run, selection, *, receivers=False, allow_empty=False):
    if selection == "all" and receivers:
        return None
    if not selection or selection == "active":
        atoms = selection_from_view(view)
        # A picked side-chain atom identifies its residue on a Cα network.
        groups = msm.get(view.molsys, element="atom", selection=atoms, group_index=True)
        labels = run.model.node_map()
        nodes = np.flatnonzero(np.isin(labels["group_index"], groups))
    else:
        atoms = msm.select(
            view.molsys,
            selection=named_selection(view, selection),
            structure_indices=run.recipe["structure_index"],
        )
        nodes = np.flatnonzero(np.isin(run.model.atom_indices, atoms))
    if not nodes.size and not allow_empty:
        invalid("selection", "a selection containing model nodes")
    return nodes.tolist()


def dispatch(view, work, receive, failed):
    """Run one job per view and publish only to its original molecular revision."""
    runtime = ensure_runtime(view)
    if runtime._job is not None:
        invalid("calculation", "waiting for the current ElastNetMT calculation")
    revision, source, model_key = runtime.revision, view.molsys, runtime.current_model

    def deliver(future):
        runtime._job = None
        if view.closed:
            return
        try:
            if (
                runtime.revision != revision
                or view.molsys is not source
                or runtime.current_model != model_key
            ):
                invalid(
                    "calculation", "the original molecular input and selected model"
                )
            receive(future.result())
        except Exception as error:
            failed(error)

    owner = view.addons.manager.post_to_owner

    def calculate():
        with enm.attribution():
            return work()

    try:
        queued = owner(lambda: None)
    except RuntimeError:
        # Ordinary headless Python views have no owner loop.
        try:
            receive(calculate())
        except Exception as error:
            failed(error)
        return
    if not queued:
        return

    executor = ThreadPoolExecutor(max_workers=1, thread_name_prefix="elastnetmt-studio")
    future = executor.submit(copy_context().run, calculate)
    runtime._job = future

    def ready(job):
        executor.shutdown(wait=False)
        try:
            if not owner(lambda: deliver(job)):
                runtime._job = None
        except RuntimeError:
            runtime._job = None

    future.add_done_callback(ready)
