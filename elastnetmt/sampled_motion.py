"""Parent-relative geometric diagnostics for retained ENM proposals."""

from copy import deepcopy
from numbers import Integral
from os import PathLike
from typing import NamedTuple

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import record
from ._private.archive import _coordinates_nm
from ._private.arguments import integer, invalid
from ._private.network_analysis import coordinate_digest
from ._pyunitwizard import puw
from .dynamics import (
    SampledConformations,
    _check_ensemble_archive,
    _positive_length,
    _rms,
)


def _positions(atoms, ids, name):
    if ids is None:
        return None
    if (
        not isinstance(ids, (list, tuple, np.ndarray))
        or (isinstance(ids, np.ndarray) and ids.ndim != 1)
        or any(isinstance(i, bool) or not isinstance(i, Integral) for i in ids)
        or len(set(ids)) != len(ids)
    ):
        invalid(name, "distinct source atom indices")
    mapping = {atom: i for i, atom in enumerate(atoms)}
    if not all(i in mapping for i in ids):
        invalid(name, "source atoms present in the sampled output")
    return [mapping[i] for i in ids]


def _vectors(system, pairs):
    return msm.structure.get_vectors(
        system,
        selection=pairs,
        pairs=True,
        pbc=False,
        parallel=False,
        output_type="dictionary",
    )


def _tips(system, reference, pair, anchors, length):
    if pair is None:
        return None
    if anchors is not None:
        anchor_xyz = puw.get_value(
            msm.get(system, selection=anchors, coordinates=True), to_unit="nm"
        )
        if (
            np.linalg.matrix_rank(anchor_xyz - anchor_xyz.mean(axis=1, keepdims=True))
            < 2
        ).any():
            invalid("projection_fit_atoms", "noncollinear anchors in every structure")
        system = msm.structure.least_rmsd_fit(
            system,
            selection_fit=anchors,
            reference_molecular_system=reference,
            reference_selection_fit=anchors,
            reference_structure_index=0,
            parallel=False,
            in_place=False,
        )
    vectors = _vectors(system, [pair])
    directions = vectors["directions"][:, 0]
    if (
        puw.get_value(vectors["distances"], to_unit="nm") <= 0
    ).any() or not np.isfinite(directions).all():
        invalid("projection_atoms", "a nonzero projection direction in every structure")
    origin = msm.get(system, selection=[pair[0]], coordinates=True)
    return puw.get_value(origin, to_unit="nm")[:, 0] + length * directions


def _geometry(system, heavy, bonds, threshold):
    lengths = None
    if len(bonds):
        lengths = puw.get_value(_vectors(system, bonds)["distances"], to_unit="nm")
    pairs = (
        msm.structure.get_contacts(
            system,
            selection=heavy,
            threshold=threshold,
            pbc=False,
            parallel=False,
            use_gpu=False,
            output_type="pairs",
            output_indices="atom",
        )
        if len(heavy) > 1
        else [[] for _ in range(msm.get(system, n_structures=True))]
    )
    contacts = [
        {tuple(sorted((int(i), int(j)))) for i, j in group if i != j} for group in pairs
    ]
    return lengths, contacts


def _heavy_bond_axes(system):
    elements = msm.get(system, element="atom", atom_type=True)
    if elements is None or any(
        not isinstance(e, str) or not e.strip() for e in elements
    ):
        invalid("samples", "known atom types to identify heavy atoms")
    heavy = np.asarray(
        msm.select(system, selection='atom_type not in ["H", "D", "T"]'), dtype=int
    )
    edges = msm.get(system, element="bond", bonded_atom_pairs=True)
    bonds = np.asarray([] if edges is None else edges, dtype=int).reshape(-1, 2)
    return heavy, bonds[np.isin(bonds, heavy).all(axis=1)]


def _matching_topology(system, other):
    return msm.compare(
        system,
        other,
        atom_id=True,
        atom_name=True,
        atom_type=True,
        group_index=True,
        group_id=True,
        group_name=True,
        chain_id=True,
        bonded_atom_pairs=True,
        bond_order=True,
    )


class _MotionGeometry(NamedTuple):
    coordinates: np.ndarray
    lengths: np.ndarray | None
    contacts: list[set[tuple[int, int]]]
    tips: np.ndarray | None


def _relaxed_parent_system(system, samples, relaxed_parents, indices):
    name = "relaxed_parent_structure_indices"
    if (
        not isinstance(indices, (tuple, list, np.ndarray))
        or (isinstance(indices, np.ndarray) and indices.ndim != 1)
        or not len(indices)
    ):
        invalid(name, "at least one saved parent index")
    indices = [integer(index, name) for index in indices]
    if len(indices) != len(set(indices)) or not set(indices) <= set(
        samples.parents[1:]
    ):
        invalid(name, "distinct structure indices of saved parents")
    relaxed = msm.convert(relaxed_parents, to_form="molsysmt.MolSys")
    if msm.get(relaxed, n_structures=True) != len(indices):
        invalid(name, "one saved parent index per control structure in input order")
    if not _matching_topology(system, relaxed):
        invalid(
            "relaxed_parents",
            "the same ordered atom identities and bonds as the ensemble output",
        )
    return relaxed, {parent: index for index, parent in enumerate(indices)}


@signal(tags=["enm", "sampling"])
@arg_digest()
def inspect_sampled_motion(
    samples,
    projection_atoms=None,
    *,
    projection_distance="3 angstrom",
    projection_fit_atoms=None,
    close_distance="1 angstrom",
    relaxed_parents=None,
    relaxed_parent_structure_indices=None,
    skip_digestion=False,
):
    """Track local geometry and an optional projected point for each retained draw.

    Parameters
    ----------
    samples : SampledConformations, str or ``os.PathLike``
        Ensemble with a proposal history. Enable
        ``retain_proposal_coordinates`` during sampling to measure both stages.
    projection_atoms : list of int, tuple or numpy.ndarray, optional
        Ordered original atom indices (origin, direction atom), e.g. N and H.
    projection_distance : str or quantity, default='3 angstrom'
        Distance from the origin along the unit direction.
    projection_fit_atoms : list of int, tuple or numpy.ndarray, optional
        Source indices of at least three noncollinear anchors. MolSysMT fits
        each structure to structure zero for the projection only. Without
        anchors, vectors are in the saved Cartesian coordinate system.
    close_distance : str or quantity, default='1 angstrom'
        Inclusive threshold for heavy pairs, including bonded atoms.
    relaxed_parents : ``molecular system``, optional
        Independently relaxed copies of saved parents on the same ordered
        output topology. Prepare them under the refinement protocol used
        for the final structures and keep the original convergence records.
    relaxed_parent_structure_indices : ``sequence of int``, optional
        Saved parent indices for the control structures in input order.
        Required with `relaxed_parents`. A control can serve multiple
        children of the same parent. A subset of parents is allowed.

    Returns
    -------
    dict
        Rows in structure order with retained draw, node RMS, new close
        pairs, largest absolute mapped heavy bond change, and optional
        projected displacement. Each limiting bond includes lengths at both
        stages when recorded. Distances and vectors are in nm. Atom indices
        are on the source axis. A missing original stage or missing bond
        coverage is reported as None.

        With controls, each row also contains `relaxed_parent` relative to
        the saved parent and `final_vs_relaxed_parent` relative to that
        control. Both include the control's index in `relaxed_parents`
        as `control_structure_index`. Missing controls give None for
        both entries. All projected points use the same fit to structure
        zero when fit anchors are supplied.

    Notes
    -----
    Compare both stages to the same saved parent. Final structures include
    any representative dynamics. Only atoms and bonds in the output are
    tested, without periodic wrapping or chemical quality thresholds.
    The caller supplies the relationship between the saved parent and
    its control, including matched preparation and minimization settings.
    """
    if isinstance(samples, (str, PathLike)):
        samples = SampledConformations.load(samples)
    elif isinstance(samples, SampledConformations):
        _check_ensemble_archive(samples)
    else:
        invalid("samples", "a sampled ensemble or its archive")
    history = samples.proposal_history
    if history is None or "proposal_history_version" not in samples.parameters:
        invalid("samples", "a recorded proposal history")
    draws = {
        row["structure_index"]: row for row in history if row["status"] == "retained"
    }
    atoms = samples.atom_indices
    nodes = samples.parameters["node_indices_on_output"]
    pair = _positions(atoms, projection_atoms, "projection_atoms")
    anchors = _positions(atoms, projection_fit_atoms, "projection_fit_atoms")
    if pair is not None and len(pair) != 2:
        invalid("projection_atoms", "an ordered pair of original atom indices")
    if anchors is not None and (pair is None or len(anchors) < 3):
        invalid("projection_fit_atoms", "at least three anchors and a projection")
    length = _positive_length(projection_distance, "projection_distance")
    cutoff = _positive_length(close_distance, "close_distance")
    system = samples.molecular_system
    if (relaxed_parents is None) != (relaxed_parent_structure_indices is None):
        invalid(
            "relaxed_parents", "both control structures and their saved parent indices"
        )
    relaxed, control_by_parent = (None, {})
    if relaxed_parents is not None:
        relaxed, control_by_parent = _relaxed_parent_system(
            system, samples, relaxed_parents, relaxed_parent_structure_indices
        )
    heavy, bonds = _heavy_bond_axes(system)
    raw = samples.proposal_coordinates_nm

    def geometry(supplied, coordinates):
        distances, contacts = _geometry(supplied, heavy, bonds, close_distance)
        return _MotionGeometry(
            coordinates,
            distances,
            contacts,
            _tips(supplied, system, pair, anchors, length),
        )

    final = geometry(system, _coordinates_nm(system))
    proposal = None if raw is None else geometry(samples._proposal_system(), raw)
    control = None
    if relaxed is not None:
        coordinates = _coordinates_nm(relaxed)
        if not np.isfinite(coordinates).all():
            invalid("relaxed_parents", "finite control coordinates")
        control = geometry(relaxed, coordinates)

    def measure(child, parent, stage, baseline, *, draw_index=None):
        limiting = None
        if stage.lengths is not None:
            differences = stage.lengths[child] - baseline.lengths[parent]
            index = int(np.argmax(np.abs(differences)))
            limiting = dict(
                atom_indices=atoms[bonds[index]].tolist(),
                parent_nm=float(baseline.lengths[parent, index]),
                proposal_nm=None
                if proposal is None or draw_index is None
                else float(proposal.lengths[draw_index, index]),
                final_nm=float(stage.lengths[child, index])
                if draw_index is None
                else float(final.lengths[draw_index, index]),
                change_nm=float(differences[index]),
            )
        projected = None
        if stage.tips is not None:
            shift = stage.tips[child] - baseline.tips[parent]
            projected = dict(
                parent_nm=baseline.tips[parent].tolist(),
                child_nm=stage.tips[child].tolist(),
                displacement_nm=shift.tolist(),
                distance_nm=float(np.linalg.norm(shift)),
            )
        return dict(
            node_rms_nm=_rms(
                stage.coordinates[child, nodes] - baseline.coordinates[parent, nodes]
            ),
            limiting_bond=limiting,
            new_close_pairs=[
                atoms[list(p)].tolist()
                for p in sorted(stage.contacts[child] - baseline.contacts[parent])
            ],
            projection=projected,
        )

    rows = []
    for i in range(1, len(samples.parents)):
        parent = int(samples.parents[i])
        row = dict(
            draw=draws[i],
            proposal=None
            if proposal is None
            else measure(i, parent, proposal, final, draw_index=i),
            final=measure(i, parent, final, final, draw_index=i),
        )
        if control is not None:
            control_index = control_by_parent.get(parent)
            row.update(relaxed_parent=None, final_vs_relaxed_parent=None)
            if control_index is not None:
                row["relaxed_parent"] = {
                    "control_structure_index": control_index,
                    **measure(control_index, parent, control, final),
                }
                row["final_vs_relaxed_parent"] = {
                    "control_structure_index": control_index,
                    **measure(i, control_index, final, control, draw_index=i),
                }
        rows.append(row)
    return dict(
        source_structure_index=samples.parameters["source_structure_index"],
        seed=samples.seed,
        amplitude=deepcopy(samples.parameters["amplitude"]),
        refinement=samples.parameters.get("refinement"),
        representative_dynamics="dynamics" in samples.parameters,
        proposal_coordinates_digest=samples.parameters.get(
            "proposal_coordinates_digest"
        ),
        output_atom_indices=atoms.tolist(),
        heavy_atoms=len(heavy),
        heavy_bonds=len(bonds),
        close_distance_nm=cutoff,
        projection_atoms=None if pair is None else atoms[pair].tolist(),
        projection_distance_nm=None if pair is None else length,
        projection_fit_atoms=None if anchors is None else atoms[anchors].tolist(),
        mode_indices=deepcopy(samples.parameters.get("mode_indices")),
        rows=rows,
        attribution=record("inspect_sampled_motion", [f"molsysmt:{msm.__version__}"]),
    )


@signal(tags=["enm", "sampling"])
@arg_digest()
def screen_sampled_geometry(
    samples,
    *,
    reference_system=None,
    stage="proposal",
    max_bond_change="0.03 nm",
    close_distance="0.10 nm",
    skip_digestion=False,
):
    """Count bond strain and new heavy contacts for each attempted draw.

    Parameters
    ----------
    samples : ``SampledConformations or TorsionalSamples``, str or ``os.PathLike``
        One ensemble or its archive. Cartesian ensembles supply their
        saved parent for each proposal. Torsional samples have one
        separately supplied reference structure.
    reference_system : ``molecular system``, optional
        The original single structure on the exact covalent atom axis and
        coordinate identity for a torsional result.
    stage : {'proposal', 'final'}, default='proposal'
        For generational sampling, select coordinates before or after
        refinement. Finite torsional samples supply the proposal stage.
    max_bond_change, close_distance : str or quantity
        Maximum absolute heavy-bond length change and inclusive short-pair
        distance. Heavy atoms exclude H, D and T. Short pairs include bonded
        atoms and are new relative to the corresponding parent.

    Returns
    -------
    dict
        Draw records in ledger order, limiting bonds and new short pairs
        in source atom indices, and overlapping reason counts. A measured
        rejection can coexist with missing bond support. Unavailable
        geometries and missing covalent coverage without a rejection
        remain unassessed. Distances are in nm.
    """
    from .archives import load_result
    from .torsion import TorsionalSamples, _covalent_state

    if stage not in ("proposal", "final"):
        invalid("stage", "proposal or final")
    limit = _positive_length(max_bond_change, "max_bond_change")
    cutoff = _positive_length(close_distance, "close_distance")
    from_archive = isinstance(samples, (str, PathLike))
    if from_archive:
        samples = load_result(samples)
    if not isinstance(samples, (SampledConformations, TorsionalSamples)):
        invalid("samples", "a Cartesian or finite torsional sample")
    system = samples.molecular_system
    if isinstance(samples, SampledConformations):
        if reference_system is not None:
            invalid("reference_system", "the saved parent of each Cartesian draw")
        if not from_archive:
            _check_ensemble_archive(samples)
        if samples.proposal_history is None:
            invalid("samples", "a recorded Cartesian proposal history")
        draws = samples.proposal_history
        atoms = samples.atom_indices
        baseline = system
        if stage == "final":
            evaluated = system
        else:
            evaluated = (
                None
                if samples.proposal_coordinates_nm is None
                else samples._proposal_system()
            )
    else:
        if stage != "proposal" or reference_system is None:
            invalid(
                "reference_system",
                "the original reference for the finite proposal stage",
            )
        baseline = msm.convert(reference_system, to_form="molsysmt.MolSys")
        reference_xyz = _coordinates_nm(baseline)
        if (
            reference_xyz.shape != (1, msm.get(system, n_atoms=True), 3)
            or coordinate_digest(reference_xyz[0])
            != samples.parameters.get("coordinate_digest_nm")
            or not _matching_topology(system, baseline)
        ):
            invalid(
                "reference_system",
                "the original ordered topology and reference coordinates",
            )
        _, _, fingerprint = _covalent_state(baseline)
        _, _, sampled_fingerprint = _covalent_state(system)
        if (
            samples.parameters.get("covalent_bonds_sha256", fingerprint) != fingerprint
            or sampled_fingerprint != fingerprint
        ):
            invalid("reference_system", "the recorded covalent state")
        draws = [
            dict(
                draw_index=i,
                parent_structure_index=0,
                structure_index=i,
                status="retained",
            )
            for i in range(len(samples.structure_indices))
        ]
        atoms = np.arange(msm.get(system, n_atoms=True))
        evaluated = system
    heavy, bonds = _heavy_bond_axes(system)
    if evaluated is not None:
        parent_lengths, parent_pairs = _geometry(baseline, heavy, bonds, close_distance)
        lengths, pairs = (
            (parent_lengths, parent_pairs)
            if evaluated is baseline
            else _geometry(evaluated, heavy, bonds, close_distance)
        )

    rows = []
    counts = dict(
        admissible=0,
        rejected=0,
        unassessed=0,
        bond_strain=0,
        new_close_pairs=0,
        missing_bond_support=0,
    )
    for draw in draws:
        row = dict(
            draw=draw, status="unassessed", limiting_bond=None, new_close_pairs=None
        )
        if evaluated is not None and draw["status"] == "retained":
            child, parent = draw["structure_index"], draw["parent_structure_index"]
            additions = pairs[child] - parent_pairs[parent]
            row["new_close_pairs"] = [
                atoms[list(pair)].tolist() for pair in sorted(additions)
            ]
            bond_strain = False
            if lengths is not None:
                delta = lengths[child] - parent_lengths[parent]
                witness = int(np.argmax(np.abs(delta)))
                change = float(delta[witness])
                row["limiting_bond"] = dict(
                    atom_indices=atoms[bonds[witness]].tolist(),
                    parent_nm=float(parent_lengths[parent, witness]),
                    structure_nm=float(lengths[child, witness]),
                    change_nm=change,
                )
                bond_strain = abs(change) > limit
            counts["bond_strain"] += int(bond_strain)
            counts["new_close_pairs"] += bool(additions)
            counts["missing_bond_support"] += lengths is None
            if bond_strain or additions:
                row["status"] = "rejected"
            elif lengths is not None:
                row["status"] = "admissible"
        counts[row["status"]] += 1
        rows.append(row)
    return dict(
        stage=stage,
        source_structure_index=samples.parameters.get("source_structure_index"),
        output_atom_indices=atoms.tolist(),
        attempted=len(draws),
        max_bond_change_nm=limit,
        close_distance_nm=cutoff,
        heavy_bonds=len(bonds),
        counts=counts,
        rows=rows,
        attribution=record("screen_sampled_geometry", [f"molsysmt:{msm.__version__}"]),
    )
