"""Prepare and evaluate tryptophan perturbations for ESSA2."""

from importlib.metadata import version
from numbers import Real

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from depdigest import dep_digest
from molsysmt.native import Structures
from smonitor import signal

from ._private.arguments import invalid
from ._private.low_modes import solve_low_modes, solve_schur_modes
from ._private.network_analysis import ReducedNetwork
from ._private.smonitor import DegenerateNetworkError, InvalidSpectrumError
from ._pyunitwizard import puw
from .model import GaussianNetworkModel
from .scans import (
    _prepare_augmentation,
    _relaxed_operator,
    _scan_rotamers,
)

_TRP_ANGLES = ((-60, 90), (-60, -90), (60, 90), (60, -90), (180, 90), (180, -90))
_BACKBONE = ("N", "CA", "C", "O", "OXT")


@dep_digest("pdbfixer")
def _mutate_to_trp(protein, group):
    return msm.build.mutate(protein, {group: "TRP"}, engine="PDBFixer")


def _group_keys(system):
    return tuple(
        zip(
            *msm.get(system, element="group", chain_id=True, group_id=True), strict=True
        )
    )


def _coordinates(system, atoms):
    coords = msm.get(system, element="atom", selection=atoms, coordinates=True)
    return puw.get_value(coords, to_unit="angstrom")[0]


def _coordinate_structure(system, atoms):
    return Structures(
        coordinates=msm.get(system, element="atom", selection=atoms, coordinates=True)
    )


def _atom_names(system, atoms):
    names = msm.get(system, element="atom", selection=atoms, atom_name=True)
    if len(set(names)) != len(atoms):
        invalid("nodes", "unique atom names in the selected residue")
    return dict(zip(names, atoms, strict=True))


def _prepared_side_chain(protein, group, target):
    group_name = msm.get(protein, element="group", selection=[group], group_name=True)[
        0
    ]
    mutated = group_name != "TRP"
    candidate = _mutate_to_trp(protein, group) if mutated else protein
    if mutated and _group_keys(candidate) != _group_keys(protein):
        invalid(
            "nodes",
            f"preserved chain and group identities when preparing group {target}",
        )
    selection = f"group_index == {group}"
    atoms = msm.select(candidate, selection)
    if msm.get(candidate, element="group", selection=[group], group_name=True)[
        0
    ] != "TRP" or msm.build.get_missing_heavy_atoms(candidate, selection=[group]):
        invalid(
            "nodes", f"a complete tryptophan heavy-atom inventory at group {target}"
        )
    rebuilt = _atom_names(candidate, atoms)
    if mutated:
        original = _atom_names(protein, msm.select(protein, selection))
        anchors = ("N", "CA", "C")
        if not all(name in original and name in rebuilt for name in anchors):
            invalid("nodes", f"N, CA and C coordinates to anchor group {target}")
        source, mapped = msm.topology.get_atom_name_correspondence(
            protein,
            selection=[atom for name, atom in original.items() if name in anchors],
            reference_molecular_system=candidate,
            reference_selection=[
                atom for name, atom in rebuilt.items() if name in anchors
            ],
        ).T
        before = _coordinates(protein, source)
        after = _coordinates(candidate, mapped)
        # The public PDBFixer conversion transports PDB coordinates at 0.001 Å precision.
        if not np.allclose(before, after, rtol=0.0, atol=0.00051):
            invalid(
                "nodes", f"backbone anchors preserved by preparation at group {target}"
            )

    quartets = msm.chemical_states.get_dihedral_quartets(
        candidate, selection=atoms, chi1=True, chi2=True
    )
    if len(quartets) != 2 or any(len(row) != 1 for row in quartets):
        invalid(
            "nodes",
            f"one covalent quartet for each tryptophan torsion at group {target}",
        )
    side_chain = [index for name, index in rebuilt.items() if name not in _BACKBONE]
    # Ring and side-chain geometry stays in MolSysMT's complete molecular context.
    return candidate, [row[0] for row in quartets], side_chain, mutated


@signal(tags=["enm", "residues", "essa2"])
@arg_digest()
def scan_essa2(
    model,
    nodes,
    *,
    torsion_angles=None,
    minimum_intergroup_distance="2 angstrom",
    n_modes=10,
    sparse=False,
    eigen_tolerance=1e-8,
    max_iterations=100,
):
    """Prepare and score tryptophan perturbations of selected protein residues.

    Use a nonperiodic Cα GNM with a constant spring. Supply the target nodes
    as model positions or a MolSysMT selection. Targets in the result are
    zero-based MolSysMT group indices on the original molecular system.

    MolSysMT reconstructs non-TRP targets using optional PDBFixer and edits
    χ1/χ2 in each proposal. The default six torsion pairs are from ProDy ESSA2.
    Supply an angular quantity of shape (n_proposals, 2) to use other pairs.
    Each proposal must reach its requested torsions and meet the minimum
    side-chain to other-group heavy-atom distance. A zero distance threshold
    retains all proposals that pass the geometry checks.

    The result includes accepted and rejected proposals for each group.
    Each requested group must have at least one accepted proposal. The
    reference Cα positions and original target backbone are used unchanged in
    the augmented networks. The contact criterion screens proximity against
    the available surrounding heavy atoms.
    Select sparse=True and a partial mode count for a finite-cutoff network
    to compute the relaxed spectra without forming dense Schur complements.
    """
    if (
        type(model) is not GaussianNetworkModel
        or model._network.periodic
        or not isinstance(model._network.spring, Real)
    ):
        invalid("model", "a nonperiodic C-alpha GNM with a constant spring")
    if n_modes != "all" and n_modes >= model.n_nodes:
        invalid("n_modes", f"at most {model.n_nodes - 1} positive GNM modes")
    if sparse and (n_modes == "all" or n_modes >= model.n_nodes - 1):
        invalid(
            "n_modes",
            "a positive partial mode count below n_nodes - 1 for sparse ESSA2",
        )
    reference = (
        solve_low_modes(model, n_modes, eigen_tolerance, max_iterations)
        if sparse
        else model
    )
    angles = (
        np.asarray(_TRP_ANGLES, dtype=float)
        if torsion_angles is None
        else torsion_angles
    )
    threshold = float(puw.get_value(minimum_intergroup_distance, to_unit="angstrom"))
    source = model.molecular_system
    protein_atoms = msm.select(
        source, 'group_type == "amino acid" and atom_type != "H"'
    )
    alpha_carbons = msm.select(
        source, 'group_type == "amino acid" and atom_name == "CA"'
    )
    groups = np.asarray(msm.get(source, element="atom", group_index=True))
    node_groups = groups[model.atom_indices]
    if (
        not np.isin(model.atom_indices, alpha_carbons).all()
        or len(np.unique(node_groups)) != model.n_nodes
    ):
        invalid("model", "one C-alpha per modeled amino-acid residue")
    targets = node_groups[model._axis(nodes)]
    protein = msm.extract(source, selection=protein_atoms)
    local_groups = msm.get(protein, element="atom", group_index=True)
    local_by_source = dict(zip(groups[protein_atoms], local_groups, strict=True))
    heavy = np.asarray(msm.select(source, 'atom_type != "H"'))
    positions = np.arange(model.n_nodes)
    variants, proposals, software = {}, {}, {"molsysmt": msm.__version__}
    for target in map(int, targets):
        candidate, quartets, side_chain, mutated = _prepared_side_chain(
            protein, local_by_source[target], target
        )
        if mutated and "pdbfixer" not in software:
            software["pdbfixer"] = version("pdbfixer")
        backbone = msm.select(
            source, f"group_index == {target} and atom_name in {list(_BACKBONE)}"
        )
        core_atoms = np.union1d(model.atom_indices, backbone)
        core = _coordinate_structure(source, core_atoms)
        retained = np.searchsorted(core_atoms, model.atom_indices)
        neighborhood = heavy[groups[heavy] != target]
        variants[target], proposals[target] = [], []
        for pair in angles:
            pose = msm.structure.set_dihedral_angles(
                candidate, quartets, puw.quantity(pair, "degree"), pbc=False
            )
            actual = msm.structure.get_dihedral_angles(
                pose, dihedral_quartets=quartets, pbc=False
            )
            error = (
                puw.get_value(actual, to_unit="degree") - pair + 180.0
            ) % 360.0 - 180.0
            _, minimum = msm.structure.get_minimum_distances(
                pose,
                selection=side_chain,
                molecular_system_2=source,
                selection_2=neighborhood,
                pbc=False,
            )
            closest = float(
                np.asarray(puw.get_value(minimum, to_unit="angstrom")).item()
            )
            status = "accepted"
            if not np.all(np.abs(error) <= 1e-5) or not np.isfinite(closest):
                status = "invalid_geometry"
            elif closest < threshold:
                status = "below_minimum_distance"
            proposals[target].append(
                {
                    "torsions": {"value": pair.tolist(), "unit": "degree"},
                    "minimum_intergroup_distance": {
                        "value": closest if np.isfinite(closest) else None,
                        "unit": "angstrom",
                    },
                    "status": status,
                }
            )
            if status == "accepted":
                side = _coordinate_structure(pose, side_chain)
                augmented = msm.add(core, side, in_place=False)
                augmentation = _prepare_augmentation(
                    model, augmented, "all", retained, model._network.spring
                )
                if sparse:
                    try:
                        spectrum = solve_schur_modes(
                            model,
                            augmentation,
                            n_modes,
                            eigen_tolerance,
                            max_iterations,
                        )
                    except (DegenerateNetworkError, InvalidSpectrumError) as error:
                        error.add_note(
                            f"ESSA2 group {target}, proposal {len(proposals[target])}"
                        )
                        raise
                else:
                    spectrum = ReducedNetwork(
                        model, positions, _relaxed_operator(model, augmentation)
                    )
                variants[target].append(spectrum)
        if not variants[target]:
            invalid(
                "torsion_angles",
                f"at least one accepted tryptophan proposal at group {target}",
            )

    return _scan_rotamers(
        reference,
        variants,
        n_modes,
        "scan_essa2",
        methods=[f"{name}:{release}" for name, release in software.items()],
        preparation={
            "source_structure_index": model._input_structure_index,
            "source": reference._model_metadata(),
            "minimum_intergroup_distance": {"value": threshold, "unit": "angstrom"},
            "software": software,
            "proposals": proposals,
            **(
                {
                    "reference_solver": reference.solver_used,
                    "candidate_solver": variants[int(targets[0])][0].solver_used,
                    "eigen_tolerance": eigen_tolerance,
                    "max_iterations": max_iterations,
                }
                if sparse
                else {}
            ),
        },
    )
