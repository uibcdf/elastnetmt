"""Prepare amide models with MolSysMT and compare them to the frozen NH studies.

Use this module for new structural inputs. The historical entry points remain
available for exact reproduction of their recorded file digests.
"""

from pathlib import Path

import molsysmt as msm
import numpy as np

from elastnetmt import pyunitwizard as puw

from . import amide_order as nh
from . import interface_resolution as ir
from . import mbp_partner as mb

HEAVY = 'atom_type!="H" and atom_type!="D"'


def junctions(system, groups, ca):
    """Return the previous C and amide N on the ordered junction axis."""
    pairs = np.column_stack((groups[:-1], groups[1:]))
    report = msm.build.assess_peptide_junctions(
        system, group_pairs=pairs, structure_index=0, pbc=False
    )
    quartets = report["atom_quartets"]
    np.testing.assert_array_equal(report["group_pairs"], pairs)
    np.testing.assert_array_equal(
        quartets[:, [0, 3]], np.column_stack((ca[:-1], ca[1:]))
    )
    distances = puw.get_value(
        puw.quantity(report["cn_distance"], report["distance_unit"]), to_unit="angstrom"
    )
    # Preserve the pilot's loose chain-break screen. The provider's tighter
    # chemical reference interval answers a different question.
    if not np.isfinite(distances).all() or np.any(distances > 2.0):
        raise ValueError("Backbone break or unavailable C–N length")
    return quartets[:, 1], quartets[:, 2]


def contact_site(system, selection, ligand, group_positions):
    """Map unique receptor groups to the experiment's sequence positions."""
    (pairs,) = msm.structure.get_contacts(
        system,
        selection=selection,
        selection_2=ligand,
        structure_indices=0,
        threshold=puw.quantity(ir.CONTACT, "angstrom"),
        output_type="pairs",
        output_indices="group",
        pbc=False,
        num_threads=1,
    )
    return sorted({group_positions[group] for group, _ in pairs})


def prepare(
    path, *, chain, sequence, offset=0, first=1, ligand=None, structure_index=0
):
    """Build the pilot's ordered Cα triplets on one contiguous segment.

    Accept a file or a loaded MolSysMT system. Use alternate A. Group IDs
    start at `first` and map to one-based experimental positions by adding
    `offset`. The sequence must end at the last modelled position.
    A specified ligand is (archive chain, compound, heavy atom count).
    """
    if isinstance(path, (str, Path)):
        system = msm.convert(
            str(path), to_form="molsysmt.MolSys", structure_indices=structure_index
        )
    else:
        system = msm.extract(path, structure_indices=structure_index)
    alt = (msm.get(system, element="atom", alternate_location=True) or [{}])[0]
    if alt:
        if not all("A" in site["location_id"] for site in alt.values()):
            raise ValueError("Missing alternate A")
        msm.build.solve_atoms_with_alternate_location(
            system, selection=list(alt), location_id="A"
        )
    receptor = f'chain_id=="{chain}" and group_type=="amino acid" and group_id>={first}'
    ca = np.asarray(msm.select(system, receptor + ' and atom_name=="CA"'), dtype=int)
    ids, names, groups = msm.get(
        system,
        element="atom",
        selection=ca,
        group_id=True,
        group_name=True,
        group_index=True,
    )
    start = offset + first - 1
    if (
        start < 0
        or len(ca) < 3
        or msm.convert(system, selection=groups, to_form="string:amino_acids_1")
        != sequence[start:]
    ):
        raise ValueError("Incompatible receptor sequence")
    np.testing.assert_array_equal(
        np.asarray(ids, int), np.arange(first, len(sequence) - offset + 1)
    )
    carbonyl, nitrogen = junctions(system, groups, ca)
    indices = np.flatnonzero(np.asarray(names[1:-1]) != "PRO") + 1
    if not len(indices):
        raise ValueError("No eligible internal amide")
    xyz = mb.coordinates(system)[0]
    derivatives = np.stack(
        [
            nh.jacobian(
                xyz[ca[i - 1 : i + 2]], xyz[nitrogen[i - 1]], xyz[carbonyl[i - 1]]
            )
            for i in indices
        ]
    )
    heavy = carbon = np.array([], dtype=int)
    site = []
    if ligand is not None:
        side, compound, count = ligand
        heavy = np.asarray(
            msm.select(system, f'chain_id=="{side}" and {HEAVY}'), dtype=int
        )
        labels, elements = msm.get(
            system, element="atom", selection=heavy, group_name=True, atom_type=True
        )
        carbon = heavy[np.asarray(elements) == "C"]
        if len(heavy) != count or set(labels) != {compound} or not len(carbon):
            raise ValueError("Incompatible ligand inventory")
        positions = {g: int(i) + offset for g, i in zip(groups, ids, strict=True)}
        site = contact_site(system, receptor + " and " + HEAVY, heavy, positions)
        if len(site) < 2:
            raise ValueError("Missing receptor contacts")
    mapping = dict(
        ca=ca.tolist(),
        names=list(names),
        positions=(indices + start + 1).tolist(),
        offset=start,
        alternates=len(alt),
        ligand=heavy.tolist(),
        carbon=carbon.tolist(),
        site=site,
    )
    return nh.Receptor(
        system, ca, xyz[ca], indices, derivatives, heavy, carbon, mapping
    )


def ligand_pairs(first, second):
    """Match exact names and elements within each pre-paired ligand group.

    The NH study pairs groups by deposited order. Names can repeat across
    the three NAG groups of chitotriose. This is a label map only.
    """

    def parts(rec):
        groups = np.asarray(
            msm.get(rec.source, element="atom", selection=rec.ligand, group_index=True)
        )
        return [rec.ligand[groups == g] for g in np.unique(groups)]

    return np.concatenate(
        [
            msm.topology.get_atom_name_correspondence(
                first.source,
                selection=left,
                reference_molecular_system=second.source,
                reference_selection=right,
            )
            for left, right in zip(parts(first), parts(second), strict=True)
        ]
    )


def compare_structures(first, second):
    """Measure receptor and ligand RMSD in Å after a single receptor fit."""
    if first.mapping["names"] != second.mapping["names"]:
        raise ValueError("Different amino acid sequences")
    options = dict(
        reference_molecular_system=first.source,
        structure_indices=0,
        reference_structure_index=0,
        num_threads=1,
        use_gpu=False,
    )
    aligned = msm.structure.least_rmsd_fit(
        second.source,
        selection_fit=second.ca,
        reference_selection_fit=first.ca,
        in_place=False,
        **options,
    )

    def rmsd(reference, mobile):
        value = msm.structure.get_rmsd(
            aligned, selection=mobile, reference_selection=reference, **options
        )
        return float(puw.get_value(value, to_unit="angstrom")[0])

    result = {"ca": rmsd(first.ca, second.ca)}
    if len(first.ligand) or len(second.ligand):
        result["ligand"] = rmsd(*ligand_pairs(first, second).T)
    return result
