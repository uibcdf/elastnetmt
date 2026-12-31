"""Prepare the fixed chain-A 4AKE and 1AKE ligand controls for ANM calibration."""

from collections import Counter

import molsysmt as msm
import numpy as np

from elastnetmt import pyunitwizard as puw

from . import mbp_geometry as geometry
from . import mbp_partner as mb

SOURCES = {
    "4AKE": "fcb2ff49a3e255797fee277ce28e0acace67f6e6ddf432841f8451f00cbde9e9",
    "1AKE": "01f41b1b42318a1a5df7f650dbab881677aa0e8d825f7c42dd26ae16a94c0948",
}
NMP = list(range(30, 68))
LID = list(range(118, 161))
CORE = [*range(1, 30), *range(68, 118), *range(161, 215)]
ANCHORS = {"domains": [NMP, LID], "nmp_core": [NMP, CORE], "lid_core": [LID, CORE]}
ALTERNATES = {"O1G", "O3G", "PD", "O1D", "O2D", "O3D", "O1E"}


def ligand(system, labels, sites, location):
    """Resolve the deposited AP5 and Arg167 positions without mixing alternates."""
    if labels["C"] != "A" or labels["D"] != "B" or location not in ("A", "B"):
        raise ValueError("Unexpected 1AKE ligand copy or alternate")
    selected = np.asarray(
        msm.select(system, selection='chain_id=="C" and group_name=="AP5"')
    )
    ids, names, elements = msm.get(
        system,
        element="atom",
        selection=selected,
        group_id=True,
        atom_name=True,
        atom_type=True,
    )
    if (
        set(map(int, ids)) != {215}
        or len(set(names)) != 57
        or Counter(elements) != Counter(C=20, N=10, O=22, P=5)
    ):
        raise ValueError("Incomplete 1AKE AP5")
    bonds = msm.get(
        system, element="atom", selection=selected, inner_bonded_atom_pairs=True
    )
    if len(bonds) != 62 or set(np.asarray(bonds).ravel()) != set(selected):
        raise ValueError("Unexpected AP5 bonding")
    arg = msm.select(
        system, selection='chain_id=="A" and group_id=="167" and group_name=="ARG"'
    )
    arg_names = msm.get(system, element="atom", selection=arg, atom_name=True)
    expected = {
        i
        for i, name in zip(arg, arg_names, strict=True)
        if name in {"CD", "NE", "CZ", "NH1", "NH2"}
    }
    expected.update(
        i for i, name in zip(selected, names, strict=True) if name in ALTERNATES
    )
    if len(expected) != 12 or set(sites) != expected:
        raise ValueError("Unexpected 1AKE alternate sites")
    targets = {}
    for i, row in sites.items():
        choices = list(row["location_id"])
        if set(choices) != {"A", "B"}:
            raise ValueError("Unpaired alternate")
        targets[i] = puw.get_value(row["coordinates"], to_unit="angstrom")[
            choices.index(location)
        ]
    msm.build.solve_atoms_with_alternate_location(
        system, selection=list(sites), location_id=location
    )
    xyz = mb.coordinates(system)[0]
    np.testing.assert_array_equal(xyz[list(targets)], list(targets.values()))
    return selected


def prepare(code, path, location="A"):
    if mb.digest(path) != SOURCES[code]:
        raise ValueError(f"Unexpected {code} mmCIF")
    system = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    labels = dict(
        zip(
            *msm.get(system, element="chain", chain_id=True, chain_name=True),
            strict=True,
        )
    )
    ca = np.asarray(
        msm.select(
            system,
            selection='chain_id=="A" and group_type=="amino acid" and atom_name=="CA"',
        )
    )
    ids, names = msm.get(
        system, element="atom", selection=ca, group_id=True, group_name=True
    )
    ids = np.asarray(ids, dtype=int)
    np.testing.assert_array_equal(ids, np.arange(1, 215))
    if labels["A"] != "A":
        raise ValueError("Changed receptor copy")
    types = Counter(msm.get(system, element="atom", group_type=True))
    nodes = {"R": ca}
    sites = msm.get(system, element="atom", alternate_location=True)
    if code == "4AKE":
        if sites or set(types) != {"amino acid", "water"}:
            raise ValueError("Unexpected 4AKE occupancy")
    else:
        if (
            set(types) != {"amino acid", "water", "small molecule"}
            or types["small molecule"] != 114
        ):
            raise ValueError("Unexpected 1AKE occupancy")
        nodes["S"] = ligand(system, labels, sites[0], location)
    return geometry.Entry(code, system, nodes, ids, list(names), [])


def credit_sources():
    import ackredit

    for code, doi, title, authors, year in (
        (
            "4AKE",
            "10.1016/S0969-2126(96)00018-4",
            "Adenylate kinase motions during catalysis: an energetic counterweight balancing substrate binding",
            ["Müller, C. W.", "Schlauderer, G. J.", "Reinstein, J.", "Schulz, G. E."],
            1996,
        ),
        (
            "1AKE",
            "10.1016/0022-2836(92)90582-5",
            "Structure of the complex between adenylate kinase from Escherichia coli and the inhibitor Ap5A refined at 1.9 Å resolution. A model for a catalytic transition state",
            ["Müller, C. W.", "Schulz, G. E."],
            1992,
        ),
    ):
        ackredit.register_item(
            id=f"doi:{doi}",
            type="article",
            doi=doi,
            title=title,
            authors=authors,
            year=year,
        )
        ackredit.track_item(
            f"doi:{doi}", roles=["experimental_structures"], context={"structure": code}
        )
