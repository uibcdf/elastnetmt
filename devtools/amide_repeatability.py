"""Repeat the NH-R1 mechanics on alternative structures and split the variance by mode rank."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record

from . import amide_order as nh
from . import amide_order_audit as audit
from . import amide_order_data as data
from . import interface_resolution as ir
from . import mbp_footprint as fp
from . import mbp_observations as obs
from . import mbp_partner as mb

PRED = data.PROTOCOL.with_name("2026-12-27-amide-order-predictions.json")
RESULT = data.PROTOCOL.with_name("2026-12-27-amide-order-results.json")
ARTICLES = Path(__file__).with_name("amide_repeatability_references.json")
SOURCES = {
    **data.SOURCES,
    "2PPN": "6defe6dbde75bffa8c8b6ec9a5e3a9a9e096b2def6c65bd8861986578c5888b2",
    "1FKB": "a483de9e6db2c1f6119258fdfc68765bf308eee3aa5101b0e07199802bbda44d",
    "193L": "9376c25aef4e498ade3c9dabd0b632f3715b8eb4bbb4f32f2f1e090f0488ea25",
    "1LZB": "7a7999e3acd36841008f14cdc944fdd57d6b1ac7152cc7f45fe7b68c8bedbd3e",
}
# Keys identify the receptor. Values are the original sample, ligand chain,
# and first retained crystal residue. The two full HBP axes are replay controls.
CASES = {
    "1UBQ.A": ("1UBQ", None, 1),
    "1D6O.A": ("1D6O", None, 1),
    "2PPN.A": ("1D6O", None, 1),
    "1D6O.B": ("1D6O", None, 1),
    "2DG3.A": ("2DG3", "B", 1),
    "1FKB.A": ("2DG3", "B", 1),
    "3GAQ.A": ("3GAQ", None, 2),
    "3GAQ.B": ("3GAQ", None, 2),
    "3G7X.A": ("3G7X", "C", 2),
    "3G7X.B": ("3G7X", "F", 2),
    "3GAQ.A.full": ("3GAQ", None, 1),
    "3G7X.A.full": ("3G7X", "C", 1),
    "1HEL.A": ("1HEL", None, 1),
    "193L.A": ("1HEL", None, 1),
    "1HEW.A": ("1HEW", "B", 1),
    "1LZB.A": ("1HEW", "B", 1),
}
PANELS = {
    "fkbp": (("1D6O.A", "2PPN.A"), ("2DG3.A", "1FKB.A")),
    "hbp": (("3GAQ.A", "3GAQ.B"), ("3G7X.A", "3G7X.B")),
    "hewl": (("1HEL.A", "193L.A"), ("1HEW.A", "1LZB.A")),
}
COMPARISONS = {
    **{
        family + "." + state: pair
        for family, panel in PANELS.items()
        for state, pair in zip(("free", "bound"), panel, strict=True)
    },
    "fkbp.copy": ("1D6O.A", "1D6O.B"),
}
WINDOWS = {
    "full": (0, 1, 2),
    "low10": (0,),
    "low50": (0, 1),
    "high50": (2,),
    "high90": (1, 2),
}


def prepare(root, key, pred):
    code, chain, *_ = key.split(".")
    parent, ligand_chain, first = CASES[key]
    sample = pred["design"]["samples"][parent]
    path = root / (code + ".cif")
    if mb.digest(path) != SOURCES[code]:
        raise ValueError("Changed structure " + code)
    if code == parent and chain == "A" and first == 1:
        return nh.prepare(root, code, sample)
    s = msm.convert(str(path), to_form="molsysmt.MolSys", structure_indices=0)
    alt = (msm.get(s, element="atom", alternate_location=True) or [{}])[0]
    if alt:
        if not all("A" in a["location_id"] for a in alt.values()):
            raise ValueError("Missing alternate A")
        msm.build.solve_atoms_with_alternate_location(
            s, selection=list(alt), location_id="A"
        )
    offset = pred["mapping"][parent]["offset"]
    selection = (
        f'chain_id=="{chain}" and group_type=="amino acid" and group_id>={first}'
    )

    def select(expr):
        return np.asarray(msm.select(s, selection=expr), int)

    ca, n, c = [
        select(selection + f' and atom_name=="{name}"') for name in ("CA", "N", "C")
    ]
    ids, names, groups = msm.get(
        s,
        element="atom",
        selection=ca,
        group_id=True,
        group_name=True,
        group_index=True,
    )
    seq = sample["sequence"][offset + first - 1 :]
    if msm.convert(s, selection=groups, to_form="string:amino_acids_1") != seq:
        raise ValueError("Changed construct " + key)
    np.testing.assert_array_equal(
        np.asarray(ids, int), np.arange(first, first + len(seq))
    )
    for axis in (n, c):
        np.testing.assert_array_equal(
            msm.get(s, element="atom", selection=axis, group_index=True), groups
        )
    xyz = mb.coordinates(s)[0]
    if np.max(np.linalg.norm(xyz[n[1:]] - xyz[c[:-1]], axis=1)) > 2:
        raise ValueError("Backbone break")
    idx = np.asarray([i for i in range(1, len(seq) - 1) if names[i] != "PRO"])
    j = np.stack(
        [nh.jacobian(xyz[ca[i - 1 : i + 2]], xyz[n[i]], xyz[c[i - 1]]) for i in idx]
    )
    ligand = np.array([], int)
    site = []
    if ligand_chain:
        heavy = ' and atom_type!="H" and atom_type!="D"'
        ligand = select(f'chain_id=="{ligand_chain}"' + heavy)
        _, compound, count = data.LIGANDS[parent]
        if len(ligand) != count or set(
            msm.get(s, element="atom", selection=ligand, group_name=True)
        ) != {compound}:
            raise ValueError("Invalid ligand")
        pairs, _ = obs.neighbors(s, select(selection + heavy), ligand, ir.CONTACT)
        ids = msm.get(
            s, element="atom", selection=np.unique(pairs[:, 0]), group_id=True
        )
        site = sorted({int(i) + offset for i in ids})
        if len(site) < 2:
            raise ValueError("Missing receptor contacts")
    mapping = dict(
        ca=ca.tolist(),
        ligand=ligand.tolist(),
        names=list(names),
        offset=offset + first - 1,
        site=site,
        alternates=len(alt),
        positions=(idx + first + offset).tolist(),
    )
    return nh.Receptor(s, ca, xyz[ca], idx, j, ligand, np.array([], int), mapping)


def ligand_keys(rec):
    groups, names, types = msm.get(
        rec.source,
        element="atom",
        selection=rec.ligand,
        group_index=True,
        atom_name=True,
        atom_type=True,
    )
    ranks = np.unique(groups, return_inverse=True)[1]
    labels = list(zip(ranks, names, types, strict=True))
    if len(set(labels)) != len(labels):
        raise ValueError("Ambiguous ligand atom")
    return labels


def compare_structures(first, second):
    if first.mapping["names"] != second.mapping["names"]:
        raise ValueError("Different amino acid sequences")
    aligned = msm.structure.least_rmsd_fit(
        second.source,
        selection_fit=second.ca,
        reference_molecular_system=first.source,
        reference_selection_fit=first.ca,
        structure_indices=0,
        reference_structure_index=0,
        in_place=False,
        num_threads=1,
        use_gpu=False,
    )

    def displacement(reference, mobile, name):
        rmsd = msm.structure.get_rmsd(
            aligned,
            selection=mobile,
            reference_molecular_system=first.source,
            reference_selection=reference,
            structure_indices=0,
            reference_structure_index=0,
            num_threads=1,
            use_gpu=False,
        )
        x = float(np.asarray(puw.get_value(rmsd, to_unit="angstrom")).item())
        return data.quantity(x, "angstrom", name)

    result = {"ca": displacement(first.ca, second.ca, "ca_rmsd")}
    if len(first.ligand):
        left, right = ligand_keys(first), ligand_keys(second)
        if set(left) != set(right):
            raise ValueError("Ligand identity mismatch")
        order = np.array([right.index(k) for k in left])
        result["ligand"] = displacement(
            first.ligand, second.ligand[order], "ligand_rmsd"
        )
    return result


def boundaries(eig):
    """Include a tied block in the lower interval at each rank boundary."""
    if not np.isfinite(eig).all() or eig[0] <= mb.ATOL or np.any(np.diff(eig) < 0):
        raise ValueError("Invalid internal spectrum")
    cuts = []
    for fraction in (0.1, 0.5):
        k = int(np.ceil(len(eig) * fraction))
        while k < len(eig) and np.isclose(eig[k - 1], eig[k], atol=1e-10, rtol=1e-8):
            k += 1
        cuts.append(k)
    if not 0 < cuts[0] < cuts[1] < len(eig):
        raise ValueError("Unresolved mode windows")
    return [0, *cuts, len(eig)]


def split(rec, operator, cov):
    eig, vectors = np.linalg.eigh(operator)
    cuts = boundaries(eig[6:])
    basis = vectors[:, 6:] / np.sqrt(eig[6:])
    axes = 3 * rec.indices[:, None] + np.arange(-3, 6)
    projected = rec.derivatives @ basis[axes]
    terms = np.square(projected).sum(axis=1)
    np.testing.assert_allclose(
        terms.sum(axis=1), rec.amplitudes(cov), atol=mb.ATOL, rtol=0
    )
    np.testing.assert_allclose(np.sum(1 / eig[6:]), np.trace(cov), atol=mb.ATOL, rtol=0)
    ranges = list(zip(cuts[:-1], cuts[1:], strict=True))
    return dict(
        cuts=cuts,
        angular=[terms[:, a:b].sum(axis=1).tolist() for a, b in ranges],
        trace=[float(np.sum(1 / eig[6 + a : 6 + b])) for a, b in ranges],
    )


def solve(rec, law):
    n = len(rec.ca)
    q = ir.rigid_basis(rec.xyz, 3)
    result = {}
    axes = {"isolated": rec.ca}
    if len(rec.ligand):
        axes["complex"] = np.r_[rec.ca, rec.ligand]
    for name, axis in axes.items():
        model = ir.network(rec.source, axis, law)
        matrix = model.get_force_constant_matrix()
        h, cov = ir.relaxed(matrix, 3 * n, q)
        if name == "isolated":
            weights = model.contact_weights
        else:
            np.testing.assert_array_equal(model.contact_weights[:n, :n], weights)
            np.linalg.cholesky(matrix[3 * n :, 3 * n :])
            np.testing.assert_allclose(fp.relaxed(model, n), h, atol=mb.ATOL, rtol=0)
        result[name] = dict(
            **split(rec, h, cov),
            degree=(model.contact_weights[:n] > 0).sum(axis=1)[rec.indices].tolist(),
            edges=int(np.count_nonzero(np.triu(model.contact_weights, 1))),
        )
    return result


def credit_sources():
    import ackredit

    data.credit("prediction")
    data.credit("evaluation")
    with ackredit.scope("NH-R2 structural repeats and mode ranks"):
        for name, ref in json.loads(ARTICLES.read_text()).items():
            key = "doi:" + ref["doi"]
            ackredit.register_item(id=key, type="article", **ref)
            if name == "temiz":
                ackredit.track_item(
                    key,
                    roles=["scientific_background"],
                    context={
                        "method": "compare ENM modes with NMR",
                        "implementation": "inspired by",
                    },
                )
            else:
                ackredit.track_item(
                    key, roles=["experimental_structures"], context={"pdb": name}
                )
        record("NH-R2 alignment and contacts", [f"molsysmt:{msm.__version__}"])


def generate(root):
    import ackredit

    pred, _ = audit.read(PRED, RESULT)
    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("NH-R2 structure repeatability", context=versions) as cap,
        enm.attribution(),
    ):
        receptors = {key: prepare(root, key, pred) for key in CASES}
        rmsd = {
            key: compare_structures(receptors[a], receptors[b])
            for key, (a, b) in COMPARISONS.items()
        }
        results = {
            law: {key: solve(rec, law) for key, rec in receptors.items()}
            for law in nh.LAWS
        }
        credit_sources()
    mapping = {
        k: {name: x for name, x in rec.mapping.items() if name != "carbon"}
        for k, rec in receptors.items()
    }
    return dict(
        sources=SOURCES,
        previous={p.name: mb.digest(p) for p in (PRED, RESULT)},
        structure_index=0,
        pbc=False,
        versions=versions,
        attribution=cap.attribution.to_dict(),
        length_scale=pred["length_scale"],
        radii=pred["radii"],
        mapping=mapping,
        rmsd=rmsd,
        results=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("structures", type=Path)
    args = parser.parse_args()
    print(json.dumps(generate(args.structures), indent=2, allow_nan=False))
