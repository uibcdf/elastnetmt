"""Predict amide S² from a fixed geometry and an independent ubiquitin scale."""

import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt._ackredit import record

from . import amide_order_data as data
from . import interface_resolution as ir
from . import mbp_footprint as fp
from . import mbp_observations as obs
from . import mbp_partner as mb

LAWS = ("anm12", "anm14")
STATES = ("A", "B", "heavy", "carbon", "footprint")
DESIGN = "cd93ba478d74a7d894c3651ddb4609dbadaed6041c0a7e8bf21729e97b32daba"


def unit(vector):
    norm = np.linalg.norm(vector)
    if not np.isfinite(norm) or norm < 1e-8:
        raise ValueError("Degenerate amide geometry")
    return vector / norm


def skew(v):
    x, y, z = v
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def jacobian(triad, nitrogen, previous_c):
    """Three output components per nine local Cα displacement components."""
    direction = -unit(unit(previous_c - nitrogen) + unit(triad[1] - nitrogen))
    q = triad - triad.mean(axis=0)
    inertia = np.trace(q.T @ q) * np.eye(3) - q.T @ q
    if np.linalg.cond(inertia) > 1e8:
        raise ValueError("Degenerate amide triad")
    rotation = np.linalg.solve(inertia, np.hstack([skew(x) for x in q]))
    return -skew(direction) @ rotation


@dataclass
class Receptor:
    source: object
    ca: np.ndarray
    xyz: np.ndarray
    indices: np.ndarray
    derivatives: np.ndarray
    ligand: np.ndarray
    carbon: np.ndarray
    mapping: dict

    def amplitudes(self, cov):
        axes = 3 * self.indices[:, None] + np.arange(-3, 6)
        blocks = cov[axes[:, :, None], axes[:, None, :]]
        return np.einsum("nai,nij,naj->n", self.derivatives, blocks, self.derivatives)


def prepare(root, code, sample):
    path = root / (code + ".cif")
    if mb.digest(path) != data.SOURCES[code]:
        raise ValueError("Wrong coordinate source for " + code)
    s = msm.convert(str(path), to_form="molsysmt.MolSys", structure_indices=0)
    alt = (msm.get(s, element="atom", alternate_location=True) or [{}])[0]
    if alt:
        if not all("A" in a["location_id"] for a in alt.values()):
            raise ValueError("Unresolved alternate site")
        msm.build.solve_atoms_with_alternate_location(
            s, selection=list(alt), location_id="A"
        )
    offset = 2 if code in data.FAMILIES["hbp"] else 0
    seq = sample["sequence"][offset:]
    chain = 'chain_id=="A" and group_type=="amino acid" and group_id>=1'

    def select(expression):
        return np.asarray(msm.select(s, selection=expression), int)

    ca = select(chain + ' and atom_name=="CA"')
    ids, names, groups = msm.get(
        s,
        element="atom",
        selection=ca,
        group_id=True,
        group_name=True,
        group_index=True,
    )
    np.testing.assert_array_equal(np.asarray(ids, int), np.arange(1, len(seq) + 1))
    if msm.convert(s, selection=groups, to_form="string:amino_acids_1") != seq:
        raise ValueError("Construct mismatch in " + code)
    # Coordinates and displacements are numerical multiples of a fixed
    # 1 Å length. Only a ratio of two model amplitudes enters the link.
    xyz = mb.coordinates(s)[0]
    backbone = []
    for atom in ("N", "C"):
        axis = select(chain + f' and atom_name=="{atom}"')
        np.testing.assert_array_equal(
            msm.get(s, element="atom", selection=axis, group_index=True), groups
        )
        backbone.append(axis)
    nitrogen, c = backbone
    if np.max(np.linalg.norm(xyz[nitrogen[1:]] - xyz[c[:-1]], axis=1)) > 2:
        raise ValueError("Chain break")
    indices = np.array([i for i in range(1, len(seq) - 1) if names[i] != "PRO"])
    derivatives = np.stack(
        [
            jacobian(xyz[ca[i - 1 : i + 2]], xyz[nitrogen[i]], xyz[c[i - 1]])
            for i in indices
        ]
    )
    site = []
    ligand = carbon = np.array([], int)
    if code in data.LIGANDS:
        label, compound, count = data.LIGANDS[code]
        heavy = ' and atom_type!="H" and atom_type!="D"'
        ligand = select(f'chain_id=="{label}"' + heavy)
        if len(ligand) != count or set(
            msm.get(s, element="atom", selection=ligand, group_name=True)
        ) != {compound}:
            raise ValueError("Wrong bound molecule")
        carbon = select(f'chain_id=="{label}" and atom_type=="C"')
        pairs, _ = obs.neighbors(s, select(chain + heavy), ligand, ir.CONTACT)
        positions = msm.get(
            s, element="atom", selection=np.unique(pairs[:, 0]), group_id=True
        )
        site = sorted(set(int(i) + offset for i in positions))
        if len(site) < 2 or not len(carbon):
            raise ValueError("Unresolved ligand site")
    mapping = dict(
        ca=ca.tolist(),
        ligand=ligand.tolist(),
        carbon=carbon.tolist(),
        names=list(names),
        offset=offset,
        site=site,
        alternates=len(alt),
        positions=(indices + 1 + offset).tolist(),
    )
    return Receptor(s, ca, xyz[ca], indices, derivatives, ligand, carbon, mapping)


def measure(rec, law):
    n = len(rec.ca)
    rigid = ir.rigid_basis(rec.xyz, 3)
    base = ir.network(rec.source, rec.ca, law)
    receptor = base.contact_weights

    def solve(model):
        matrix = model.get_force_constant_matrix()
        if model.n_nodes > n:
            np.testing.assert_array_equal(model.contact_weights[:n, :n], receptor)
            np.linalg.cholesky(matrix[3 * n :, 3 * n :])
        h, cov = ir.relaxed(matrix, 3 * n, rigid)
        if model.n_nodes > n:
            np.testing.assert_allclose(h, fp.relaxed(model, n), atol=mb.ATOL, rtol=0)
        degree = (model.contact_weights[:n] > 0).sum(axis=1)
        return dict(
            amplitude=rec.amplitudes(cov).tolist(),
            degree=degree[rec.indices].tolist(),
            edges=int(np.count_nonzero(np.triu(model.contact_weights, 1))),
        )

    result = {"isolated": solve(base)}
    if len(rec.ligand):
        for label, nodes in [("heavy", rec.ligand), ("carbon", rec.carbon)]:
            result[label] = solve(ir.network(rec.source, np.r_[rec.ca, nodes], law))
        site = np.asarray(rec.mapping["site"]) - 1 - rec.mapping["offset"]
        amount = int(receptor[np.ix_(site, site)].sum() / 2)
        spring = enm.FootprintSpring(
            atom_indices=rec.ca[site], added_weight=float(amount)
        )
        patch = ir.network(rec.source, rec.ca, law, spring)
        expected = receptor.copy()
        expected[np.ix_(site, site)] *= 2
        np.testing.assert_allclose(
            patch.contact_weights, expected, atol=mb.ATOL, rtol=0
        )
        result["footprint"] = solve(patch)
        result["footprint"]["reinforced"] = amount
    return result


def observations(mapping, rows):
    """Keep explicit invalid estimates separate from absent positions."""
    found = {}
    for pos, name, raw, fit in rows:
        index = pos - mapping["offset"] - 1
        if (
            pos in found
            or not 0 <= index < len(mapping["names"])
            or mapping["names"][index] != name
        ):
            raise ValueError("Duplicate or mismatched NMR observation")

        def number(x):
            return float(x) if x not in ("", ".", "?") else np.nan

        val, error = number(raw), number(fit)
        found[pos] = (
            val if 0 <= val <= 1 else None,
            error if np.isfinite(error) and error > 0 else None,
        )
    return found


def scale(donor, positions, labels):
    valid = np.asarray(
        [i for i, k in enumerate(positions) if k in labels and labels[k][0] is not None]
    )
    if len(valid) < 0.6 * len(positions):
        raise ValueError("Insufficient calibration")
    m = float(np.median([labels[positions[i]][0] for i in valid]))
    if not 0 < m < 1:
        raise ValueError("Degenerate calibration")
    return dict(
        n=len(valid),
        median_order=m,
        amplitude=float(np.median(np.asarray(donor["amplitude"])[valid])),
        packing=float(np.median(1 / np.asarray(donor["degree"])[valid])),
    )


def predict(states, ref):
    """Store predicted orders, so each contrast has its original two states."""

    def order(values, normalizer):
        z = np.asarray(values) / normalizer
        if np.any(z <= 0) or not np.isfinite(z).all():
            raise ValueError("Invalid mobility")
        return np.exp(np.log(ref["median_order"]) * z)

    predictions = {
        k: order(v["amplitude"], ref["amplitude"]) for k, v in states.items()
    }
    for name in ("heavy", "carbon", "footprint"):
        if np.max(predictions["B"] - predictions[name]) > mb.ATOL:
            raise ValueError("Decreased order after positive coupling")
    for name in ("A", "heavy"):
        predictions["packing_" + name] = order(
            1 / np.asarray(states[name]["degree"]), ref["packing"]
        )
    return {k: v.tolist() for k, v in predictions.items()}


def generate(root, design):
    import ackredit

    data.verify_samples(design["samples"])
    if data.fingerprint(design) != DESIGN:
        raise ValueError("Changed design")
    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("NH-R1 prediction", context=versions) as cap,
        enm.attribution(),
    ):
        structures = {
            code: prepare(root, code, design["samples"][code]) for code in data.SOURCES
        }
        mapping = {k: v.mapping for k, v in structures.items()}
        donor = mapping["1UBQ"]
        labels = observations(donor, design["calibration"])
        results = {}
        for law in LAWS:
            calibration = measure(structures["1UBQ"], law)["isolated"]
            ref = scale(calibration, donor["positions"], labels)
            families = {}
            for family, (a, b) in data.FAMILIES.items():
                for field in ("positions", "names"):
                    if mapping[a][field] != mapping[b][field]:
                        raise ValueError("Different receptor axes")
                bound = measure(structures[b], law)
                states = dict(
                    A=measure(structures[a], law)["isolated"],
                    B=bound.pop("isolated"),
                    **bound,
                )
                families[family] = dict(states=states, orders=predict(states, ref))
            results[law] = dict(calibration=calibration, scale=ref, families=families)
        record("NH-R1 mapping", [f"molsysmt:{msm.__version__}"])
        data.credit("prediction")
    return dict(
        protocol_sha256=mb.digest(data.PROTOCOL),
        design=design,
        sources=data.SOURCES,
        structure_index=0,
        pbc=False,
        n_modes="all",
        length_scale=data.quantity(1.0, "angstrom", "length_scale"),
        mapping=mapping,
        radii={
            k: data.quantity(x, "angstrom", k)
            for k, x in [
                *((key, ir.RADII[key]) for key in LAWS),
                ("contact", ir.CONTACT),
            ]
        },
        results=results,
        versions=versions,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("structures", type=Path)
    parser.add_argument("design", type=Path)
    args = parser.parse_args()
    print(
        json.dumps(
            generate(args.structures, json.loads(args.design.read_text())),
            indent=2,
            allow_nan=False,
        )
    )
