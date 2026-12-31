"""NH-R9. Freeze the NH-R8 rules on signed mixtures before obtaining any new gaps."""

import argparse
import gzip
import json
import sys
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record

from . import amide_direction as direction
from . import amide_free as free
from . import amide_modal_score as modal_score
from . import amide_modal_study as modal
from . import amide_order_data as data
from . import amide_screen as screen
from . import amide_screen_score as prior
from . import amide_screen_study as old
from . import interface_resolution as ir
from . import mbp_partner as mb

BASE = free.BASE.with_name("2026-12-28-amide-mixtures")
PROTOCOL = BASE.with_name(BASE.name + "-protocol.md")
PRED = BASE.with_name(BASE.name + "-predictions.json.gz")
FREEZE = BASE.with_name(BASE.name + "-freeze.sha256")
ALLOCATIONS = ("batch", "proposal")
SINGLES = 30
MIXED = 100


def directions():
    """Single modes, then all equal-weight pairs and triples up to global sign."""
    rows = []
    for size in (1, 2, 3):
        for active in combinations(range(3), size):
            for signs in product(modal.SIGNS, repeat=size - 1):
                row = np.zeros(3, int)
                row[list(active)] = (1, *signs)
                rows.append(row)
    return np.array(rows)


def coefficients():
    rows = directions()
    unit = rows / np.linalg.norm(rows, axis=1, keepdims=True)
    step = np.asarray(modal.GRID)[:, None] * modal.SIGNS
    return (unit[:, None, None, :] * step[None, :, :, None]).reshape(-1, 3)


def inputs():
    return {
        p.name: mb.digest(p)
        for p in (
            PROTOCOL,
            free.PANEL,
            direction.prior.PRED,
            old.BASE.with_suffix(".sha256"),
            old.PRED,
            direction.ARCHIVE,
            modal.ARCHIVE,
        )
    }


def displacement(samples, indices):
    """Read actual proposal vectors from the reference row on the model axis."""
    nodes = samples.node_indices_on_output
    vectors = msm.structure.get_vectors(
        samples.molecular_system,
        selection=nodes,
        selection_2=nodes,
        pairs=True,
        structure_indices=[0] * len(indices),
        structure_indices_2=indices,
        pbc=False,
        num_threads=1,
    )
    return puw.get_value(vectors, to_unit="angstrom")


def proposals(system, i, ca, xyz):
    model = ir.network(msm.extract(system, structure_indices=i), ca, "anm12")
    eig = model.get_eigenvalues()
    np.testing.assert_array_equal(modal.window(eig), [0, 1, 2])
    v = model.get_modes()[:3].reshape(3, -1)
    np.testing.assert_allclose(v @ v.T, np.eye(3), atol=ir.ATOL, rtol=0)
    orientation = np.sign(v[np.arange(3), np.abs(v).argmax(axis=1)])
    coeff = np.vstack([np.zeros(3), coefficients() * orientation])
    samples = enm.sample_modes(
        model,
        modes=[0, 1, 2],
        coefficients=puw.quantity(coeff, "angstrom"),
        output_selection=None,
    )
    np.testing.assert_array_equal(samples.node_atom_indices, ca)
    np.testing.assert_array_equal(samples.node_indices_on_output, np.arange(len(ca)))
    np.testing.assert_allclose(
        mb.coordinates(samples.molecular_system)[0], xyz, atol=ir.ATOL, rtol=0
    )
    d = displacement(samples, samples.structure_indices[1:])
    np.testing.assert_allclose(
        d.reshape(len(d), -1), np.sqrt(len(ca)) * coeff[1:] @ v, rtol=0, atol=ir.ATOL
    )
    rms = np.sqrt((d * d).sum(axis=2).mean(axis=1))
    np.testing.assert_allclose(
        rms, np.linalg.norm(coeff[1:], axis=1), atol=ir.ATOL, rtol=0
    )
    return samples, d, eig[:4]


def digest(d):
    return sha256(np.ascontiguousarray(d, dtype="<f8").tobytes()).hexdigest()


def flag_rows(scores, allocation):
    if allocation == "batch":
        return screen.flags(scores)
    if allocation == "proposal":
        return np.stack([screen.flags(row) for row in scores])
    raise ValueError("Unknown allocation")


def decode(text, n):
    if len(text) != (SINGLES + MIXED) * n or not set(text) <= {"0", "1", "2"}:
        raise ValueError("Invalid NH-R9 flag stream")
    return (np.frombuffer(text.encode("ascii"), dtype=np.uint8) - 48).reshape(-1, n)


def rank(samples, d, sites, original, i):
    scores = screen.local(samples.molecular_system, sites[:, None] + np.arange(-1, 2))
    lengths = np.linalg.norm(d, axis=2)
    rms = np.sqrt(np.mean(lengths**2, axis=1))
    peak = lengths.max(axis=1)
    scores.update(
        rms=rms[:, None],
        peak=peak[:, None],
        node=lengths[:, sites],
        end=(sites < 5) | (sites >= lengths.shape[1] - 5),
    )
    decisions = {}
    for rule in screen.RULES:
        values = np.broadcast_to(scores[rule], (len(d), len(sites)))
        decisions[rule] = {}
        for allocation in ALLOCATIONS:
            flags = np.vstack(
                [
                    flag_rows(values[:SINGLES], allocation),
                    flag_rows(values[SINGLES:], allocation),
                ]
            )
            if allocation == "batch":
                baseline = np.asarray(original["flags"][rule][i][0]).reshape(
                    SINGLES, -1
                )
                np.testing.assert_array_equal(flags[:SINGLES], baseline)
            decisions[rule][allocation] = (flags + 48).tobytes().decode("ascii")
    return rms, peak, decisions


def source(path, mapping):
    if mb.digest(path) != free.panel()[path.stem]["cif"]:
        raise ValueError("Changed NH-R3 coordinates " + path.stem)
    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    ca = np.asarray(mapping["ca"])
    sites = np.asarray(mapping["positions"]) - 1 - mapping["offset"]
    xyz = mb.coordinates(system)[:, ca]
    if (
        len(xyz) != free.panel()[path.stem]["n_structures"]
        or min(sites) < 1
        or max(sites) >= len(ca) - 1
    ):
        raise ValueError("Incomplete NH-R9 source")
    return system, ca, xyz, sites


def protein(path, mapping, original):
    code = path.stem
    system, ca, xyz, sites = source(path, mapping)
    rows, rms, peak = [], [], []
    for i, start in enumerate(xyz):
        try:
            samples, d, eig = proposals(system, i, ca, start)
            np.testing.assert_allclose(
                eig, original["eigenvalues"][i], atol=1e-10, rtol=1e-8
            )
            r, p, flags = rank(samples, d, sites, original, i)
        except Exception as exc:
            raise ValueError(f"Unresolved {code} structure_index={i}") from exc
        rows.append(dict(structure_index=i, displacements=digest(d), flags=flags))
        rms.append(r)
        peak.append(p)
    result = dict(positions=mapping["positions"], structures=rows)
    for key, values in (("rms", rms), ("peak", peak)):
        baseline = modal_score.angstrom("screen." + code, original, key)[:, 0].reshape(
            len(xyz), -1
        )
        np.testing.assert_allclose(
            np.asarray(values)[:, :SINGLES], baseline, atol=ir.ATOL, rtol=0
        )
        result[key] = data.quantity(
            np.asarray(values), "angstrom", f"mixtures.{code}.{key}"
        )
    return result


def generate(directory):
    import ackredit

    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    original = prior.read()
    if versions != original["versions"]:
        raise ValueError("Sampler environment differs from NH-R8")
    with (
        ackredit.capture("NH-R9 mixture rankings", context=versions) as cap,
        enm.attribution(),
    ):
        screen.controls()
        maps = direction.mappings()
        panel = {
            code: protein(directory / (code + ".cif"), maps[code], baseline)
            for code, baseline in original["panel"].items()
        }
        record("NH-R9 local geometry", [f"molsysmt:{msm.__version__}"])
        with ackredit.scope("NH-R9 controls and structures"):
            for ref, role, context in old.credits():
                key = "doi:" + ref["doi"]
                ackredit.register_item(id=key, **{"type": "article", **ref})
                ackredit.track_item(key, roles=[role], context=context)
    return dict(
        inputs=inputs(),
        versions=versions,
        allocations=ALLOCATIONS,
        directions=directions().tolist(),
        signs=modal.SIGNS,
        coefficients=data.quantity(coefficients(), "angstrom", "mixtures.coefficients"),
        budget=screen.BUDGET,
        missed_cost=screen.MISSED_COST,
        threshold=original["threshold"],
        panel=panel,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", type=Path)
    args = parser.parse_args()
    raw = json.dumps(
        generate(args.coordinates), separators=(",", ":"), allow_nan=False
    ).encode()
    sys.stdout.buffer.write(gzip.compress(raw, mtime=0))
