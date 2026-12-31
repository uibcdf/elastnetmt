"""NH-R4 diagnostic calculations on the known NH-R3 panel, before joining scores."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt._ackredit import record

from . import amide_free as free
from . import amide_free_score as prior
from . import amide_order as nh
from . import amide_orientation as axes
from . import amide_structures as inputs
from . import interface_resolution as ir
from . import mbp_partner as mb

BASE = free.BASE.with_name("2026-12-27-amide-orientation")
PROTOCOL = BASE.with_name(BASE.name + "-protocol.md")
MEASUREMENTS = BASE.with_name(BASE.name + "-measurements.json")
REFERENCES = Path(__file__).with_name("amide_orientation_references.json")
FITS = ("whole", "interior", "packed")


def credits():
    refs = json.loads(REFERENCES.read_text())
    for key in ("kabsch76", "kabsch78"):
        yield (
            refs[key],
            "scientific_criterion",
            dict(method="MolSysMT finite rotation check"),
        )
    for key, use in (
        ("abseher", "sensitivity to fitting nodes"),
        ("musselman", "reference domain and hinge control"),
        ("prompers", "alternative iRED approach, not implemented"),
        ("hamaneh", "limits on interpreting motion coupling"),
    ):
        yield refs[key], "scientific_background", dict(motivation=use)


def register():
    import ackredit

    with ackredit.scope("NH-R4 orientation controls"):
        for ref, role, context in credits():
            key = "doi:" + ref["doi"]
            ackredit.register_item(id=key, type="article", **ref)
            ackredit.track_item(key, roles=[role], context=context)


def verify_credits(archive):
    prior.verify_credits(archive, "prediction")
    attr = archive["attribution"]
    items = {item["id"]: item for item in attr["items"]}
    for ref, role, context in credits():
        key = "doi:" + ref["doi"]
        if any(items.get(key, {}).get(k) != v for k, v in ref.items()) or not any(
            u["item_id"] == key and u["roles"] == [role] and u["context"] == context
            for u in attr["uses"]
        ):
            raise ValueError("Missing orientation source " + key)


def hashes():
    return {
        p.name: mb.digest(p)
        for p in (PROTOCOL, REFERENCES, prior.PRED, free.DONOR, free.PANEL)
    }


def compare(rec, law, raw, *, detail=False):
    network = ir.network(rec.source, rec.ca, law)
    degree = (network.contact_weights > 0).sum(axis=1)
    np.testing.assert_array_equal(degree[rec.indices], raw["degree"])
    if degree.sum() != 2 * raw["edges"]:
        raise ValueError("Changed network")
    row = axes.measure(rec, network, axes.references(degree), detail=detail)
    row["degree"] = degree.tolist()
    np.testing.assert_allclose(
        row["fits"]["whole"]["variance"], raw["amplitude"], atol=ir.ATOL, rtol=1e-6
    )
    return row


def donor(directory):
    """Use exactly the 1UBQ geometry and calibration positions of NH-R1."""
    original = json.loads(free.DONOR.read_text())
    path = directory / "1UBQ.cif"
    if mb.digest(path) != original["sources"]["1UBQ"]:
        raise ValueError("Changed control coordinates")
    rec = inputs.prepare(
        path, chain="A", sequence=original["design"]["samples"]["1UBQ"]["sequence"]
    )
    if rec.mapping != original["mapping"]["1UBQ"]:
        raise ValueError("Changed donor map")
    return {
        law: compare(rec, law, original["results"][law]["calibration"])
        for law in nh.LAWS
    }


def protein(directory, code, case, entry):
    path = directory / (code + ".cif")
    if mb.digest(path) != case["cif"]:
        raise ValueError("Changed coordinates " + code)
    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    if msm.get(system, n_structures=True) != case["n_structures"]:
        raise ValueError("Incomplete structural ensemble")
    rows = []
    for i, old in enumerate(entry["structures"]):
        rec = inputs.prepare(
            system,
            chain="A",
            sequence=case["sequence"][: case["end"]],
            offset=case["begin"] - case["first"],
            first=case["first"],
            structure_index=i,
        )
        if i != old["structure_index"] or rec.mapping != entry["mapping"]:
            raise ValueError("Changed receptor map")
        detail = code == "2LZJ" and i in (8, 15)
        models = {
            law: compare(rec, law, old["models"][law], detail=detail) for law in nh.LAWS
        }
        rows.append(dict(structure_index=i, models=models))
    return rows


def generate(directory):
    import ackredit

    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("NH-R4 orientation", context=versions) as cap,
        enm.attribution(),
    ):
        synthetic = axes.controls()
        pred, _ = prior.read_frozen(prior.PRED)
        control = donor(directory)
        panel = {
            code: protein(directory, code, case, pred["predictions"][code])
            for code, case in free.panel().items()
        }
        record("NH-R4 finite rotations and structures", [f"molsysmt:{msm.__version__}"])
        free.register("prediction")
        register()
    archive = dict(
        inputs=hashes(),
        versions=versions,
        controls=synthetic,
        donor=control,
        panel=panel,
        attribution=cap.attribution.to_dict(),
    )
    verify_credits(archive)
    return archive


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", type=Path)
    args = parser.parse_args()
    print(
        json.dumps(generate(args.coordinates), separators=(",", ":"), allow_nan=False)
    )
