"""NH-R3 prediction from coordinates, sample metadata and the NH-R1 calibration."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt._ackredit import record

from . import amide_order as nh
from . import amide_order_data as data
from . import amide_structures as inputs
from . import mbp_partner as mb

PANEL = Path(__file__).with_name("amide_free_inputs.json")
DONOR = data.PROTOCOL.with_name("2026-12-27-amide-order-predictions.json")
BASE = DONOR.with_name("2026-12-27-amide-free")
PROTOCOL = BASE.with_name(BASE.name + "-protocol.md")
PRIMARY = ("2JUO", "2LZJ", "2RQS", "9QUX")
SENSITIVITY = ("2L6B", "5MWW")


def panel():
    if (
        mb.digest(PANEL)
        != "075afce7aed4a478f60f276c3c7d2644b054528a613a94aca7b64c8aa8e38275"
    ):
        raise ValueError("Changed evaluation metadata")
    return json.loads(PANEL.read_text())


def calibration():
    """Use only the original calibration protein, with no new fit."""
    if (
        mb.digest(DONOR)
        != "2a00b7d4210ae7805149bea2f99a89c3cf00862e6e21022c24cd266d3f593381"
    ):
        raise ValueError("Changed NH-R1 calibration file")
    donor = json.loads(DONOR.read_text())
    mapping = donor["mapping"]["1UBQ"]
    labels = nh.observations(mapping, donor["design"]["calibration"])
    scales = {}
    for law in nh.LAWS:
        original = donor["results"][law]
        scale = nh.scale(original["calibration"], mapping["positions"], labels)
        if (
            scale != original["scale"]
            or scale["n"] != 63
            or scale["median_order"] != 0.851
        ):
            raise ValueError("Changed calibration scale")
        scales[law] = scale
    return scales


def orders(raw, scale):
    """Convert angular variance and inverse degree using the same donor median."""
    angular = np.asarray(raw["amplitude"], dtype=float)
    degree = np.asarray(raw["degree"])
    if (
        angular.ndim != 1
        or not len(angular)
        or degree.shape != angular.shape
        or not np.isfinite(angular).all()
        or np.any(angular <= 0)
        or degree.dtype.kind not in "iu"
        or np.any(degree < 1)
    ):
        raise ValueError("Invalid amide mobility or degree")
    log_median = np.log(scale["median_order"])
    return dict(
        anm=np.exp(log_median * (angular / scale["amplitude"])).tolist(),
        packing=np.exp(log_median * ((1.0 / degree) / scale["packing"])).tolist(),
    )


def predict(path, case, scales):
    """Preserve a common experimental site map across all deposited structures."""
    if mb.digest(path) != case["cif"]:
        raise ValueError("Changed coordinates " + path.name)
    system = msm.convert(str(path), to_form="molsysmt.MolSys")
    count = msm.get(system, n_structures=True)
    if count != case["n_structures"]:
        raise ValueError("Incomplete structural ensemble")
    structures = []
    mapping = None
    for i in range(count):
        rec = inputs.prepare(
            system,
            chain="A",
            sequence=case["sequence"][: case["end"]],
            offset=case["begin"] - case["first"],
            first=case["first"],
            structure_index=i,
        )
        if mapping is None:
            mapping = rec.mapping
        if mapping != rec.mapping:
            raise ValueError("Changed receptor positions within one deposit")
        models = {}
        for law, scale in scales.items():
            raw = nh.measure(rec, law)["isolated"]
            models[law] = dict(**raw, orders=orders(raw, scale))
        structures.append(dict(structure_index=i, models=models))
    return dict(mapping=mapping, structures=structures)


def credits(stage):
    """Register the sources used at each stage without mixing calibration and evaluation."""
    refs = json.loads(data.REFERENCES.read_text())
    if stage == "prediction":
        yield refs["lipari"], "scientific_criterion", {"observable": "amide S2"}
        for key, method in (
            ("ming", "local angular rotation"),
            ("zhang", "inverse degree"),
        ):
            yield (
                refs[key],
                "scientific_background",
                dict(method=method, implementation="inspired by"),
            )
        yield (
            refs["1UBQ"],
            "experimental_structures",
            dict(pdb="1UBQ", use="calibration"),
        )
        yield (
            refs["ubiquitin"],
            "experimental_data",
            dict(bmrb="6470", use="calibration"),
        )
        yield (
            dict(title="BMRB entry 6470", doi="10.13018/BMR6470", type="dataset"),
            "experimental_data",
            dict(bmrb="6470", use="calibration", list="1"),
        )
    for code, case in panel().items():
        if stage == "prediction":
            yield (
                dict(
                    title="Protein Data Bank entry " + code,
                    doi=f"10.2210/pdb{code}/pdb",
                    type="dataset",
                ),
                "experimental_structures",
                dict(pdb=code),
            )
            yield case["publication"], "experimental_structures", dict(pdb=code)
        elif stage == "evaluation":
            entry = case["entry"]
            context = dict(bmrb=entry, atom="N", entity="1", list="1", use="evaluation")
            yield case["publication"], "experimental_data", context
            yield (
                dict(
                    title="BMRB entry " + entry,
                    doi="10.13018/BMR" + entry,
                    type="dataset",
                ),
                "experimental_data",
                context,
            )
        else:
            raise ValueError("Unknown NH-R3 stage")


def register(stage):
    import ackredit

    with ackredit.scope("NH-R3 " + stage):
        for ref, role, context in credits(stage):
            key = "doi:" + ref["doi"]
            item = {"type": "article", **ref}
            ackredit.register_item(id=key, **item)
            ackredit.track_item(key, roles=[role], context=context)


def generate(directory):
    import ackredit

    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    cases = panel()
    scales = calibration()
    with (
        ackredit.capture("NH-R3 prediction", context=versions) as cap,
        enm.attribution(),
    ):
        predictions = {
            code: predict(directory / (code + ".cif"), case, scales)
            for code, case in cases.items()
        }
        record("NH-R3 molecular preparation", [f"molsysmt:{msm.__version__}"])
        register("prediction")
    return dict(
        inputs={p.name: mb.digest(p) for p in (PANEL, DONOR, PROTOCOL)},
        preparation_sha256=mb.digest(Path(inputs.__file__)),
        versions=versions,
        primary=PRIMARY,
        sensitivity=SENSITIVITY,
        chain="A",
        pbc=False,
        n_modes="all",
        cutoffs={
            law: data.quantity(inputs.ir.RADII[law], "angstrom", law) for law in nh.LAWS
        },
        scales=scales,
        predictions=predictions,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates", type=Path)
    args = parser.parse_args()
    print(json.dumps(generate(args.coordinates), indent=2, allow_nan=False))
