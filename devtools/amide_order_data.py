"""Partition BMRB tables before predicting amide order. No target fits here."""

import argparse
import csv
import json
from hashlib import sha256
from pathlib import Path

from pyunitwizard.record import QuantityRecord

from elastnetmt import pyunitwizard as puw

# PDB chain A, BMRB accession, backbone order list, temperature (K), pH.
SAMPLES = {
    "1UBQ": ("6470", "1", 300, 4.7),
    "1D6O": ("16925", "1", 298.15, 7.0),
    "2DG3": ("16931", "1", 298.15, 7.0),
    "3GAQ": ("25728", "2", 298, 7.3),
    "3G7X": ("25727", "1", 298, 7.3),
    "1HEL": ("18304", "1", 308.15, 4.7),
    "1HEW": ("18305", "1", 308.15, 4.7),
}
FAMILIES = {
    "fkbp": ("1D6O", "2DG3"),
    "hbp": ("3GAQ", "3G7X"),
    "hewl": ("1HEL", "1HEW"),
}
PRIMARY = ("fkbp", "hbp")
LIGANDS = {"2DG3": ("B", "RAP", 65), "3G7X": ("C", "HSM", 8), "1HEW": ("B", "NAG", 43)}
SOURCES = {
    "1UBQ": "056f98710cb2b36f633c45e41902a02eb446e82871da21ff2dd44f74a56ca0f6",
    "1D6O": "4c3926c550c7542d77ee59c6adb6468bdb6019a33b200c14e92fbf876129db41",
    "2DG3": "a5757f9612d8815bc5d06191809342f7111d0b3fdf857e719c233b3ac7c24569",
    "3GAQ": "9c56adc8bb892caeb48b7d2020e916bc1af18e272910c60bfdb4a4e0debfea11",
    "3G7X": "b03c98fbfa65af3c35bd6aea2cd0005dd6a9a6d5d94e32f9aa81d5d0e758af32",
    "1HEL": "20a77f2e2a08a09ec5598ded70d035224eb3a4552c8b7bb749efac31cf0c0de8",
    "1HEW": "4edeee2c1f751b1c538c100aac56c0bf0765d4655aaa7560d260e218405ed9b8",
}
PROTOCOL = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/2026-12-27-amide-order-protocol.md"
)
REFERENCES = Path(__file__).with_name("amide_order_references.json")


def fingerprint(obj):
    return sha256(json.dumps(obj, sort_keys=True, allow_nan=False).encode()).hexdigest()


def quantity(value, unit, field):
    return QuantityRecord.from_quantity(
        puw.quantity(value, unit), field="amide." + field, unit=unit
    ).to_dict()


def check_quantity(series, unit, field, expected):
    q = QuantityRecord.from_dict(series).to_quantity(field="amide." + field, unit=unit)
    if puw.get_value(q, to_unit=unit) != expected:
        raise ValueError("Changed " + field)


def select_tables(root):
    """Read relational metadata and split the selected raw strings by role."""
    by_id = {spec[0]: code for code, spec in SAMPLES.items()}

    def read(table):
        with (root / (table + ".csv")).open(newline="") as f:
            for row in csv.DictReader(f):
                code = by_id.get(row["Entry_ID"])
                if code:
                    yield code, row

    samples = {}
    for code, row in read("Order_parameter_list"):
        if row["ID"] != SAMPLES[code][1]:
            continue
        if code in samples:
            raise ValueError("Duplicate list")
        samples[code] = dict(
            entry=row["Entry_ID"],
            order_list=row["ID"],
            conditions=row["Sample_condition_list_ID"],
            entity="1",
            atom="N",
        )
    for code, row in read("Entity"):
        if row["ID"] == "1":
            seq = "".join(row["Polymer_seq_one_letter_code"].split())
            if (
                len(seq) != int(row["Number_of_monomers"])
                or "sequence" in samples[code]
            ):
                raise ValueError("Invalid entity sequence")
            samples[code]["sequence"] = seq
    for code, row in read("Sample_condition_variable"):
        sample = samples[code]
        field = row["Type"]
        if row["Sample_condition_list_ID"] != sample["conditions"] or field not in (
            "temperature",
            "pH",
        ):
            continue
        if field in sample:
            raise ValueError("Duplicate condition")
        if field == "temperature":
            if row["Val_units"] != "K":
                raise ValueError("Expected temperature in kelvin")
            sample[field] = quantity(float(row["Val"]), "kelvin", "temperature")
        else:
            if row["Val_units"] != "pH":
                raise ValueError("Expected pH")
            sample[field] = float(row["Val"])
    verify_samples(samples)
    observations = {code: [] for code in samples}
    for code, row in read("Order_param"):
        if (
            row["Order_parameter_list_ID"] != samples[code]["order_list"]
            or row["Entity_ID"] != "1"
            or row["Atom_ID"] != "N"
        ):
            continue
        if (
            row["Atom_isotope_number"] not in ("15", "")
            or row["Seq_ID"] != row["Comp_index_ID"]
        ):
            raise ValueError("Unexpected nitrogen or residue numbering")
        observations[code].append(
            [
                int(row["Seq_ID"]),
                row["Comp_ID"],
                row["Order_param_val"],
                row["Order_param_val_fit_err"],
            ]
        )
    for rows in observations.values():
        rows.sort()
        if not rows or len({r[0] for r in rows}) != len(rows):
            raise ValueError("Empty or duplicated NMR list")
    calibration = observations.pop("1UBQ")
    return dict(
        samples=samples,
        calibration=calibration,
        target_sha256=fingerprint(observations),
    ), observations


def verify_samples(samples):
    if set(samples) != set(SAMPLES):
        raise ValueError("Incomplete samples")
    for code, (entry, number, temp, ph) in SAMPLES.items():
        row = samples[code]
        if (
            row["entry"],
            row["order_list"],
            row["conditions"],
            row["entity"],
            row["atom"],
            row["pH"],
        ) != (entry, number, "2" if code == "3GAQ" else "1", "1", "N", ph):
            raise ValueError("Wrong sample, list or pH")
        check_quantity(row["temperature"], "kelvin", "temperature", temp)
    for free, bound in FAMILIES.values():
        if samples[free]["sequence"] != samples[bound]["sequence"]:
            raise ValueError("Unequal constructs")


def credit(stage):
    """Keep experimental labels out of the prediction capture."""
    import ackredit

    sources = json.loads(REFERENCES.read_text())

    def track(ref, role, context, kind="article"):
        key = "doi:" + ref["doi"]
        ackredit.register_item(id=key, type=kind, **ref)
        ackredit.track_item(key, roles=[role], context=context)

    with ackredit.scope("NH-R1 " + stage):
        if stage == "prediction":
            for code in SOURCES:
                ref = sources.get(
                    code,
                    {
                        "title": "Protein Data Bank entry " + code,
                        "doi": "10.2210/pdb" + code + "/pdb",
                    },
                )
                track(
                    ref,
                    "experimental_structures",
                    {"pdb": code},
                    "article" if code in sources else "dataset",
                )
            for key, method in [
                ("ming", "orientation from local rotations"),
                ("zhang", "inverse coordination baseline"),
            ]:
                track(
                    sources[key],
                    "scientific_background",
                    {"method": method, "implementation": "inspired by"},
                )
            track(sources["lipari"], "scientific_criterion", {"observable": "amide S2"})
            studies = {"ubiquitin": ["1UBQ"]}
        else:
            studies = FAMILIES
        for name, codes in studies.items():
            ids = [SAMPLES[c][0] for c in codes]
            track(sources[name], "experimental_data", {"bmrb": ids, "use": stage})
            for code in codes:
                entry, number, *_ = SAMPLES[code]
                track(
                    dict(
                        doi="10.13018/BMR" + entry,
                        title="Biological Magnetic Resonance Bank entry " + entry,
                    ),
                    "experimental_data",
                    {"atom": "N", "list": number, "use": stage},
                    "dataset",
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tables", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    design, targets = select_tables(args.tables)
    args.output.mkdir(exist_ok=True)
    for key, part in (("design", design), ("targets", targets)):
        (args.output / (key + ".json")).write_text(
            json.dumps(part, indent=2, allow_nan=False) + "\n"
        )
