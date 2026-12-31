"""Verify NH-R7 site records and reproduce the comparison without coordinates."""

import argparse
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path
from statistics import fmean

import numpy as np
from pyunitwizard.record import QuantityRecord

from elastnetmt import pyunitwizard as puw

from . import amide_direction as direction
from . import amide_direction_score as prior
from . import amide_free as free
from . import amide_modal_study as study

METRICS = ("rms", "peak", "gap", "terminal", "internal")


def angstrom(label, records, key):
    q = QuantityRecord.from_dict(records[key]).to_quantity(
        field=f"amide.{label}.{key}", unit="angstrom"
    )
    return np.asarray(puw.get_value(q, to_unit="angstrom"))


def combine(directory):
    """Keep one copy of identical settings and Ackredit snapshots."""
    common = None
    panel = {}
    for code in free.panel():
        batch = json.loads((directory / (code + ".json")).read_text())
        one = batch.pop("panel")
        if set(one) != {code} or (common is not None and batch != common):
            raise ValueError("Inconsistent NH-R7 batch " + code)
        common = batch
        panel.update(one)
    return dict(common, panel=panel)


def read():
    return json.loads(gzip.decompress(study.ARCHIVE.read_bytes()))


def validate(archive):
    if (
        archive["inputs"] != study.inputs()
        or archive["panel"].keys() != free.panel().keys()
        or archive["signs"] != list(study.SIGNS)
        or archive["designs"] != list(study.DESIGNS)
    ):
        raise ValueError("Changed NH-R7 inputs or axes")
    np.testing.assert_allclose(
        angstrom("modal", archive, "grid"), study.GRID, rtol=0, atol=1e-12
    )
    prior.verify_credits(archive)
    methods = {
        u["used_by"]
        for u in archive["attribution"]["uses"]
        if u["item_id"] == "doi:10.1016/S0006-3495(01)76033-X"
        and u["roles"] == ["scientific_criterion"]
    }
    if not {"solve", "sample_modes"} <= methods:
        raise ValueError("Missing ANM solve or sampling attribution")


def arrays(label, entry, n_nodes, n_sites, lowest):
    values = np.asarray(entry["eigenvalues"])
    blocks = study.window(values)
    if len(values) != len(blocks) + 1 or blocks.tolist() != entry["blocks"]:
        raise ValueError("Incomplete modal block")
    np.testing.assert_allclose(values[0], lowest, atol=1e-10, rtol=1e-8)
    expected = np.stack(
        [np.abs(study.coefficients(values[0] / v)) for v in values[:-1]]
    )
    rms, peak = (angstrom(label, entry, k) for k in ("rms", "peak"))
    gap = prior.degrees(label, entry, "gap")
    if (
        rms.shape != expected.shape
        or peak.shape != expected.shape
        or gap.shape != (*expected.shape, n_sites)
        or not np.all((0 <= gap) & (gap <= 180))
    ):
        raise ValueError("Invalid NH-R7 angles or dimensions")
    tol = study.ir.ATOL
    np.testing.assert_allclose(rms, expected, rtol=0, atol=tol)
    if not np.all((peak >= rms - tol) & (peak <= np.sqrt(n_nodes) * rms + tol)):
        raise ValueError("Inconsistent peak displacement")
    # Each mode has one peak/RMS ratio across signs, designs and amplitudes.
    np.testing.assert_allclose(
        peak, expected * peak[:, 0, -1, 1, None, None, None], atol=tol, rtol=0
    )
    np.testing.assert_allclose(gap[0, 0], gap[0, 1], atol=direction.ATOL, rtol=0)
    return rms, peak, gap


def rows(code, protein, mapping, references):
    positions = protein["positions"]
    entries = protein["structures"]
    if (
        positions != mapping["positions"]
        or len(entries) != len(references)
        or len(entries) != free.panel()[code]["n_structures"]
    ):
        raise ValueError("Changed NH-R7 sites or structures")
    n = len(mapping["ca"])
    sites = np.asarray(positions) - 1 - mapping["offset"]
    terminal = (sites < 5) | (sites >= n - 5)
    if not terminal.any() or terminal.all():
        raise ValueError("Empty NH-R7 stratum")
    for i, (entry, ref) in enumerate(zip(entries, references, strict=True)):
        if i != entry["structure_index"] or i != ref["structure_index"]:
            raise ValueError("Changed NH-R7 structure index")
        rms, peak, gap = arrays(
            f"modal.{code}.{i}", entry, n, len(sites), ref["models"]["anm12"]["lowest"]
        )
        for k, j, a in np.ndindex(gap.shape[:3]):
            g = gap[k, j, a]
            sign, site = np.unravel_index(g.argmax(), g.shape)
            yield dict(
                code=code,
                role="primary" if code in free.PRIMARY else "sensitivity",
                structure_index=i,
                mode=k,
                block=entry["blocks"][k],
                eigenvalue=entry["eigenvalues"][k],
                design=study.DESIGNS[j],
                length_unit="angstrom",
                amplitude=study.GRID[a],
                rms=float(rms[k, j, a].mean()),
                peak=float(peak[k, j, a].max()),
                angle_unit="degree",
                gap=float(g.mean()),
                terminal=float(g[:, terminal].mean()),
                internal=float(g[:, ~terminal].mean()),
                max_gap=float(g.max()),
                max_position=positions[site],
                max_sign=study.SIGNS[sign],
            )


def summarize(archive):
    validate(archive)
    maps = direction.mappings()
    ref = json.loads(study.axes.MEASUREMENTS.read_text())["panel"]
    table = [
        r
        for code, protein in archive["panel"].items()
        for r in rows(code, protein, maps[code], ref[code])
    ]
    # A tied window can have more modes in one structure than in another.
    groups = defaultdict(list)
    for row in table:
        if row["role"] == "primary":
            groups[
                row["design"], row["amplitude"], row["code"], row["structure_index"]
            ].append(row)
    cases = free.panel()
    primary = []
    for design in study.DESIGNS:
        for amplitude in study.GRID:
            proteins = []
            for code in free.PRIMARY:
                structures = [
                    groups[design, amplitude, code, i]
                    for i in range(cases[code]["n_structures"])
                ]
                proteins.append(
                    {
                        k: fmean(fmean(r[k] for r in modes) for modes in structures)
                        for k in METRICS
                    }
                )
            primary.append(
                dict(
                    design=design,
                    amplitude=amplitude,
                    **{k: fmean(p[k] for p in proteins) for k in METRICS},
                    max_gap=max(
                        r["max_gap"]
                        for r in table
                        if r["role"] == "primary"
                        and r["design"] == design
                        and r["amplitude"] == amplitude
                    ),
                )
            )
    return table, primary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    output = parser.add_mutually_exclusive_group()
    output.add_argument(
        "--combine", type=Path, help="Directory of six CODE.json batches"
    )
    output.add_argument("--table", action="store_true")
    output.add_argument("--bibtex", action="store_true")
    args = parser.parse_args()
    archive = combine(args.combine) if args.combine else read()
    table, primary = summarize(archive)
    if args.combine:
        raw = json.dumps(archive, separators=(",", ":"), allow_nan=False).encode()
        sys.stdout.buffer.write(gzip.compress(raw, mtime=0))
    elif args.table:
        writer = csv.DictWriter(
            sys.stdout, fieldnames=list(table[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(table)
    elif args.bibtex:
        print(prior.bibliography(archive).strip())
    else:
        print(
            json.dumps(
                dict(angle_unit="degree", length_unit="angstrom", primary=primary),
                indent=2,
                allow_nan=False,
            )
        )
