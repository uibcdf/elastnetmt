"""Evaluate the prose and caption readings of the PDZ3 four-site scan."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import pdz3_partner_check as pdz

BASELINE = (
    Path(__file__).parents[1] / "devguide/validation/2026-12-31-anchored-pdz3.json"
)
# Only the first position is distinguished in the normalized determinant.
TRIADS = {
    "caption": (320, 330, 372),
    "anchor_only": (330, 320, 372),
    "site_only": (322, 330, 372),
    "text": (330, 322, 372),
}
TRANSITIONS = (
    ("5HEB", "5HED"),
    ("5HEB", "5HEY"),
    ("5HEB", "5HF1"),
    ("5HFC", "5HFF"),
    ("5HEB", "5HFB"),
)
TARGET = 332
POSITIONS = range(300, 416)


def _profile(path, reference):
    digest = sha256(path.read_bytes()).hexdigest()
    if digest != reference["sha256"]:
        raise ValueError(f"Different deposited input for {path.stem}")
    source = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    receptor, peptide, skipped = pdz._selections(source)
    if (
        skipped != reference["skipped_atom_indices"]
        or len(peptide) != reference["peptide_nodes"]
    ):
        raise ValueError(f"Different alternate or peptide selection for {path.stem}")
    groups = msm.get(source, element="atom", selection=receptor, group_id=True)
    ids = [int(i) for i in groups]
    if len(set(ids)) != len(ids) or len(ids) != reference["receptor_nodes"]:
        raise ValueError(f"Different or ambiguous receptor for {path.stem}")
    selected = np.union1d(receptor, peptide)
    full = enm.GaussianNetworkModel(
        source,
        selection=f"atom_index in {selected.tolist()}",
        cutoff=f"{pdz._CUTOFF} angstrom",
        spring=enm.MultiscaleSpring((f"{pdz._DECAY} angstrom",), (1.0,), exponent=1.0),
        pbc=False,
    )
    np.testing.assert_array_equal(full.atom_indices, selected)
    axis = np.searchsorted(selected, receptor)
    reduced = full.reduce(axis, environment_motion="relaxed")
    np.testing.assert_array_equal(reduced.atom_indices, receptor)
    relative = reduced.get_relative_fluctuations()
    np.testing.assert_allclose(
        relative, full.get_relative_fluctuations(nodes=axis), atol=pdz._ATOL, rtol=0
    )
    readings = {}
    for name, triad in TRIADS.items():
        fixed = [ids.index(i) for i in triad]
        sites = [i for i in POSITIONS if i in ids and i not in triad]
        chi = [pdz._decoupling(relative, [*fixed, ids.index(i)]) for i in sites]
        original = [*fixed, ids.index(TARGET)]
        value = enm.anchored_fluctuations(reduced, original).normalized_determinant
        control = pdz._minor_check(source, full, axis[original])
        np.testing.assert_allclose(
            [value, control], chi[sites.index(TARGET)], atol=pdz._ATOL, rtol=0
        )
        if name == "caption":
            np.testing.assert_allclose(value, reference["chi"], rtol=0, atol=pdz._ATOL)
        readings[name] = dict(
            sites=sites,
            chi=chi,
            target=value,
            minor_abs_error=abs(value - control),
            target_atom_indices=receptor[original].tolist(),
        )
    return dict(
        sha256=digest,
        receptor_group_ids=ids,
        receptor_atom_indices=receptor.tolist(),
        profiles=readings,
    )


def contrast(first, second):
    """Use common mediator positions and preserve signed endpoint order."""

    def pairs(row):
        values = dict(zip(row["sites"], row["chi"], strict=True))
        if len(values) != len(row["sites"]) or TARGET not in values:
            raise ValueError("Expected unique sites including 332")
        return values

    a, b = pairs(first), pairs(second)
    sites = sorted(a.keys() & b.keys())
    delta = np.array([b[i] - a[i] for i in sites])
    pos = sites.index(TARGET)
    return dict(
        shared=len(sites),
        first_only=sorted(a.keys() - b.keys()),
        second_only=sorted(b.keys() - a.keys()),
        target_delta=float(delta[pos]),
        absolute_peak_site=sites[int(np.argmax(np.abs(delta)))],
        target_absolute_rank=1 + int(np.count_nonzero(np.abs(delta) > abs(delta[pos]))),
    )


def run(folder):
    """Return four fixed readings and all five plotted transitions."""
    baseline = json.loads(BASELINE.read_text())
    with ackredit.capture("PDZ3 anchored four-site scans") as cap, enm.attribution():
        rows = {
            code: _profile(folder / f"{code}.pdb", baseline["results"][code])
            for code in sorted({code for pair in TRANSITIONS for code in pair})
        }
        doi, title, authors, year, role = pdz._ARTICLES[1]
        ackredit.register_item(
            id=f"doi:{doi}",
            type="article",
            title=title,
            authors=authors,
            year=year,
            doi=doi,
        )
        ackredit.track_item(f"doi:{doi}", roles=[role])
    contrasts = {
        f"{a}-{b}": {
            key: contrast(rows[a]["profiles"][key], rows[b]["profiles"][key])
            for key in TRIADS
        }
        for a, b in TRANSITIONS
    }
    return dict(
        settings_sha256=sha256(BASELINE.read_bytes()).hexdigest(),
        triads_anchor_first=TRIADS,
        target=TARGET,
        mediator_interval=[POSITIONS.start, POSITIONS.stop - 1],
        direction="second minus first",
        results=rows,
        contrasts=contrasts,
        attribution=cap.attribution.to_dict(),
        versions={m.__name__: m.__version__ for m in (enm, msm, np, ackredit)},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(run(parser.parse_args().directory), indent=2, allow_nan=False))
