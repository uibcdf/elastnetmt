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
    readings, scans = {}, {}
    for name, triad in TRIADS.items():
        fixed = [ids.index(i) for i in triad]
        sites = [i for i in POSITIONS if i in ids and i not in triad]
        chi = [pdz._decoupling(relative, [*fixed, ids.index(i)]) for i in sites]
        scans[name] = enm.scan_anchored_fluctuations(
            reduced, fixed, other_nodes=[ids.index(i) for i in sites]
        )
        scan = scans[name]
        np.testing.assert_array_equal(scan.fixed_atoms, receptor[fixed])
        np.testing.assert_array_equal(
            scan.mediator_atoms, receptor[[ids.index(i) for i in sites]]
        )
        np.testing.assert_allclose(
            scan.normalized_determinant, chi, rtol=0, atol=pdz._ATOL
        )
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
    return scans, dict(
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


def _verify_scans(profiles, rows, contrasts):
    path = BASELINE.with_name("2026-12-31-pdz3-quartets.json")
    previous = json.loads(path.read_text())
    by_residue = {}
    errors, changes, pairs = [], [], {}
    for code, row in rows.items():
        original = previous["results"][code]
        for axis in ("receptor_atom_indices", "receptor_group_ids"):
            if row[axis] != original[axis]:
                raise ValueError("Different original atom mapping")
        by_residue[code] = dict(
            zip(row["receptor_group_ids"], row["receptor_atom_indices"], strict=True)
        )
        for name, scan in profiles[code].items():
            old = previous["results"][code]["profiles"][name]
            if row["profiles"][name]["sites"] != old["sites"]:
                raise ValueError("Changed mediator selection")
            errors.extend(abs(scan.normalized_determinant - old["chi"]))
    for a, b in TRANSITIONS:
        key = f"{a}-{b}"
        pairs[key] = {}
        mapping = {
            x: by_residue[b][k] for k, x in by_residue[a].items() if k in by_residue[b]
        }
        for name in TRIADS:
            joined = enm.compare_anchored_scans(
                profiles[a][name], profiles[b][name], atom_map=mapping
            )
            expected = contrasts[key][name]
            if joined["shared"] != expected["shared"]:
                raise ValueError("Different mediator coverage")
            measured = {r["reference_atom"]: r for r in joined["rows"]}
            first, second = [previous["results"][c]["profiles"][name] for c in (a, b)]
            for site, x, y in zip(
                first["sites"], first["chi"], second["chi"], strict=True
            ):
                check = measured[by_residue[a][site]]
                assert check["variant_atom"] == by_residue[b][site]
                changes.append(abs(check["delta"] - (y - x)))
            reporter = measured[by_residue[a][TARGET]]
            assert reporter["absolute_rank"] == expected["target_absolute_rank"]
            assert (
                measured[by_residue[a][expected["absolute_peak_site"]]]["absolute_rank"]
                == 1
            )
            pairs[key][name] = dict(
                shared=joined["shared"],
                target=reporter,
                absolute_peak_site=expected["absolute_peak_site"],
            )
    if max(errors + changes) > pdz._ATOL:
        raise ValueError("Anchored results drifted from the independent control")
    return dict(
        baseline_sha256=sha256(path.read_bytes()).hexdigest(),
        n_determinants=len(errors),
        n_differences=len(changes),
        maximum_determinant_error=float(max(errors)),
        maximum_delta_error=float(max(changes)),
        contrasts=pairs,
    )


def run(folder, *, check_scans=False):
    """Return four fixed readings and all five plotted transitions."""
    baseline = json.loads(BASELINE.read_text())
    with ackredit.capture("PDZ3 anchored four-site scans") as cap, enm.attribution():
        results = {
            code: _profile(folder / f"{code}.pdb", baseline["results"][code])
            for code in sorted({code for pair in TRANSITIONS for code in pair})
        }
        scans = {code: data[0] for code, data in results.items()}
        rows = {code: data[1] for code, data in results.items()}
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
    if check_scans:
        return dict(
            **_verify_scans(scans, rows, contrasts),
            attribution=cap.attribution.to_dict(),
        )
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
    parser.add_argument("--check-scans", action="store_true")
    args = parser.parse_args()
    print(
        json.dumps(
            run(args.directory, check_scans=args.check_scans), indent=2, allow_nan=False
        )
    )
