"""Compare receptor contact models at fixed PDZ3–T-2F geometry."""

import argparse
import json
from hashlib import file_digest
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import pdz3_partner_check as reference
from elastnetmt import pyunitwizard as puw

_HEAVY = 'group_type == "amino acid" and chain_id == "A" and atom_type != "H" and atom_type != "D"'
_BACKBONE = 'atom_name in ["N", "CA", "C", "O"]'
_BASELINE = (
    Path(__file__).resolve().parents[1]
    / "devguide/validation/2026-12-26-pdz3-partners.json"
)
_ATOL = reference._ATOL


def _load(directory, baseline, codes=reference._T2F):
    systems, receptors, peptides, maps = {}, {}, {}, {}
    for code in codes:
        path = directory / f"{code}.pdb"
        with path.open("rb") as stream:
            digest = file_digest(stream, "sha256").hexdigest()
        if digest != baseline["results"][code]["sha256"]:
            raise ValueError(f"PDZ3 input hash changed for {code}")
        source = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
        heavy, peptide, skipped = reference._selections(source, _HEAVY)
        ca = np.intersect1d(heavy, msm.select(source, selection=reference._RECEPTOR))
        systems[code] = source
        receptors[code] = reference._node_map(source, ca)
        peptides[code] = reference._node_map(source, peptide)
        maps[code] = {
            "sha256": digest,
            "skipped_atom_indices": skipped,
            "observed": [ca.tolist(), peptide.tolist()],
        }
    common_ca = reference._common_selection(receptors)
    common_peptide = reference._common_selection(peptides)
    for code, row in maps.items():
        row["shared"] = [
            list(map(int, common_ca[code])),
            list(map(int, common_peptide[code])),
        ]
    return systems, maps


def _replay(systems, maps, baseline):
    errors = []
    for name, key in (("observed", "results"), ("shared", "t2f_common_nodes")):
        for code, source in systems.items():
            result = reference._compare(code, source, *maps[code][name])
            for field in ("R_330_372", "R_330_372_without_peptide"):
                errors.append(abs(result[field] - baseline[key][code][field]))
    if max(errors) > _ATOL:
        raise ValueError("Exponential GNM failed the archived pair control")
    return max(errors)


def _receptor(source, nodes, spring=None):
    model = enm.GaussianNetworkModel(
        source,
        selection=f"atom_index in {nodes}",
        pbc=False,
        cutoff="7.8 angstrom" if spring is None else "all",
        spring=1.0 if spring is None else spring,
    )
    np.testing.assert_array_equal(model.atom_indices, nodes)
    return model


def _models(source, nodes, skipped):
    """Vary receptor edges only. Match the count total to its binary graph."""
    atoms = _HEAVY
    if skipped:
        atoms += f" and atom_index not in {skipped}"
    yield "ca", _receptor(source, nodes)
    for name, threshold, selection in (
        ("heavy", "4.5 angstrom", atoms),
        ("wide", "5 angstrom", atoms),
        ("backbone", "4.5 angstrom", f"({atoms}) and ({_BACKBONE})"),
    ):
        options = dict(cutoff=threshold, selection=selection)
        binary = _receptor(
            source, nodes, enm.AtomicContactSpring(**options, weighting="binary")
        )
        yield f"{name}_binary", binary
        counts = _receptor(source, nodes, enm.AtomicContactSpring(**options))
        np.testing.assert_array_equal(counts.contacts, binary.contacts)
        yield f"{name}_count", counts
        total = np.trace(binary.get_force_constant_matrix())
        factor = float(total / np.trace(counts.get_force_constant_matrix()))
        matched = _receptor(
            source, nodes, enm.AtomicContactSpring(**options, scale=factor)
        )
        np.testing.assert_allclose(
            np.trace(matched.get_force_constant_matrix()), total, rtol=1e-12
        )
        yield f"{name}_matched", matched


def _with_partner(source, receptor, peptide):
    """Copy receptor springs exactly. Add identical unit contacts for the peptide."""
    isolated = receptor.get_force_constant_matrix()
    nodes = receptor.atom_indices
    position = np.full(msm.get(source, n_atoms=True), -1, dtype=int)
    position[nodes] = np.arange(len(nodes))

    def coupled(distances, pairs):
        i, j = position[pairs].T
        internal = (i >= 0) & (j >= 0)
        weights = (puw.get_value(distances, to_unit="angstrom") <= 7.8).astype(float)
        weights[internal] = -isolated[i[internal], j[internal]]
        return weights

    all_atoms = np.union1d(nodes, peptide)
    full = enm.GaussianNetworkModel(
        source,
        selection=f"atom_index in {all_atoms.tolist()}",
        cutoff="all",
        spring=coupled,
        pbc=False,
    )
    np.testing.assert_array_equal(full.atom_indices, all_atoms)
    axis = np.flatnonzero(position[full.atom_indices] >= 0)
    np.testing.assert_array_equal(full.atom_indices[axis], nodes)
    retained = full.reduce(axis, environment_motion="relaxed")
    np.testing.assert_array_equal(retained.atom_indices, nodes)
    response = retained.get_relative_fluctuations()
    projected = full.get_relative_fluctuations(nodes=axis)
    np.testing.assert_allclose(response, projected, atol=_ATOL, rtol=0)
    return response, float(np.max(np.abs(response - projected))), retained


def _compare(source, mapping, name, *, operators=None):
    nodes, peptide = mapping[name]
    ids = list(
        map(int, msm.get(source, element="atom", selection=nodes, group_id=True))
    )
    pair = (ids.index(330), ids.index(372))
    results = {}
    for law, model in _models(source, nodes, mapping["skipped_atom_indices"]):
        if law == "ca":
            ca = model.contacts
        contacts = model.contacts
        row = {
            "edges": int(np.count_nonzero(np.triu(contacts, 1))),
            "gained": int(np.count_nonzero(np.triu(contacts & ~ca, 1))),
            "lost": int(np.count_nonzero(np.triu(ca & ~contacts, 1))),
            "total_stiffness": float(np.trace(model.get_force_constant_matrix()) / 2),
            "scale": model.spring_parameters.get("scale", 1.0),
        }
        results[law] = row
        try:
            bare = model.get_relative_fluctuations()
            bound, error, retained = _with_partner(source, model, peptide)
        except enm.DegenerateNetworkError:
            row["unresolved"] = "disconnected network"
            continue
        if np.max(bound - bare) > _ATOL:
            raise ValueError(f"Unexpected pair variance increase for {law}")
        if operators is not None:
            operators[law] = {
                "B": model.get_force_constant_matrix(),
                "C": retained.get_force_constant_matrix(),
            }
        row.update(
            B=float(bare[pair]),
            C=float(bound[pair]),
            change=float(bound[pair] - bare[pair]),
            reduction_error=error,
        )
    return results


def _difference(rows, law, field):
    wt, first, second, double = (rows[code][law][field] for code in reference._T2F)
    return double - first - second + wt


def _cycles(rows):
    cycles = {}
    for law in rows[reference._T2F[0]]:
        if any("unresolved" in row[law] for row in rows.values()):
            cycles[law] = None
            continue
        cycles[law] = {
            field: _difference(rows, law, field) for field in ("B", "C", "change")
        }
    return cycles


def _label_control(source, mapping):
    """Change only a group name. Keep the original atoms even for the new label."""
    nodes, _ = mapping["shared"]
    ids = list(
        map(int, msm.get(source, element="atom", selection=nodes, group_id=True))
    )
    group = msm.get(
        source, element="atom", selection=[nodes[ids.index(330)]], group_index=True
    )
    changed = msm.copy(source)
    msm.set(changed, element="group", selection=group, group_name="THR")
    np.testing.assert_array_equal(
        msm.get(changed, element="group", selection=group, group_name=True), ["THR"]
    )
    for law in (None, enm.AtomicContactSpring(cutoff="4.5 angstrom", selection=_HEAVY)):
        old = _receptor(source, nodes, law)
        new = _receptor(changed, nodes, law)
        np.testing.assert_array_equal(
            old.get_force_constant_matrix(), new.get_force_constant_matrix()
        )
        np.testing.assert_allclose(
            old.get_relative_fluctuations(),
            new.get_relative_fluctuations(),
            rtol=0,
            atol=_ATOL,
        )


def _generated_screen(model, atoms):
    """Assess moved or generated heavy atoms on the complete fixed template."""
    screen = msm.structure.get_steric_overlaps(
        model,
        selection=atoms,
        selection_2="all",
        exclude_bonded_within=3,
        overlap_threshold="0.04 nm",
        pbc=False,
    )
    return {
        k: screen[k]
        for k in (
            "n_pairs_evaluated",
            "n_pairs_unassessed",
            "n_overlaps",
            "length_unit",
            "max_overlap_nm",
            "overlap_threshold_nm",
            "exclude_bonded_within",
        )
    }


def _mapped_mutation(original, keep, edits, required_axes):
    """Construct a mutation and preserve the required original atom axes."""
    result = msm.build.mutate(original, mutations=edits, return_report=True)
    model, report = result["molecular_system"], result["report"]
    receipt = {
        key: report[key] for key in ("status", "unassessed", "dropped_attributes")
    }
    if report["unassessed"] or report["status"] == "incomplete":
        return None, receipt
    link = np.asarray(report["source_to_output_atom_indices"])
    retained = link >= 0
    before, after = (
        puw.get_value(msm.get(m, element="atom", coordinates=True), to_unit="nm")[0]
        for m in (original, model)
    )
    np.testing.assert_allclose(
        before[retained], after[link[retained]], atol=1e-10, rtol=0
    )
    generated = report["generated_output_atom_indices"]
    receipt.update(removed=keep[~retained].tolist(), generated=generated.tolist())
    axes = []
    for atoms in required_axes:
        positions = np.searchsorted(keep, atoms)
        np.testing.assert_array_equal(keep[positions], atoms)
        if not retained[positions].all():
            raise ValueError("Lost a backbone or peptide node during preparation")
        axes.append(link[positions].tolist())
    receipt["shared"] = axes
    return model, receipt


def _mutate(original, keep, edits, required_axes):
    """Construct and screen a mapped mutation at its first prepared pose."""
    model, receipt = _mapped_mutation(original, keep, edits, required_axes)
    if model is not None and receipt["generated"]:
        screen = receipt["steric_screen"] = _generated_screen(
            model, receipt["generated"]
        )
        if screen["n_pairs_unassessed"] or screen["n_overlaps"]:
            receipt.pop("shared")
            return None, receipt
    return model, receipt


def _prepare(source, mapping, template, code):
    """Build one of the deposited identities on a fixed experimental backbone."""
    keep = np.setdiff1d(
        msm.select(source, selection=f"({_HEAVY}) or ({reference._PEPTIDE})"),
        mapping["skipped_atom_indices"],
    )
    original = msm.extract(source, selection=keep)
    residues, groups = msm.get(
        original,
        element="atom",
        selection=reference._RECEPTOR,
        group_id=True,
        group_index=True,
    )
    group = dict(zip(map(int, residues), map(int, groups), strict=True))
    edits = {
        group[number]: reference._PANEL[code][i]
        for i, number in enumerate((330, 372))
        if reference._PANEL[code][i] != reference._PANEL[template][i]
    }
    model, receipt = _mutate(original, keep, edits, mapping["shared"])
    if model is None:
        return None, receipt
    axes = receipt["shared"]
    labels, names = msm.get(
        model, element="atom", selection=axes[0], group_id=True, group_name=True
    )
    by_id = dict(zip(map(int, labels), names, strict=True))
    if (by_id[330], by_id[372]) != reference._PANEL[code][:2]:
        raise ValueError("Unexpected prepared residue identity")
    return model, receipt


def _common_backbone(systems, maps):
    """Keep failed preparations visible and compare only complete quartets."""
    _, attempt = _prepare(systems["5HED"], maps["5HED"], "5HED", "5HFF")
    template = "5HF1"
    rows, receipts, operators = {}, {}, {}
    for code in reference._T2F:
        model, receipt = _prepare(systems[template], maps[template], template, code)
        receipts[code] = receipt
        if model is not None:
            mapping = {"shared": receipt["shared"], "skipped_atom_indices": []}
            operators[code] = {}
            rows[code] = _compare(model, mapping, "shared", operators=operators[code])
    cycles = _cycles(rows) if len(rows) == len(reference._T2F) else None
    residuals = {}
    if cycles is not None:
        for key in ("ca", "backbone_binary", "backbone_count", "backbone_matched"):
            if cycles[key] is not None:
                np.testing.assert_allclose(
                    list(cycles[key].values()), 0, atol=_ATOL, rtol=0
                )
        # On the fixed backbone all four operators use the same ordered axis.
        for law, cycle in cycles.items():
            if cycle is None:
                continue
            residuals[law] = {
                field: float(np.abs(_difference(operators, law, field)).max())
                for field in ("B", "C")
            }
    return {
        "initial_5HED_double_attempt": attempt,
        "template": template,
        "variant_labels_only": {
            code: list(reference._PANEL[code][:2]) for code in reference._T2F
        },
        "preparation": receipts,
        "results": rows,
        "maximum_absolute_stiffness_cycle": residuals,
        "double_minus_singles_plus_wt": cycles,
    }


def run(directory):
    """Replay deposited structures, then compare all four cells on each node set."""
    import ackredit

    baseline = json.loads(_BASELINE.read_text())
    with ackredit.capture("PDZ3 contact sensitivity") as capture, enm.attribution():
        systems, maps = _load(directory, baseline)
        replay_error = _replay(systems, maps, baseline)
        _label_control(systems["5HED"], maps["5HED"])
        records, cycles = {}, {}
        for name in ("shared", "observed"):
            rows = {
                code: _compare(source, maps[code], name)
                for code, source in systems.items()
            }
            records[name] = rows
            cycles[name] = _cycles(rows)
        common_backbone = _common_backbone(systems, maps)
        if "5HF1" in common_backbone["results"]:
            for law, cell in common_backbone["results"]["5HF1"].items():
                if "unresolved" in cell:
                    continue
                for key in ("B", "C"):
                    np.testing.assert_allclose(
                        cell[key],
                        records["shared"]["5HF1"][law][key],
                        atol=_ATOL,
                        rtol=0,
                    )
        for doi, title, authors, year, role in reference._ARTICLES[:2]:
            ackredit.register_item(
                id=f"doi:{doi}",
                type="article",
                title=title,
                doi=doi,
                authors=authors,
                year=year,
            )
            ackredit.track_item(
                f"doi:{doi}", roles=[role], context={"panel": "PDZ3 T-2F"}
            )
    return {
        "baseline": _BASELINE.name,
        "baseline_max_error": replay_error,
        "label_control": "5HED Gly330 relabelled Thr, CA and heavy count invariant",
        "structure_index": 0,
        "alternate_locations": "blank or A",
        "pbc": False,
        "n_modes": "all",
        "absolute_tolerance": _ATOL,
        "measurement": "R(330,372) in reduced GNM units, change = C - B",
        "cutoffs": {
            "unit": "angstrom",
            "ca": 7.8,
            "peptide": 7.8,
            "heavy": 4.5,
            "wide": 5.0,
            "backbone": 4.5,
        },
        "receptor_atoms": _HEAVY,
        "backbone": _BACKBONE,
        "peptide": reference._PEPTIDE,
        "node_maps_receptor_then_peptide": maps,
        "versions": {
            "elastnetmt": enm.__version__,
            "molsysmt": msm.__version__,
            "numpy": np.__version__,
            "ackredit": ackredit.__version__,
        },
        "double_minus_singles_plus_wt": cycles,
        "results": records,
        "common_backbone": common_backbone,
        "attribution": capture.attribution.to_dict(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", type=Path, help="Directory with the four original T-2F PDBs"
    )
    print(json.dumps(run(parser.parse_args().directory), indent=2, allow_nan=False))
