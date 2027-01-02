"""Bound reciprocal peptide preparations by an independent geometric screen."""

import argparse
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import pdz3_peptide_edit as prior
from elastnetmt import pyunitwizard as puw

MAX_ATTEMPTS = 32


def _coords(system):
    return puw.get_value(msm.get(system, coordinates=True)[0], to_unit="nm")


def _clean(screen):
    return screen["n_pairs_evaluated"] > 0 and not (
        screen["n_pairs_unassessed"] or screen["n_overlaps"]
    )


def _contest(source, mapping, code):
    contacts, ref = prior.contacts, prior.PRIOR
    keep = np.setdiff1d(
        msm.select(source, selection=f"({contacts._HEAVY}) or ({ref._PEPTIDE})"),
        mapping["skipped_atom_indices"],
    )
    original = msm.extract(source, selection=keep)
    backbone = np.intersect1d(
        mapping["observed"][1], msm.select(source, selection=contacts._BACKBONE)
    )
    receptor = np.intersect1d(keep, msm.select(source, selection=contacts._HEAVY))
    ca = mapping["shared"][0]
    site = f'({ref._PEPTIDE}) and group_id=="7"'
    g, n = msm.get(original, selection=site, group_index=True, group_name=True)
    [group], [native] = set(g), set(n)
    target = {"THR": "PHE", "PHE": "THR"}[native]
    built, evidence = contacts._mapped_mutation(
        original, keep, {group: target}, (ca, backbone, receptor)
    )
    if built is None:
        return dict(
            source_sha256=mapping["sha256"], status="incomplete", build=evidence
        )
    fixed, anchors, unchanged_receptor = evidence.pop("shared")
    generated = np.asarray(evidence["generated"])
    evidence["steric_screen"] = contacts._generated_screen(built, generated)
    np.testing.assert_array_equal(
        unchanged_receptor, msm.select(built, selection=contacts._HEAVY)
    )
    [output_group] = set(msm.get(built, selection=site, group_index=True))
    prepared = msm.build.sample_side_chain_rotamers(
        built,
        [output_group],
        move_existing=True,
        max_attempts=MAX_ATTEMPTS,
        max_candidates=MAX_ATTEMPTS,
        overlap_threshold="0.04 nm",
    )
    report = prepared["report"]
    candidates = []
    surviving = []
    for index, (candidate, candidate_report) in enumerate(
        zip(prepared["molecular_systems"], report["candidates"], strict=True)
    ):
        changed = np.array(candidate_report["changed_atom_indices"], dtype=int)
        stationary = np.setdiff1d(np.arange(msm.get(built, n_atoms=True)), changed)
        np.testing.assert_array_equal(
            _coords(candidate)[stationary], _coords(built)[stationary]
        )
        if np.intersect1d(changed, [*anchors, *unchanged_receptor]).size:
            raise ValueError("A rotamer moved the fixed backbone or receptor")
        screen = contacts._generated_screen(candidate, np.union1d(changed, generated))
        good = _clean(screen)
        candidates.append(
            dict(
                rank=index + 1,
                attempt=candidate_report["attempt"],
                screen=screen,
                accepted=good,
            )
        )
        if good:
            surviving.append((candidate, index))
    before_ca = np.searchsorted(keep, ca)
    native_fluctuation = prior._measure(
        original, before_ca, msm.select(original, selection=ref._PEPTIDE)
    )
    bare = prior._measure(original, before_ca, [])
    neutral = prior._measure(original, before_ca, np.searchsorted(keep, backbone))
    for candidate, index in surviving:
        np.testing.assert_allclose(
            [
                prior._measure(candidate, fixed, []),
                prior._measure(candidate, fixed, anchors),
            ],
            [bare, neutral],
            rtol=0,
            atol=1e-12,
        )
        value = prior._measure(
            candidate, fixed, msm.select(candidate, selection=ref._PEPTIDE)
        )
        candidates[index].update(
            relative=value, delta_from_native=value - native_fluctuation
        )
    return dict(
        source_sha256=mapping["sha256"],
        native=native,
        target=target,
        build=evidence,
        search=report,
        chosen_rank=None if not surviving else surviving[0][1] + 1,
        status="measured" if surviving else "no_candidate_passed",
        native_fluctuation=native_fluctuation,
        deletion=bare,
        backbone=neutral,
        placements=candidates,
    )


def run(directory):
    with ackredit.capture("PDZ3 peptide steric placements") as cap, enm.attribution():
        baseline = json.loads(prior.contacts._BASELINE.read_text())
        systems, maps = prior.contacts._load(directory, baseline, codes=prior.TEMPLATES)
        cases = {
            code: _contest(systems[code], maps[code], code) for code in prior.TEMPLATES
        }
        for code in prior.TEMPLATES:
            prior.credit_structure(code)
        prior.credit_panel(prior.TEMPLATES)
    return dict(
        max_attempts=MAX_ATTEMPTS, cases=cases, attribution=cap.attribution.to_dict()
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(run(parser.parse_args().directory), indent=2, allow_nan=False))
