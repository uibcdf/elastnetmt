"""Test the effect of tetramer context on frozen 1STP and newer crystal predictions."""

import argparse
import gzip
import json
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import ligand_transfer as panel
from devtools.ligand_b_factors import CA, _model
from devtools.representation_inputs import read_structure
from elastnetmt import pyunitwizard as puw

RECORD = panel.TRAINING.with_name("2026-12-31-ligand-transfer.json")
BTN = 'group_name=="BTN" and atom_type not in ["H","D"]'


def _assembly(source):
    heavy = msm.select(
        source,
        selection=f'(group_type=="amino acid" or ({BTN})) and atom_type not in ["H","D"]',
    )
    alternatives = msm.get(
        source, element="atom", selection=heavy, alternate_location=True
    )
    locations = alternatives[0] if alternatives else {}
    use_a = [i for i, site in locations.items() if "A" in site["location_id"]]
    omit = sorted(set(locations) - set(use_a))
    if use_a:
        msm.build.solve_atoms_with_alternate_location(
            source, selection=use_a, location_id="A"
        )
    staged = msm.build.make_bioassembly(source, bioassembly="1", return_report=True)
    system, report = staged["molecular_system"], staged["report"]
    maps = {}
    omit_output = []
    for row in report["chain_copies"]:
        links = row["atom_correspondence"]
        np.testing.assert_equal(len(links), len(np.unique(links[:, 1])))
        omit_output.extend(links[np.isin(links[:, 0], omit), 1])
        maps[row["output_chain_id"]] = links
    n = msm.get(system, n_atoms=True)
    np.testing.assert_array_equal(
        np.sort(np.concatenate(list(maps.values()))[:, 1]), np.arange(n)
    )
    if omit_output:
        system = msm.remove(system, selection=sorted(omit_output), in_place=False)
    # Review the four protein copies independently of ligand and water chain IDs.
    ca = msm.select(system, selection=CA)
    chain_ids = list(dict.fromkeys(msm.get(system, selection=ca, chain_id=True)))
    if len(chain_ids) != 4:
        raise ValueError("Expected four protein subunits")
    record = dict(
        assembly_id=report["assembly_id"],
        source_structure_indices=report["source_structure_indices"].tolist(),
        operations=[
            dict(
                index=int(row["operation_index"]),
                identity=bool(row["is_identity"]),
                rotation=row["rotation"].tolist(),
                translation_nm=puw.get_value(row["translation"], to_unit="nm").tolist(),
            )
            for row in report["operations"]
        ],
        source_to_assembly={k: a.tolist() for k, a in maps.items()},
        omitted_assembly_atoms=list(map(int, sorted(omit_output))),
        protein_chains=chain_ids,
        ligand_atoms=len(msm.select(system, selection=BTN)),
    )
    return system, record


def _calibrate(directory):
    expected = json.loads(RECORD.read_bytes())["scales"]
    training, _ = panel.prepare(directory, "3UUO")
    fits = panel._matrix(training)
    for key, fit in fits.items():
        saved = expected["/".join(key)]
        np.testing.assert_equal(fit.parameters["digest"], saved["digest"])
        np.testing.assert_equal(
            fit.parameters["scale_angstrom2"], saved["scale_angstrom2"]
        )
    return fits


def _identity_cases(directory, calibrations):
    original, settings = panel.prepare(directory, "1STP")
    source = read_structure(directory, "1STP")
    system, mapping = _assembly(source)
    if mapping["omitted_assembly_atoms"] or mapping["ligand_atoms"] != 64:
        raise ValueError("Expected four complete BTN groups and no omitted 1STP atoms")
    target = f'({CA}) and chain_id=="A"'
    first = msm.select(original, selection=target)
    copied = msm.select(system, selection=target)
    deposited = msm.select(source, selection=target)
    links = np.asarray(mapping["source_to_assembly"]["A"])
    identity = links[np.isin(links[:, 0], deposited)]
    np.testing.assert_array_equal(identity, np.column_stack((deposited, copied)))
    assert mapping["operations"][0]["identity"]
    for attr, unit in (("coordinates", "nm"), ("b_factor", "angstrom**2")):

        def values(mol, selection):
            return puw.get_value(
                msm.get(mol, selection=selection, **{attr: True}), to_unit=unit
            )

        np.testing.assert_array_equal(values(original, first), values(system, copied))
    ids, names = msm.get(system, selection=copied, group_id=True, group_name=True)
    residues = list(zip(ids, names, strict=True))
    assert len(residues) == 121
    cases, profiles, residuals = {}, {}, {}
    old = json.loads(RECORD.read_bytes())["systems"]["1STP"]["scores"]
    for geometry, molecule in (("monomer", original), ("tetramer", system)):
        predicted = {}
        for law in ("uniform", "atomic_distance"):
            for state in panel.STATES:
                model = _model(molecule, law, state == "retained", panel.PARTNER)
                for predictor in panel.PREDICTORS:
                    for obs in ("node", "group_heavy_mean"):
                        key = (law, state, predictor, obs)
                        fit = enm.compare_b_factors(
                            model,
                            target,
                            predictor=predictor,
                            observation=obs,
                            scale_from=calibrations[key],
                        )
                        predicted[key] = fit
        cases[geometry], profiles[geometry] = panel._target(predicted)
        residuals[geometry] = {
            "/".join(key): puw.get_value(fit.predicted, to_unit="angstrom**2")
            - fit.observed_angstrom2
            for key, fit in predicted.items()
        }
    np.testing.assert_equal(cases["monomer"]["scores"], old)
    np.testing.assert_equal(
        profiles["monomer"]["observed_angstrom2"],
        profiles["tetramer"]["observed_angstrom2"],
    )
    contrasts = {}
    for key, a in residuals["monomer"].items():
        b = residuals["tetramer"][key]
        same = np.isclose(abs(b), abs(a), atol=1e-12, rtol=1e-12)
        contrasts[key] = dict(
            improved=int(((abs(b) < abs(a)) & ~same).sum()),
            tied=int(same.sum()),
            worsened=int(((abs(b) > abs(a)) & ~same).sum()),
            rmse_change_angstrom2=float(
                np.sqrt(np.mean(b * b)) - np.sqrt(np.mean(a * a))
            ),
            focal_errors_angstrom2={
                rid: [float(a[i]), float(b[i])]
                for i, (rid, _) in enumerate(residues)
                if rid in ("116", "117")
            },
        )
    return dict(
        input=settings,
        mapping=mapping,
        residues=residues,
        cases=cases,
        profiles=profiles,
        assembly_contrasts=contrasts,
    )


def run(directory):
    with ackredit.capture("Streptavidin tetramer controls") as cap, enm.attribution():
        calibrations = _calibrate(directory)
        data = _identity_cases(directory, calibrations)
    return dict(
        **data,
        versions={m.__name__: m.__version__ for m in (msm, enm, ackredit, np)},
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    payload = json.dumps(
        run(args.directory), allow_nan=False, separators=(",", ":")
    ).encode()
    with args.output.open("xb") as stream:
        stream.write(gzip.compress(payload, mtime=0))
