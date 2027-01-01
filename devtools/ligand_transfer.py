"""Transfer 3UUO calibrations to other ligand complexes without target refits."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools import ligand_b_factors as prior
from devtools.representation_inputs import HASHES, read_structure
from elastnetmt import pyunitwizard as puw

TRAINING = Path(__file__).parents[1] / "devguide/validation/2026-12-31-3uuo.json"
TARGETS = {"1HCK": ("ATP", 400), "1STP": ("BTN", 300), "3HS4": ("AZM", 701)}
# Select only one ligand group before evaluating this common expression.
PARTNER = 'group_name in ["0CV","ATP","BTN","AZM"]'
PREDICTORS = ("spectral", "inverse_degree")
STATES = ("deleted", "retained")


def prepare(directory, code):
    source = read_structure(directory, code)
    label, number = TARGETS.get(code, ("0CV", None))
    ligand = f'group_name=="{label}"'
    if number is not None:
        ligand += f' and group_id=="{number}"'
    selection = f'chain_id=="A" and atom_type not in ["H","D"] and (group_type=="amino acid" or ({ligand}))'
    selected = msm.select(source, selection=selection)
    alternatives = msm.get(
        source, element="atom", selection=selected, alternate_location=True
    )
    sites = alternatives[0] if alternatives else {}
    keep = [int(i) for i, row in sites.items() if "A" in row["location_id"]]
    omit = [int(i) for i, row in sites.items() if "A" not in row["location_id"]]
    if keep:
        msm.build.solve_atoms_with_alternate_location(
            source, selection=keep, location_id="A"
        )
    system = msm.extract(source, selection=np.setdiff1d(selected, omit))
    atoms = msm.select(system, selection=PARTNER)
    if (
        len(atoms) == 0
        or len(set(msm.get(system, selection=atoms, element="atom", group_index=True)))
        != 1
    ):
        raise ValueError(f"Expected one ligand for {code}")
    return system, dict(
        sha256=HASHES[code],
        ligand=label,
        group_id=number,
        ligand_atoms=len(atoms),
        selected_A=keep,
        omitted=omit,
    )


def _matrix(system, calibrations=None):
    results = {}
    for law in prior.LAWS:
        for state in STATES:
            model = prior._model(system, law, state == "retained", PARTNER)
            for predictor in PREDICTORS:
                for observation in prior.OBSERVATIONS:
                    key = (law, state, predictor, observation)
                    source = None if calibrations is None else calibrations[key]
                    if source is not None:
                        prediction = enm.predict_b_factors(model, source, prior.CA)
                    result = enm.compare_b_factors(
                        model,
                        prior.CA,
                        observation=observation,
                        predictor=predictor,
                        scale_from=source,
                    )
                    if source is not None:
                        np.testing.assert_array_equal(
                            prediction.atom_indices, result.atom_indices
                        )
                        np.testing.assert_array_equal(
                            prediction.fluctuations, result.fluctuations
                        )
                        np.testing.assert_equal(
                            result.parameters["scale_source_digest"],
                            source.parameters["digest"],
                        )
                        np.testing.assert_equal(
                            result.parameters["scale_angstrom2"],
                            source.parameters["scale_angstrom2"],
                        )
                    results[key] = result
    return results


def _compact(first, second):
    pair = enm.compare_b_factor_errors(first, second)
    return {
        k: pair[k]
        for k in ("delta_rmse_angstrom2", "sites", "improved", "tied", "worsened")
    }


def _target(results):
    contrasts = {}
    data = {}
    profiles = {}
    for (law, state, predictor, obs), fit in results.items():
        key = "/".join((law, state, predictor, obs))
        data[key] = dict(
            pearson=fit.correlation,
            rmse_angstrom2=float(puw.get_value(fit.rmse, to_unit="angstrom**2")),
            bias_angstrom2=float(
                np.mean(
                    fit.fluctuations * fit.parameters["scale_angstrom2"]
                    - fit.observed_angstrom2
                )
            ),
            scale_source_digest=fit.parameters["scale_source_digest"],
        )
        profiles[key] = fit.fluctuations.tolist()
        if state == "retained":
            contrasts[f"add_ligand/{law}/{predictor}/{obs}"] = _compact(
                results[law, "deleted", predictor, obs], fit
            )
        if predictor == "spectral":
            contrasts[f"replace_degree/{law}/{state}/{obs}"] = _compact(
                results[law, state, "inverse_degree", obs], fit
            )
    first = next(iter(results.values()))
    observed = {}
    for (*_, obs), fit in results.items():
        np.testing.assert_array_equal(first.atom_indices, fit.atom_indices)
        values = observed.setdefault(obs, fit.observed_angstrom2.tolist())
        np.testing.assert_array_equal(values, fit.observed_angstrom2)
    return dict(scores=data, contrasts=contrasts), dict(
        ca_indices=first.atom_indices.tolist(),
        observed_angstrom2=observed,
        raw=profiles,
    )


def run(directory, profiles_path):
    old = TRAINING.read_bytes()
    reference = json.loads(old)["chains"]["A"]["models"]
    systems, profiles, coefficients = {}, {}, {}
    with ackredit.capture("3UUO ligand transfer") as cap, enm.attribution():
        training, info = prepare(directory, "3UUO")
        calibrations = _matrix(training)
        for key, fit in calibrations.items():
            law, state, predictor, obs = key
            if predictor == "spectral":
                np.testing.assert_allclose(
                    fit.parameters["scale_angstrom2"],
                    reference[law][state][obs]["local_scale_angstrom2"],
                    rtol=1e-12,
                )
            coefficients["/".join(key)] = dict(
                scale_angstrom2=fit.parameters["scale_angstrom2"],
                digest=fit.parameters["digest"],
            )
        for code in TARGETS:
            system, settings = prepare(directory, code)
            measurements, profiles[code] = _target(_matrix(system, calibrations))
            numbers, names = msm.get(
                system,
                element="atom",
                selection=profiles[code]["ca_indices"],
                group_id=True,
                group_name=True,
            )
            profiles[code]["residues"] = list(zip(numbers, names, strict=True))
            systems[code] = dict(**settings, **measurements)
    payload = json.dumps(profiles, separators=(",", ":"), allow_nan=False).encode()
    with profiles_path.open("xb") as stream:
        stream.write(gzip.compress(payload, mtime=0))
    return dict(
        training=info,
        training_receipt_sha256=sha256(old).hexdigest(),
        scales=coefficients,
        systems=systems,
        profiles_sha256=sha256(payload).hexdigest(),
        versions={m.__name__: m.__version__ for m in (msm, enm, ackredit, np)},
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("profiles", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.directory, args.profiles), allow_nan=False, indent=2))
