"""Within-crystal B-factor calibration and ordered ANM frequency controls."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools.representation_inputs import HASHES, read_structure
from elastnetmt import pyunitwizard as puw

CA = 'group_type=="amino acid" and atom_name=="CA"'
LIGAND = 'group_name=="0CV"'
LAWS = ("uniform", "atomic_distance")
OBSERVATIONS = ("node", "group_heavy_mean")


def _model(system, law, bound, ligand=LIGAND):
    options = dict(cutoff="12 angstrom")
    if law == "atomic_distance":
        options = dict(
            cutoff="all",
            spring=enm.AtomicDistanceSpring(
                cutoff="10 angstrom",
                decay_length="4 angstrom",
                atomistic_selection=ligand if bound else None,
            ),
        )
    selection = f"({CA}) or ({ligand})" if bound else CA
    model = enm.AnisotropicNetworkModel(
        system, selection=selection, pbc=False, **options
    )
    model.solve_modes("all")
    return model


def _measure(model, calibrations, key, profiles):
    observation = key[-1]
    local = enm.compare_b_factors(model, CA, observation=observation)
    np.testing.assert_array_equal(profiles["ca_indices"], local.atom_indices)
    raw = local.fluctuations.tolist()
    if profiles["fluctuations"].setdefault("/".join(key[:2]), raw) != raw:
        raise ValueError("The experimental observable changed the mechanical model")
    measurements = dict(
        angstrom2=local.observed_angstrom2.tolist(), counts=local.atom_counts.tolist()
    )
    if profiles["observed"].setdefault(observation, measurements) != measurements:
        raise ValueError("Changed B factors on a shared structure")
    result = dict(
        sites=len(local.atom_indices),
        atoms=int(local.atom_counts.sum()),
        pearson=local.correlation,
        local_scale_angstrom2=local.parameters["scale_angstrom2"],
        local_rmse_angstrom2=float(puw.get_value(local.rmse, to_unit="angstrom**2")),
        digest=local.parameters["digest"],
    )
    if key not in calibrations:
        calibrations[key] = local
    else:
        applied = enm.compare_b_factors(
            model, CA, observation=observation, scale_from=calibrations[key]
        )
        result.update(
            transferred_rmse_angstrom2=float(
                puw.get_value(applied.rmse, to_unit="angstrom**2")
            ),
            transferred_scale_angstrom2=applied.parameters["scale_angstrom2"],
            scale_source_digest=applied.parameters["scale_source_digest"],
        )
    return result


def common_site_errors(profiles, chains):
    """Exploratory restriction of B to sites also present in A, without refitting."""
    axes = {k: list(map(tuple, v["residues"])) for k, v in profiles.items()}
    if any(len(set(axis)) != len(axis) for axis in axes.values()):
        raise ValueError("Ambiguous residue identities")
    reference = set(axes["A"])
    mask = np.array([site in reference for site in axes["B"]])
    if not mask.any():
        raise ValueError("No shared sites between chains")
    measures = profiles["B"]
    errors = {}
    for key, values in measures["fluctuations"].items():
        law, state = key.split("/")
        errors[key] = {}
        for obs, data in measures["observed"].items():
            row = chains["B"]["models"][law][state][obs]
            delta = np.asarray(values) * row[
                "transferred_scale_angstrom2"
            ] - np.asarray(data["angstrom2"])
            np.testing.assert_allclose(
                np.sqrt(np.mean(delta**2)),
                row["transferred_rmse_angstrom2"],
                rtol=1e-12,
            )
            errors[key][obs] = float(np.sqrt(np.mean(delta[mask] ** 2)))
    return dict(sites=int(mask.sum()), rmse_angstrom2=errors)


def run(directory, profile_path):
    calibrations = {}
    chains = {}
    profiles = {}
    with (
        ackredit.capture("3UUO paired B factors and ordered frequencies") as cap,
        enm.attribution(),
    ):
        source = read_structure(directory, "3UUO")
        for chain in ("A", "B"):
            system = msm.extract(
                source,
                selection=f'chain_id=="{chain}" and atom_type not in ["H","D"] and (group_type=="amino acid" or {LIGAND})',
            )
            ligand = msm.select(system, selection=LIGAND)
            if (
                len(ligand) == 0
                or len(
                    set(
                        msm.get(
                            system, element="atom", selection=ligand, group_index=True
                        )
                    )
                )
                != 1
            ):
                raise ValueError("Expected exactly one 0CV group per copy")
            numbers, names = msm.get(
                system, element="atom", selection=CA, group_id=True, group_name=True
            )
            profiles[chain] = dict(
                residues=list(zip(numbers, names, strict=True)),
                ca_indices=list(map(int, msm.select(system, selection=CA))),
                observed={},
                fluctuations={},
            )
            summaries = {}
            for law in LAWS:
                conditions = {}
                for state in ("deleted", "retained"):
                    model = _model(system, law, state == "retained")
                    conditions[state] = {
                        obs: _measure(
                            model, calibrations, (law, state, obs), profiles[chain]
                        )
                        for obs in OBSERVATIONS
                    }
                    if state == "deleted":
                        control = model.get_eigenvalues()[:10]
                    else:
                        shift = enm.compare_partner_frequencies(model, LIGAND)
                        np.testing.assert_allclose(
                            shift["eigenvalues_without_partner"],
                            control,
                            rtol=1e-9,
                            atol=1e-11,
                        )
                        conditions["frequencies"] = {
                            k: v
                            for k, v in shift.items()
                            if k
                            not in (
                                "receptor_atoms",
                                "partner_atoms",
                                "parameters",
                                "attribution",
                            )
                        }
                        conditions["graph_digest"] = shift["parameters"]["graph_digest"]
                summaries[law] = conditions
            chains[chain] = dict(ligand_nodes=len(ligand), models=summaries)
    restricted = common_site_errors(profiles, chains)
    payload = json.dumps(profiles, separators=(",", ":"), allow_nan=False).encode()
    with profile_path.open("xb") as stream:
        stream.write(gzip.compress(payload, mtime=0))
    return dict(
        pdb="3UUO",
        uncompressed_profile_sha256=sha256(payload).hexdigest(),
        exploratory_common_sites=restricted,
        sha256=HASHES["3UUO"],
        ligand="0CV",
        fit_chain="A",
        test_chain="B",
        settings=dict(
            uniform_cutoff_angstrom=12,
            atomic_cutoff_angstrom=10,
            decay_length_angstrom=4,
            exponent=2,
            positive_ranks=10,
            b_factor_modes="all",
            pbc=False,
        ),
        chains=chains,
        versions={m.__name__: m.__version__ for m in (msm, enm, np, ackredit)},
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("profiles", type=Path, help="New file for per-site JSON.gz")
    args = parser.parse_args()
    print(json.dumps(run(args.directory, args.profiles), indent=2, allow_nan=False))
