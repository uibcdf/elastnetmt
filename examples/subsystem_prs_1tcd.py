"""Compare ENM responses and pocket rankings on one fixed 1TCD pocket set."""

import argparse
import csv
import json
from contextlib import nullcontext
from hashlib import file_digest
from importlib import import_module
from pathlib import Path

import molsysmt as msm
import numpy as np
from depdigest import is_installed

import elastnetmt as enm

_CHAINS = ("A", "B")
_PROTEIN = 'group_type == "amino acid" and (chain_id == "A" or chain_id == "B")'
_NODES = f'({_PROTEIN}) and atom_name == "CA"'
_CUTOFFS = (8, 10, 12)
_MODES = (5, 10, 20)
_SCORE_CUTOFF = "8 angstrom"


def _map_pockets(source, nodes, topography):
    groups = np.asarray(msm.get(source, element="atom", group_index=True))
    node_chains = np.asarray(
        msm.get(source, element="atom", selection=nodes, chain_id=True)
    )
    pocket_atoms = {}
    memberships = {chain: {} for chain in _CHAINS}
    for label, pocket in topography.items():
        contacts = np.asarray(pocket.atom_indices)
        mapped = np.isin(groups[nodes], groups[contacts])
        pocket_atoms[label] = contacts.tolist()
        for chain in _CHAINS:
            atoms = nodes[mapped & (node_chains == chain)]
            if atoms.size:
                memberships[chain][label] = atoms.tolist()
    return pocket_atoms, memberships, node_chains


def _pocket_rms(reference, response, rows, field):
    """RMS change across receivers in mean off-diagonal pocket response."""
    eligible = reference.source_atoms[rows, None] != reference.receiver_atoms
    differences = getattr(response, field)[rows] - getattr(reference, field)[rows]
    eligible &= np.isfinite(differences)
    counts = eligible.sum(axis=0)
    observed = counts > 0
    if not observed.any():
        return None
    deltas = np.where(eligible, differences, 0).sum(axis=0)[observed] / counts[observed]
    return float(np.sqrt(np.mean(deltas**2)))


def _score_pockets(output, source, nodes, pocket_atoms, topography):
    """Evaluate ESSA and APOP on projected memberships of one dimer pocket set."""
    atom_groups, atom_chains = (
        np.asarray(values)
        for values in msm.get(source, element="atom", group_index=True, chain_id=True)
    )
    pockets = dict(topography.items())
    hydrophobicity = {}
    results = {}
    for context in ("A+B", *_CHAINS):
        selection = (
            _NODES if context == "A+B" else f'({_NODES}) and chain_id == "{context}"'
        )
        model = enm.GaussianNetworkModel(
            source, selection=selection, cutoff=_SCORE_CUTOFF, pbc=False
        )
        expected = nodes if context == "A+B" else nodes[atom_chains[nodes] == context]
        if not np.array_equal(model.atom_indices, expected):
            raise ValueError("The scoring GNM must preserve the declared atom axis.")
        groups = atom_groups[model.atom_indices]
        memberships = {}
        axes = {}
        records = {}
        for label, atoms in pocket_atoms.items():
            contacts = np.asarray(atoms, dtype=np.int64)
            if context != "A+B":
                contacts = contacts[atom_chains[contacts] == context]
            pocket_groups = np.unique(atom_groups[contacts])
            axis = np.flatnonzero(np.isin(groups, pocket_groups))
            records[label] = {
                "group_indices": pocket_groups.tolist(),
                "source_atom_indices": model.atom_indices[axis].tolist(),
                "status": (
                    "unmapped"
                    if not len(axis)
                    else "scored"
                    if len(axis) == len(pocket_groups)
                    else "partially_mapped"
                ),
            }
            if len(axis):
                memberships[label] = pocket_groups
                axes[label] = axis
        essa = enm.scan_residues(
            model, np.unique(np.concatenate(list(axes.values()))), sparse=True
        )
        summaries = essa.aggregate_essa(memberships)
        score_inputs = (
            {label: pockets[label] for label in axes} if context == "A+B" else axes
        )
        apop = enm.scan_pockets(
            model,
            score_inputs,
            hydrophobicity=(
                None
                if context == "A+B"
                else {label: hydrophobicity[label] for label in axes}
            ),
            reference_modes=5,
            candidate_modes=9,
            matching="independent",
        )
        if context == "A+B":
            if apop.hydrophobicity is None:
                raise ValueError(
                    "The fixed 1TCD pocket set must provide fpocket hydrophobicity."
                )
            hydrophobicity = dict(
                zip(apop.targets, apop.hydrophobicity.tolist(), strict=True)
            )
        rank = {label: position for position, label in enumerate(apop.ranking, 1)}
        for row, label in enumerate(apop.targets):
            records[label]["essa"] = summaries[label]
            records[label]["apop"] = {
                "mean_shift_percent": float(apop.mean_shift_percent[row]),
                "mechanical_z": float(apop.mechanical_z[row]),
                "hydrophobic_z": float(apop.hydrophobic_z[row]),
                "score": float(apop.score[row]),
                "rank": rank[label],
            }
        archives = {
            method: f"{context.replace('+', '')}-{method}.npz"
            for method in ("essa", "apop")
        }
        essa.save(output / archives["essa"])
        apop.save(output / archives["apop"])
        results[context] = {
            "archives": archives,
            "essa_cohort_size": len(essa.targets),
            "apop_cohort_size": len(apop.targets),
            "pockets": records,
        }
    return results, hydrophobicity


def _compare(
    output, source, nodes, node_chains, memberships, fluctuations, cutoffs, mode_counts
):
    retained = {chain: np.flatnonzero(node_chains == chain) for chain in _CHAINS}
    opposite = dict(zip(_CHAINS, reversed(_CHAINS), strict=True))
    groups = msm.get(source, element="atom", selection=nodes, group_id=True)
    sources = {
        chain: np.flatnonzero(
            np.isin(
                nodes[retained[chain]],
                np.concatenate(list(memberships[chain].values())),
            )
        )
        for chain in _CHAINS
    }
    for cutoff in cutoffs:
        model = enm.AnisotropicNetworkModel(
            source, selection=_NODES, cutoff=f"{cutoff} angstrom", pbc=False
        )
        if not np.array_equal(model.atom_indices, nodes):
            raise ValueError("The 1TCD ANM must preserve the declared source axis.")
        for count in mode_counts:
            try:
                dimer = model.get_low_modes(count)
            except (enm.DegenerateNetworkError, enm.InvalidSpectrumError) as error:
                for chain in _CHAINS:
                    yield {
                        "chain": chain,
                        "cutoff_angstrom": cutoff,
                        "n_modes": count,
                        "status": "uncertified",
                        "error": f"{type(error).__name__}: {error}",
                        "notes": ["Full dimer"],
                    }
                continue
            for chain in _CHAINS:
                case = {"chain": chain, "cutoff_angstrom": cutoff, "n_modes": count}
                destination = opposite[chain]
                across = dimer.perturbation_response(
                    sources=retained[chain][sources[chain]],
                    receivers=retained[destination],
                )
                name = f"{chain}-to-{destination}-{cutoff}A-{count}modes.npz"
                across.save(output / name)
                case["cross_chain_archive"] = name
                try:
                    result = model.compare_subsystem_response(
                        retained[chain], sources=sources[chain], n_modes=count
                    )
                except (enm.DegenerateNetworkError, enm.InvalidSpectrumError) as error:
                    case["status"] = "uncertified"
                    case["error"] = f"{type(error).__name__}: {error}"
                    case["notes"] = getattr(error, "__notes__", [])
                    yield case
                    continue
                case["status"] = "certified"
                case["archives"] = {}
                for context, response in result.responses.items():
                    name = f"{chain}-{context}-{cutoff}A-{count}modes.npz"
                    response.save(output / name)
                    case["archives"][context] = name
                for row, node in enumerate(retained[chain]):
                    fluctuations.writerow(
                        (
                            chain,
                            cutoff,
                            count,
                            int(result.retained_atoms[row]),
                            str(groups[node]),
                            *(
                                result.fluctuations[context][row]
                                for context in ("full", "relaxed", "isolated")
                            ),
                        )
                    )
                case["pockets"] = {}
                for label, atoms in memberships[chain].items():
                    rows = np.isin(result.full.source_atoms, atoms)
                    case["pockets"][label] = {
                        measure: {
                            context: _pocket_rms(result.full, response, rows, field)
                            for context, response in (
                                ("relaxed", result.relaxed),
                                ("isolated", result.isolated),
                            )
                        }
                        for measure, field in (("raw", "raw"), ("normalized", "matrix"))
                    }
                yield case


def _write_pocket_summary(output, memberships, cases):
    with (output / "pockets.csv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            (
                "chain",
                "pocket",
                "sources",
                "measure",
                "observed_configurations",
                "relaxed_closer",
                "isolated_closer",
                "tied",
                "relaxed_rms_min",
                "relaxed_rms_max",
                "isolated_rms_min",
                "isolated_rms_max",
            )
        )
        for chain, pockets in memberships.items():
            certified = [
                case
                for case in cases
                if case["chain"] == chain and case["status"] == "certified"
            ]
            for label, atoms in pockets.items():
                for measure in ("raw", "normalized"):
                    pairs = [
                        tuple(
                            case["pockets"][label][measure][context]
                            for context in ("relaxed", "isolated")
                        )
                        for case in certified
                    ]
                    valid = [
                        (r, i) for r, i in pairs if r is not None and i is not None
                    ]
                    ranges = (
                        [
                            bound
                            for values in zip(*valid)
                            for bound in (min(values), max(values))
                        ]
                        if valid
                        else [None] * 4
                    )
                    writer.writerow(
                        (
                            chain,
                            label,
                            len(atoms),
                            measure,
                            len(valid),
                            sum(r < i for r, i in valid),
                            sum(i < r for r, i in valid),
                            sum(r == i for r, i in valid),
                            *ranges,
                        )
                    )


def pocket_receiver_robustness(
    directory, chain, pocket, *, context="relaxed", measure="normalized", top_k=10
):
    """Read the archived 1TCD configurations and summarize one pocket per receiver."""
    directory = Path(directory)
    report = json.loads((directory / "report.json").read_text(encoding="utf-8"))
    atoms = report["pockets"]["sources_by_chain"][chain][pocket]
    reference, member = {}, {}
    for case in report["configurations"]:
        if case["chain"] != chain:
            continue
        label = f"{case['cutoff_angstrom']}A-{case['n_modes']}modes"
        if case["status"] == "certified":
            reference[label] = directory / case["archives"]["full"]
            member[label] = directory / case["archives"][context]
        else:
            reference[label] = member[label] = None
    return enm.summarize_prs_robustness(
        reference, member, source_atoms=atoms, measure=measure, top_k=top_k
    )


def run(directory, *, cutoffs=_CUTOFFS, mode_counts=_MODES):
    """Write certified PRS, ESSA and APOP results with mappings and citations."""
    import topomt as topo

    cutoffs, mode_counts = tuple(cutoffs), tuple(mode_counts)
    for axis in (cutoffs, mode_counts):
        if not axis or min(axis) <= 0 or len(set(axis)) != len(axis):
            raise ValueError("Use distinct positive cutoffs and mode counts.")
    capture = nullcontext()
    if is_installed("ackredit"):
        capture = import_module("ackredit").capture("1TCD subsystem PRS")

    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)
    path = msm.systems["TcTIM"]["1tcd.pdb"]
    with path.open("rb") as stream:
        sha256 = file_digest(stream, "sha256").hexdigest()
    source = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    nodes = np.asarray(msm.select(source, selection=_NODES))
    with capture as bibliography, enm.attribution():
        topography = topo.get_topography(
            source,
            selection=_PROTEIN,
            structure_index=0,
            method="fpocket4",
            implementation="native",
        )
        pocket_atoms, memberships, node_chains = _map_pockets(source, nodes, topography)
        with (output / "fluctuations.csv").open(
            "x", newline="", encoding="utf-8"
        ) as stream:
            fluctuations = csv.writer(stream)
            fluctuations.writerow(
                (
                    "chain",
                    "cutoff_angstrom",
                    "n_modes",
                    "atom_index",
                    "group_id",
                    "full",
                    "relaxed",
                    "isolated",
                )
            )
            cases = list(
                _compare(
                    output,
                    source,
                    nodes,
                    node_chains,
                    memberships,
                    fluctuations,
                    cutoffs,
                    mode_counts,
                )
            )
        scores, hydrophobicity = _score_pockets(
            output, source, nodes, pocket_atoms, topography
        )
    report = {
        "input": {"file": path.name, "sha256": sha256, "structure_index": 0},
        "producers": {
            "elastnetmt": enm.__version__,
            "molsysmt": msm.__version__,
            "topomt": topo.__version__,
        },
        "network": {
            "selection": _NODES,
            "spring": 1.0,
            "pbc": False,
            "cutoffs_angstrom": cutoffs,
            "positive_mode_windows": mode_counts,
        },
        "pockets": {
            "selection": _PROTEIN,
            "method": "fpocket4",
            "implementation": "native",
            "source_rule": "chain C-alpha of each group contacting the fixed pocket",
            "contact_atoms": pocket_atoms,
            "sources_by_chain": memberships,
            "attribution": topo.get_attribution(topography),
        },
        "receivers": {chain: nodes[node_chains == chain].tolist() for chain in _CHAINS},
        "metric": (
            "RMS across retained receivers of the change from full in pocket "
            "mean sensitivity, with same-atom pairs excluded"
        ),
        "cross_chain": {
            "context": "full dimer",
            "sources": "same fixed pocket sources as the within-chain queries",
            "receivers": "all C-alpha nodes of the opposite chain",
        },
        "fluctuations": {
            "file": "fluctuations.csv",
            "quantity": "mean-square displacement in normalized spring units",
            "spectrum": "same certified positive modes as the corresponding PRS",
        },
        "pocket_scoring": {
            "network": "isolated-boundary uniform-spring C-alpha GNM",
            "cutoff": {"value": 8, "unit": "angstrom"},
            "essa": "equal-weight mean of mapped residue shifts and residue z scores",
            "apop": {
                "pocket_spring": 10.0,
                "reference_modes": 5,
                "candidate_modes": 9,
                "matching": "independent",
                "hydrophobic_descriptor": "local_hydrophobic_density_score",
                "hydrophobicity_from_dimer": hydrophobicity,
            },
            "standardization": (
                "within each model context: ESSA over the union of scanned pocket "
                "residues, APOP over its mapped pockets"
            ),
            "contexts": scores,
        },
        "configurations": cases,
    }
    if bibliography is not None:
        report["ackredit"] = bibliography.attribution.to_dict()
        (output / "references.bib").write_text(
            bibliography.attribution.report("bibtex"), encoding="utf-8"
        )
    with (output / "report.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    _write_pocket_summary(output, memberships, cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="new output directory")
    parser.add_argument(
        "--cutoffs",
        type=int,
        nargs="+",
        default=_CUTOFFS,
        help="PRS cutoffs in angstroms",
    )
    parser.add_argument(
        "--mode-counts",
        type=int,
        nargs="+",
        default=_MODES,
        help="positive PRS mode counts",
    )
    args = parser.parse_args()
    run(args.directory, cutoffs=args.cutoffs, mode_counts=args.mode_counts)
