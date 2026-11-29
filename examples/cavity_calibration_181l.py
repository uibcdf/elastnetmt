"""Compare the sampled 181L cavity with three L99A crystal structures."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
from depdigest import check_dependency
from molsysmt import pyunitwizard as puw
from pyunitwizard.record import QuantityRecord
from smonitor import signal

from examples.ensemble_interface_181l import (
    _SITE_PILOT_SCHEMA,
    _attribution_failed,
    _capture_attribution,
    _checksum,
    _finish_report,
    _saved_file,
)

_EXPERIMENTAL = {"closed": "4W52", "intermediate": "4W57", "open": "4W59"}
_PROTEIN = 'chain_id == "A" and group_type == "amino acid"'
_HELIX = tuple(range(107, 116))
_PROBES = ("1.4 angstrom", "1.0 angstrom")
_VOLUME_OPTIONS = {
    "observable": "bare_empty",
    "region": "resident",
    "method": "mc",
    "n_samples": 16000,
    "seed": 81,
    "confidence_level": 0.95,
}
_CPU = {"num_threads": 1, "parallel": False, "use_gpu": False}
_REFERENCES = (
    (
        "10.1073/pnas.1500806112",
        "Homologous ligands accommodated by discrete conformations of a buried cavity",
        ["Merski, M.", "Fischer, M.", "Balius, T. E.", "Eidam, O.", "Shoichet, B. K."],
        2015,
        "experimental_controls",
    ),
    (
        "10.1021/acs.jcim.4c01364",
        "Kinetics-Based State Definitions for Discrete Binding Conformations of T4 L99A in MD via Markov State Modeling",
        ["Zhang, C.", "Osato, M.", "Mobley, D. L."],
        2024,
        "selection_of_experimental_states",
    ),
    (
        "10.1107/S0567739476001873",
        "A solution for the best rotation to relate two sets of vectors",
        ["Kabsch, W."],
        1976,
        "alignment_criterion",
    ),
)


def _credit_calibration(recorder, summary, *, additional_references=()):
    if recorder is None:
        return
    try:
        with recorder.scope("examples.cavity_calibration_181l"):
            for doi, title, authors, year, usage in (
                *_REFERENCES,
                *additional_references,
            ):
                item_id = f"elastnetmt:doi:{doi}"
                recorder.register_item(
                    id=item_id,
                    type="article",
                    doi=doi,
                    title=title,
                    authors=authors,
                    year=year,
                )
                recorder.track_item(item_id, roles=[usage])
            item_id = f"software:molsysmt:{msm.__version__}"
            recorder.register_item(
                id=item_id,
                type="software",
                title="MolSysMT",
                version=msm.__version__,
                url="https://github.com/uibcdf/molsysmt",
                doi="10.5281/zenodo.1298752",
                authors=["Prada-Gracia, Diego", "Moreno-Vargas, Liliana M."],
            )
            recorder.track_item(item_id, roles=["executed_software"])
    except Exception as error:
        _attribution_failed(summary, error)


def _record(quantity, field, unit="nm"):
    return QuantityRecord.from_quantity(
        quantity, field=f"181l_cavity.{field}", unit=unit
    ).to_dict()


def _calpha_map(system):
    selection = msm.select(system, selection=f'{_PROTEIN} and atom_name == "CA"')
    numbers, names = msm.get(
        system, element="atom", selection=selection, group_id=True, group_name=True
    )
    identities = {
        (int(number), name): int(atom)
        for number, name, atom in zip(numbers, names, selection, strict=True)
    }
    if len(identities) != len(selection) or len(set(map(int, numbers))) != len(
        selection
    ):
        raise ValueError(
            "C-alpha correspondence requires unique chain A residue numbers."
        )
    return identities


def _anchor_tetrahedra(mesh, anchor_nm):
    """Locate the reference benzene center in the existing DFND triangulation."""
    cells = mesh.points[mesh.simplices]
    candidates = np.flatnonzero(
        np.all(
            (cells.min(axis=1) <= anchor_nm) & (anchor_nm <= cells.max(axis=1)), axis=1
        )
    )
    cells = cells[candidates]
    edges = (cells[:, 1:] - cells[:, :1]).transpose(0, 2, 1)
    regular = np.linalg.det(edges) != 0
    coordinates = np.linalg.solve(
        edges[regular], (anchor_nm - cells[regular, 0])[..., None]
    )[..., 0]
    tolerance = 1e-10
    inside = np.all(coordinates >= -tolerance, axis=1) & (
        coordinates.sum(axis=1) <= 1 + tolerance
    )
    return candidates[regular][inside].tolist()


def _measure_component(data, anchor_tetrahedra, probe):
    anchor_ids = set(anchor_tetrahedra)
    matches = [
        c
        for c in data.dfn.components.values()
        if c.side == "wet" and anchor_ids.intersection(c.node_indices)
    ]
    result = {
        "probe_radius": _record(puw.ensure_quantity(probe), "probe_radius"),
        "candidate_component_ids": [c.component_id for c in matches],
    }
    if len(matches) != 1:
        return {**result, "status": "unresolved_anchor"}

    component = matches[0]
    measurement = data.solvent_volume_measurement(
        component.component_id, **_VOLUME_OPTIONS
    )
    physical = component.boundary["physical_openings"]
    return {
        **result,
        "status": "mapped",
        "component_id": component.component_id,
        "component_key": component.component_key,
        "topology_family": component.family,
        "anchor_is_in_resident_support": bool(
            anchor_ids.intersection(component.resident_node_indices)
        ),
        "resident_tetrahedron_count": len(component.resident_node_indices),
        "dfnd_exterior_link_count": component.n_mouths,
        "physical_boundary": {
            "status": physical["status"],
            "n_patches": physical["n_patches"],
            "reason": physical.get("reason"),
        },
        "component_volume": {
            "value": _record(measurement["volume"], "component_volume", "nm**3"),
            "interval": [
                _record(q, "component_volume_interval", "nm**3")
                for q in measurement["interval"] or ()
            ],
            "status": measurement["status"],
            "n_empty": measurement["n_empty"],
            "n_samples": measurement["n_samples"],
            "uncertainty_scope": measurement["uncertainty_scope"],
            "reason": measurement["reason"],
        },
    }


def _measure_topography(topomt, system, index, anchor_nm, *, probe_radii=_PROBES):
    topography = topomt.get_topography(
        system,
        method="dfnd",
        selection=_PROTEIN,
        structure_indices=index,
        probe_radius=probe_radii[0],
        radii_model="vdw",
        hydrogen_policy="exclude",
    )
    data = topography.dfnd
    tetrahedra = _anchor_tetrahedra(data.mesh.delaunay, anchor_nm)
    probes = [_measure_component(data, tetrahedra, probe_radii[0])]
    for probe in probe_radii[1:]:
        probes.append(
            _measure_component(
                data.at_probe(puw.ensure_quantity(probe)), tetrahedra, probe
            )
        )
    return {
        "anchor_tetrahedron_ids": tetrahedra,
        "protein_heavy_atom_count": len(data.input_context.atom_indices),
        "probes": probes,
        "attribution": topomt.get_attribution(topography),
    }


def _calculate(topomt, sampled, experimental):
    reference = sampled.molecular_system
    systems = {"181L": reference, **experimental}
    maps = {label: _calpha_map(system) for label, system in systems.items()}
    common = sorted(set.intersection(*(set(mapping) for mapping in maps.values())))
    helix = [key for key in common if key[0] in _HELIX]
    core = [key for key in common if key[0] not in _HELIX]
    if [key[0] for key in helix] != list(_HELIX):
        raise ValueError(
            "The comparison requires F-helix residues 107–115 in all structures."
        )

    def atom_lists(keys):
        return {
            label: [mapping[key] for key in keys] for label, mapping in maps.items()
        }

    core_atoms, helix_atoms = atom_lists(core), atom_lists(helix)
    aligned = {
        label: msm.structure.least_rmsd_fit(
            system,
            selection_fit=core_atoms[label],
            reference_molecular_system=reference,
            reference_selection_fit=core_atoms["181L"],
            precision="double",
            **_CPU,
        )
        for label, system in systems.items()
    }
    anchor = msm.structure.get_center(
        reference,
        selection='group_name == "BNZ"',
        structure_indices=0,
        num_threads=1,
        parallel=False,
    )[0]
    anchor_nm = puw.get_value(anchor, to_unit="nm")
    rows = []
    for label, system in aligned.items():
        count = msm.get(system, n_structures=True)
        for index in range(count):

            def rmsd(target, atoms):
                return msm.structure.get_rmsd(
                    system,
                    selection=atoms[label],
                    structure_indices=index,
                    reference_molecular_system=aligned[target],
                    reference_selection=atoms[target],
                    **_CPU,
                )[0]

            helix_rmsd = {target: rmsd(target, helix_atoms) for target in aligned}
            comparison = {
                state: float(puw.get_value(helix_rmsd[state], to_unit="nm"))
                for state in _EXPERIMENTAL
            }
            row = {
                "source": label,
                "structure_index": index,
                "core_rmsd_to_181l": _record(rmsd("181L", core_atoms), "core_rmsd"),
                "f_helix_rmsd": {
                    target: _record(q, "f_helix_rmsd")
                    for target, q in helix_rmsd.items()
                },
                "nearest_experimental_f_helix": min(comparison, key=comparison.get),
                "topography": _measure_topography(topomt, system, index, anchor_nm),
            }
            if label == "181L":
                row["parent"] = int(sampled.parents[index])
                row["generation"] = int(sampled.generations[index])
            rows.append(row)
    return {
        "anchor": _record(anchor, "reference_benzene_center"),
        "fit_residue_numbers": [number for number, _ in core],
        "f_helix_residue_numbers": list(_HELIX),
        "structures": rows,
    }


def _load_pilot(pilot_directory):
    from elastnetmt import SampledConformations

    pilot = Path(pilot_directory)
    manifest = (pilot / "report.json").read_bytes()
    report = json.loads(manifest)
    if report.get("schema") != _SITE_PILOT_SCHEMA:
        raise ValueError("The input must be a completed 181L site pilot.")
    archive = _saved_file(pilot, report, report["ensemble"])
    return SampledConformations.load(archive), {
        "report_sha256": sha256(manifest).hexdigest(),
        "ensemble_sha256": _checksum(archive),
    }


def _load_crystal(directory, pdb_id):
    path = Path(directory) / f"{pdb_id}.cif"
    system = msm.convert(path, to_form="molsysmt.MolSys")
    if msm.get(system, n_structures=True) != 1:
        raise ValueError(f"{pdb_id} must supply one deposited model.")
    msm.build.solve_atoms_with_alternate_location(
        system, selection=_PROTEIN, location_id="A"
    )
    return system, {
        "pdb_id": pdb_id,
        "sha256": _checksum(path),
        "alternate_location": "A",
    }


@signal(tags=["example", "ensemble", "cavity", "calibration"])
def run(pilot_directory, experimental_directory, directory):
    """Reopen a site pilot and compare it with the local experimental mmCIFs."""
    check_dependency(
        "topomt", pypi_name=None, conda_name=None, caller="181L cavity calibration"
    )
    import topomt

    import elastnetmt as enm

    sampled, pilot = _load_pilot(pilot_directory)
    inputs, systems = {}, {}
    for state, pdb_id in _EXPERIMENTAL.items():
        systems[state], inputs[state] = _load_crystal(experimental_directory, pdb_id)

    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)
    attribution = {}
    with _capture_attribution(
        attribution, "181L experimental cavity calibration"
    ) as recorder:
        results = _calculate(topomt, sampled, systems)
        _credit_calibration(recorder, attribution)
    return _finish_report(
        output,
        {
            "schema": "elastnetmt.example.181l_cavity_calibration@1",
            "producers": {p.__name__: p.__version__ for p in (enm, msm, topomt)},
            "pilot": pilot,
            "experimental_controls": inputs,
            "method": {
                "fit": "molsysmt.Kabsch",
                "protein_selection": _PROTEIN,
                "topography": "topomt.dfnd",
                "vdw_hydrogens": "excluded",
                "volume": _VOLUME_OPTIONS,
            },
            **results,
        },
        attribution,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot_directory", type=Path, help="completed 181L site pilot")
    parser.add_argument(
        "experimental_directory",
        type=Path,
        help="directory with 4W52.cif, 4W57.cif and 4W59.cif",
    )
    parser.add_argument("directory", type=Path, help="new output directory")
    args = parser.parse_args()
    report = run(args.pilot_directory, args.experimental_directory, args.directory)
    print(
        f"Saved {len(report['structures'])} structural comparisons in {args.directory / 'report.json'}"
    )


if __name__ == "__main__":
    main()
