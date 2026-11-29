"""Sample the 181L receptor around its observed, fixed benzene pose."""

import argparse
import json
from contextlib import ExitStack, contextmanager
from hashlib import file_digest, sha256
from pathlib import Path

import molsysmt as msm
import numpy as np
from depdigest import check_dependency, is_installed
from molsysmt import pyunitwizard as puw
from pyunitwizard.record import QuantityRecord
from smonitor import signal

_SCHEMA = "elastnetmt.example.181l_benzene@1"
_SOURCE = "MolSysMT:181L:pdb"
_PROTEIN = 'group_type == "amino acid"'
_LIGAND = 'group_name == "BNZ"'
_CUTOFF = "4 angstrom"
_ENSEMBLE = "ensemble.h5msm"
_PHARMACOPHORE = "benzene-pharmacophore.json"
_SITE_PILOT_SCHEMA = "elastnetmt.example.181l_site_pilot@1"
_SITE_SCREEN_SCHEMA = "elastnetmt.example.181l_site_screen@1"
_SITE_SCREEN_TRANSLATIONS = "181l_site_screen.translations"
_SITE_ENSEMBLE = "181l-site-ensemble.npz"
_EXCLUSION_RADIUS = "1.2 angstrom"
_CONTROL_RADIUS = "4 angstrom"


def _require(*providers):
    for name in providers:
        check_dependency(name, conda_name=None, caller="181L ensemble example")


def _checksum(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def _write_json(path, payload):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, indent=2, allow_nan=False)
        stream.write("\n")


def _finish_report(output, report, attribution):
    report["attribution"] = attribution
    report["files"] = {path.name: _checksum(path) for path in sorted(output.iterdir())}
    _write_json(output / "report.json", report)
    return report


def _atom_map(n_atoms, output_to_source):
    from elastnetmt._private.archive import compose_atom_maps

    inverse = np.full(n_atoms, -1, dtype=int)
    inverse[output_to_source] = np.arange(len(output_to_source))
    return compose_atom_maps(
        [
            {
                "schema": "molsysmt.atom_map@1",
                "n_source_atoms": n_atoms,
                "n_output_atoms": len(output_to_source),
                "source_to_output_atom_indices": inverse,
                "output_to_source_atom_indices": output_to_source,
            }
        ]
    )


def _coordinates(system, *, selection="all", structure_indices="all"):
    return msm.get(
        system,
        element="atom",
        selection=selection,
        structure_indices=structure_indices,
        coordinates=True,
    )


def _attribution_failed(summary, error):
    from elastnetmt._private.smonitor import emit_catalog

    summary.update(status="failed", exception_type=type(error).__name__)
    emit_catalog(
        "ENM-W020",
        source="examples.ensemble_interface_181l",
        exception_type=type(error).__name__,
    )


@contextmanager
def _capture_attribution(summary, name="181L fixed-pose ensemble"):
    """Keep optional recorder failures separate from the scientific operation."""
    if not is_installed("ackredit"):
        summary["status"] = "unavailable"
        yield None
        return
    stack = ExitStack()
    try:
        import ackredit

        capture = stack.enter_context(ackredit.capture(name))
    except Exception as error:
        _attribution_failed(summary, error)
        yield None
        return
    try:
        yield ackredit
    finally:
        try:
            stack.close()
        except Exception as error:
            _attribution_failed(summary, error)
    if summary.get("status") != "failed":
        try:
            summary.update(status="captured", references=capture.attribution.to_dict())
        except Exception as error:
            _attribution_failed(summary, error)


def _credit_bindingmt(bindingmt, recorder, summary, scope):
    if recorder is None:
        return
    try:
        with recorder.scope(scope):
            item_id = f"software:bindingmt:{bindingmt.__version__}"
            recorder.register_item(
                id=item_id,
                type="software",
                title="BindingMT",
                version=bindingmt.__version__,
                url="https://github.com/uibcdf/bindingmt",
            )
            recorder.track_item(item_id, roles=["executed_software"])
    except Exception as error:
        _attribution_failed(summary, error)


def _prepare_benzene(source, ligand):
    """Transfer the declared six-carbon graph onto the observed geometry."""
    from rdkit import __version__ as rdkit_version

    observed = msm.extract(source, selection=ligand, structure_indices=0)
    names = msm.get(observed, element="atom", atom_name=True)
    if list(names) != [f"C{index}" for index in range(1, 7)]:
        raise ValueError("The 181L benzene fixture must have the declared C1–C6 order.")
    smiles = "c1ccccc1"
    template = msm.convert(
        msm.convert(f"smiles:{smiles}", to_form="rdkit.Mol"), to_form="molsysmt.MolSys"
    )
    prepared = msm.physchem.apply_chemical_template(
        observed,
        template,
        np.column_stack((np.arange(6), np.arange(6))),
        template_provenance={
            "identity": "Declared heavy-atom benzene template",
            "version": f"RDKit {rdkit_version}",
            "source_uri": f"smiles:{smiles}",
            "checksum": f"sha256:{sha256(smiles.encode()).hexdigest()}",
            "checksum_scope": "UTF-8 SMILES reference bytes",
            "hydrogen_policy": "stored_counts",
        },
    )["molecular_system"]
    np.testing.assert_array_equal(
        puw.get_value(_coordinates(prepared), to_unit="nm"),
        puw.get_value(_coordinates(observed), to_unit="nm"),
    )
    return prepared


def _measure_contacts(interface):
    calculation = interface.contact_calculation
    quantity = QuantityRecord.from_dict(calculation["distances"]).to_quantity(
        field="bindingmt.contacts.distances", unit="angstrom", dimensionality={"[L]": 1}
    )
    values = puw.get_value(quantity, to_unit="angstrom", value_type=list)
    return dict(zip(map(tuple, calculation["source_pairs"]), values, strict=True))


def _contact_changes(reference, current):
    retained = sorted(reference.keys() & current.keys())
    return {
        "retained": retained,
        "gained": sorted(current.keys() - reference.keys()),
        "lost": sorted(reference.keys() - current.keys()),
        "distance_changes_angstrom": [
            current[pair] - reference[pair] for pair in retained
        ],
    }


def _pocket_points(system, atoms, frame):
    from pharmacophoremt.modeler import get_features

    records = get_features(
        system, selection=atoms, structure_index=frame, features=["included volume"]
    )["features"]
    return {
        row["atom_indices"][0]: puw.get_value(row["center"], to_unit="angstrom")
        for row in records
    }


def _aromatic_geometry(query, ligand):
    """Keep the native ring geometry available to a display-only reader."""
    return [
        {
            "center_nm": puw.get_value(site.center, to_unit="nm", value_type=list),
            "normal": puw.get_value(
                site.shape.normal, to_unit="dimensionless", value_type=list
            ),
            "radius_nm": puw.get_value(site.radius, to_unit="nm", value_type=float),
            "atom_indices": ligand[site.metadata["atom_indices"]].tolist(),
        }
        for site in query.interaction_sites
        if site.shape_name == "disk"
    ]


def _contact_filename(frame):
    return f"contacts-{frame:03d}.json"


def _calculate(output, amplitude, seed, sparse_modes, recorder, attribution_summary):
    import bindingmt as bmt
    import pharmacophoremt as pmt
    from pharmacophoremt.io import to_json
    from pharmacophoremt.modeler import from_feature_inventory, get_features

    import elastnetmt as enm

    pdb = Path(msm.systems["T4 lysozyme L99A"]["181l.pdb"])
    source = msm.convert(pdb, to_form="molsysmt.MolSys")
    protein = np.asarray(msm.select(source, selection=_PROTEIN))
    ligand = np.asarray(msm.select(source, selection=_LIGAND))
    n_atoms = msm.get(source, n_atoms=True)
    atom_map = _atom_map(n_atoms, np.arange(n_atoms))
    with enm.attribution(), pmt.attribution():
        prepared = _prepare_benzene(source, ligand)
        inventory = get_features(prepared, features=["aromatic ring", "hydrophobicity"])
        query = from_feature_inventory(inventory, name="181L observed benzene")
        model = enm.AnisotropicNetworkModel(
            source,
            selection=f'atom_name == "CA" and {_PROTEIN}',
            cutoff="8 angstrom",
            pbc=False,
            spring=enm.SecondaryStructureSpring(),
        )
        ensemble = enm.sample_conformations(
            model,
            output_selection=_PROTEIN,
            n_modes=3,
            generations=1,
            samples_per_parent=2,
            max_parents=2,
            amplitude=amplitude,
            cluster_radius="0.001 angstrom",
            seed=seed,
            sparse=sparse_modes,
        )
        np.testing.assert_array_equal(ensemble.atom_indices, protein)
        source_frame = ensemble.parameters["source_frame"]
        frames = msm.extract(
            source, structure_indices=[source_frame] * len(ensemble.parents)
        )
        msm.set(
            frames,
            element="atom",
            selection=ensemble.atom_indices,
            coordinates=_coordinates(ensemble.molecular_system),
        )
        fixed = puw.get_value(
            _coordinates(source, selection=ligand, structure_indices=source_frame),
            to_unit="nm",
        )
        np.testing.assert_array_equal(
            puw.get_value(_coordinates(frames, selection=ligand), to_unit="nm"),
            np.repeat(fixed, len(ensemble.parents), axis=0),
        )

        frame_records = []
        for frame, (parent, generation) in enumerate(
            zip(ensemble.parents, ensemble.generations, strict=True)
        ):
            interface = bmt.calculate_interface_contacts(
                frames,
                participants={"protein": protein, "benzene": ligand},
                cutoff=_CUTOFF,
                structure_index=frame,
                source_id=_SOURCE,
                atom_map=atom_map,
                source_structure_index=source_frame,
            )
            interface.save(output / _contact_filename(frame))
            contacts = _measure_contacts(interface)
            if frame == 0:
                reference = contacts
                pocket = sorted({atom for atom, _ in reference})
                reference_points = (
                    _pocket_points(frames, pocket, frame) if pocket else {}
                )
                points = reference_points
            else:
                points = _pocket_points(frames, pocket, frame) if pocket else {}
            frame_records.append(
                {
                    "structure_index": frame,
                    "parent": int(parent),
                    "generation": int(generation),
                    "contacts": _contact_changes(reference, contacts),
                    "pocket_displacements_angstrom": [
                        float(np.linalg.norm(points[atom] - reference_points[atom]))
                        for atom in pocket
                    ],
                }
            )

    msm.h5msm.write(frames, str(output / _ENSEMBLE), format_version="1.0")
    msm.h5msm.write(
        prepared, str(output / "benzene-prepared.h5msm"), format_version="1.0"
    )
    to_json(query, str(output / _PHARMACOPHORE))

    _credit_bindingmt(
        bmt, recorder, attribution_summary, "examples.ensemble_interface_181l.contacts"
    )
    return {
        "schema": _SCHEMA,
        "producers": {
            package.__name__: package.__version__ for package in (enm, msm, pmt, bmt)
        },
        "source": {
            "id": _SOURCE,
            "sha256": _checksum(pdb),
            "structure_index": source_frame,
        },
        "contact_cutoff": _CUTOFF,
        "seed": ensemble.seed,
        "sampling": ensemble.parameters,
        "sampling_attribution": ensemble.attribution,
        "output_to_source_atom_indices": atom_map[
            "output_to_source_atom_indices"
        ].tolist(),
        "sampled_protein_atom_indices": ensemble.atom_indices.tolist(),
        "ligand_atom_indices": ligand.tolist(),
        "ligand_aromatic_rings": _aromatic_geometry(query, ligand),
        "reference_pocket_atom_indices": pocket,
        "frames": frame_records,
    }


@signal(tags=["example", "binding", "ensemble"])
def run(directory, *, amplitude="0.15 angstrom", seed=79, sparse_modes=False):
    """Write the fixed-pose ensemble and analyses into a new directory."""
    _require("bindingmt", "pharmacophoremt", "rdkit")
    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)
    attribution = {}
    with _capture_attribution(attribution) as recorder:
        report = _calculate(
            output, amplitude, seed, sparse_modes, recorder, attribution
        )
    return _finish_report(output, report, attribution)


def _clash_control(system, structure_index, receptor_atoms, ligand_atoms, prepared):
    distances = msm.structure.get_distances(
        system,
        selection=receptor_atoms,
        selection_2=ligand_atoms,
        structure_indices=structure_index,
        pbc=False,
        use_gpu=False,
        parallel=False,
        num_threads=1,
    )
    matrix = puw.get_value(distances, to_unit="nm")[0]
    receptor, ligand = np.unravel_index(np.argmin(matrix), matrix.shape)
    receptor_atom = int(receptor_atoms[receptor])
    target = _coordinates(
        system, selection=[receptor_atom], structure_indices=structure_index
    )
    start = _coordinates(prepared, selection=[int(ligand)], structure_indices=0)
    translation = puw.quantity(
        puw.get_value(target, to_unit="nm") - puw.get_value(start, to_unit="nm"), "nm"
    )
    control = msm.structure.translate(prepared, translation=translation)
    return control, {
        "receptor_atom_index_on_ensemble": receptor_atom,
        "benzene_atom_index_on_prepared_ligand": int(ligand),
        "translation": QuantityRecord.from_quantity(
            translation[0, 0],
            field="181l_site_pilot.clash_translation",
            unit="nm",
        ).to_dict(),
    }


def _evaluate_site_query(
    output,
    system,
    structure_index,
    state,
    site_atoms,
    ligand_atoms,
    prepared,
    positive_inventory,
    region_file,
):
    from pharmacophoremt.io import to_json
    from pharmacophoremt.modeler import (
        from_feature_inventory,
        get_excluded_volume_sites,
        get_features,
    )
    from pharmacophoremt.screening import PoseEvaluator

    inventory = get_features(
        system,
        selection=site_atoms,
        structure_index=structure_index,
        chemical_state=state,
        features=["included volume"],
    )
    exclusions = get_excluded_volume_sites(inventory, radius=_EXCLUSION_RADIUS)
    query = from_feature_inventory(
        positive_inventory,
        radius=_CONTROL_RADIUS,
        name=f"181L site, structure {structure_index}",
    )
    first_exclusion = query.n_interaction_sites
    for exclusion in exclusions["interaction_sites"]:
        query.add_interaction_site(exclusion)
    query.metadata["excluded_volumes"] = {
        **exclusions["report"],
        "global_site_indices": list(range(first_exclusion, query.n_interaction_sites)),
    }
    query.metadata["receptor_region"] = {
        "uri": region_file.name,
        "sha256": _checksum(region_file),
    }
    query_file = f"query-{structure_index:03d}.json"
    to_json(query, str(output / query_file))

    receptor_atoms = sorted(row["atom_indices"][0] for row in inventory["features"])
    control, placement = _clash_control(
        system, structure_index, receptor_atoms, ligand_atoms, prepared
    )
    evaluator = PoseEvaluator(query)
    observed = evaluator.evaluate(prepared, pose_id="observed_benzene")
    clash = evaluator.evaluate(control, pose_id="steric_clash_control")
    controls_file = f"controls-{structure_index:03d}.json"
    _write_json(
        output / controls_file,
        {
            "clash_placement": placement,
            "observed": observed,
            "clash": clash,
        },
    )
    return {
        "query": query_file,
        "controls": controls_file,
        "exclusion_sites": len(receptor_atoms),
        "observed": _pose_summary(observed),
        "clash": _pose_summary(clash),
    }


def _pose_summary(result):
    return {
        "status": result["status"],
        "fit_value": result["fit_value"],
        "missing_essential_sites": result["missing_essential_sites"],
        "clash_count": len(result["excluded_volume_clashes"]),
    }


def _calculate_site_pilot(output, amplitude, recorder, attribution):
    import bindingmt as bmt
    import pharmacophoremt as pmt
    from pharmacophoremt.modeler import get_features

    import elastnetmt as enm

    pdb = Path(msm.systems["T4 lysozyme L99A"]["181l.pdb"])
    source = msm.convert(pdb, to_form="molsysmt.MolSys")
    protein = np.asarray(msm.select(source, selection=_PROTEIN))
    ligand = np.asarray(msm.select(source, selection=_LIGAND))
    state = int(msm.get(source, structure_chemical_state_index=True)[0])
    source_checksum = _checksum(pdb)
    n_atoms = msm.get(source, n_atoms=True)
    with enm.attribution(), pmt.attribution():
        prepared = _prepare_benzene(source, ligand)
        positive_inventory = get_features(prepared, features=["aromatic ring"])
        msm.h5msm.write(
            prepared, str(output / "benzene-prepared.h5msm"), format_version="1.0"
        )
        reference = bmt.calculate_interface_contacts(
            source,
            participants={"protein": protein, "benzene": ligand},
            cutoff=_CUTOFF,
            structure_index=0,
            source_id=_SOURCE,
        )
        reference_contacts = _measure_contacts(reference)
        if not reference_contacts:
            raise ValueError("The 181L reference site requires benzene contacts.")
        pocket_atoms = sorted({atom for atom, _ in reference_contacts})
        groups = sorted(
            {
                int(group)
                for group in msm.get(
                    source, element="atom", selection=pocket_atoms, group_index=True
                )
            }
        )
        site = bmt.BindingSite.from_groups(
            source={
                "owner": "MolSysMT",
                "id": _SOURCE,
                "revision": f"sha256:{source_checksum}",
            },
            group_indices=groups,
            structure_indices=[0],
            chemical_state_indices=[state],
            name="181L reference benzene contact site",
        )
        site.save(output / "site.json")

        model = enm.AnisotropicNetworkModel(
            source,
            selection=f'atom_name == "CA" and {_PROTEIN}',
            cutoff="12 angstrom",
            pbc=False,
        )
        ensemble = enm.sample_conformations(
            model,
            mode_indices=[0, 2, 5],
            relative_coefficients=[[1, 0, 0], [0, 1, -0.4], [-1, 0.4, 0.3]],
            generations=1,
            max_parents=3,
            amplitude=amplitude,
            cluster_radius="0.001 angstrom",
            clustering="average",
            output_selection="all",
            interpolation_scope="component",
        )
        ensemble.save(output / _SITE_ENSEMBLE)
        restored = enm.SampledConformations.load(output / _SITE_ENSEMBLE)
        system = restored.molecular_system
        source_index = restored.parameters["source_structure_index"]
        atom_map = _atom_map(n_atoms, restored.atom_indices)
        ligand_out = atom_map["source_to_output_atom_indices"][ligand].tolist()
        fixed = puw.get_value(
            _coordinates(source, selection=ligand, structure_indices=source_index),
            to_unit="nm",
        )
        moved = puw.get_value(_coordinates(system, selection=ligand_out), to_unit="nm")
        np.testing.assert_allclose(
            moved, np.broadcast_to(fixed, moved.shape), rtol=0, atol=1e-13
        )
        structure_map = [source_index] * len(restored.parents)

        rows = []
        for index, (parent, generation) in enumerate(
            zip(restored.parents, restored.generations, strict=True)
        ):
            region = site.resolve_region(
                source,
                target=system,
                atom_map=atom_map,
                structure_correspondence=structure_map,
                structure_index=source_index,
                target_structure_index=index,
                chemical_state=state,
                expansion="source_members",
            )
            atoms = region["projection"]["exported_target_atom_indices"]
            region_file = output / f"region-{index:03d}.json"
            _write_json(region_file, dict(region))
            interface = bmt.calculate_interface_contacts(
                system,
                participants={"protein": atoms, "benzene": ligand_out},
                cutoff=_CUTOFF,
                structure_index=index,
                source_id=_SOURCE,
                atom_map=atom_map,
                source_structure_index=source_index,
            )
            contacts_file = _contact_filename(index)
            interface.save(output / contacts_file)
            comparison = _contact_changes(
                reference_contacts, _measure_contacts(interface)
            )
            rows.append(
                {
                    "structure_index": index,
                    "parent": int(parent),
                    "generation": int(generation),
                    "region": region_file.name,
                    "coverage": region["projection"]["coverage"],
                    "contacts_file": contacts_file,
                    "contacts": comparison,
                    **_evaluate_site_query(
                        output,
                        system,
                        index,
                        state,
                        atoms,
                        ligand_out,
                        prepared,
                        positive_inventory,
                        region_file,
                    ),
                }
            )

    _credit_bindingmt(
        bmt, recorder, attribution, "examples.ensemble_interface_181l.site_pilot"
    )
    return {
        "schema": _SITE_PILOT_SCHEMA,
        "producers": {
            package.__name__: package.__version__ for package in (enm, msm, pmt, bmt)
        },
        "source": {
            "id": _SOURCE,
            "sha256": source_checksum,
            "structure_index": source_index,
            "chemical_state_index": state,
        },
        "ensemble": _SITE_ENSEMBLE,
        "site": "site.json",
        "benzene": "benzene-prepared.h5msm",
        "reference_site_groups": groups,
        "reference_contact_count": len(reference_contacts),
        "contact_cutoff": _CUTOFF,
        "exclusion_radius": _EXCLUSION_RADIUS,
        "aromatic_control_radius": _CONTROL_RADIUS,
        "positive_query_source": "observed_benzene_aromatic_ring",
        "structures": rows,
    }


@signal(tags=["example", "binding", "ensemble", "site"])
def run_site_pilot(directory, *, amplitude="0.40 angstrom"):
    """Replay a four-structure 181L ensemble through site and exclusion queries."""
    _require("bindingmt", "pharmacophoremt", "rdkit")
    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)
    attribution = {}
    with _capture_attribution(attribution, "181L site exclusion pilot") as recorder:
        report = _calculate_site_pilot(output, amplitude, recorder, attribution)
    return _finish_report(output, report, attribution)


def _saved_file(directory, report, name):
    path = directory / name
    if _checksum(path) != report["files"].get(name):
        raise ValueError(f"{name} does not match the completed ensemble report.")
    return path


def _compare_screen_decisions(static, ensemble):
    static = np.asarray(static, dtype=bool)
    ensemble = np.asarray(ensemble, dtype=bool)
    return {
        "static_matched": int(static.sum()),
        "ensemble_matched": int(ensemble.sum()),
        "matched_by_both": int((static & ensemble).sum()),
        "matched_only_by_ensemble": int((~static & ensemble).sum()),
        "matched_only_by_static": int((static & ~ensemble).sum()),
        "matched_by_neither": int((~static & ~ensemble).sum()),
    }


def _calculate_site_screen(pilot, output, input_report):
    import pharmacophoremt as pmt
    from pharmacophoremt.io import load_json
    from pharmacophoremt.screening import PoseEvaluator

    input_path = pilot / "report.json"
    manifest = json.loads(input_report)
    if manifest.get("schema") != _SITE_PILOT_SCHEMA:
        raise ValueError(f"{input_path} must be a completed 181L site pilot report.")
    structures = manifest["structures"]
    if [row["structure_index"] for row in structures] != list(range(4)):
        raise ValueError("The 181L screen requires query structures 0, 1, 2 and 3.")

    benzene = _saved_file(pilot, manifest, manifest["benzene"])
    prepared = msm.h5msm.read(str(benzene))
    query_paths = [_saved_file(pilot, manifest, row["query"]) for row in structures]
    evaluators = [PoseEvaluator(load_json(str(path))) for path in query_paths]

    # Eight offsets per axis. Each 2 by 2 tile at fixed z gives four nearby
    # placements and uses all four ensemble queries once, with a rotating order.
    levels = np.arange(-3.5, 4.0, 1.0)
    translations, groups = [], []
    with pmt.attribution():
        for block_x, block_y, z in np.ndindex(4, 4, 8):
            group = []
            for lane, (dx, dy) in enumerate(np.ndindex(2, 2)):
                index = len(translations)
                offset = levels[[2 * block_x + dx, 2 * block_y + dy, z]]
                translations.append(offset.tolist())
                pose = msm.structure.translate(
                    prepared, translation=puw.quantity(offset, "angstrom")
                )
                ensemble_index = (block_x + block_y + z + lane) % len(evaluators)
                # Make both calls even when the assigned structure is the reference.
                static = evaluators[0].evaluate(pose, pose_id=index)
                ensemble = evaluators[ensemble_index].evaluate(pose, pose_id=index)
                group.append(
                    {
                        "pose_index": index,
                        "ensemble_structure_index": ensemble_index,
                        "static": _pose_summary(static),
                        "ensemble": _pose_summary(ensemble),
                    }
                )
            groups.append(group)

    offsets = QuantityRecord.from_quantity(
        puw.quantity(translations, "angstrom"),
        field=_SITE_SCREEN_TRANSLATIONS,
        unit="nm",
    ).to_dict()
    _write_json(
        output / "pose-evaluations.json", {"translations": offsets, "groups": groups}
    )
    static_poses = [
        row["static"]["status"] == "matched" for group in groups for row in group
    ]
    ensemble_poses = [
        row["ensemble"]["status"] == "matched" for group in groups for row in group
    ]
    return {
        "schema": _SITE_SCREEN_SCHEMA,
        "producers": {package.__name__: package.__version__ for package in (msm, pmt)},
        "pilot": {
            "report_sha256": sha256(input_report).hexdigest(),
            "files": {
                path.name: manifest["files"][path.name]
                for path in [benzene, *query_paths]
            },
            "queries_in_structure_order": [path.name for path in query_paths],
            "benzene": benzene.name,
        },
        "panel": "translated_benzene_cartesian_grid@1",
        "evaluations": "pose-evaluations.json",
        "budget": {
            "static_structure_index": 0,
            "poses": len(translations),
            "groups": len(groups),
            "poses_per_group": 4,
            "evaluations_per_arm": len(translations),
            "static_counts_in_structure_order": [len(translations), 0, 0, 0],
            "ensemble_counts_in_structure_order": [len(groups)] * len(evaluators),
        },
        "aggregation": "any_complete_pose_match_per_group",
        "pose_matches": _compare_screen_decisions(static_poses, ensemble_poses),
        "group_matches": _compare_screen_decisions(
            [
                any(row["static"]["status"] == "matched" for row in group)
                for group in groups
            ],
            [
                any(row["ensemble"]["status"] == "matched" for row in group)
                for group in groups
            ],
        ),
    }


@signal(tags=["example", "binding", "ensemble", "screening"])
def run_site_screen(pilot_directory, directory):
    """Compare the static and ensemble queries from a saved 181L site pilot."""
    _require("pharmacophoremt")
    pilot = Path(pilot_directory)
    input_report = (pilot / "report.json").read_bytes()
    output = Path(directory)
    output.mkdir(parents=True, exist_ok=False)
    attribution = {}
    with _capture_attribution(attribution, "181L matched-budget site screen"):
        report = _calculate_site_screen(pilot, output, input_report)
    return _finish_report(output, report, attribution)


def _read_interface(directory, report, frame):
    from bindingmt import BindingInterface

    return BindingInterface.read(
        _saved_file(directory, report, _contact_filename(frame)), experimental=True
    )


@signal(tags=["example", "viewer", "ensemble"])
def view_frame(directory, frame=0):
    """Open one saved structure with pocket motion, benzene and contact overlays."""
    _require("bindingmt", "molsysviewer")
    from molsysviewer import MolSysView

    directory = Path(directory)
    report = json.loads((directory / "report.json").read_text(encoding="utf-8"))
    if report.get("schema") != _SCHEMA:
        raise ValueError("Choose a completed report from the 181L ensemble example.")
    if type(frame) is not int or not 0 <= frame < len(report["frames"]):
        raise ValueError(
            f"Choose a structure index from 0 through {len(report['frames']) - 1}."
        )

    reference = _measure_contacts(_read_interface(directory, report, 0))
    current = (
        reference
        if frame == 0
        else _measure_contacts(_read_interface(directory, report, frame))
    )
    changes = _contact_changes(reference, current)
    ensemble = msm.h5msm.read(str(_saved_file(directory, report, _ENSEMBLE)))
    view = MolSysView()
    view.load(
        ensemble,
        structure_indices=[frame],
        label=f"181L and benzene, structure {frame}",
    )
    view.whole.set_representation("cartoon")

    pocket = report["reference_pocket_atom_indices"]
    if pocket:
        view.regions.add(
            atom_indices=pocket,
            representation="ball-and-stick",
            tag="Reference pocket atoms",
        )
        if any(report["frames"][frame]["pocket_displacements_angstrom"]):
            before = _coordinates(ensemble, selection=pocket, structure_indices=0)[0]
            after = _coordinates(view.molsys, selection=pocket, structure_indices=0)[0]
            view.shapes.add_displacement_vectors(
                origins=before,
                vectors=after - before,
                length_scale=6.0,
                tag="Pocket displacement ×6",
            )
    ligand = view.regions.add(
        atom_indices=report["ligand_atom_indices"],
        representation="ball-and-stick",
        tag="Fixed benzene",
    )
    ligand.set_color("#e89b32")

    retained = changes["retained"]
    if retained:
        colors = [
            "#b2182b" if delta > 1e-8 else "#2166ac" if delta < -1e-8 else "#777777"
            for delta in changes["distance_changes_angstrom"]
        ]
        view.shapes.add_links(
            atom_pairs=retained,
            radius="0.07 angstrom",
            color=colors,
            tag="Retained contacts",
        )
    for name, color in (("gained", "#16855b"), ("lost", "#9151a5")):
        if pairs := changes[name]:
            view.shapes.add_links(
                atom_pairs=pairs,
                radius="0.07 angstrom",
                color=color,
                tag=f"{name.capitalize()} contacts",
            )

    rings = report["ligand_aromatic_rings"]
    if rings:
        view.shapes.add_rings(
            centers=puw.quantity([ring["center_nm"] for ring in rings], "nm"),
            normals=[ring["normal"] for ring in rings],
            radii=puw.quantity([ring["radius_nm"] for ring in rings], "nm"),
            thickness="0.05 angstrom",
            colors=["#7756c0"],
            tag="Benzene aromatic ring",
        )
    view.camera.focus_selection(_LIGAND, duration="0 ms")
    return view


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    generate = commands.add_parser("run", help="calculate and save an ensemble")
    generate.add_argument("directory", type=Path, help="new output directory")
    generate.add_argument(
        "--amplitude", default="0.15 angstrom", help="node RMS displacement"
    )
    generate.add_argument("--seed", type=int, default=79)
    generate.add_argument(
        "--sparse-modes", action="store_true", help="use certified Rust low modes"
    )
    pilot = commands.add_parser(
        "site-pilot", help="replay a saved ensemble through site exclusion queries"
    )
    pilot.add_argument("directory", type=Path, help="new output directory")
    pilot.add_argument(
        "--amplitude", default="0.40 angstrom", help="node RMS displacement"
    )
    screen = commands.add_parser(
        "site-screen", help="compare static and ensemble queries on identical poses"
    )
    screen.add_argument(
        "pilot_directory", type=Path, help="completed site-pilot directory"
    )
    screen.add_argument("directory", type=Path, help="new output directory")
    render = commands.add_parser(
        "view", help="export a saved structure as standalone HTML"
    )
    render.add_argument("directory", type=Path)
    render.add_argument("--frame", type=int, default=0)
    args = parser.parse_args()
    if args.command == "run":
        report = run(
            args.directory,
            amplitude=args.amplitude,
            seed=args.seed,
            sparse_modes=args.sparse_modes,
        )
        print(
            f"Saved {len(report['frames'])} structures in {args.directory / 'report.json'}"
        )
    elif args.command == "site-pilot":
        report = run_site_pilot(args.directory, amplitude=args.amplitude)
        print(
            f"Saved {len(report['structures'])} site projections in {args.directory / 'report.json'}"
        )
    elif args.command == "site-screen":
        report = run_site_screen(args.pilot_directory, args.directory)
        print(
            f"Saved {report['budget']['evaluations_per_arm']} evaluations per arm "
            f"in {args.directory / 'report.json'}"
        )
    else:
        output = args.directory / f"frame-{args.frame:03d}.html"
        if output.exists():
            parser.error(f"{output} already exists")
        view = view_frame(args.directory, frame=args.frame)
        view.export.html(
            str(output), title=f"181L and benzene · Structure {args.frame}"
        )
        print(f"Saved {output}")


if __name__ == "__main__":
    main()
