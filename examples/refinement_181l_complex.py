"""Refine 181L using the benzene topology in ParmEd's solvent test fixture."""

import argparse
import json
from contextlib import nullcontext
from hashlib import file_digest
from pathlib import Path

import molsysmt as msm
import numpy as np
from depdigest import check_dependency, is_installed
from ensemble_interface_181l import _prepare_benzene

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw


def _bond_pairs(molecular_system):
    bonds = msm.get(molecular_system, element="bond", bonded_atom_pairs=True)
    return {tuple(sorted(pair)) for pair in bonds}


def _parameter_order(benzene):
    bonds = _bond_pairs(benzene)
    hydrogens = msm.select(benzene, selection='atom_type == "H"')
    parents = {}
    for hydrogen in hydrogens:
        (parent,) = [
            next(iter(set(pair) - {hydrogen})) for pair in bonds if hydrogen in pair
        ]
        parents[parent] = hydrogen
    return msm.permute_atoms(benzene, [*range(6), *(parents[i] for i in range(6))])


def _energy(system, template):
    context = msm.convert(
        system,
        to_form="openmm.Context",
        coordinates=msm.get(template, coordinates=True),
        platform="Reference",
    )
    return float(
        puw.get_value(
            msm.molecular_mechanics.get_potential_energy(context), to_unit="kJ/mol"
        )
    )


def run(baseline_archive, ligand_topology, directory):
    """Save the refined complex, the exact mechanical model and its provenance."""
    import parmed
    from openmm import XmlSerializer, app

    directory = Path(directory)
    directory.mkdir(parents=True)
    fixture = Path(ligand_topology)
    with fixture.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    attribution = nullcontext()
    item = {
        "id": f"software:parmed:{parmed.__version__}",
        "title": "ParmEd",
        "type": "software",
        "url": "https://github.com/ParmEd/ParmEd",
        "version": parmed.__version__,
    }
    if is_installed("ackredit"):
        import ackredit

        attribution = ackredit.capture("181L parameterized complex")

    baseline = enm.RefinedModePath.load(baseline_archive)
    data = msm.systems["T4 lysozyme L99A"]
    protein = msm.convert(
        data["t4_lysozyme_L99A.h5msm"], selection='molecule_type == "protein"'
    )
    source = msm.convert(data["181l.pdb"])
    with enm.attribution(), attribution as capture:
        observed = _prepare_benzene(
            source, msm.select(source, selection='group_name == "BNZ"')
        )
        preparation = msm.build.add_missing_hydrogens(
            observed,
            pH=None,
            mode="fixed_chemical_state",
            engine="RDKit",
            return_report=True,
        )
        benzene = _parameter_order(preparation["molecular_system"])
        observed_xyz = msm.get(observed, coordinates=True)
        np.testing.assert_array_equal(
            puw.get_value(
                msm.get(benzene, selection=np.arange(6), coordinates=True), to_unit="nm"
            ),
            puw.get_value(observed_xyz, to_unit="nm"),
        )
        solvent_sample = parmed.load_file(str(fixture))
        atoms = next(
            residue.atoms
            for residue in solvent_sample.residues
            if residue.name == "ZFH"
        )
        ligand = solvent_sample[[atom.idx for atom in atoms]].copy(parmed.Structure)
        assert [atom.name for atom in ligand.atoms] == [
            f"{symbol}{i}" for symbol in ("C", "H") for i in range(1, 7)
        ]
        if _bond_pairs(benzene) != {
            tuple(sorted((bond.atom1.idx, bond.atom2.idx))) for bond in ligand.bonds
        }:
            raise ValueError(
                "The benzene fixture and prepared molecule must have the same mapped bonds."
            )
        native = msm.convert(
            protein,
            to_form="openmm.System",
            constraints="none",
            non_bonded_method="no cutoff",
        )
        mechanics = parmed.openmm.load_topology(
            msm.convert(protein, to_form="openmm.Topology"), native
        )
        options = dict(
            nonbondedMethod=app.NoCutoff,
            constraints=None,
            rigidWater=False,
            removeCMMotion=False,
        )
        reference_energy = _energy(native, protein)
        imported_energy = _energy(mechanics.createSystem(**options), protein)
        np.testing.assert_allclose(imported_energy, reference_energy, rtol=0, atol=1e-5)
        complex_system = msm.add(protein, benzene, in_place=False)
        complex_model = (mechanics + ligand).createSystem(**options)
        complex_energy = _energy(complex_model, complex_system)
        if capture is not None:
            ackredit.register_item(**item)
            ackredit.track_item(
                item["id"],
                roles=["executed_software"],
                context={"parameter_fixture_sha256": digest},
            )
        result = enm.refine_mode_path(
            baseline.targets,
            complex_system,
            atom_map=baseline.atom_map,
            openmm_system=complex_model,
            restraint_strength="20000 kJ/mol/nm**2",
            max_iterations=1200,
        )
    result.save(directory / "refined-complex.npz")
    (directory / "openmm-model.xml").write_text(XmlSerializer.serialize(complex_model))
    report = {
        "parameters_sha256": digest,
        "source_topology": fixture.name,
        "software": item,
        "ackredit": None if capture is None else capture.attribution.to_dict(),
        "protein_energy": {"value": reference_energy, "unit": "kJ/mol"},
        "imported_protein_energy": {"value": imported_energy, "unit": "kJ/mol"},
        "initial_complex_energy": {"value": complex_energy, "unit": "kJ/mol"},
        "observed_benzene_atom_indices": msm.select(
            complex_system, selection='group_name == "BNZ" and atom_type == "C"'
        ),
    }
    (directory / "model-provenance.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "baseline_archive", help="Protein path strength-20000-steps-4.npz"
    )
    parser.add_argument(
        "ligand_topology", help="ParmEd benzene_cyclohexane_10_500.prmtop fixture"
    )
    parser.add_argument("directory", help="New directory for the complex and model")
    inputs = parser.parse_args()
    for provider in ("parmed", "rdkit", "openmm"):
        check_dependency(provider, caller="181L complex refinement example")
    path = run(inputs.baseline_archive, inputs.ligand_topology, inputs.directory)
    print(f"Converged structures: {sum(path.converged)}/{len(path.converged)}")
