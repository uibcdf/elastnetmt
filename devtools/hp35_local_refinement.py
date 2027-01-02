"""Compare fixed HP35 proposals at a bounded Reference minimization endpoint."""

import argparse
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import ackredit
import molsysmt as msm
import numpy as np
import openmm

import elastnetmt as enm
from elastnetmt._private.mechanics import minimization_report_record


def run(iterations):
    source = msm.systems["chicken villin HP35"]["chicken_villin_HP35.h5msm"]
    model = enm.AnisotropicNetworkModel(source, cutoff="12 angstrom", pbc=False)
    pair = [6, 7]
    assert pair in msm.get(
        model.molecular_system, element="bond", bonded_atom_pairs=True
    )
    optimizer = []

    def relax(system):
        result = msm.molecular_mechanics.potential_energy_minimization(
            system,
            platform="Reference",
            max_iterations=iterations,
            force_tolerance="10 kJ/mol/nm",
            return_report=True,
        )
        optimizer.append(minimization_report_record(result["report"]))
        return result["molecular_system"]

    with ackredit.capture("HP35 bounded refinement") as cap, enm.attribution():
        samples = enm.sample_conformations(
            model,
            output_selection="all",
            mode_indices=[0, 2],
            relative_coefficients=[[-1, 0], [1, 1]],
            amplitude="0.2 angstrom",
            interpolation_scope="component",
            generations=1,
            max_parents=2,
            clustering="average",
            cluster_radius="0.001 angstrom",
            refine=relax,
            retain_proposal_coordinates=True,
        )
        with TemporaryDirectory() as temp:
            path = Path(temp) / "hp35.npz"
            samples.save(path)
            report = enm.inspect_sampled_motion(
                path, pair, projection_fit_atoms=samples.node_atom_indices
            )
        with ackredit.scope("relax"):
            version = openmm.__version__
            software = f"software:openmm:{version}"
            ackredit.register_item(
                id=software,
                type="software",
                title="OpenMM",
                version=version,
                url="https://openmm.org",
            )
            ackredit.track_item(
                software,
                roles=["executed_software"],
                context={"software": "openmm", "version": version},
            )
            doi = "10.1007/BF01589116"
            key = "doi:" + doi
            ackredit.register_item(
                id=key,
                doi=doi,
                type="article",
                year=1989,
                authors=["Liu, Dong C.", "Nocedal, Jorge"],
                title="On the limited memory BFGS method for large scale optimization",
            )
            ackredit.track_item(
                key, roles=["scientific_criterion"], context={"method": "L-BFGS"}
            )
    assert len(optimizer) == len(samples.proposal_history)
    return dict(
        system_sha256=sha256(Path(source).read_bytes()).hexdigest(),
        versions={m.__name__: m.__version__ for m in (enm, msm, np, openmm)},
        cutoff_angstrom=12,
        interpolation_scope="component",
        platform="Reference",
        max_iterations=iterations,
        optimizer_reports=optimizer,
        measurements=report,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--iterations", type=int, default=900, choices=(30, 900))
    print(json.dumps(run(parser.parse_args().iterations), indent=2, allow_nan=False))
