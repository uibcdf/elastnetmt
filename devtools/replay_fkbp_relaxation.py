"""Compare the four retained stages of the PharmacophoreMT FKBP12 study."""

import argparse
import json
from hashlib import file_digest
from pathlib import Path

import ackredit
import molsysmt as msm
import numpy as np

import elastnetmt as enm
from devtools.representation_inputs import credit_structure
from elastnetmt import pyunitwizard as puw

METHOD = "PharmacophoreMT #219"
INPUTS = {
    "report.json": "71f97e55664dd6ef8d380eb3445dccbf8bfbdb0ff5520c56b4c2d68d645682b7",
    "2ppp_A/0.04-relaxed.zip": "e918076c4e9e2d164a568d60736bdd0b099753c1b3fb74e448b941400f3251c0",
    "2ppp_A/relaxed-parent.npy": "d9542da2194cfd423e945a13c9445e5c19537d761aee0391c4d611a141813e76",
}


def _study_rows(source, motion):
    parent = source["relaxed_parent"]["endpoints"]
    baseline = parent["signed_nm"]
    archive_rows = source["groups"]["0.04"]["relaxed"]
    for measured, saved in zip(motion["rows"], archive_rows, strict=True):
        if measured["draw"] != saved["draw"]:
            raise ValueError("Saved FKBP draw identity changed")
        proposal = saved["proposal"].get("signed_nm")
        final = saved["final"].get("signed_nm")
        yield dict(
            **measured,
            frozen_target_projection_nm=dict(
                parent=0.0,
                proposal=proposal,
                final=final,
                relaxed_parent=baseline,
                final_vs_relaxed_parent=None if final is None else final - baseline,
            ),
            destination_reproduced=saved["final"].get("reproduced"),
            refinement=saved["relaxation"],
        )


def run(directory):
    for relative, expected in INPUTS.items():
        with (directory / relative).open("rb") as stream:
            if file_digest(stream, "sha256").hexdigest() != expected:
                raise ValueError(f"Changed PharmacophoreMT input {relative}")
    source = json.loads((directory / "report.json").read_text())["2ppp_A"]
    samples = enm.load_result(directory / "2ppp_A/0.04-relaxed.zip")
    np.testing.assert_array_equal(samples.parents, [-1] + [0] * 13)
    parent_control = msm.extract(samples.molecular_system, structure_indices=0)
    coordinates = np.load(directory / "2ppp_A/relaxed-parent.npy", allow_pickle=False)
    msm.set(parent_control, coordinates=puw.quantity(coordinates[None], "nm"))

    with ackredit.capture("FKBP12 parent and proposal relaxation replay") as cap:
        credit_structure("2PPP")
        doi = "10.1093/nar/gkad1084"
        key = f"doi:{doi}"
        ackredit.register_item(id=key, doi=doi, type="article", title="ATLAS")
        ackredit.track_item(
            key, roles=["reference_data"], context={"entry": "2ppp_A", "study": METHOD}
        )
        with enm.attribution():
            motion = enm.inspect_sampled_motion(
                samples,
                projection_atoms=source["mapping"]["tyr"],
                projection_fit_atoms=source["mapping"]["anchors"],
                relaxed_parents=parent_control,
                relaxed_parent_structure_indices=[0],
            )
    motion["rows"] = list(_study_rows(source, motion))
    return dict(
        study=METHOD,
        inputs_sha256=INPUTS,
        standard_units=puw.configure.report()["standard_units"],
        input_target=source["target"],
        parent_control=source["relaxed_parent"]["report"],
        motion=motion,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="the retained #219 run directory")
    parser.add_argument("--unit", choices=("nm", "angstrom"), default="nm")
    args = parser.parse_args()
    with puw.context(
        standard_units=[args.unit, "ps", "radians", "K", "kJ/mol", "kJ/mol/nm", "1/ps"]
    ):
        print(json.dumps(run(args.directory), indent=2, allow_nan=False))
