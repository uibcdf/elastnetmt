"""Post-score checks of soft modes, endpoint records and rank ties in NH-R3."""

import argparse
import json
from pathlib import Path

import molsysmt as msm
import numpy as np
from scipy.stats import spearmanr

import elastnetmt as enm
from elastnetmt._ackredit import record

from . import amide_free as model
from . import amide_free_score as score
from . import amide_structures as inputs
from . import interface_resolution as ir
from . import mbp_partner as mb


def read():
    pred, digest = score.read_frozen(score.PRED)
    result = json.loads(score.RESULT.read_text())
    score.verify_result(pred, digest, result)
    return pred, result


def regional_motion(rec, mode, measured):
    """How closely does the mode move all measured triplets as one rigid body?"""
    triplets = rec.indices[measured, None] + np.arange(-1, 2)
    sites = np.unique(triplets)
    rigid = ir.rigid_basis(rec.xyz[sites], 3)
    local = mode.reshape(-1, 3)[sites].ravel()
    residual = local - rigid @ (rigid.T @ local)
    derivatives = rec.derivatives[measured]
    axes = 3 * np.searchsorted(sites, triplets)[:, :, None] + np.arange(3)

    def energy(vector):
        fields = vector[axes].reshape(len(triplets), 9)
        return np.sum(np.einsum("nij,nj->ni", derivatives, fields) ** 2)

    amplitude = energy(local)
    return dict(
        nodes=len(sites),
        rigid_share=float(1 - residual @ residual / (local @ local))
        if local @ local
        else None,
        residual_angular_ratio=float(energy(residual) / amplitude)
        if amplitude
        else None,
    )


def modal_check(rec, law, raw, measured, scale):
    """Project out rigid motions first and sum variances in the internal basis."""
    network = ir.network(rec.source, rec.ca, law)
    h = network.get_force_constant_matrix()
    rigid = ir.rigid_basis(rec.xyz, 3)
    internal = np.linalg.qr(rigid, mode="complete")[0][:, 6:]
    eig, vec = np.linalg.eigh(internal.T @ h @ internal)
    if eig[0] <= mb.ATOL or np.isclose(eig[0], eig[1], atol=1e-10, rtol=1e-8):
        raise ValueError("Unresolved lowest mode")
    modes = internal @ vec
    axes = 3 * rec.indices[:, None] + np.arange(-3, 6)
    angular = rec.derivatives @ modes[axes]
    by_mode = np.sum(angular**2, axis=1) / eig
    total = by_mode.sum(axis=1)
    expected = np.array(raw["amplitude"])
    np.testing.assert_allclose(total, expected, atol=mb.ATOL, rtol=1e-6)
    np.testing.assert_array_equal(
        (network.contact_weights > 0).sum(axis=1)[rec.indices], raw["degree"]
    )
    first = np.sum(modes[:, 0].reshape(-1, 3) ** 2, axis=1)
    rebuilt = np.exp(np.log(scale["median_order"]) * (total / scale["amplitude"]))
    return dict(
        minimum_stiffness=float(eig[0]),
        condition_number=float(eig[-1] / eig[0]),
        mode_one_terminal_share=float(first[:5].sum() + first[-5:].sum()),
        mode_one_region=regional_motion(rec, modes[:, 0], measured),
        mode_one_site=int(np.argmax(first) + 1 + rec.mapping["offset"]),
        mode_one_angular_share=float(
            by_mode[measured, 0].sum() / total[measured].sum()
        ),
        max_relative_error=float(np.max(np.abs(total / expected - 1))),
        max_order_difference=float(np.max(np.abs(rebuilt - raw["orders"]["anm"]))),
    )


def diagnose(directory):
    import ackredit

    pred, result = read()
    families = {}
    versions = dict(
        elastnetmt=enm.__version__,
        molsysmt=msm.__version__,
        numpy=np.__version__,
        ackredit=ackredit.__version__,
    )
    with (
        ackredit.capture("NH-R3 internal spectrum audit", context=versions) as cap,
        enm.attribution(),
    ):
        for code, case in model.panel().items():
            path = directory / (code + ".cif")
            if mb.digest(path) != case["cif"]:
                raise ValueError("Changed source")
            system = msm.convert(str(path), to_form="molsysmt.MolSys")
            entry = pred["predictions"][code]
            pos = result["scores"]["families"][code]["mask"]["selected"]
            measured = np.isin(entry["mapping"]["positions"], pos)
            rows = []
            for row in entry["structures"]:
                i = row["structure_index"]
                rec = inputs.prepare(
                    system,
                    chain="A",
                    sequence=case["sequence"][: case["end"]],
                    offset=case["begin"] - case["first"],
                    first=case["first"],
                    structure_index=i,
                )
                if rec.mapping != entry["mapping"]:
                    raise ValueError("Changed receptor map")
                rows.append(
                    dict(
                        structure_index=i,
                        **{
                            law: modal_check(
                                rec, law, raw, measured, pred["scales"][law]
                            )
                            for law, raw in row["models"].items()
                        },
                    )
                )
            families[code] = rows
        record("NH-R3 spectral check", [f"molsysmt:{msm.__version__}"])
    return dict(
        inputs={p.name: mb.digest(p) for p in (score.PRED, score.RESULT)},
        versions=versions,
        families=families,
        attribution=cap.attribution.to_dict(),
    )


def observations(pred, result):
    """Independently recompute the metrics and flag ambiguous zero/zero records."""
    out = {}
    for code, entry in pred["predictions"].items():
        panel = result["scores"]["families"][code]
        sites = panel["mask"]
        position = np.array(sites["selected"])
        y = np.array(sites["observed"])
        fits = {i: fit for i, _, _, fit in result["targets"][code]}
        flagged = np.array(
            [
                val == 0 and fits[k] not in ("", ".", "?") and float(fits[k]) == 0
                for k, val in zip(position, y, strict=True)
            ]
        )
        check = {"zero_zero": position[flagged].tolist()}
        for law, ref in pred["scales"].items():
            x = score.values(entry, law, position, ref["median_order"])
            table = panel[law]["all"]["profiles"]
            for name, values in x.items():
                for row, expected in zip(
                    values, table[name]["per_structure"], strict=True
                ):
                    np.testing.assert_allclose(
                        expected["mae"],
                        np.linalg.norm(row - y, ord=1) / len(y),
                        atol=1e-14,
                        rtol=0,
                    )
                    if name == "constant":
                        if expected["spearman"] is not None:
                            raise ValueError("Undefined rank")
                    else:
                        np.testing.assert_allclose(
                            expected["spearman"],
                            spearmanr(row, y).statistic,
                            atol=1e-14,
                            rtol=0,
                        )
            ties = {}
            for k in ("anm", "packing"):
                ties[k] = [
                    i
                    for i, (a, b) in enumerate(zip(x[k], x["half_" + k], strict=True))
                    if len(np.unique(a)) != len(np.unique(b))
                ]
            check[law] = dict(half_step_ties=ties)
            if np.any(flagged):
                sensitivity = score.summarize(
                    {k: v[:, ~flagged] for k, v in x.items()}, y[~flagged]
                )
                check[law]["excluding_zero_zero"] = {
                    name: d["average"] for name, d in sensitivity["profiles"].items()
                }
        out[code] = check
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coordinates", type=Path)
    args = parser.parse_args()
    output = diagnose(args.coordinates) if args.coordinates else observations(*read())
    print(json.dumps(output, indent=2, allow_nan=False))
