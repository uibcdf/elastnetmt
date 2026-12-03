"""Replay fixed 3LKF pockets through TopoMT, ElastNetMT and AlloMT."""

import argparse
import json
from hashlib import file_digest
from pathlib import Path
from tempfile import TemporaryDirectory

import molsysmt as msm
import numpy as np
from allomt import (
    ReceptorContext,
    SiteScore,
    assess_sites,
    assess_spectral_site_evidence,
)
from topomt.third_party import fpocket

import elastnetmt as enm

_RANK_SOURCE = "ElastNetMT PocketRanking with ProDy local hydrophobic density screening"


def _rank_scores(rankings, sites):
    scores = {label: [] for label in sites}
    for ranking in rankings:
        method = ranking.parameters["method"]
        for label in sites:
            scores[label].append(
                SiteScore(
                    "residue group coverage",
                    ranking.pockets[label]["coverage"],
                    "dimensionless",
                    method,
                    _RANK_SOURCE,
                )
            )
        for criterion, order in (
            ("maximum", ranking.by_maximum),
            ("median", ranking.by_median),
        ):
            ranks = {label: position for position, label in enumerate(order, start=1)}
            for label in sites:
                scores[label].append(
                    SiteScore(
                        f"pocket rank by {criterion} residue z score",
                        ranks.get(label),
                        "dimensionless",
                        method,
                        _RANK_SOURCE,
                    )
                )
    return scores


def compare(pdb_file, output_dir):
    """Validate archive readback, original pocket memberships and consumer scores."""
    with pdb_file.open("rb") as stream:
        source_id = f"3LKF:sha256:{file_digest(stream, 'sha256').hexdigest()}"
    source = msm.convert(str(pdb_file), to_form="molsysmt.MolSys")
    pockets = fpocket.load_topography(source, pdb_file=pdb_file, output_dir=output_dir)
    sites = {
        label: tuple(map(int, pocket.atom_indices)) for label, pocket in pockets.items()
    }
    assert len(sites) == 7
    groups = np.asarray(msm.get(source, element="atom", group_index=True))
    receptor = ReceptorContext(source_id, "submitted 3LKF structure", tuple(groups))
    model = enm.GaussianNetworkModel(
        source,
        selection='group_type == "amino acid" and atom_name == "CA"',
        cutoff="10 angstrom",
        engine="rust",
        pbc=False,
    )
    node_groups = groups[model.atom_indices]
    site_groups = {label: set(groups[list(atoms)]) for label, atoms in sites.items()}
    cohort = np.flatnonzero(
        np.isin(node_groups, list(set.union(*site_groups.values())))
    )
    tryptophans = msm.select(source, 'group_name == "TRP" and atom_name == "CA"')
    trp_nodes = cohort[np.isin(model.atom_indices[cohort], tryptophans)]
    assert len(cohort) == 76 and len(trp_nodes) == 5
    with enm.attribution():
        essa = enm.scan_residues(model, cohort, reference_modes=5, candidate_modes=9)
        essa2 = enm.scan_essa2(model, trp_nodes, n_modes=5)
        rankings = [enm.rank_essa_pockets(scan, pockets) for scan in (essa, essa2)]
    with TemporaryDirectory() as directory:
        path = Path(directory) / "essa-scan.npz"
        essa.save(path)
        observed = assess_spectral_site_evidence(
            receptor, sites, essa=enm.load_result(path)
        )
        reopened_rankings = []
        for rank in rankings:
            path = Path(directory) / f"{rank.parameters['method']}.npz"
            rank.save(path)
            restored = enm.load_result(path)
            assert restored == rank
            reopened_rankings.append(restored)

    for label, measurement in observed.measurements["essa_mean_shift"].items():
        scored = np.isin(essa.targets, list(site_groups[label]))
        assert not measurement.missing_groups
        np.testing.assert_allclose(
            measurement.score.value, np.mean(essa.mean_shift_percent[scored])
        )

    # POC-2 is a fixed receiver selection for this check of the atom axes.
    received = assess_sites(
        model.perturbation_response(n_modes=5),
        receptor=receptor,
        sites=sites,
        functional_atoms=sites["POC-2"],
        site_scores=_rank_scores(reopened_rankings, sites),
    )
    for site in received.sites:
        label = site.site_id
        assert site.site_atoms == sites[label]
        expected_nodes = model.atom_indices[
            np.isin(node_groups, list(site_groups[label]))
        ]
        np.testing.assert_array_equal(site.source_atoms, expected_nodes)
        assert not site.unmapped_site_atoms

    orders = {}
    for rank in rankings:
        method = rank.parameters["method"]
        orders[method] = {}
        for site in received.sites:
            coverage = next(
                score
                for score in site.scores
                if score.method == method and score.quantity == "residue group coverage"
            )
            assert coverage.value == rank.pockets[site.site_id]["coverage"]
        for criterion, expected in (
            ("maximum", rank.by_maximum),
            ("median", rank.by_median),
        ):
            ranked = {}
            for site in received.sites:
                measure = next(
                    score
                    for score in site.scores
                    if score.method == method
                    and score.quantity == f"pocket rank by {criterion} residue z score"
                )
                if measure.value is not None:
                    ranked[measure.value] = site.site_id
            order = tuple(ranked[key] for key in sorted(ranked))
            assert order == expected
            orders[method][criterion] = order
    return {
        "source": source_id,
        "network_nodes": model.n_nodes,
        "pockets": len(sites),
        "essa_targets": len(essa.targets),
        "essa2_targets": essa2.targets,
        "essa2_rotamer_counts": essa2.rotamer_counts,
        "essa2_missing_groups_by_pocket": {
            label: len(row["missing_groups"])
            for label, row in rankings[1].pockets.items()
        },
        "rank_order_received_by_allomt": orders,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "pdb_file", type=Path, help="TopoMT's submitted 3LKF.pdb fixture"
    )
    parser.add_argument(
        "output_dir", type=Path, help="Saved fpocket 3LKF_out directory"
    )
    options = parser.parse_args()
    print(json.dumps(compare(options.pdb_file, options.output_dir), indent=2))
