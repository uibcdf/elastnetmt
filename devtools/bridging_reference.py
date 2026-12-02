"""Replay Ponzoni's published μ-opioid affinity and compare the residue scores."""

import argparse
import json
from hashlib import file_digest
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter
from zipfile import ZipFile

import molsysmt as msm
import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse.csgraph import laplacian
from scipy.stats import spearmanr

from elastnetmt import load_result, mechanical_bridging_scores_from_affinity

_DIGEST = "4166489f2d75592db7be501307f4f27c082d93c2d443d7365b27323bb215ea47"
_ROOT = "SI_additional_data/m-opioid/"
_PUBLISHED_MODES = 19


def _read_fixture(path):
    with path.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != _DIGEST:
            raise ValueError(
                "The supplement does not match the pinned Ponzoni S1 data."
            )
    with ZipFile(path) as archive:
        with archive.open(_ROOT + "domain_decomposition/similarity_matrix.dat") as data:
            rows, columns, weights = np.loadtxt(data).T
        with archive.open(_ROOT + "bridging_score.dat") as data:
            annotated_residues, published = np.loadtxt(data).T
        residue_ids, reconstructed = _reconstruct_affinity(archive)
    size = len(residue_ids)
    affinity = np.zeros((size, size))
    rows, columns = rows.astype(int), columns.astype(int)
    affinity[rows, columns] = affinity[columns, rows] = weights
    # Explicitly protect sequence-adjacent rows in this C-alpha-only replay.
    adjacent = np.flatnonzero(np.diff(residue_ids) == 1)
    protected = np.column_stack((adjacent, adjacent + 1))
    by_id = {int(resid): i for i, resid in enumerate(residue_ids)}
    selected = [by_id[int(resid)] for resid in annotated_residues]
    return affinity, protected, selected, published, reconstructed, annotated_residues


def _reconstruct_affinity(archive):
    distances = []
    axes = []
    with TemporaryDirectory() as directory:
        for code in ("4DKL", "5C1M"):
            pdb = Path(directory, f"{code}.pdb")
            pdb.write_bytes(archive.read(f"{_ROOT}structures/comm_res_{code}_CA.pdb"))
            system = msm.convert(
                str(pdb), to_form="molsysmt.MolSys", get_missing_bonds=False
            )
            axes.append(msm.get(system, element="atom", group_id=True))
            distance = msm.structure.get_distances(system, pbc=False)
            distances.append(
                msm.pyunitwizard.get_value(distance, to_unit="angstrom")[0]
            )
    np.testing.assert_array_equal(*axes)
    contacts = np.mean(distances, axis=0) <= 12
    np.fill_diagonal(contacts, False)
    deviations = np.std(distances, axis=0)
    scale = deviations[contacts].mean()
    return np.asarray(axes[0], dtype=int), np.exp(
        -0.5 * (deviations / scale) ** 2
    ) * contacts


def _trace(affinity, modes):
    values = eigvalsh(laplacian(affinity, normed=True))
    tolerance = 32 * np.finfo(float).eps * len(values) * max(1.0, values[-1])
    positive = values[values > tolerance]
    return np.reciprocal(positive[:modes]).sum()


def _perturbed_traces(affinity, protected, selected, modes=None):
    traces = []
    for node in selected:
        perturbed = affinity.copy()
        neighbors = set(protected[protected[:, 0] == node, 1])
        neighbors.update(protected[protected[:, 1] == node, 0])
        removed = [
            index for index in np.flatnonzero(affinity[node]) if index not in neighbors
        ]
        perturbed[node, removed] = perturbed[removed, node] = 0.0
        traces.append(_trace(perturbed, modes))
    return np.asarray(traces)


def _published_profile(affinity, protected, selected, published, annotated_residues):
    positions = {node: index for index, node in enumerate(selected)}
    links = np.array(
        [
            (positions[i], positions[j])
            for i, j in protected
            if i in positions and j in positions
        ]
    )
    graph = affinity[np.ix_(selected, selected)]
    result = mechanical_bridging_scores_from_affinity(
        graph, links, bridging_modes=_PUBLISHED_MODES
    )
    result.parameters["reference_residue_ids"] = annotated_residues.astype(int).tolist()
    result.parameters["reference_supplement_sha256"] = _DIGEST
    with TemporaryDirectory() as directory:
        archive = Path(directory, "published-bridging.npz")
        result.save(archive)
        reopened = load_result(archive)
    assert reopened.parameters == result.parameters
    np.testing.assert_array_equal(result.perturbed_trace, reopened.perturbed_trace)
    dense = _perturbed_traces(graph, links, range(len(graph)), _PUBLISHED_MODES)
    np.testing.assert_allclose(reopened.perturbed_trace, dense, atol=1e-10, rtol=0)
    # The table is serialized at four decimal places and coordinates at three.
    np.testing.assert_allclose(reopened.perturbed_trace, published, atol=6e-5, rtol=0)
    return {
        "graph_nodes": len(graph),
        "positive_modes": _PUBLISHED_MODES,
        "protected_pairs": len(links),
        "intact_trace": result.parameters["intact_trace"],
        "max_dense_trace_difference": float(
            np.max(np.abs(dense - reopened.perturbed_trace))
        ),
        "max_published_difference": float(
            np.max(np.abs(reopened.perturbed_trace - published))
        ),
        "rows_matching_at_four_decimals": int(
            np.count_nonzero(np.round(reopened.perturbed_trace, 4) == published)
        ),
        "published_spearman": float(
            spearmanr(published, reopened.perturbed_trace).statistic
        ),
    }


def compare(path):
    """Compare the full Eq. 4 result and the convention used in the table."""
    affinity, protected, selected, published, reconstructed, labels = _read_fixture(
        path
    )
    np.testing.assert_allclose(reconstructed, affinity, atol=5e-7, rtol=0)
    started = perf_counter()
    result = mechanical_bridging_scores_from_affinity(
        affinity, protected, nodes=selected
    )
    elapsed = perf_counter() - started
    baseline = _trace(affinity, None)
    scores = _perturbed_traces(affinity, protected, selected) - baseline
    np.testing.assert_allclose(result.parameters["intact_trace"], baseline, atol=1e-10)
    np.testing.assert_allclose(result.scores, scores, atol=1e-10, rtol=0)
    residual = published - result.scores
    offset = float(np.median(residual))
    return {
        "supplement_sha256": _DIGEST,
        "affinity_sha256": result.parameters["affinity_sha256"],
        "graph_nodes": len(affinity),
        "annotated_positions": len(selected),
        "intact_trace": float(baseline),
        "max_dense_score_difference": float(np.max(np.abs(result.scores - scores))),
        "published_spearman": float(spearmanr(published, result.scores).statistic),
        "published_median_offset": offset,
        "max_residual_after_offset": float(np.max(np.abs(residual - offset))),
        "native_seconds": elapsed,
        "reconstructed_affinity_max_difference": float(
            np.max(np.abs(reconstructed - affinity))
        ),
        "published_table": _published_profile(
            reconstructed, protected, selected, published, labels
        ),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "supplement", type=Path, help="Ponzoni et al. S1 Additional Data ZIP"
    )
    options = parser.parse_args()
    print(json.dumps(compare(options.supplement), indent=2))
