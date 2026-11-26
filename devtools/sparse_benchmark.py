"""Measure a sparse GNM or ANM in a fresh process and verify its spectrum."""

import argparse
import json
import math
import platform
import sys
from pathlib import Path

from .enm_benchmark import measure, peak_rss_bytes


def run(args):
    import molsysmt as msm
    import numpy as np
    import scipy
    from molsysmt.native import MolSys, Structures
    from scipy.sparse import csr_matrix, diags
    from scipy.sparse.linalg import LinearOperator, eigsh
    from scipy.spatial import cKDTree
    from threadpoolctl import threadpool_info, threadpool_limits

    import elastnetmt as enm
    from elastnetmt import _rust
    from elastnetmt import pyunitwizard as puw

    n = args.nodes
    rng = np.random.default_rng(817)
    if args.geometry == "chain":
        xyz = np.column_stack((np.arange(n) * 0.2, np.zeros((n, 2))))
    else:
        xyz = rng.uniform(0, 3 * (n / 1200) ** (1 / 3), (n, 3))
    source = MolSys(n_atoms=n)
    source.structures = Structures(coordinates=puw.quantity(xyz[None], "nm"))
    directional = args.model == "anm"
    factory = enm.AnisotropicNetworkModel if directional else enm.GaussianNetworkModel
    with threadpool_limits(limits=1):
        rss_baseline = peak_rss_bytes()
        model, prepare = measure(
            lambda: factory(
                source, selection="all", cutoff=f"{args.cutoff} nm", pbc=False
            )
        )
        samples = []
        queries = []
        spectra = []
        for _ in range(args.repeats):
            spectrum, duration = measure(
                lambda: model.get_low_modes(
                    args.modes, solver=args.solver, eigen_tolerance=1e-10
                )
            )
            spectra.append(spectrum)
            samples.append(duration)
            _, query = measure(
                lambda: spectrum.perturbation_response(
                    sources=range(12), receivers=range(48)
                )
            )
            queries.append(query)
        rss_modes = peak_rss_bytes()
        scan = None
        if args.pockets:
            tree = cKDTree(xyz)
            pockets = {
                str(node): tree.query(xyz[node], k=12)[1].tolist()
                for node in np.linspace(0, n - 1, args.pockets, dtype=int)
            }
            result, elapsed = measure(
                lambda: enm.scan_pockets(
                    model,
                    pockets,
                    sparse=True,
                    reference_modes=5,
                    candidate_modes=9,
                    matching="independent",
                    eigen_tolerance=1e-10,
                )
            )
            scan = {
                "pockets": len(pockets),
                "seconds": elapsed,
                "peak_rss_bytes": peak_rss_bytes(),
            }
            assert set(result.ranking) == pockets.keys()
            assert np.isfinite(result.percent_shifts).all()

        pairs = cKDTree(xyz).query_pairs(args.cutoff, output_type="ndarray")
        u, v = pairs.T
        k = args.modes
        if directional:
            delta = xyz[v] - xyz[u]
            directions = delta / np.linalg.norm(delta, axis=1, keepdims=True)
            cartesian = np.arange(3)
            columns = np.r_[
                (3 * u[:, None] + cartesian).ravel(),
                (3 * v[:, None] + cartesian).ravel(),
            ]
            row = np.repeat(np.arange(len(u)), 3)
            gradient = csr_matrix(
                (
                    np.r_[-directions.ravel(), directions.ravel()],
                    (np.r_[row, row], columns),
                ),
                shape=(len(u), n * 3),
            )
            operator = gradient.T @ gradient
            rigid = np.concatenate(
                (
                    np.broadcast_to(np.eye(3), (n, 3, 3)),
                    np.cross(
                        np.eye(3)[:, None, :], xyz[None] - xyz.mean(axis=0)
                    ).transpose(1, 2, 0),
                ),
                axis=2,
            )
            rigid, _ = np.linalg.qr(rigid.reshape(n * 3, 6))
            np.testing.assert_allclose(operator @ rigid, 0, atol=1e-11)
            shift = 2 * np.asarray(abs(operator).sum(axis=1)).max()
            lifted = LinearOperator(
                operator.shape,
                matvec=lambda x: operator @ x + shift * (rigid @ (rigid.T @ x)),
            )
            values, vectors = eigsh(
                lifted, k=k + 1, which="SA", tol=1e-11, v0=rng.normal(size=n * 3)
            )
            order = np.argsort(values)
            reference, vectors = values[order], vectors[:, order]
            assert reference[0] > 1e-10
        else:
            adjacency = csr_matrix(
                (np.ones(2 * len(u)), (np.r_[u, v], np.r_[v, u])), shape=(n, n)
            )
            operator = diags(np.asarray(adjacency.sum(axis=1)).ravel()) - adjacency
        if args.geometry == "chain":
            indices = np.arange(1, k + 2)
            reference = 4 * np.sin(indices * np.pi / (2 * n)) ** 2
            vectors = np.sqrt(2 / n) * np.cos(
                (np.arange(n)[:, None] + 0.5) * indices * np.pi / n
            )
        elif not directional:
            values, vectors = eigsh(
                operator, k=k + 2, which="SA", tol=1e-11, v0=rng.normal(size=n)
            )
            order = np.argsort(values)
            np.testing.assert_allclose(values[order[0]], 0, atol=1e-11)
            reference, vectors = values[order[1:]], vectors[:, order[1:]]
        basis = vectors[:, :k]
        residual = angle = relative = 0.0
        for spectrum in spectra:
            values = spectrum.get_eigenvalues()
            modes = spectrum.get_modes().reshape(k, -1).T
            diagnostics = spectrum.diagnostics
            np.testing.assert_allclose(values, reference[:k], rtol=1e-8, atol=1e-11)
            assert (
                spectrum.n_zero_modes == (6 if directional else 1)
                and reference[k - 1] < diagnostics.separator < reference[k]
            )
            error = np.linalg.norm(operator @ modes - modes * values, axis=0)
            angle = max(
                angle, float(np.linalg.norm(modes - basis @ (basis.T @ modes), 2))
            )
            residual = max(residual, float(error.max() / diagnostics.operator_bound))
            relative = max(relative, float(np.max(np.abs(values / reference[:k] - 1))))
        assert angle < 1e-6 and residual < 1e-9

        return {
            "case": vars(args) | {"output": str(args.output)},
            "environment": {
                "platform": platform.platform(),
                "python": platform.python_version(),
                "numpy": np.__version__,
                "scipy": scipy.__version__,
                "molsysmt": msm.__version__,
                "elastnetmt": enm.__version__,
                "native_file": _rust.__file__,
                "threadpools": threadpool_info(),
            },
            "edges": len(pairs),
            "mean_degree": 2 * len(pairs) / n,
            "prepare_seconds": prepare,
            "solve_seconds": samples,
            "query_seconds": queries,
            "peak_rss_before_preparation_bytes": rss_baseline,
            "peak_rss_after_modes_bytes": rss_modes,
            "factor_entries": diagnostics.factor_entries,
            "factor_ordering": diagnostics.factor_ordering,
            "independent_residual_over_bound": residual,
            "subspace_sine": angle,
            "max_relative_eigenvalue_error": relative,
            "scan": scan,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=("gnm", "anm"), default="gnm")
    parser.add_argument("--geometry", choices=("chain", "cloud"), required=True)
    parser.add_argument("--nodes", type=int, required=True)
    parser.add_argument("--cutoff", type=float, required=True, help="cutoff in nm")
    parser.add_argument("--modes", type=int, required=True)
    parser.add_argument(
        "--solver", choices=("shift-invert", "lanczos"), default="shift-invert"
    )
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--pockets", type=int, default=0)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.nodes < 48 or not 0 < args.modes < args.nodes - 2 or args.repeats < 1:
        parser.error(
            "use at least 48 nodes, a positive partial mode count and at least one repeat"
        )
    if (
        not 0 <= args.pockets <= args.nodes
        or not math.isfinite(args.cutoff)
        or args.cutoff <= 0
    ):
        parser.error("use a positive cutoff and a nonnegative pocket count")
    if args.geometry == "chain" and (
        args.model != "gnm" or not 0.2 < args.cutoff < 0.4
    ):
        parser.error(
            "the analytic chain requires a GNM with only nearest-neighbor contacts"
        )
    if args.pockets and args.model != "gnm":
        parser.error("the fixed-pocket scan requires a GNM")
    result = run(args)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(
        json.dumps(
            {key: result[key] for key in ("solve_seconds", "edges", "factor_entries")}
        )
    )


if __name__ == "__main__":
    sys.exit(main())
