"""Experimental calibration of individual elastic springs to pair fluctuations."""

from dataclasses import dataclass

import numpy as np
from argdigest import arg_digest
from scipy import __version__ as scipy_version
from scipy.optimize import least_squares
from smonitor import signal

from ._private.archive import NumericResultArchive
from ._private.arguments import invalid
from ._private.engines import diagonalize_rust
from .model.anisotropic_network_model import AnisotropicNetworkModel
from .springs import scalar


@dataclass(frozen=True)
class HeterogeneousSpringFit(NumericResultArchive):
    """Calibrated source contacts and sensitivity to their log spring weights."""

    atom_pairs: np.ndarray
    weights: np.ndarray
    target_variance: np.ndarray
    fitted_variance: np.ndarray
    sensitivity_singular_values: np.ndarray
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.heterogeneous_spring_fit@1"
    _units = {
        "weight": "relative spring stiffness",
        "variance": "normalized spring units",
    }

    def _check_archive(self):
        pairs = self.atom_pairs
        if (
            pairs.ndim != 2
            or pairs.shape[1] != 2
            or not len(pairs)
            or pairs.dtype.kind not in "iu"
            or np.any(pairs < 0)
            or np.any(pairs[:, 0] == pairs[:, 1])
            or len(np.unique(np.sort(pairs, axis=1), axis=0)) != len(pairs)
            or any(
                a.shape != (len(pairs),)
                for a in (
                    self.weights,
                    self.target_variance,
                    self.fitted_variance,
                    self.sensitivity_singular_values,
                )
            )
            or np.any(self.weights <= 0)
            or np.any(self.target_variance <= 0)
            or np.any(self.fitted_variance < 0)
            or np.any(self.sensitivity_singular_values < 0)
        ):
            invalid(
                "path",
                "positive fitted springs and pair variances on distinct atom pairs",
            )

    def __call__(self, distances, atom_pairs):
        """Supply calibrated weights on the original contact and atom axis."""
        lookup = dict(
            zip(map(tuple, np.sort(self.atom_pairs, axis=1)), self.weights, strict=True)
        )
        weights = np.asarray(
            [lookup.get(tuple(pair), 0.0) for pair in np.sort(atom_pairs, axis=1)]
        )
        if np.count_nonzero(weights) != len(self.weights):
            invalid("spring", "the original fitted atom indices and full contact set")
        return weights


@signal(tags=["enm", "springs", "calibration"])
@arg_digest()
def fit_heterogeneous_springs(
    model,
    target_pair_variance,
    *,
    regularization=0.01,
    max_iterations=100,
    skip_digestion=False,
):
    """Fit a dense heteroENM pilot to normalized longitudinal pair variances.

    Supply one positive target per contact, ordered as the upper-triangle
    rows of ``model.contacts``. A measured variance can be divided by the
    desired thermal scale in nm², ``RT / reference_stiffness``. The fit
    minimizes relative residuals and penalizes squared log-weight changes.
    Memory is quadratic in the number of contacts. The reported sensitivity
    excludes the regularizer so rank reflects observable constraints.
    """
    from . import _rust

    if (
        type(model) is not AnisotropicNetworkModel
        or model._network.periodic
        or model._fixed_orientation
    ):
        invalid("model", "an isolated central-force ANM")
    penalty = scalar(regularization, "regularization")
    if penalty < 0:
        invalid("regularization", "a nonnegative penalty for log-weight changes")
    pairs = np.column_stack(np.nonzero(np.triu(model.contacts, k=1)))
    targets = np.asarray(target_pair_variance)
    if (
        targets.shape != (len(pairs),)
        or targets.dtype.kind not in "iuf"
        or not np.isfinite(targets).all()
        or np.any(targets <= 0)
    ):
        invalid(
            "target_pair_variance",
            "one positive normalized variance per upper-triangle contact",
        )
    edge_order = np.lexsort(model._network.edges.T[::-1])
    baseline = model._weights[edge_order]
    model._solve()
    basis = model._eigenvectors[:, model._eigenvalues > 0]
    extensions = model._distance_projections(pairs, basis)
    data_size = len(pairs)
    root_penalty = np.sqrt(penalty)
    penalty_jacobian = root_penalty * np.eye(data_size)
    last_log = None
    variance = jacobian = None

    def evaluate(log_weights):
        nonlocal last_log, variance, jacobian
        if not np.array_equal(last_log, log_weights):
            weights = baseline * np.exp(log_weights)
            weighted = extensions.T * np.sqrt(weights)
            values, vectors = diagonalize_rust(_rust.covariance(weighted, weighted))
            if np.any(~np.isfinite(values)) or np.any(values <= 0):
                invalid(
                    "target_pair_variance", "a fit with a positive vibrational operator"
                )
            factors = (extensions @ vectors) / np.sqrt(values)
            pair_response = _rust.covariance(factors, factors)
            variance = pair_response.diagonal().copy()
            jacobian = -np.square(pair_response) * (weights / targets[:, None])
            last_log = log_weights.copy()
        return variance, jacobian

    def residual(log_weights):
        variance, _ = evaluate(log_weights)
        return np.concatenate((variance / targets - 1, root_penalty * log_weights))

    def derivative(log_weights):
        _, jacobian = evaluate(log_weights)
        return np.vstack((jacobian, penalty_jacobian))

    bound = np.log(1e3)
    solution = least_squares(
        residual,
        np.zeros(data_size),
        jac=derivative,
        bounds=(-bound, bound),
        max_nfev=max_iterations,
    )
    fitted, sensitivity = evaluate(solution.x)
    singular_values = np.linalg.svd(sensitivity, compute_uv=False)
    rank_cutoff = float(singular_values[0] * np.finfo(float).eps * data_size)
    return HeterogeneousSpringFit(
        model.atom_indices[pairs],
        baseline * np.exp(solution.x),
        targets.astype(float, copy=True),
        fitted,
        singular_values,
        {
            "source_structure_index": model._input_structure_index,
            "calibration_model": model._model_metadata(),
            "regularization": penalty,
            "n_evaluations": solution.nfev,
            "converged": bool(solution.success),
            "relative_rmse": float(
                np.linalg.norm(fitted / targets - 1) / np.sqrt(data_size)
            ),
            "sensitivity_rank": int(np.count_nonzero(singular_values > rank_cutoff)),
            "sensitivity_rank_cutoff": rank_cutoff,
            "n_active_bounds": int(np.count_nonzero(solution.active_mask)),
            "log_weight_bound": float(bound),
        },
        model._credit(
            "fit_heterogeneous_springs", "heterogeneous_enm", f"scipy:{scipy_version}"
        ),
    )
