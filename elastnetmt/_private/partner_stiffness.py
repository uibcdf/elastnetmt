"""Match a static receptor stiffness before interpreting partner responses."""

from copy import copy
from dataclasses import dataclass

import numpy as np

from ..springs import scalar
from .arguments import invalid
from .network_analysis import coordinates_axis
from .smonitor import InvalidSpectrumError

MAX_INTERFACE_SCALE = 64.0


def matched(value, target):
    """Enforce the benchmark tolerance also when the target is small."""
    return (
        type(value) is float
        and np.isfinite(value)
        and abs(value - target) <= min(1e-8, 1e-6 * target)
    )


def _diagonal(network, receptor):
    """Relax every non-receptor node, preserving the model's receptor order."""
    axis = np.flatnonzero(np.isin(network.atom_indices, receptor))
    if len(axis) < network.n_nodes:
        network = network.reduce(axis, environment_motion="relaxed")
    return network.get_force_constant_matrix().diagonal().copy()


@dataclass(frozen=True)
class StiffnessTarget:
    """Diagonal of the deletion control and measured detailed half-trace."""

    receptor: np.ndarray
    baseline: np.ndarray
    value: float

    @classmethod
    def from_complex(cls, model, pair, dense_memory_mib):
        # Allow six square float64 arrays, independently of the PRS solver.
        budget = scalar(dense_memory_mib, "dense_memory_mib")
        if 48 * (model.n_nodes * model._components) ** 2 > budget * 2**20:
            invalid("dense_memory_mib", "a budget covering dense static relaxation")
        keep = np.flatnonzero(~np.isin(model.atom_indices, pair.partner_atoms))
        receptor = pair.receptor_atoms
        baseline = _diagonal(model._isolated_subgraph(keep), receptor)
        reference = _diagonal(copy(model), receptor)
        value = float((reference - baseline).sum() / 2)
        if (
            not np.isfinite(value)
            or value <= 8 * np.finfo(float).eps * abs(reference).sum()
        ):
            invalid(
                "match_effective_stiffness", "a resolved positive stiffness increment"
            )
        return cls(receptor, baseline, value)

    def verify(self, network):
        """Certify the actual reweighted graph with a full native reduction."""
        value = float((_diagonal(network, self.receptor) - self.baseline).sum() / 2)
        if not matched(value, self.value):
            raise InvalidSpectrumError(
                extra={
                    "model": "Partner stiffness",
                    "reason": "failed relaxed half-trace check",
                }
            )
        return value

    def interface_scale(self, network, partner):
        """Vary only surviving receptor–partner springs in a reduced complex."""
        dim = network._components
        receptor = np.isin(network.atom_indices, self.receptor)
        retained = coordinates_axis(np.flatnonzero(receptor), dim)
        env = coordinates_axis(np.flatnonzero(~receptor), dim)
        mobile = np.flatnonzero(np.isin(network.atom_indices[~receptor], partner))
        direct = coordinates_axis(mobile, dim)
        operator = network.get_force_constant_matrix()
        offset = (operator.diagonal()[retained] - self.baseline).sum()
        block = operator[np.ix_(env, env)]
        coupling = operator[np.ix_(env, retained)]

        # In a central-spring operator each edge contributes opposite blocks
        # on and off the diagonal. Sum only the partner rows coupled to the
        # receptor. Background contacts stay in both blocks at their own weights.
        n = len(env) // dim
        diagonal = np.zeros_like(block)
        diagonal.reshape(n, dim, n, dim)[mobile, :, mobile, :] = (
            -coupling[direct].reshape(len(mobile), dim, -1, dim).sum(axis=2)
        )
        nominal = np.trace(diagonal)
        if nominal <= 0:
            invalid("reduced_partner", "a direct receptor contact to match stiffness")

        def evaluate(scale):
            cross = coupling.copy()
            cross[direct] *= scale
            try:
                relaxation = np.linalg.solve(block + (scale - 1) * diagonal, cross)
            except np.linalg.LinAlgError as error:
                raise InvalidSpectrumError(
                    extra={"model": "Partner stiffness", "reason": str(error)}
                ) from error
            feedback = np.einsum("ij,ij->", cross, relaxation)
            return (offset + (scale - 1) * nominal - feedback) / 2

        # The reduced graph deletes positive springs. Its relaxed stiffness
        # cannot exceed the original at scale one and grows monotonically.
        low, high = 0.0, None
        scale = 1.0
        for _ in range(64):
            value = evaluate(scale)
            if not np.isfinite(value):
                break
            if abs(value - self.value) <= min(1e-10, self.value * 1e-10):
                return scale
            if value < self.value:
                if scale == MAX_INTERFACE_SCALE:
                    break
                low = scale
            else:
                high = scale
            scale = 2 * low if high is None else (low + high) / 2
        invalid(
            "reduced_partner",
            "a reachable relaxed stiffness at interface scale up to 64",
        )
