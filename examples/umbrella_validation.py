"""Validate an umbrella-to-MBAR handoff and inspect sampled molecular windows."""

import argparse
import json

import numpy as np
from depdigest import check_dependency
from scipy.constants import R
from scipy.stats import norm

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw
from elastnetmt._ackredit import record
from elastnetmt.umbrella import _biases


def harmonic_control():
    """Compare the reweighted histogram with known canonical bin probabilities."""
    import pymbar

    thermal_energy = R * 300 / 1000
    field_strength = 500
    bias_strength = 1000
    centers = np.linspace(-0.16, 0.16, 5)
    counts = np.full(len(centers), 4000, dtype=int)
    rng = np.random.default_rng(1729)
    combined_strength = field_strength + bias_strength
    coordinate = rng.normal(
        (bias_strength / combined_strength * centers)[:, None],
        np.sqrt(thermal_energy / combined_strength),
        size=(len(centers), counts[0]),
    ).ravel()
    field = 0.5 * field_strength * coordinate**2
    reduced = (
        field[None, :] + _biases(coordinate, centers, bias_strength)
    ) / thermal_energy
    edges = np.linspace(-0.14, 0.14, 15)
    bins = (edges[1:] + edges[:-1]) * 0.5
    estimator = pymbar.FES(reduced, counts, verbose=False)
    estimator.generate_fes(
        field / thermal_energy,
        coordinate,
        histogram_parameters={"bin_edges": edges},
    )
    result = estimator.get_fes(bins, uncertainty_method="analytical")
    exact = -np.log(
        np.diff(norm.cdf(edges, scale=np.sqrt(thermal_energy / field_strength)))
    )
    exact -= exact.min()
    estimate = result["f_i"]
    error = (estimate - exact) * thermal_energy
    report = {
        "temperature": {"value": 300, "unit": "kelvin"},
        "sample_counts": counts.tolist(),
        "bin_edges": {"value": edges.tolist(), "unit": "nm"},
        "estimated_free_energy": {
            "value": (estimate * thermal_energy).tolist(),
            "unit": "kJ/mol",
        },
        "exact_free_energy": {
            "value": (exact * thermal_energy).tolist(),
            "unit": "kJ/mol",
        },
        "bin_uncertainty": {
            "value": (result["df_i"] * thermal_energy).tolist(),
            "unit": "kJ/mol",
        },
        "profile_rmse": {"value": float(np.sqrt(np.mean(error**2))), "unit": "kJ/mol"},
        "overlap_scalar": float(estimator.mbar.compute_overlap()["scalar"]),
        "attribution": record(
            "analytic_umbrella_validation", ["mbar", f"pymbar:{pymbar.__version__}"]
        ),
    }
    return report


def inspect_windows(samples):
    """Report empirical CV overlap and provisional statistical inefficiencies."""
    from pymbar import __version__, timeseries

    coordinate = puw.get_value(samples.reaction_coordinate, to_unit="angstrom")
    energy = puw.get_value(samples.force_field_energy, to_unit="kJ/mol")
    bounds = []
    windows = []
    for row, center in enumerate(puw.get_value(samples.centers, to_unit="angstrom")):
        indices = samples.window_indices == row
        values = coordinate[indices]
        bounds.append((float(values.min()), float(values.max())))
        observables = (values, energy[indices])
        factors = [
            float(timeseries.statistical_inefficiency(x))
            if len(x) >= 3 and np.ptp(x) > 0
            else None
            for x in observables
        ]
        count = None if None in factors else len(values) / max(factors)
        windows.append(
            {
                "window": row,
                "center": {"value": float(center), "unit": "angstrom"},
                "observed_range": {"value": list(bounds[-1]), "unit": "angstrom"},
                "sample_count": len(values),
                "provisional_effective_count": count,
            }
        )
    gaps = [
        [left, left + 1]
        for left, ((lo1, hi1), (lo2, hi2)) in enumerate(
            zip(bounds, bounds[1:], strict=False)
        )
        if max(lo1, lo2) >= min(hi1, hi2)
    ]
    return {
        "windows": windows,
        "adjacent_pairs_without_empirical_overlap": gaps,
        "attribution": record("inspect_umbrella_windows", [f"pymbar:{__version__}"]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", help="Inspect a saved molecular umbrella ensemble")
    arguments = parser.parse_args()
    check_dependency("pymbar", caller="Umbrella validation example")
    with enm.attribution():
        report = (
            inspect_windows(enm.UmbrellaSamples.load(arguments.archive))
            if arguments.archive
            else harmonic_control()
        )
    print(json.dumps(report, indent=2))
