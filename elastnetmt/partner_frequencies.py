"""Ordered frequency ratios and spring-block curvature for Cartesian ANMs."""

from copy import copy

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import _without_tracking, record
from ._private.arguments import invalid
from ._private.contact_graph import graph_digest
from ._private.smonitor import InvalidSpectrumError
from ._private.spectral import positive_mode_window
from .model import AnisotropicNetworkModel
from .springs import scalar


def _spectrum(model, count, budget):
    model.solve_modes("all", dense_memory_mib=budget)
    window, _ = positive_mode_window(model._eigenvalues, count)
    return model._eigenvalues[window], model._eigenvectors[:, window]


def _curvature(model, partner, values, modes):
    """Accumulate k (e_ij dot (u_i-u_j))² with bounded edge temporaries."""
    edges = model._network.edges
    weights = model._weights
    coords = model._coordinates()
    vectors = modes.reshape(model.n_nodes, 3, -1)
    membership = np.zeros(model.n_nodes, dtype=np.int8)
    membership[partner] = 1
    classes = membership[edges].sum(axis=1)
    totals = np.zeros(3)
    sites = np.zeros(model.n_nodes)
    block = max(1, 65536 // len(values))
    for start in range(0, len(edges), block):
        batch = slice(start, start + block)
        left, right = edges[batch].T
        unit = coords[left] - coords[right]
        unit /= np.linalg.norm(unit, axis=1)[:, None]
        change = np.einsum("ij,ijk->ik", unit, vectors[left] - vectors[right])
        energy = weights[batch] * np.einsum("ij,ij->i", change, change)
        totals += np.bincount(classes[batch], weights=energy, minlength=3)
        cross = classes[batch] == 1
        if not cross.any():
            continue
        extensions = change[cross]
        # The derivative of the mean log frequency under log scaling
        # of a spring is k_e times its modal compliance divided by 2k.
        terms = (
            weights[batch][cross]
            * np.einsum("ij,ij,j->i", extensions, extensions, 1.0 / values)
            / (2 * len(values))
        )
        for ends in (left, right):
            np.add.at(sites, ends[cross], terms)
    if not np.isclose(totals.sum(), values.sum(), rtol=1e-8, atol=0):
        raise InvalidSpectrumError(
            extra={
                "model": "ANM",
                "reason": "spring curvature differs from the selected eigenvalue sum",
            }
        )
    blocks = {
        key: dict(
            edges=int(np.sum(classes == i)),
            weight_sum=float(weights[classes == i].sum()),
            curvature=float(totals[i]),
        )
        for i, key in enumerate(("receptor", "interface", "partner"))
    }

    return blocks, sites


def _axes(model, partner):
    if type(model) is not AnisotropicNetworkModel or model._network.periodic:
        invalid("model", "an isolated central-spring ANM")
    partner = model._axis(partner, "partner")
    keep = np.setdiff1d(np.arange(model.n_nodes), partner)
    if len(keep) < model._minimum_nodes:
        invalid("partner", "at least three retained ANM nodes")
    return partner, keep


def _measure(complex_model, partner, keep, base, original, dense_memory_mib):
    bound, modes = _spectrum(complex_model, len(base), dense_memory_mib)
    retained = modes.reshape(complex_model.n_nodes, 3, -1)[keep].reshape(
        3 * len(keep), -1
    )
    products = original.T @ retained
    overlap = float(np.einsum("ij,ij->", products, products) / len(base))
    blocks, sites = _curvature(complex_model, partner, bound, modes)
    return dict(
        eigenvalues_with_partner=bound.tolist(),
        log_frequency_ratios=(0.5 * (np.log(bound) - np.log(base))).tolist(),
        subspace_overlap=overlap,
        spring_blocks=blocks,
    ), sites


def _provenance(model, control, n_modes):
    return dict(
        model=model._model_metadata(),
        n_modes=n_modes,
        control_solver=control.solver_used,
        graph_digest=graph_digest(model._network.edges, model._weights),
        convention="equal_mass_ranked_log_bound_over_deletion",
    )


def _credit(operation, model, control):
    return record(
        operation,
        [
            *model._citations(),
            *control._citations(),
            "uanm_background",
            f"molsysmt:{msm.__version__}",
        ],
    )


@signal(tags=["enm", "partner", "frequencies"])
@arg_digest()
def compare_partner_frequencies(model, partner, *, n_modes=10, dense_memory_mib=256):
    """Compare ordered ANM frequencies before and after partner deletion.

    Parameters
    ----------
    model : AnisotropicNetworkModel
        Isolated central-spring complex with equal node masses.
    partner : str, list of int or numpy.ndarray
        Positions or atom selection to remove. Every other node stays in
        the receptor with its original coordinates and edge weights.
    n_modes : int or {'all'}, default=10
        Number of lowest positive ranks in each spectrum. 'all' uses the
        positive count of the deletion control. Both windows must include
        the whole final eigenvalue cluster.
    dense_memory_mib : float, default=256
        Memory budget in MiB for each dense solve.

    Returns
    -------
    dict
        Original atom axes, ordered eigenvalues, natural log frequency
        ratios, squared subspace overlap, complex curvature by edge type
        and provenance. Frequencies are in normalized model units.

    Notes
    -----
    A positive shift means a higher frequency at that rank in the complex.
    Rank does not identify a corresponding displacement. The overlap is
    the squared Frobenius norm of the cross-basis product divided by the
    number of ranks, with zeros on partner coordinates in the control.
    Curvature sums the projected squared extensions times spring weights
    over the selected complex modes. These sums are invariant to rotations
    inside complete degenerate subspaces. The frequency diagnostic draws
    on Huang, Lai and Liu (2022), DOI 10.1021/acs.jcim.2c00138.

    Examples
    --------
    >>> import numpy as np
    >>> import elastnetmt as enm
    >>> xyz = enm.pyunitwizard.quantity(np.random.default_rng(9).normal(size=(1,9,3)), "nm")
    >>> import molsysmt as msm
    >>> system = msm.convert(xyz, to_form="molsysmt.MolSys")
    >>> model = enm.AnisotropicNetworkModel(system, selection="all", cutoff="all", pbc=False)
    >>> result = enm.compare_partner_frequencies(model, [8], n_modes=3)
    >>> assert len(result["log_frequency_ratios"]) == 3
    """
    partner, keep = _axes(model, partner)
    with _without_tracking():
        complex_model = copy(model)
        control = model._isolated_subgraph(keep)
        base, original = _spectrum(control, n_modes, dense_memory_mib)
        metrics, _ = _measure(
            complex_model, partner, keep, base, original, dense_memory_mib
        )
        parameters = _provenance(complex_model, control, n_modes)
    return dict(
        receptor_atoms=model.atom_indices[keep].tolist(),
        partner_atoms=model.atom_indices[partner].tolist(),
        eigenvalues_without_partner=base.tolist(),
        **metrics,
        parameters=parameters,
        attribution=_credit("compare_partner_frequencies", complex_model, control),
    )


@signal(tags=["enm", "partner", "frequencies"])
@arg_digest()
def scan_interface_stiffness(
    model,
    partner,
    *,
    interface_scales=(0.5, 1.0, 2.0),
    n_modes=10,
    dense_memory_mib=256,
):
    """Rescale crossing ANM springs and locate frequency sensitivity on both sides.

    Parameters
    ----------
    model : AnisotropicNetworkModel
        Isolated central-spring ANM with fixed geometry and equal masses.
    partner : str, list of int or numpy.ndarray
        Mobile partner. Every remaining node is on the receptor side.
    interface_scales : list of float or tuple, optional
        Distinct positive factors relative to the prepared interface.
        Measurements follow input order. Both sets of internal springs
        retain their original weights.
    n_modes : int or {'all'}, default=10
        Positive ranks as in ``compare_partner_frequencies``.
    dense_memory_mib : float, default=256
        Dense workspace budget per solve in MiB.

    Returns
    -------
    dict
        One deletion control and one row per scale. Site slopes follow
        the original atom axes. Each side separately sums to the complete
        derivative of the mean log frequency ratio with respect to the
        log of the interface scale.

    Notes
    -----
    Each crossing edge contributes its stiffness times its projected
    compliance in the selected window, divided by twice the number of
    ranks. A site's slope corresponds to rescaling all its crossing
    springs together. The two sides describe the same contacts.
    Complete terminal eigenvalue clusters are required at each scale.
    """
    partner, keep = _axes(model, partner)
    if (
        not isinstance(interface_scales, (tuple, list, np.ndarray))
        or (isinstance(interface_scales, np.ndarray) and interface_scales.ndim != 1)
        or not len(interface_scales)
    ):
        invalid("interface_scales", "a nonempty sequence of positive factors")
    scales = [scalar(value, "interface_scales") for value in interface_scales]
    if min(scales) <= 0 or len(set(scales)) != len(scales):
        invalid("interface_scales", "distinct positive factors")
    cross = np.isin(model._network.edges, partner).sum(axis=1) == 1
    if not cross.any():
        invalid("partner", "at least one crossing spring")
    with _without_tracking():
        control = model._isolated_subgraph(keep)
        base, original = _spectrum(control, n_modes, dense_memory_mib)
        rows = []
        for scale in scales:
            trial = copy(model)
            if scale != 1.0:
                trial._reset_spectral_results()
                trial._weights = model._weights.copy()
                with np.errstate(over="ignore", under="ignore"):
                    trial._weights[cross] *= scale
                if (
                    not np.isfinite(trial._weights).all()
                    or (trial._weights[cross] <= 0).any()
                ):
                    invalid(
                        "interface_scales", "finite positive scaled crossing weights"
                    )
            metrics, sites = _measure(
                trial, partner, keep, base, original, dense_memory_mib
            )
            rows.append(
                dict(
                    interface_scale=scale,
                    **metrics,
                    mean_log_frequency_ratio=float(
                        np.mean(metrics["log_frequency_ratios"])
                    ),
                    log_scale_derivative=float(sites[partner].sum()),
                    receptor_slopes=sites[keep].tolist(),
                    partner_slopes=sites[partner].tolist(),
                    graph_digest=graph_digest(trial._network.edges, trial._weights),
                )
            )
        parameters = _provenance(trial, control, n_modes)
        parameters["graph_digest"] = graph_digest(model._network.edges, model._weights)
    return dict(
        receptor_atoms=model.atom_indices[keep].tolist(),
        partner_atoms=model.atom_indices[partner].tolist(),
        eigenvalues_without_partner=base.tolist(),
        rows=rows,
        parameters=parameters,
        attribution=_credit("scan_interface_stiffness", model, control),
    )
