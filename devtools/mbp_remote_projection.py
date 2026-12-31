"""Compare MBP geometry, scalar communication routes, and local ANM work."""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import allomt
import molsysmt as msm
import networkx as nx
import numpy as np

import elastnetmt as enm
from devtools import mbp_geometry as geometry
from devtools import mbp_partner as mb

REPORTERS = (278, 322)
XENON_SHA = "4a8869ee41735f0188f20d073bc9ce128e7dd14fd9076d51b5d49cc17c682fb2"


def _xenon(path):
    if mb.digest(path) != XENON_SHA:
        raise ValueError("Unexpected 1LLS data")
    source = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
    alternates = msm.get(source, element="atom", alternate_location=True)
    if alternates is not None and alternates[0]:
        msm.build.solve_atoms_with_alternate_location(
            source, selection=list(alternates[0]), location_id="A"
        )
    nodes = np.asarray(
        msm.select(
            source,
            selection='chain_id=="A" and group_type=="amino acid" and atom_name=="CA"',
        )
    )
    ids, names = msm.get(source, selection=nodes, group_id=True, group_name=True)
    return geometry.Entry(
        "1LLS", source, {"R": nodes}, np.asarray(ids, dtype=int), list(names), []
    )


def _hinge(entry, ids):
    local = geometry.mapped_indices(entry.ids, ids)
    xyz = mb.coordinates(entry.system)[0, entry.nodes["R"][local]]
    return float(np.linalg.norm(mb.centre_vector(xyz, mb.domain_axes(ids))))


def _project(entries):
    sequences = {
        code: dict(zip(e.ids, e.names, strict=True)) for code, e in entries.items()
    }
    common = geometry.matching({code: sequences[code] for code in geometry.SOURCES})
    apo = sequences["1OMP"]
    ids = np.asarray([i for i in common if sequences["1LLS"].get(i) == apo[i]])
    values = {code: _hinge(entry, ids) for code, entry in entries.items()}
    open_, closed = values["1OMP"], values["1ANF"]
    return dict(
        matched_residues=ids.tolist(),
        hinge_angstrom=values,
        normalized_closure={
            code: (v - open_) / (closed - open_) for code, v in values.items()
        },
    )


def _modal_projection(entries, matched):
    """Fit the common atoms to 1OMP and project on its first ten ANM modes."""
    root = entries["1OMP"]
    positions = geometry.mapped_indices(root.ids, matched)
    atoms = root.nodes["R"][positions]
    model = enm.AnisotropicNetworkModel(
        root.system,
        selection=f"atom_index in {root.nodes['R'].tolist()}",
        cutoff="12 angstrom",
        pbc=False,
    )
    np.testing.assert_array_equal(model.atom_indices, root.nodes["R"])
    reference = mb.coordinates(root.system)[0, atoms]
    shifts = {}
    for code, entry in entries.items():
        if code == "1OMP":
            shifts[code] = np.zeros_like(reference)
            continue
        mobile = entry.nodes["R"][geometry.mapped_indices(entry.ids, matched)]
        aligned = msm.structure.least_rmsd_fit(
            entry.system,
            selection_fit=mobile.tolist(),
            structure_indices=0,
            reference_molecular_system=root.system,
            reference_selection_fit=atoms.tolist(),
            reference_structure_index=0,
            in_place=False,
            use_gpu=False,
            num_threads=1,
        )
        shifts[code] = mb.coordinates(aligned)[0, mobile] - reference
    codes = sorted(shifts)
    matrix = np.stack([shifts[code] for code in codes])
    projections = model.project_displacement(
        enm.pyunitwizard.quantity(matrix, "angstrom"), nodes=positions, n_modes=10
    )
    np.testing.assert_array_equal(projections.atom_indices, atoms)
    amplitudes = enm.pyunitwizard.get_value(projections.amplitudes, to_unit="angstrom")
    basis = model.get_modes()[:10, positions].reshape(10, -1)
    flat = matrix.reshape(len(codes), -1)
    np.testing.assert_allclose(amplitudes, flat @ basis.T, rtol=1e-11, atol=1e-11)

    def closure(features):
        transition = features[codes.index("1ANF")]
        scale = float(transition @ transition)
        if scale <= 1e-12:
            raise ValueError("No calibration signal for the closure coordinate")
        return dict(zip(codes, (features @ transition / scale).tolist(), strict=True))

    return dict(
        model_source="1OMP",
        cutoff_angstrom=12,
        n_modes=10,
        pbc=False,
        matched_atoms=len(atoms),
        calibration=["1OMP", "1ANF"],
        modal_closure=closure(amplitudes),
        cartesian_closure=closure(flat),
        amplitudes_angstrom=dict(zip(codes, amplitudes.tolist(), strict=True)),
    )


def _model(entry, site, code, reference_atoms):
    selection = entry.nodes["R"]
    selection_query = f"atom_index in {selection.tolist()}"
    xyz = mb.coordinates(entry.system)[0, selection]
    positions = geometry.mapped_indices(entry.ids, REPORTERS)
    site_positions = geometry.mapped_indices(entry.ids, site)
    distances = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    gnm = enm.GaussianNetworkModel(
        entry.system,
        selection=selection_query,
        cutoff="8 angstrom",
        engine="vectorized",
        pbc=False,
    )
    np.testing.assert_array_equal(gnm.atom_indices, selection)
    (pairs,) = msm.structure.get_contacts(
        entry.system,
        selection=selection.tolist(),
        structure_indices=0,
        threshold="8 angstrom",
        pbc=False,
        output_type="pairs",
        output_indices="atom",
    )
    context = allomt.ReceptorContext(
        geometry.SOURCES[code],
        "A",
        tuple(msm.get(entry.system, element="atom", group_index=True)),
    )
    cov = gnm.get_low_modes(10).get_cross_correlations(n_modes=10)
    np.testing.assert_allclose(cov, cov.T, rtol=0, atol=1e-12)
    # With AlloMT's -log(abs(score)) cost this equals distance divided by 8 Å on every edge.
    proximity = np.exp(-distances / 8)
    models = {
        name: allomt.CommunicationModel(
            context,
            selection,
            pairs,
            scores,
            f"{code} {name} 8 Å",
            reference_atoms=reference_atoms,
        )
        for name, scores in (("gnm_10", cov), ("distance", proximity))
    }
    anm = enm.AnisotropicNetworkModel(
        entry.system,
        selection=selection_query,
        cutoff="25 angstrom",
        spring=enm.HinsenSpring(),
        engine="vectorized",
        pbc=False,
    )
    work = enm.site_restraint_work(anm, [site_positions.tolist()])
    return (
        context,
        models,
        dict(
            distance_ca_angstrom=float(distances[tuple(positions)]),
            min_site_distances_angstrom=distances[np.ix_(positions, site_positions)]
            .min(axis=1)
            .tolist(),
            hinge_angstrom=_hinge(entry, entry.ids),
            work_kj_mol=work.work[positions].tolist(),
            spectrum_work_kj_mol=float(work.spectral_work),
        ),
    )


def _unresolved_control(equilibrium):
    """Use an outside-basin sample of known weight with a distinct source ID."""
    rows = [(10, 0.0, 3.0), (21, 1.0, 1.0), (37, 0.5, 2.0)]

    def measure(records):
        ids, values, weights = zip(*records, strict=True)
        result = equilibrium.basin_populations(
            list(values),
            {"closed": (-0.1, 0.1), "open": (0.9, 1.1)},
            kT=1.0,
            weights=list(weights),
            source_indices=list(ids),
            reference_basin="closed",
            weight_source="Prescribed analytic closed, open and unassigned weights 3, 1 and 2",
            uncertainty=None,
        )
        np.testing.assert_array_equal(result.source_indices["closed"], [[0, 10]])
        np.testing.assert_array_equal(result.source_indices["open"], [[0, 21]])
        known = sum(result.populations.values())
        low = result.populations["open"]
        return dict(
            populations=result.populations,
            unassigned=result.unassigned_fraction,
            open_given_assigned=low / known,
            bounds=[low, low + result.unassigned_fraction],
            open_minus_closed_kT=float(result.free_energy["open"]),
            weight_source=result.metadata["weight_source"],
            input_by_source={str(i): [value, weight] for i, value, weight in records},
            source_indices={k: v.tolist() for k, v in result.source_indices.items()},
        )

    forward = measure(rows)
    if forward != measure(rows[::-1]):
        raise ValueError("The weighted control changed under row permutation")
    np.testing.assert_allclose(forward["bounds"], [1 / 6, 3 / 6])
    np.testing.assert_allclose(forward["open_given_assigned"], 1 / 4)
    np.testing.assert_allclose(forward["open_minus_closed_kT"], np.log(3))
    return forward


def _weighted_control():
    import ackredit
    import landscapemt
    from landscapemt import equilibrium

    with landscapemt.attribution():
        unresolved = _unresolved_control(equilibrium)
        assigned = equilibrium.basin_populations(
            [0.0, 1.0],
            {"open": (-0.1, 0.1), "closed": (0.9, 1.1)},
            kT=1.0,
            weights=[3.0, 1.0],
            source_indices=[10, 21],
            weight_source="Prescribed analytic 3:1 control",
            reference_basin="open",
            uncertainty=None,
        )
    np.testing.assert_allclose(assigned.populations["closed"], 0.25)
    np.testing.assert_allclose(assigned.free_energy["closed"], np.log(3))
    version = landscapemt.__version__
    software = f"software:landscapemt:{version}"
    ackredit.register_item(
        id=software,
        type="software",
        title="LandscapeMT",
        version=version,
        url="https://github.com/uibcdf/landscapemt",
    )
    ackredit.track_item(software, roles=["equilibrium_basin_analysis"])
    return dict(
        populations=assigned.populations,
        unresolved_control=unresolved,
        closed_minus_open_kT=float(assigned.free_energy["closed"]),
        source_indices={k: v.tolist() for k, v in assigned.source_indices.items()},
        weight_source=assigned.metadata["weight_source"],
        landscapemt_version=version,
    )


def _credit():
    import ackredit

    sources = (
        (
            "10.1016/j.bpj.2024.01.033",
            "Measuring conformational equilibria in allosteric proteins with time-resolved tmFRET",
            2024,
            "independent_probe_distance_experiment",
        ),
        (
            "10.1016/S0022-2836(02)00739-8",
            "Detection and characterization of xenon-binding sites in proteins by 129Xe NMR spectroscopy",
            2002,
            "experimental_structure",
        ),
    )
    for doi, title, year, role in sources:
        ackredit.register_item(
            id=f"doi:{doi}", type="article", title=title, doi=doi, year=year
        )
        ackredit.track_item(f"doi:{doi}", roles=[role])
    mb.credit_sources()


def run(directory, xenon, with_fab):
    import ackredit

    entries = {
        code: geometry.prepare(code, directory / f"{code}.pdb")
        for code in ("1OMP", "1ANF")
    }
    entries["1LLS"] = _xenon(xenon)
    entries["3PGF"] = geometry.prepare("3PGF", with_fab)
    apo, bound = entries["1OMP"], entries["1ANF"]
    site = bound.wall
    apo_atoms = apo.nodes["R"]
    with (
        ackredit.capture("MBP remote reporter calibration") as cap,
        enm.attribution(),
        allomt.attribution(),
    ):
        receptor, apo_models, apo_values = _model(apo, site, "1OMP", None)
        _, bound_models, bound_values = _model(bound, site, "1ANF", apo_atoms)
        model_set = {
            f"{code}_{name}": model
            for code, models in (("1OMP", apo_models), ("1ANF", bound_models))
            for name, model in models.items()
        }
        route = allomt.compare_communication_routes(
            model_set,
            reference=receptor,
            site_id="1ANF maltose footprint",
            site_atoms=apo_atoms[geometry.mapped_indices(apo.ids, site)],
            functional_atoms=apo_atoms[geometry.mapped_indices(apo.ids, REPORTERS)],
            graph_backend=nx,
            max_paths=3,
            min_abs_correlation=0.2,
        )
        atom_to_residue = dict(zip(apo_atoms.tolist(), apo.ids.tolist(), strict=True))
        paths = {
            cfg.label: [[atom_to_residue[i] for i in path] for path in cfg.paths]
            for cfg in route.configurations
        }
        per_reporter = {}
        for residue in REPORTERS:
            measurement = allomt.compare_communication_routes(
                model_set,
                reference=receptor,
                site_id="1ANF maltose footprint",
                site_atoms=apo_atoms[geometry.mapped_indices(apo.ids, site)],
                functional_atoms=apo_atoms[geometry.mapped_indices(apo.ids, [residue])],
                graph_backend=nx,
                max_paths=3,
                min_abs_correlation=0.2,
            )
            per_reporter[residue] = {
                cfg.label: [[atom_to_residue[i] for i in path] for path in cfg.paths]
                for cfg in measurement.configurations
            }
        projection = _project(entries)
        projection["anm"] = _modal_projection(entries, projection["matched_residues"])
        try:
            control = {"status": "measured", **_weighted_control()}
        except ImportError as exc:
            control = {
                "status": "provider_unavailable",
                "reason": str(exc),
            }
        _credit()
    return dict(
        probe_residues=REPORTERS,
        site_residues=site,
        structure_hashes=geometry.SOURCES | {"1LLS": XENON_SHA},
        route_residues=paths,
        exploratory_routes_per_reporter=per_reporter,
        route_evidence=[asdict(r) for r in route.routes],
        geometry_and_work={"1OMP": apo_values, "1ANF": bound_values},
        experimental_mean_change_angstrom={"Ru": 6.46, "Fe": 5.90},
        projection=projection,
        synthetic_landscapemt_control=control,
        attribution=cap.attribution.to_dict(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("xenon", type=Path)
    parser.add_argument("with_fab", type=Path)
    args = parser.parse_args()
    print(
        json.dumps(
            run(args.directory, args.xenon, args.with_fab), allow_nan=False, indent=2
        )
    )
