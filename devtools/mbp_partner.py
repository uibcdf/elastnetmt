"""Generate the four fixed-coordinate 3PGF controls and signed samples."""

import argparse
import json
from hashlib import file_digest
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

SOURCE = "6ceaf66481bccd5d820f14ea74146532b4f3329843df43cdf84e525b0e3ffa80"
CONDITIONS = ("R", "RS", "RF", "RSF")
CUTOFFS = (12, 14)
ATOL = 1e-8
DOMAINS = (((1, 109), (264, 309)), ((114, 258), (316, 370)))
SAMPLING = dict(
    generations=1,
    mode_indices=[0],
    relative_coefficients=[[-1], [1]],
    amplitude="0.3 angstrom",
    clustering="average",
    cluster_radius="0.05 angstrom",
    max_parents=2,
    interpolation_scope="chain",
    output_selection="all",
    seed=0,
)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def coordinates(system):
    return puw.get_value(msm.get(system, coordinates=True), to_unit="angstrom")


def prepare(path):
    """Validate both chain conventions and the covalent link on the pinned input."""
    if digest(path) != SOURCE:
        raise ValueError("Expected the recorded 3PGF mmCIF")
    system = msm.convert(str(path), to_form="molsysmt.MolSys", structure_indices=0)
    labels, authors = msm.get(system, element="chain", chain_id=True, chain_name=True)
    chains = dict(zip(labels, authors, strict=True))
    if [chains[k] for k in "ABCD"] != list("AHLB"):
        raise ValueError("Unexpected archive to author chain mapping")
    sites = msm.get(system, element="atom", alternate_location=True)[0]
    if len(sites) != 72 or not all(
        "A" in site["location_id"] for site in sites.values()
    ):
        raise ValueError("Unexpected alternate sites")
    msm.build.solve_atoms_with_alternate_location(
        system, selection=list(sites), location_id="A"
    )
    indices = {
        k: np.asarray(msm.select(system, selection=f'chain_id=="{k}"')) for k in "ABCD"
    }
    atoms = dict(
        R=indices["A"], F=np.union1d(indices["B"], indices["C"]), S=indices["D"]
    )
    ca = np.asarray(
        msm.select(system, selection='group_type=="amino acid" and atom_name=="CA"')
    )
    nodes = dict(
        R=np.intersect1d(atoms["R"], ca), F=np.intersect1d(atoms["F"], ca), S=atoms["S"]
    )
    np.testing.assert_array_equal([len(indices[k]) for k in "AD"], [2777, 23])
    np.testing.assert_array_equal(
        [len(np.intersect1d(indices[k], ca)) for k in "ABC"], [358, 222, 214]
    )
    maltose_carbons(system, atoms["S"])
    ids = np.asarray(
        msm.get(system, element="atom", selection=nodes["R"], group_id=True), dtype=int
    )
    np.testing.assert_array_equal(ids, np.r_[1:166, 175:368])
    for key, group in atoms.items():
        np.testing.assert_array_equal(group, np.arange(group[0], group[-1] + 1))
        if {"H", "D"}.intersection(
            msm.get(system, element="atom", selection=group, atom_type=True)
        ):
            raise ValueError(f"Unexpected hydrogen in component {key}")
    return system, atoms, nodes, domain_axes(ids)


def maltose_carbons(system, sugar):
    """Check both glucose groups and the O4–C1 bond before taking carbon nodes."""
    names, ids, groups = msm.get(
        system,
        element="atom",
        selection=sugar,
        atom_name=True,
        group_id=True,
        group_name=True,
    )
    if list(ids) != ["1"] * 12 + ["2"] * 11 or set(groups) != {"GLC"}:
        raise ValueError("Expected two complete sugar units")
    mapping = dict(zip(zip(ids, names, strict=True), sugar, strict=True))
    expected = {
        (unit, f"{element}{number}")
        for unit in ("1", "2")
        for element in ("C", "O")
        for number in range(1, 7)
    } - {("2", "O1")}
    if set(mapping) != expected:
        raise ValueError("Unexpected glucose atom map")
    link = {mapping["1", "O4"], mapping["2", "C1"]}
    bonds = msm.get(
        system, element="atom", selection=sugar, inner_bonded_atom_pairs=True
    )
    if not any(set(pair) == link for pair in bonds):
        raise ValueError("Missing maltose linkage")
    return np.asarray(
        [atom for (_, name), atom in mapping.items() if name.startswith("C")]
    )


def domain_axes(ids):
    """Map the published domain ranges to a supplied receptor residue axis."""
    return [
        np.flatnonzero(
            np.logical_or.reduce([(ids >= a) & (ids <= b) for a, b in ranges])
        )
        for ranges in DOMAINS
    ]


def axis(mapping, condition):
    return np.sort(np.concatenate([mapping[k] for k in condition]))


def centre_vector(xyz, domains):
    first, second = domains
    return xyz[second].mean(axis=0) - xyz[first].mean(axis=0)


def load_vector(xyz, domains):
    separation = centre_vector(xyz, domains)
    direction = separation / np.linalg.norm(separation)
    force = np.zeros_like(xyz)
    for group, sign in zip(domains, (-1, 1), strict=True):
        force[group] = sign * direction / len(group)
    return force


def projected_spectrum(matrix, xyz, load):
    """Return the stable internal modes and their individual contributions to X."""
    np.testing.assert_allclose(matrix, matrix.T, atol=ATOL, rtol=0)
    centred = xyz - xyz.mean(axis=0)
    rigid = np.stack(
        [
            v.ravel()
            for axis in np.eye(3)
            for v in (np.broadcast_to(axis, xyz.shape), np.cross(axis, centred))
        ],
        axis=1,
    )
    np.testing.assert_allclose(matrix @ rigid, 0, atol=ATOL, rtol=0)
    np.testing.assert_allclose(load.ravel() @ rigid, 0, atol=ATOL, rtol=0)
    values, vectors = np.linalg.eigh(matrix)
    if np.max(np.abs(values[:6])) > ATOL or values[6] <= ATOL:
        raise ValueError("Expected six rigid modes and a stable internal spectrum")
    terms = (load.ravel() @ vectors[:, 6:]) ** 2 / values[6:]
    return values[6:], vectors[:, 6:], terms


def variance(matrix, xyz, load):
    """Independent projection onto all positive modes in the rigid complement."""
    return float(projected_spectrum(matrix, xyz, load)[2].sum())


def contrast(values, predicted):
    """Keep the effect of inverse stiffness separate from direct coupling."""
    without_sugar = values["RF"] - values["R"]
    with_sugar = values["RSF"] - values["RS"]
    return dict(
        binder_without_sugar=without_sugar,
        binder_with_sugar=with_sugar,
        raw_cycle=with_sugar - without_sugar,
        additive_variance=predicted,
        predicted_cycle=predicted - values["RS"] - without_sugar,
        residual=values["RSF"] - predicted,
    )


def compare(source, atoms, nodes, domains, cutoff, directory):
    xyz = coordinates(source)[0]
    receptor = xyz[nodes["R"]]
    load = load_vector(receptor, domains)
    n = len(receptor)
    relaxed, values, rows = {}, {}, {}
    for condition in CONDITIONS:
        keep, selected = axis(atoms, condition), axis(nodes, condition)
        system = msm.extract(source, selection=keep, structure_indices=0)
        np.testing.assert_array_equal(coordinates(system)[0], xyz[keep])
        local = np.searchsorted(keep, selected)
        model = enm.AnisotropicNetworkModel(
            system,
            selection=f"atom_index in {local.tolist()}",
            cutoff=f"{cutoff} angstrom",
            engine="vectorized",
            pbc=False,
        )
        np.testing.assert_array_equal(keep[model.atom_indices], selected)
        np.testing.assert_array_equal(selected[:n], nodes["R"])
        full = model.get_force_constant_matrix()
        if condition == "RSF":
            boundary = 3 * (n + len(nodes["F"]))
            if np.count_nonzero(full[3 * n : boundary, boundary:]):
                raise ValueError(
                    "Direct F-S springs require a separate uncoupled control"
                )
        # Cross-node blocks encode the internal receptor edges. Diagonal
        # blocks also contain the springs contributed by mobile partners.
        if condition != "R":
            delta = full[: 3 * n, : 3 * n] - relaxed["R"]
            diagonal = np.arange(n)
            delta.reshape(n, 3, n, 3)[diagonal, :, diagonal, :] = 0
            np.testing.assert_allclose(delta, 0, rtol=0, atol=ATOL)
        retained = (
            model
            if condition == "R"
            else model.reduce(
                np.arange(n), environment_motion="relaxed", retain_environment=True
            )
        )
        relaxed[condition] = retained.get_force_constant_matrix()
        values[condition] = variance(relaxed[condition], receptor, load)
        motion = model.respond_to_force(
            load, sources=np.arange(n), receivers=np.arange(n)
        )
        projected = float(np.sum(load * motion))
        np.testing.assert_allclose(projected, values[condition], atol=ATOL, rtol=0)
        rigid = int(
            np.count_nonzero(model.get_eigenvalues(include_rigid_modes=True) == 0)
        )
        if rigid != 6:
            raise ValueError("Unexpected full network nullity")
        rows[condition] = dict(
            nodes=model.n_nodes,
            full_nullity=rigid,
            full_variance=projected,
            relaxed_variance=values[condition],
        )
        if cutoff == CUTOFFS[0]:
            sample = enm.sample_conformations(retained, **SAMPLING)
            sample.save(directory / f"{condition}.npz")
    additive = relaxed["RF"] + relaxed["RS"] - relaxed["R"]
    error = float(np.max(np.abs(additive - relaxed["RSF"])))
    np.testing.assert_allclose(additive, relaxed["RSF"], atol=ATOL, rtol=0)
    predicted = variance(additive, receptor, load)
    return dict(
        cutoff_angstrom=cutoff,
        direct_sugar_binder_springs=0,
        max_stiffness_error=error,
        conditions=rows,
        **contrast(values, predicted),
    )


def credit_sources():
    import ackredit

    for doi, title, authors, year, role in (
        (
            "10.1038/nsmb.2002",
            "Allosteric control of ligand-binding affinity using engineered conformation-specific effector proteins",
            [
                "Rizk, S. S.",
                "Paduch, M.",
                "Heithaus, J. H.",
                "Duguid, E. M.",
                "Sandstrom, A.",
                "Kossiakoff, A. A.",
            ],
            2011,
            "experimental_structures",
        ),
        (
            "10.1006/jmbi.2001.4695",
            "Ligand-induced structural changes to maltodextrin-binding protein as studied by solution NMR spectroscopy",
            [
                "Evenäs, J.",
                "Tugarinov, V.",
                "Skrynnikov, N. R.",
                "Goto, N. K.",
                "Muhandiram, R.",
                "Kay, L. E.",
            ],
            2001,
            "scientific_criterion",
        ),
    ):
        ackredit.register_item(
            id=f"doi:{doi}",
            type="article",
            doi=doi,
            title=title,
            authors=authors,
            year=year,
        )
        ackredit.track_item(f"doi:{doi}", roles=[role], context={"structure": "3PGF"})


def generate(path, directory):
    import ackredit

    directory.mkdir(exist_ok=False)
    with ackredit.capture("3PGF fixed-geometry controls") as capture, enm.attribution():
        source, atoms, nodes, domains = prepare(path)
        credit_sources()
        comparisons = [
            compare(source, atoms, nodes, domains, cutoff, directory)
            for cutoff in CUTOFFS
        ]
    data = dict(
        source="3PGF.cif",
        sha256=SOURCE,
        structure_index=0,
        label_to_author=dict(A="A", B="H", C="L", D="B"),
        alternate="A",
        anchor_ranges=DOMAINS,
        anchor_counts=list(map(len, domains)),
        source_atom_intervals={
            k: [int(v[0]), int(v[-1]) + 1] for k, v in atoms.items()
        },
        receptor_ca_indices=nodes["R"].tolist(),
        sampling_cutoff_angstrom=CUTOFFS[0],
        sampling=SAMPLING,
        mechanics=comparisons,
        attribution=capture.attribution.to_dict(),
        versions=dict(
            elastnetmt=enm.__version__,
            molsysmt=msm.__version__,
            numpy=np.__version__,
            ackredit=ackredit.__version__,
        ),
    )
    manifest = dict(
        record=data, files={k: digest(directory / f"{k}.npz") for k in CONDITIONS}
    )
    (directory / "manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n"
    )
    return comparisons


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Original 3PGF.cif")
    parser.add_argument(
        "directory", type=Path, help="New directory for the manifest and ensembles"
    )
    args = parser.parse_args()
    print(json.dumps(generate(args.source, args.directory), indent=2, allow_nan=False))
