"""Check one PDZ3 quartet against principal minors of the full network."""

import argparse
import json
from hashlib import file_digest
from pathlib import Path

import molsysmt as msm
import numpy as np

import elastnetmt as enm
from elastnetmt import pyunitwizard as puw

_RECEPTOR = 'group_type == "amino acid" and chain_id == "A" and atom_name == "CA"'
_PEPTIDE = 'group_type == "amino acid" and chain_id == "B" and atom_type != "H" and atom_type != "D"'
_QUARTET = (320, 330, 372, 332)
# Receptor 330, receptor 372 and the peptide residue two positions from its end.
_PANEL = {
    "1BFE": ("GLY", "HIS", None),
    "5HET": ("THR", "HIS", None),
    "5HEB": ("GLY", "HIS", "THR7"),
    "5HED": ("GLY", "HIS", "PHE7"),
    "5HEY": ("THR", "HIS", "THR7"),
    "5HF1": ("THR", "HIS", "PHE7"),
    "5HFB": ("GLY", "ALA", "THR7"),
    "5HFC": ("GLY", "ALA", "PHE7"),
    "5HFF": ("THR", "ALA", "PHE7"),
}
_T2F = ("5HED", "5HF1", "5HFC", "5HFF")
_CUTOFF = 7.8
_DECAY = 1.0
_ATOL = 1e-8
_REFERENCE = "990c1cbdee23cf979dcf32204037f672f51dcc7e"
_ARTICLES = (
    (
        "10.1002/prot.70188",
        "The Geometry of Allostery: Quantifying Pathway Organization in Protein Networks",
        ["Senguler Ciftci, Fatma", "Erman, Burak"],
        2026,
        "scientific_criterion",
    ),
    (
        "10.1016/j.cell.2016.05.047",
        "Origins of Allostery and Evolvability in Proteins: A Case Study",
        ["Raman, A. S.", "White, K. I.", "Ranganathan, R."],
        2016,
        "experimental_structures",
    ),
    (
        "10.1016/S0092-8674(00)81307-0",
        "Crystal structures of a complexed and peptide-free membrane protein-binding domain: molecular basis of peptide recognition by PDZ",
        [
            "Doyle, D. A.",
            "Lee, A.",
            "Lewis, J.",
            "Kim, E.",
            "Sheng, M.",
            "MacKinnon, R.",
        ],
        1996,
        "experimental_structures",
    ),
)


def _selections(source, receptor_selection=_RECEPTOR):
    """Keep blank and A alternate locations in the first structure."""
    both = f"({receptor_selection}) or ({_PEPTIDE})"
    alt = msm.get(source, element="atom", selection=both, alternate_location=True)
    sites = alt[0] if alt else {}
    use_a = [int(i) for i, s in sites.items() if "A" in s["location_id"]]
    if use_a:
        msm.build.solve_atoms_with_alternate_location(
            source, selection=use_a, location_id="A"
        )
    skip = [int(i) for i, s in sites.items() if "A" not in s["location_id"]]
    receptor = np.setdiff1d(msm.select(source, selection=receptor_selection), skip)
    peptide = np.setdiff1d(msm.select(source, selection=_PEPTIDE), skip)
    return receptor, peptide, skip


def _node_map(source, indices):
    """Use chain-local residue numbers and atom names across the T-2F panel."""
    groups, atoms = msm.get(
        source, element="atom", selection=indices, group_id=True, atom_name=True
    )
    keys = zip(groups, atoms, strict=True)
    mapping = dict(zip(keys, indices, strict=True))
    if len(mapping) != len(indices):
        raise ValueError("Ambiguous atom keys in the T-2F panel")
    return mapping


def _common_selection(maps):
    common = set.intersection(*(set(mapping) for mapping in maps.values()))
    return {
        code: sorted(mapping[key] for key in common) for code, mapping in maps.items()
    }


def _decoupling(relative, quartet):
    """Normalized Gram determinant with the first residue as anchor."""
    anchor, *others = quartet
    radii = relative[anchor, others]
    gram = (radii[:, None] + radii[None, :] - relative[np.ix_(others, others)]) / 2
    return float(np.linalg.det(gram) / np.prod(radii))


def _minor_check(source, full, quartet):
    """Rebuild the unreduced Laplacian and bypass the covariance entirely."""
    distances = msm.structure.get_distances(
        source, selection=full.atom_indices, structure_indices=0, pbc=False
    )
    d = puw.get_value(distances[0], to_unit="angstrom")
    weights = np.where(d <= _CUTOFF, np.exp(-d / _DECAY), 0.0)
    np.fill_diagonal(weights, 0)
    laplacian = np.diag(weights.sum(axis=1)) - weights
    np.testing.assert_allclose(
        laplacian, full.get_force_constant_matrix(), rtol=0, atol=1e-12
    )

    def log_minor(deleted):
        keep = np.ones(len(laplacian), dtype=bool)
        keep[list(deleted)] = False
        sign, value = np.linalg.slogdet(laplacian[np.ix_(keep, keep)])
        if sign != 1:
            raise ValueError(
                "Expected positive principal minors of a connected network"
            )
        return value

    anchor, *others = quartet
    numerator = log_minor(quartet) + 2 * log_minor([anchor])
    denominator = sum(log_minor([anchor, j]) for j in others)
    return float(np.exp(numerator - denominator))


def _compare(code, source, receptor, partner):
    options = {
        "cutoff": f"{_CUTOFF} angstrom",
        "spring": enm.MultiscaleSpring((f"{_DECAY} angstrom",), (1.0,), exponent=1.0),
        "pbc": False,
    }
    isolated = enm.GaussianNetworkModel(
        source, selection=f"atom_index in {np.asarray(receptor).tolist()}", **options
    )
    np.testing.assert_array_equal(isolated.atom_indices, receptor)
    ids, names = msm.get(
        source,
        element="atom",
        selection=isolated.atom_indices,
        group_id=True,
        group_name=True,
    )
    ids = list(map(int, ids))
    if len(ids) != len(set(ids)):
        raise ValueError(f"Ambiguous receptor numbers in {code}")
    quartet = [ids.index(i) for i in _QUARTET]
    first, second, ligand = _PANEL[code]
    if (names[quartet[1]], names[quartet[2]]) != (first, second):
        raise ValueError(f"Unexpected receptor variant in {code}")
    if bool(len(partner)) != (ligand is not None):
        raise ValueError(f"Unexpected peptide assignment in {code}")
    if len(partner):
        selected = np.union1d(receptor, partner)
        full = enm.GaussianNetworkModel(
            source, selection=f"atom_index in {selected.tolist()}", **options
        )
        axis = np.flatnonzero(np.isin(full.atom_indices, isolated.atom_indices))
        np.testing.assert_array_equal(full.atom_indices[axis], isolated.atom_indices)
        np.testing.assert_array_equal(np.delete(full.atom_indices, axis), partner)
        retained = full.reduce(axis, environment_motion="relaxed")
        np.testing.assert_array_equal(retained.atom_indices, isolated.atom_indices)
    else:
        full = retained = isolated
        axis = np.arange(len(ids))

    relative = retained.get_relative_fluctuations()
    projected = full.get_relative_fluctuations(nodes=axis)
    np.testing.assert_allclose(relative, projected, rtol=0, atol=_ATOL)
    measurement = enm.anchored_fluctuations(retained, quartet)
    chi = measurement.normalized_determinant
    np.testing.assert_allclose(chi, _decoupling(relative, quartet), rtol=0, atol=_ATOL)
    direct = _minor_check(source, full, axis[quartet])
    np.testing.assert_allclose(chi, direct, rtol=0, atol=_ATOL)
    pair = (quartet[1], quartet[2])
    row = {
        "receptor_nodes": len(ids),
        "quartet_names": [str(names[i]) for i in quartet],
        "peptide_nodes": len(partner),
        "R_330_372": float(relative[pair]),
        "chi": chi,
        "complement": measurement.complement,
        "minor_abs_error": abs(chi - direct),
    }
    if len(partner):
        bare = isolated.get_relative_fluctuations()
        if (relative - bare).max() > _ATOL:
            raise ValueError(f"Unexpected increase in pair variance in {code}")
        peptide_ids, peptide_names = msm.get(
            source, element="atom", selection=partner, group_id=True, group_name=True
        )
        row.update(
            peptide_groups=list(
                dict.fromkeys(
                    f"{n}{i}" for i, n in zip(peptide_ids, peptide_names, strict=True)
                )
            ),
            max_reduction_abs_error=float(np.abs(relative - projected).max()),
            R_330_372_without_peptide=float(bare[pair]),
            chi_without_peptide=enm.anchored_fluctuations(
                isolated, quartet
            ).normalized_determinant,
        )
        if ligand not in row["peptide_groups"]:
            raise ValueError(f"Unexpected peptide sequence in {code}")
    return row


def _contrast(rows):
    """Measure departure from additivity on each mechanical scale separately."""
    wt, first, second, double = (rows[code] for code in _T2F)
    return {
        key: double[key] - first[key] - second[key] + wt[key]
        for key in (
            "R_330_372",
            "R_330_372_without_peptide",
            "chi",
            "chi_without_peptide",
        )
    }


def run(directory):
    """Return one fixed quartet per structure, with the references used."""
    import ackredit

    with (
        ackredit.capture("PDZ3 peptide and mutation control") as capture,
        enm.attribution(),
    ):
        rows, sources, receptors, peptides = {}, {}, {}, {}
        for code in _PANEL:
            path = directory / f"{code}.pdb"
            source = msm.convert(path, to_form="molsysmt.MolSys", structure_indices=0)
            receptor, peptide, skipped = _selections(source)
            rows[code] = _compare(code, source, receptor, peptide)
            with path.open("rb") as stream:
                rows[code]["sha256"] = file_digest(stream, "sha256").hexdigest()
            rows[code]["skipped_atom_indices"] = skipped
            if code in _T2F:
                sources[code] = source
                receptors[code] = _node_map(source, receptor)
                peptides[code] = _node_map(source, peptide)
        common_r = _common_selection(receptors)
        common_p = _common_selection(peptides)
        matched = {
            code: _compare(code, sources[code], common_r[code], common_p[code])
            for code in _T2F
        }
        for doi, title, authors, year, role in _ARTICLES:
            key = f"doi:{doi}"
            ackredit.register_item(
                id=key, type="article", title=title, doi=doi, authors=authors, year=year
            )
            ackredit.track_item(key, roles=[role], context={"panel": "PSD-95 PDZ3"})
    return {
        "structure_index": 0,
        "receptor": _RECEPTOR,
        "peptide": _PEPTIDE,
        "alternate_locations": "blank or A",
        "cutoff_angstrom": _CUTOFF,
        "exponential_decay_length_angstrom": _DECAY,
        "pbc": False,
        "n_modes": "all",
        "quartet_anchor_first": _QUARTET,
        "absolute_tolerance": _ATOL,
        "settings_source": f"https://github.com/fatmasenguler/laplacian-minor-hierarchy/blob/{_REFERENCE}/FOURTHS.ipynb",
        "versions": {
            "elastnetmt": enm.__version__,
            "molsysmt": msm.__version__,
            "numpy": np.__version__,
            "ackredit": ackredit.__version__,
        },
        "results": rows,
        "t2f_common_nodes": matched,
        "t2f_double_minus_singles_plus_wt": {
            "observed_nodes": _contrast(rows),
            "common_nodes": _contrast(matched),
        },
        "attribution": capture.attribution.to_dict(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", type=Path, help="Directory of local PDB files with uppercase IDs"
    )
    print(json.dumps(run(parser.parse_args().directory), indent=2, allow_nan=False))
