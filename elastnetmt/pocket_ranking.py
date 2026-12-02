"""Rank a fixed pocket cohort using an existing ESSA or ESSA2 residue scan."""

from collections.abc import Mapping
from dataclasses import dataclass

import molsysmt as msm
import numpy as np
from argdigest import arg_digest
from smonitor import signal

from ._ackredit import record
from ._private.archive import read_numeric_archive
from ._private.arguments import invalid
from ._private.network_analysis import (
    coordinate_digest,
    positions,
    write_result_archive,
)
from ._pyunitwizard import puw
from .scans import ModeShiftScan, RotamerScan, _pocket_hydrophobicity
from .springs import scalar


@dataclass(frozen=True)
class PocketRanking:
    """Pocket rows with residue coverage, raw scores and hydrophobic screening."""

    pockets: dict
    by_maximum: tuple
    by_median: tuple
    parameters: dict
    attribution: dict

    _schema = "elastnetmt.essa_pocket_ranking@1"

    def save(self, path):
        """Save the original ordered cohort with its native labels."""
        write_result_archive(
            path,
            {
                "schema": self._schema,
                "pockets": list(self.pockets.items()),
                "by_maximum": self.by_maximum,
                "by_median": self.by_median,
                "parameters": self.parameters,
                "attribution": self.attribution,
            },
        )

    @classmethod
    def load(cls, path):
        """Restore the rankings and their original detached references."""
        _, meta = read_numeric_archive(path, cls._schema, ())
        rows = meta.get("pockets")
        if (
            not isinstance(rows, list)
            or not rows
            or not all(
                isinstance(pair, list)
                and len(pair) == 2
                and type(pair[0]) in (str, int)
                and isinstance(pair[1], dict)
                for pair in rows
            )
        ):
            invalid("path", "labeled pocket rows")
        pockets = dict(rows)
        if len(pockets) != len(rows) or not all(
            isinstance(meta.get(key), dict) for key in ("parameters", "attribution")
        ):
            invalid("path", "distinct pocket labels, parameters and attribution")
        for row in pockets.values():
            if not all(
                isinstance(row.get(key), list)
                and all(type(group) is int and group >= 0 for group in row[key])
                for key in ("groups", "missing_groups")
            ):
                invalid("path", "mapped and missing group indices for each pocket")
            if (
                type(row.get("eligible")) is not bool
                or row.get("reason")
                not in (
                    None,
                    "no_scored_groups",
                    "missing_lhd",
                    "constant_lhd",
                    "below_lhd_threshold",
                )
                or row["eligible"] != (row.get("reason") is None)
                or not isinstance(row.get("coverage"), (float, int))
                or not 0 <= row["coverage"] <= 1
                or not all(
                    key in row
                    and (
                        row[key] is None
                        or isinstance(row[key], (int, float))
                        and np.isfinite(row[key])
                    )
                    for key in ("maximum", "median", "lhd", "lhd_z")
                )
            ):
                invalid("path", "valid measurements and coverage for each pocket")
        eligible = {key for key, row in pockets.items() if row["eligible"]}
        for key in ("by_maximum", "by_median"):
            labels = meta.get(key)
            if (
                not isinstance(labels, list)
                or any(type(value) not in (int, str) for value in labels)
                or len(labels) != len(eligible)
                or set(labels) != eligible
            ):
                invalid("path", "rankings of the eligible pockets")
        return cls(
            pockets,
            tuple(meta["by_maximum"]),
            tuple(meta["by_median"]),
            meta["parameters"],
            meta["attribution"],
        )


def _topography_groups(pocket, metadata, checked_sources):
    source = pocket.molecular_system
    context = pocket.topography.input_context
    structure_index = (context.structure_index or 0) if context is not None else 0
    key = (id(source), structure_index)
    if key not in checked_sources:
        axis = metadata.get("node_map", {})
        atoms = axis.get("atom_index")
        if source is None or atoms is None:
            invalid(
                "pockets", "attached pockets with a source matching the residue scan"
            )
        data = msm.get(
            source,
            selection=atoms,
            structure_indices=structure_index,
            coordinates=True,
            group_index=True,
            atom_name=True,
            chain_id=True,
            group_id=True,
            output_type="dictionary",
        )
        coordinates = puw.get_value(data["coordinates"], to_unit="nm")[0]
        if coordinate_digest(coordinates) != metadata.get(
            "coordinate_digest_nm"
        ) or any(
            axis.get(field) is not None and not np.array_equal(data[field], axis[field])
            for field in ("group_index", "atom_name", "chain_id", "group_id")
        ):
            invalid("pockets", "TopoMT pockets mapped to the scan source and structure")
        checked_sources[key] = np.asarray(
            msm.get(source, element="atom", group_index=True)
        )
    return checked_sources[key][pocket.atom_indices]


@signal(tags=["enm", "residues", "pockets"])
@arg_digest()
def rank_essa_pockets(scan, pockets, *, hydrophobicity=None):
    """Rank pockets by maximum or median residue z score with ProDy LHD screening.

    Pockets accepts a mapping from pocket labels to original MolSysMT group
    indices or attached TopoMT pockets from the scan's source structure.
    Hydrophobicity can supply fpocket local hydrophobic density by label.
    A partially mapped pocket contributes its available residues exactly once.
    The returned cohort retains raw statistics and reasons for exclusion.
    """
    from . import _rust

    if isinstance(scan, ModeShiftScan) and scan.attribution.get("operation") == "essa":
        method, raw_scores, metadata = "ESSA", scan.score, scan.metadata
    elif isinstance(scan, RotamerScan):
        method, raw_scores, metadata = (
            "ESSA2",
            scan.scores,
            scan.preparation.get("source", {}),
        )
    else:
        invalid("scan", "an ESSA or ESSA2 residue scan")
    if (
        not all(
            isinstance(target, (int, np.integer)) and target >= 0
            for target in scan.targets
        )
        or len(scan.targets) != len(raw_scores)
        or len(set(scan.targets)) != len(scan.targets)
        or not np.isfinite(raw_scores).all()
    ):
        invalid("scan", "finite scores indexed by distinct source group indices")
    if not hasattr(pockets, "items"):
        invalid("pockets", "a labeled mapping or a TopoMT Topography")
    items = list(pockets.items())
    if not items or any(
        type(key) not in (int, str) and not isinstance(key, np.integer)
        for key, _ in items
    ):
        invalid("pockets", "one or more pockets with integer or string labels")
    if hydrophobicity is not None and (
        not isinstance(hydrophobicity, Mapping)
        or not set(hydrophobicity).issubset(key for key, _ in items)
    ):
        invalid(
            "hydrophobicity", "local hydrophobic density values for known pocket labels"
        )
    scores = dict(zip(scan.targets, raw_scores, strict=True))
    rows = {}
    checked = {}
    pocket_scores = []
    for key, pocket in items:
        key = int(key) if isinstance(key, np.integer) else key
        attached = hasattr(pocket, "atom_indices")
        indices = (
            _topography_groups(pocket, metadata, checked)
            if attached
            else positions(pocket, "pockets")
        )
        if (
            not isinstance(indices, np.ndarray)
            or not indices.size
            or (indices < 0).any()
        ):
            invalid("pockets", "nonempty groups on the original MolSysMT axis")
        groups = list(dict.fromkeys(map(int, indices)))
        present = [group for group in groups if group in scores]
        missing = [group for group in groups if group not in scores]
        descriptor = (
            hydrophobicity.get(key)
            if hydrophobicity is not None
            else _pocket_hydrophobicity(pocket)
        )
        lhd = None if descriptor is None else scalar(descriptor, "hydrophobicity")
        reason = (
            "no_scored_groups"
            if not present
            else "missing_lhd"
            if lhd is None
            else None
        )
        rows[key] = {
            "groups": present,
            "missing_groups": missing,
            "coverage": len(present) / len(groups),
            "lhd": lhd,
            "lhd_z": None,
            "eligible": False,
            "reason": reason,
        }
        pocket_scores.append([float(scores[group]) for group in present])
    for row, (maximum, median) in zip(
        rows.values(), _rust.pocket_statistics(pocket_scores), strict=True
    ):
        row["maximum"] = maximum if row["groups"] else None
        row["median"] = median if row["groups"] else None

    cohort = tuple(key for key, row in rows.items() if row["reason"] is None)
    threshold = rule = None
    if cohort:
        raw = np.array([rows[key]["lhd"] for key in cohort])
        if np.all(raw == raw[0]):
            for key in cohort:
                rows[key]["reason"] = "constant_lhd"
        else:
            raw /= np.max(np.abs(raw))
            centered = raw - raw.mean()
            z = centered / np.sqrt(np.mean(centered**2))
            if np.count_nonzero(z >= 0) >= len(cohort) // 4:
                threshold, rule = 0.0, "at_or_above_mean"
            else:
                threshold, rule = float(np.quantile(z, 0.85)), "85th_percentile"
            for key, value in zip(cohort, z, strict=True):
                row = rows[key]
                row["lhd_z"] = float(value)
                row["eligible"] = value >= threshold
                row["reason"] = None if row["eligible"] else "below_lhd_threshold"
                row["eligible"] = bool(row["eligible"])

    def ranking(field):
        return tuple(
            sorted(
                (key for key, row in rows.items() if row["eligible"]),
                key=lambda key: (
                    np.round(rows[key][field], 1),
                    np.round(rows[key]["lhd_z"], 2),
                ),
                reverse=True,
            )
        )

    return PocketRanking(
        rows,
        ranking("maximum"),
        ranking("median"),
        {
            "method": method,
            "profile": "prody",
            "lhd_cohort": list(cohort),
            "lhd_threshold": threshold,
            "lhd_rule": rule,
            "structure_index": metadata.get("source_frame"),
            "coordinate_digest_nm": metadata.get("coordinate_digest_nm"),
            "source_chemical_state_index": metadata.get("source_chemical_state_index"),
        },
        {
            **record(
                "rank_essa_pockets",
                ["ESSA", *(["ESSA2"] if method == "ESSA2" else []), "fpocket"],
            ),
            "residue_scan": scan.attribution,
        },
    )
