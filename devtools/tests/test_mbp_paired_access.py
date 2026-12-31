import pytest

from devtools.mbp_paired_access import _contrast


def _point(access, *, fit="free", hull="interior"):
    return dict(
        status="measured", center_nm=["0", "0", "0"], fit=fit, hull=hull, access=access
    )


def test_paired_access_keeps_exclusion_and_failed_queries_distinct():
    open_ = _point("open")
    assert _contrast(open_, _point("enclosed")) == "lost_access"
    assert _contrast(open_, _point("excluded", fit="overlap")) == "center_excluded"
    assert _contrast(open_, _point("outside", hull="outside")) == "unresolved_hull"
    assert _contrast(open_, {"status": "unavailable_query"}) == "unavailable_query"
    with pytest.raises(ValueError, match="restored access"):
        _contrast(_point("enclosed"), open_)


def test_provider_evidence_reconstructs_one_feature_and_two_points():
    import json
    from copy import deepcopy
    from hashlib import sha256

    from devtools import mbp_access_replay as replay

    raw = replay.FIT.read_bytes()
    ref = json.loads(raw)["reference"]
    data = json.loads(
        replay.FIT.with_name("2026-12-31-mbp-access-replay.json").read_text()
    )
    assert data["provider_sha256"] == replay.DIGESTS
    assert data["fit_sha256"] == sha256(raw).hexdigest()
    assert data["provider_evidence_revision"] == replay.PROVIDER
    for probe in ("1.0", "1.4"):
        views = [data["captures"][f"{view}{probe}"] for view in ("R", "RF")]
        assert replay._support(*views) == data["opening_support"][probe]
        assert data["opening_support"][probe]["common"] == 38
        for row in views:
            opening = row["opening"]
            assert not opening["mapping_overlap"]
            assert (row["feature_id"], opening["mouth_id"]) == ("POC-1", "MOU-1")
            rings = data["source_rings"]
            indices = range(row["atoms"])
            header = dict(
                stage="prepared",
                source_sha256=data["source_sha256"],
                dry="face",
                view=row["view"],
                probe_A=float(probe),
                rings=rings,
                indices_sha256=row["indices_sha256"],
                atoms=len(indices),
                mapping=ref["center_transfer"]["source_wall_atom_indices"],
            )
            points = [
                dict(
                    stage="point",
                    ring=ring,
                    hull="interior",
                    feature_id=row["feature_id"],
                    component_key=row["component_key"],
                    result_key=row["result_key"],
                    openings={
                        "1": dict(
                            mouth_id=opening["mouth_id"],
                            patch_ids=list(range(opening["patch_count"])),
                            atom_indices=opening["atom_indices"],
                        )
                    },
                    **values,
                )
                for ring, values in row["observations"].items()
            ]
            lines = [header, dict(stage="capture", features=1), *points]

            def check(records):
                return replay._join(
                    records, ref, row["view"], float(probe), rings, indices
                )

            assert check(lines) == row
            for i, changes in [
                (0, dict(view="bad")),
                (0, dict(rings={})),
                (0, dict(indices_sha256="bad")),
                (3, dict(ring="1")),
                (2, dict(access="unknown")),
                (2, dict(center_nm=[0] * 3)),
                (2, dict(component_key="other")),
                (2, dict(openings=None)),
            ]:
                bad = deepcopy(lines)
                bad[i].update(changes)
                with pytest.raises(ValueError):
                    check(bad)
