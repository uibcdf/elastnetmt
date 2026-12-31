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
