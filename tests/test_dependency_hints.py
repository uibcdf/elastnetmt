"""Check the installer commands exposed to users by DepDigest."""

import pytest
from depdigest import get_info


def _installation_routes():
    dependencies = get_info("elastnetmt", format="dict")["dependencies"]
    return {entry["library"]: entry["install"] for entry in dependencies}


@pytest.mark.parametrize("name", ["ackredit", "lindelint", "molsysmt", "pyunitwizard"])
def test_suite_installation_hints_use_only_uibcdf(name):
    assert _installation_routes()[name] == {
        "conda": f"conda install -c uibcdf {name}",
        "pypi": None,
    }


def test_depdigest_installation_channels():
    routes = _installation_routes()
    assert routes["membranemt"] == {"conda": None, "pypi": None}
    assert routes["cooler"]["conda"] == "conda install -c bioconda cooler"
    for name in ("openmm", "mrcfile"):
        assert routes[name]["conda"] == f"conda install -c conda-forge {name}"
