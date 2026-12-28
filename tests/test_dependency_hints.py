"""Check the installer commands exposed to users by DepDigest."""

from depdigest import get_info


def test_depdigest_installation_channels():
    dependencies = get_info("elastnetmt", format="dict")["dependencies"]
    routes = {entry["library"]: entry["install"] for entry in dependencies}
    assert routes["ackredit"] == {
        "conda": "conda install -c uibcdf ackredit",
        "pypi": None,
    }
    assert routes["cooler"]["conda"] == "conda install -c bioconda cooler"
    for name in ("openmm", "mrcfile"):
        assert routes[name]["conda"] == f"conda install -c conda-forge {name}"
