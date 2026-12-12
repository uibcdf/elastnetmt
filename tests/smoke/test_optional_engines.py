"""Absence and transitive failures must preserve explicit backend selection."""

import os
import subprocess
import sys

import molsysmt as msm
import numpy as np
import pytest

from elastnetmt import AnisotropicNetworkModel, GaussianNetworkModel
from elastnetmt import pyunitwizard as puw
from elastnetmt._private import engines


def test_import_does_not_load_optional_engines():
    code = """
import molsysmt, pyunitwizard
import sys
before = set(sys.modules)
import elastnetmt
added = set(sys.modules) - before
assert not any(n == 'numba' or n.startswith('numba.') or n == 'cupy' or n.startswith('cupy.') for n in added), added
"""
    result = subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
        timeout=120,
    )
    assert result.returncode == 0, result.stdout + result.stderr


def test_auto_uses_bundled_rust_without_loading_numba(network_pdb):
    model = GaussianNetworkModel(network_pdb)
    model.get_eigenvalues()
    assert model.engine_used == "rust"
    assert engines.select_engine("vectorized") == "vectorized"


@pytest.mark.parametrize("engine, dependency", [("parallel", "numba"), ("gpu", "cupy")])
def test_requested_missing_engine_is_not_replaced(
    network_pdb, monkeypatch, engine, dependency
):
    from depdigest.core import checker

    real_is_installed = checker.is_installed
    monkeypatch.setattr(
        checker,
        "is_installed",
        lambda name: False if name == dependency else real_is_installed(name),
    )
    model = GaussianNetworkModel(network_pdb, engine=engine)
    with pytest.raises(ImportError, match=dependency):
        model.get_eigenvalues()
    assert model._eigenvalues is None


def test_transitive_backend_failure_is_not_an_absence_fallback(
    network_pdb, monkeypatch
):
    def broken(*args):
        raise ImportError("broken native backend dependency")

    monkeypatch.setattr(
        "elastnetmt.model.gaussian_network_model.build_kirchhoff_rust", broken
    )
    model = GaussianNetworkModel(network_pdb)
    with pytest.raises(ImportError, match="broken native"):
        model.get_eigenvalues()
    assert model._eigenvalues is None
    assert model.kirchhoff_matrix is None
    assert model.engine_used is None


@pytest.fixture(params=[False, True], ids=["isolated", "periodic"])
def edge_system(network_pdb, request):
    source = msm.convert(network_pdb, to_form="molsysmt.MolSys")
    if request.param:
        msm.set(source, box=puw.quantity(np.eye(3)[None] * 1.4, "nm"))
    return source


@pytest.mark.parametrize("factory", [GaussianNetworkModel, AnisotropicNetworkModel])
def test_explicit_parallel_edge_assembly_needs_numba(edge_system, monkeypatch, factory):
    from depdigest.core import checker

    model = factory(edge_system, spring=2.0, engine="parallel")
    real = checker.is_installed
    monkeypatch.setattr(
        checker, "is_installed", lambda name: False if name == "numba" else real(name)
    )
    with pytest.raises(ImportError, match="numba"):
        model.get_eigenvalues()
    assert model.engine_used is None


@pytest.mark.parametrize("factory", [GaussianNetworkModel, AnisotropicNetworkModel])
@pytest.mark.parametrize("engine", ["vectorized", "parallel"])
def test_edge_operators_match_rust_and_record_assembly(
    edge_system, monkeypatch, factory, engine
):
    from elastnetmt import InversePowerSpring, _rust

    if engine == "parallel":
        pytest.importorskip("numba")
    options = dict(spring=InversePowerSpring(), cutoff="all")
    reference = factory(edge_system, engine="auto", **options)
    expected = reference.get_force_constant_matrix()

    def unexpected_rust(*args):
        pytest.fail("An explicitly selected CPU engine dispatched to Rust")

    monkeypatch.setattr(_rust, "edge_operator", unexpected_rust)
    model = factory(edge_system, engine=engine, **options)
    metadata = model.perturbation_response().metadata
    np.testing.assert_allclose(model.get_force_constant_matrix(), expected, atol=1e-14)
    assert metadata["engine_requested"] == metadata["assembly_engine"] == engine
    assert metadata["solver"] == "NumPy LAPACK"
