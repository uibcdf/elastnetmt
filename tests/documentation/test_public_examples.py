"""Execute the published model docstrings against bundled local structures."""

import doctest
import importlib

import pytest


@pytest.mark.parametrize(
    "module",
    [
        "model.elastic_network_model",
        "model.gaussian_network_model",
        "model.anisotropic_network_model",
        "b_factor_comparison",
        "partner_frequencies",
    ],
)
def test_public_model_examples(module):
    owner = importlib.import_module(f"elastnetmt.{module}")
    result = doctest.testmod(owner, optionflags=doctest.ELLIPSIS)
    assert result.attempted > 0, "The model must provide a runnable public example"
    assert result.failed == 0, "Published example assertions must match the public API"
