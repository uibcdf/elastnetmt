"""
ElastNetMT
A toolkit for Elastic Network Models in the MolSysSuite ecosystem.
"""

# Ruff E402 is intentional: configure SMonitor before importing models.
# ruff: noqa: E402

# versioningit
from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("elastnetmt")
except PackageNotFoundError:
    # Package is not installed
    try:
        from ._version import __version__
    except ImportError:
        __version__ = "0.2.0"

# 1. SMonitor Configuration
from smonitor.integrations import ensure_configured as _ensure_smonitor_configured

from elastnetmt._private.smonitor import PACKAGE_ROOT as _SMONITOR_PACKAGE_ROOT

_ensure_smonitor_configured(_SMONITOR_PACKAGE_ROOT)

# 2. Units (PyUnitWizard)
# 5. Support ArgDigest and DepDigest
from argdigest import arg_digest
from depdigest import dep_digest

# 4. Import Core Models
from ._ackredit import attribution as attribution
from ._private.interpolation import ModeInterpolationCache as ModeInterpolationCache
from ._private.low_modes import LowModeSpectrum as LowModeSpectrum
from ._private.low_modes import SparseDiagnostics as SparseDiagnostics
from ._private.network_analysis import ModeProjection as ModeProjection
from ._private.network_analysis import PerturbationResponse as PerturbationResponse
from ._private.network_analysis import ReducedNetwork as ReducedNetwork
from ._private.network_analysis import SubsystemResponse as SubsystemResponse

# 3. Expose Exceptions and Diagnostics
from ._private.smonitor import (
    ArgumentError as ArgumentError,
)
from ._private.smonitor import (
    CutoffOptimizationError as CutoffOptimizationError,
)
from ._private.smonitor import (
    DegenerateNetworkError as DegenerateNetworkError,
)
from ._private.smonitor import (
    ElastNetMTError as ElastNetMTError,
)
from ._private.smonitor import (
    ElastNetMTWarning as ElastNetMTWarning,
)
from ._private.smonitor import (
    InternalAlgorithmError as InternalAlgorithmError,
)
from ._private.smonitor import (
    InvalidSpectrumError as InvalidSpectrumError,
)
from ._private.smonitor import (
    LibraryNotFoundError as LibraryNotFoundError,
)
from ._private.smonitor import (
    UndefinedCorrelationError as UndefinedCorrelationError,
)
from ._private.smonitor import (
    warn as warn,
)
from ._pyunitwizard import puw as pyunitwizard
from .dynamics import (
    ConformationalPath,
    ModeComparison,
    SampledConformations,
    adaptive_anm,
    compare_modes,
    hinge_candidates,
    sample_conformations,
)
from .force_sampling import ForceResponseSamples, sample_force_response
from .guided_dynamics import GuidedModePath, drive_mode_path
from .model import (
    AnisotropicNetworkModel,
    ElasticNetworkModel,
    GaussianNetworkModel,
)
from .refinement import RefinedModePath, refine_mode_path
from .robustness import PRSRobustness as PRSRobustness
from .robustness import summarize_prs_robustness as summarize_prs_robustness
from .rotamers import scan_essa2
from .sampling import ModeSamples, fit_mode_samples, sample_modes, traverse_modes
from .scalar_sampling import (
    ScalarField,
    ScalarModeSamples,
    interpolate_scalar_field,
    project_scalar_fluctuations,
    sample_scalar_modes,
)
from .scans import (
    ModeShiftScan,
    RotamerScan,
    scan_pockets,
    scan_residues,
    scan_rotamers,
)
from .signatures import (
    FamilyDynamics,
    FamilyPerturbationResponse,
    family_perturbation_response,
    family_signatures,
)
from .springs import InversePowerSpring as InversePowerSpring
from .springs import SecondaryStructureSpring as SecondaryStructureSpring
from .springs import SequenceSpring as SequenceSpring
from .umbrella import UmbrellaSamples, sample_umbrella
from .variants import (
    BlockNetwork,
    GeneralizedAnisotropicNetworkModel,
    HarmonicTerm,
    ImplicitMembraneANM,
    TensorialNetworkModel,
    explicit_environment,
    rigid_blocks,
)

__all__ = [
    "pyunitwizard",
    "GaussianNetworkModel",
    "AnisotropicNetworkModel",
    "ElasticNetworkModel",
    "InversePowerSpring",
    "SequenceSpring",
    "SecondaryStructureSpring",
    "PerturbationResponse",
    "SubsystemResponse",
    "PRSRobustness",
    "summarize_prs_robustness",
    "ModeProjection",
    "LowModeSpectrum",
    "ModeSamples",
    "ModeInterpolationCache",
    "ScalarField",
    "ScalarModeSamples",
    "sample_scalar_modes",
    "interpolate_scalar_field",
    "project_scalar_fluctuations",
    "RefinedModePath",
    "GuidedModePath",
    "drive_mode_path",
    "UmbrellaSamples",
    "sample_umbrella",
    "refine_mode_path",
    "sample_modes",
    "fit_mode_samples",
    "ForceResponseSamples",
    "sample_force_response",
    "traverse_modes",
    "SparseDiagnostics",
    "ReducedNetwork",
    "attribution",
    "ModeShiftScan",
    "RotamerScan",
    "scan_pockets",
    "scan_residues",
    "scan_rotamers",
    "scan_essa2",
    "BlockNetwork",
    "GeneralizedAnisotropicNetworkModel",
    "TensorialNetworkModel",
    "HarmonicTerm",
    "rigid_blocks",
    "ImplicitMembraneANM",
    "explicit_environment",
    "ConformationalPath",
    "ModeComparison",
    "FamilyDynamics",
    "FamilyPerturbationResponse",
    "family_perturbation_response",
    "family_signatures",
    "SampledConformations",
    "adaptive_anm",
    "compare_modes",
    "hinge_candidates",
    "sample_conformations",
    "arg_digest",
    "dep_digest",
    "ArgumentError",
    "InternalAlgorithmError",
    "CutoffOptimizationError",
    "DegenerateNetworkError",
    "InvalidSpectrumError",
    "UndefinedCorrelationError",
]
