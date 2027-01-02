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
        __version__ = "0.3.1"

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
    MinimizationConvergenceError as MinimizationConvergenceError,
)
from ._private.smonitor import (
    UndefinedCorrelationError as UndefinedCorrelationError,
)
from ._private.smonitor import (
    warn as warn,
)
from ._pyunitwizard import puw as pyunitwizard
from .access import (
    compare_refinement_access,
    compare_sampled_access,
    evaluate_pocket_localization,
    summarize_sampled_access,
)
from .anchored_fluctuations import (
    AnchoredFluctuations,
    AnchoredFluctuationScan,
    anchored_fluctuations,
    compare_anchored_scans,
    scan_anchored_fluctuations,
)
from .archives import load_result
from .b_factor_comparison import (
    BFactorComparison,
    BFactorPrediction,
    compare_b_factor_errors,
    compare_b_factors,
    predict_b_factors,
)
from .chromatin import GenomicContactGNM, HiCAnalysis, hic_gnm, read_cooler_gnm
from .communication import (
    EntropyTransfer,
    PassageTimes,
    entropy_transfer,
    passage_times,
)
from .configurational_work import (
    ConfigurationalWork,
    compare_configurational_work,
    site_restraint_work,
)
from .contact_changes import (
    ContactChangeComparison,
    compare_contact_changes,
    perturb_contacts,
)
from .covariance_response import (
    covariance_force_response,
    prs_from_covariance,
    prs_from_ensemble,
)
from .density import DensityMap, DensityRanking, rank_sampled_density, read_density_map
from .directional import (
    ContactForceFit,
    DirectionalForceFit,
    DirectionalResponse,
    directional_response,
    fit_contact_forces,
    fit_directional_response,
)
from .domains import (
    DynamicDomains,
    MechanicalBridgingScores,
    dynamic_domains,
    mechanical_bridging_scores,
    mechanical_bridging_scores_from_affinity,
)
from .dynamics import (
    ConformationalPath,
    ModeComparison,
    SampledConformations,
    adaptive_anm,
    compare_modes,
    hinge_candidates,
    sample_conformations,
)
from .empirical import (
    EmpiricalComparison,
    SpringLawComparison,
    compare_empirical_dynamics,
    compare_spring_laws,
    mode_convergence,
)
from .encom import ENCoMParameters, PreparedENCoM, encom_contact_coefficients
from .force_sampling import ForceResponseSamples, sample_force_response
from .guided_dynamics import GuidedModePath, drive_mode_path
from .heterogeneous import HeterogeneousSpringFit, fit_heterogeneous_springs
from .membrane import PreparedMembrane, explicit_membrane, prepared_membrane
from .model import (
    AnisotropicNetworkModel,
    ElasticNetworkModel,
    GaussianNetworkModel,
)
from .mutation_cycle_decomposition import (
    CycleStiffness,
    MutationCycleDecomposition,
    decompose_mutation_cycle,
)
from .mutation_cycle_robustness import (
    CycleMeasurements,
    CycleStatistics,
    MutationCycleRobustness,
    summarize_mutation_cycle_robustness,
)
from .mutation_sensitivity import summarize_mutation_sensitivity
from .partner_effects import PartnerEffectComparison, compare_partner_effects
from .partner_fluctuations import (
    PartnerFluctuationComparison,
    compare_partner_fluctuations,
)
from .partner_frequencies import compare_partner_frequencies, scan_interface_stiffness
from .partner_mobility import (
    CartesianPartnerMobility,
    PartnerMobility,
    compare_partner_mobility,
    match_reporter_controls,
)
from .partner_mutation_cycle import PartnerMutationCycle, compare_partner_mutation_cycle
from .partner_representations import (
    PartnerRepresentationComparison,
    compare_partner_representations,
)
from .partners import PartnerResponse, compare_partner_response
from .pocket_ranking import PocketRanking, rank_essa_pockets
from .refinement import RefinedModePath, refine_mode_path
from .robustness import PRSRobustness as PRSRobustness
from .robustness import summarize_prs_robustness as summarize_prs_robustness
from .rotamers import scan_essa2
from .sampled_motion import inspect_sampled_motion, screen_sampled_geometry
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
    SubfamilyDynamics,
    compare_subfamilies,
    family_perturbation_response,
    family_signatures,
)
from .spanning_trees import (
    SpanningTreeStatistics,
    find_spanning_tree_paths,
    spanning_tree_statistics,
)
from .springs import AtomicContactSpring as AtomicContactSpring
from .springs import AtomicDistanceSpring as AtomicDistanceSpring
from .springs import EDENMSpring as EDENMSpring
from .springs import FootprintSpring as FootprintSpring
from .springs import HinsenSpring as HinsenSpring
from .springs import InversePowerSpring as InversePowerSpring
from .springs import MultiscaleSpring as MultiscaleSpring
from .springs import SecondaryStructureSpring as SecondaryStructureSpring
from .springs import SequenceSpring as SequenceSpring
from .springs import TypedRadiusSpring as TypedRadiusSpring
from .torsion import (
    TorsionalModes,
    TorsionalSamples,
    sample_torsional_directions,
    sample_torsional_modes,
    torsional_modes,
)
from .tree_path_comparison import (
    SpanningTreePathComparison,
    compare_spanning_tree_paths,
)
from .umbrella import UmbrellaSamples, sample_umbrella
from .variants import (
    BlockNetwork,
    GeneralizedAnisotropicNetworkModel,
    HarmonicTerm,
    ImplicitMembraneANM,
    TensorialNetworkModel,
    crystal_environment,
    explicit_environment,
    rigid_blocks,
)
from .vibrations import VibrationalModes, vibrational_modes

__all__ = [
    "pyunitwizard",
    "GaussianNetworkModel",
    "GenomicContactGNM",
    "HiCAnalysis",
    "hic_gnm",
    "read_cooler_gnm",
    "AnisotropicNetworkModel",
    "ElasticNetworkModel",
    "InversePowerSpring",
    "SequenceSpring",
    "SecondaryStructureSpring",
    "AtomicContactSpring",
    "AtomicDistanceSpring",
    "FootprintSpring",
    "EDENMSpring",
    "TypedRadiusSpring",
    "MultiscaleSpring",
    "VibrationalModes",
    "vibrational_modes",
    "ENCoMParameters",
    "PreparedENCoM",
    "encom_contact_coefficients",
    "TorsionalModes",
    "TorsionalSamples",
    "torsional_modes",
    "sample_torsional_directions",
    "sample_torsional_modes",
    "PerturbationResponse",
    "PassageTimes",
    "passage_times",
    "AnchoredFluctuations",
    "anchored_fluctuations",
    "BFactorComparison",
    "BFactorPrediction",
    "predict_b_factors",
    "compare_b_factor_errors",
    "compare_b_factors",
    "AnchoredFluctuationScan",
    "scan_anchored_fluctuations",
    "compare_anchored_scans",
    "SpanningTreeStatistics",
    "HinsenSpring",
    "ConfigurationalWork",
    "compare_configurational_work",
    "site_restraint_work",
    "spanning_tree_statistics",
    "find_spanning_tree_paths",
    "SpanningTreePathComparison",
    "compare_spanning_tree_paths",
    "EntropyTransfer",
    "entropy_transfer",
    "prs_from_covariance",
    "prs_from_ensemble",
    "covariance_force_response",
    "DensityMap",
    "DensityRanking",
    "read_density_map",
    "rank_sampled_density",
    "DirectionalResponse",
    "DirectionalForceFit",
    "ContactForceFit",
    "directional_response",
    "fit_directional_response",
    "fit_contact_forces",
    "DynamicDomains",
    "dynamic_domains",
    "MechanicalBridgingScores",
    "mechanical_bridging_scores",
    "mechanical_bridging_scores_from_affinity",
    "EmpiricalComparison",
    "SpringLawComparison",
    "compare_spring_laws",
    "load_result",
    "compare_empirical_dynamics",
    "mode_convergence",
    "HeterogeneousSpringFit",
    "fit_heterogeneous_springs",
    "SubsystemResponse",
    "PartnerResponse",
    "ContactChangeComparison",
    "compare_contact_changes",
    "perturb_contacts",
    "compare_partner_response",
    "PartnerEffectComparison",
    "compare_partner_effects",
    "PartnerFluctuationComparison",
    "compare_partner_fluctuations",
    "PartnerMobility",
    "CartesianPartnerMobility",
    "compare_partner_mobility",
    "compare_partner_frequencies",
    "scan_interface_stiffness",
    "match_reporter_controls",
    "PartnerMutationCycle",
    "compare_partner_mutation_cycle",
    "CycleStiffness",
    "MutationCycleDecomposition",
    "decompose_mutation_cycle",
    "summarize_mutation_sensitivity",
    "summarize_mutation_cycle_robustness",
    "MutationCycleRobustness",
    "CycleMeasurements",
    "CycleStatistics",
    "PartnerRepresentationComparison",
    "compare_partner_representations",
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
    "PocketRanking",
    "rank_essa_pockets",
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
    "crystal_environment",
    "explicit_environment",
    "PreparedMembrane",
    "prepared_membrane",
    "explicit_membrane",
    "ConformationalPath",
    "ModeComparison",
    "FamilyDynamics",
    "FamilyPerturbationResponse",
    "SubfamilyDynamics",
    "compare_subfamilies",
    "family_perturbation_response",
    "family_signatures",
    "SampledConformations",
    "summarize_sampled_access",
    "evaluate_pocket_localization",
    "compare_sampled_access",
    "compare_refinement_access",
    "adaptive_anm",
    "compare_modes",
    "hinge_candidates",
    "sample_conformations",
    "inspect_sampled_motion",
    "screen_sampled_geometry",
    "arg_digest",
    "dep_digest",
    "ArgumentError",
    "InternalAlgorithmError",
    "CutoffOptimizationError",
    "DegenerateNetworkError",
    "InvalidSpectrumError",
    "MinimizationConvergenceError",
    "UndefinedCorrelationError",
]
