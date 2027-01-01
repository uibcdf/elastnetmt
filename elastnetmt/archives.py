"""Open versioned results with their owning scientific readers."""

import json
from pathlib import Path
from zipfile import BadZipFile

import numpy as np

from ._private.arguments import invalid


def load_result(path):
    """Read a saved ElastNetMT NPZ and validate its schema, axes and units."""
    from . import (
        AnchoredFluctuations,
        AnchoredFluctuationScan,
        BFactorComparison,
        BFactorPrediction,
        CartesianPartnerMobility,
        ConfigurationalWork,
        ConformationalPath,
        ContactChangeComparison,
        ContactForceFit,
        DensityRanking,
        DirectionalForceFit,
        DirectionalResponse,
        DynamicDomains,
        EmpiricalComparison,
        EntropyTransfer,
        ForceResponseSamples,
        GuidedModePath,
        HeterogeneousSpringFit,
        HiCAnalysis,
        MechanicalBridgingScores,
        ModeComparison,
        ModeSamples,
        ModeShiftScan,
        MutationCycleDecomposition,
        MutationCycleRobustness,
        PartnerEffectComparison,
        PartnerFluctuationComparison,
        PartnerMobility,
        PartnerMutationCycle,
        PartnerRepresentationComparison,
        PartnerResponse,
        PassageTimes,
        PerturbationResponse,
        PocketRanking,
        PreparedMembrane,
        PRSRobustness,
        RefinedModePath,
        SampledConformations,
        ScalarModeSamples,
        SpanningTreePathComparison,
        SpanningTreeStatistics,
        SpringLawComparison,
        SubfamilyDynamics,
        TorsionalModes,
        TorsionalSamples,
        UmbrellaSamples,
        VibrationalModes,
    )

    readers = {
        AnchoredFluctuations._schema: AnchoredFluctuations,
        AnchoredFluctuationScan._schema: AnchoredFluctuationScan,
        BFactorComparison._schema: BFactorComparison,
        BFactorPrediction._schema: BFactorPrediction,
        CartesianPartnerMobility._schema: CartesianPartnerMobility,
        ContactChangeComparison._schema: ContactChangeComparison,
        PreparedMembrane._schema: PreparedMembrane,
        DensityRanking._schema: DensityRanking,
        HiCAnalysis._schema: HiCAnalysis,
        MechanicalBridgingScores._schema: MechanicalBridgingScores,
        SubfamilyDynamics._schema: SubfamilyDynamics,
        EntropyTransfer._schema: EntropyTransfer,
        PassageTimes._schema: PassageTimes,
        SpanningTreeStatistics._schema: SpanningTreeStatistics,
        ConfigurationalWork._schema: ConfigurationalWork,
        SpanningTreePathComparison._schema: SpanningTreePathComparison,
        PartnerEffectComparison._schema: PartnerEffectComparison,
        PartnerFluctuationComparison._schema: PartnerFluctuationComparison,
        PartnerMobility._schema: PartnerMobility,
        PartnerMutationCycle._schema: PartnerMutationCycle,
        MutationCycleDecomposition._schema: MutationCycleDecomposition,
        MutationCycleRobustness._schema: MutationCycleRobustness,
        PartnerRepresentationComparison._schema: PartnerRepresentationComparison,
        PartnerResponse._schema: PartnerResponse,
        PocketRanking._schema: PocketRanking,
        ContactForceFit._schema: ContactForceFit,
        HeterogeneousSpringFit._schema: HeterogeneousSpringFit,
        TorsionalModes._schema: TorsionalModes,
        VibrationalModes._schema: VibrationalModes,
        "elastnetmt.prs@1": PerturbationResponse,
        "elastnetmt.mode_comparison@1": ModeComparison,
        "elastnetmt.prs_robustness@1": PRSRobustness,
        "elastnetmt.mode_samples@1": ModeSamples,
        "elastnetmt.fitted_mode_samples@1": ModeSamples,
        "elastnetmt.scalar_mode_samples@1": ScalarModeSamples,
        "elastnetmt.force_response_samples@1": ForceResponseSamples,
        "elastnetmt.force_response_with_environment@1": ForceResponseSamples,
        "elastnetmt.force_response_rtb@1": ForceResponseSamples,
        "elastnetmt.mode_shift_scan@1": ModeShiftScan,
        "elastnetmt.sampled_conformations@1": SampledConformations,
        "elastnetmt.sampled_conformations@2": SampledConformations,
        "elastnetmt.conformational_path@1": ConformationalPath,
        "elastnetmt.conformational_path@2": ConformationalPath,
        "elastnetmt.refined_mode_path@1": RefinedModePath,
        "elastnetmt.refined_cartesian_path@1": RefinedModePath,
        "elastnetmt.refined_mode_samples@1": RefinedModePath,
        "elastnetmt.refined_torsional_samples@1": RefinedModePath,
        "elastnetmt.refined_force_response_samples@1": RefinedModePath,
        "elastnetmt.guided_mode_path@1": GuidedModePath,
        "elastnetmt.guided_cartesian_path@1": GuidedModePath,
        "elastnetmt.umbrella_samples@1": UmbrellaSamples,
        "elastnetmt.umbrella_cartesian_samples@1": UmbrellaSamples,
        "elastnetmt.directional_response@1": DirectionalResponse,
        "elastnetmt.directional_force_fit@1": DirectionalForceFit,
        "elastnetmt.dynamic_domains@1": DynamicDomains,
        "elastnetmt.empirical_comparison@1": EmpiricalComparison,
        "elastnetmt.spring_law_comparison@1": SpringLawComparison,
        "elastnetmt.torsional_samples@1": TorsionalSamples,
    }
    with Path(path).open("rb") as stream:
        try:
            with np.load(stream, allow_pickle=False) as archive:
                metadata = archive["metadata"]
                if metadata.ndim or metadata.dtype.kind != "U":
                    invalid("path", "a scalar JSON metadata record")
                schema = json.loads(metadata.item())["schema"]
                reader = readers[schema]
        except (KeyError, TypeError, ValueError, BadZipFile):
            invalid("path", "a supported ElastNetMT result archive")
        stream.seek(0)
        return reader.load(stream)
