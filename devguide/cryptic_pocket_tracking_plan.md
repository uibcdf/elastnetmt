# Tracking candidate cryptic pockets across molecular structures

**Research plan · 26 December 2026**

[Integrated research plan](integrated_research_plan.md#3-cryptic-pockets-and-interfaces) ·
[Sampling and reconstruction](anm_sampling_plan.md#applications-with-molsyssuite) ·
[Effects of binding partners](binding_partner_effects_plan.md) ·
[ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)

Can we find a site that is inaccessible in the starting receptor, identify
the same region when access changes, and explain which motions accompany
the change? Use **TopoMT DFND** as the first detector throughout. OpenCASTp
is an optional independent comparison. The [synthetic replay](validation/2026-12-26-p1.md#branching-chamber-results)
has passed on two probes. The 181L molecular screen remains deferred.

## What counts as evidence

| Question | Minimum evidence | Result to report |
| --- | --- | --- |
| Did we generate a plausible opening? | Mapped receptor, fixed probe and an independently specified local access test | Candidate structures, gate geometry, provenance and exclusions |
| Is it the same site? | Mapped walls and aligned local support, with split and merge history | Supported matches, alternatives and unresolved observations |
| Did we recover a cryptic site? | A qualified closed reference and a held-out ligand-supported site revealed after ranking | Recovery at a frozen rank and localization error per target |
| How often is it open? | Samples representative of a declared distribution, with justified weights where needed | Population, support, unresolved mass and uncertainty |
| How fast does it change? | Continuous physical segments, time calibration, adequate transitions and validated dynamics | Time-dependent estimates only within their validated regime |
| Does a partner affect function? | Matched conditions, a prespecified remote reporter and independent evidence | [AlloMT comparison](https://git.uibcdf.org/MolI/allomt/issues/41) with its limits |

An opening is a change in accessibility of a mapped region at a fixed
probe. A large buried void can stay inaccessible. An open depression can
lose its pocket classification as the mouth widens. Keep the observation
of local access separate from the feature name and the total volume of a
connected component. A transient opening alone leaves ligand binding,
affinity and allosteric function unresolved.

## First replay

Run [the chamber experiment](../devtools/branching_pocket.py) or reopen
the [saved DFND observations](validation/2026-12-26-branching-pocket.json)
with the [recorded commands](validation/README.md#first-p1-controls-on-26-december-2026).
The detector sees the whole geometry. Rank candidate openings from
TopoMT's matches before comparing them with the known chamber wall.

Use a synthetic chamber with a known throat, a remote decoy and a fixed
probe. Set the throat widths independently of the detector. Keep an open
and a closed control safely away from the threshold. Exercise a near-tie
separately. Use the parent pattern already reproduced in the
[181L selection control](anm_sampling_plan.md#short-dynamics-of-cluster-representatives).
The following access calls are **test inputs**, independent of 181L.
First test the counting logic with these labels. Then withhold the labels,
chamber location and opening schedule from DFND and the ranker. Compare
their frozen output to the same truth table. Include an always accessible
site and a permanently sealed site alongside the decoy.

| structure_index | Parent | Chamber | Expected use |
| ---: | ---: | --- | --- |
| 0 | −1 | Closed | Starting reference, excluded from proposal counts |
| 1 | 0 | Open | First opening on this branch |
| 2 | 0 | Closed | Alternative from the same parent |
| 3 | 2 | Open with two mouths | One hit for this site |
| 4 | 1 | Closed | Resolved closure on this branch |

1. Recover the four edges and two hits in four measured proposals. Exchange
   siblings and remap all parent indices. Require identical evidence after
   mapping back. Generation and file order supply no elapsed time.
2. Force the analysis of structure 2 to fail. Recover two hits in three
   measured proposals and one unknown. An independent site match can
   identify structure 3 as open. Both 0 → 2 and 2 → 3 remain unknown.
3. Repeat after rigid transformation and atom reordering. Split one
   component, merge it with a neighbour and supply an ambiguous match.
   Preserve the alternatives without double counting. Repeat at a second
   probe and keep the comparisons separate.
4. Add a removable obstacle and a joint cleft. Check receptor-only and
   full-assembly views at identical receptor coordinates under
   [TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204).
5. Reopen the saved structures, settings, assignments and citations in a
   fresh process. Reproduce counts, exclusion reasons, parent edges and the
   mapping to each source. Freeze tolerances before comparing the geometry.

## Coverage and missing observations

[summarize_sampled_access](../elastnetmt/access.py) computes these counts
and bounds for one sampled tree. Supply `samples.parents` and a mapping of
structure indices to states. Evaluate correspondence on each parent edge
with TopoMT first. Use `unresolved_edges` for unreliable links between
individually interpretable structures. The denominator covers the supplied
tree. Use `samples.proposal_history` to count evaluated proposals excluded
from the tree. Unsaved structures have no measured site state.

Choose the cohort before detection. For example, use all generated
proposals for a geometric comparison or all selected representatives for
a refinement comparison. The initial reference stays outside both.
Preserve one row per requested proposal with a stable run and proposal
identifier. Link parent, generation, cluster, selection, refinement and
measurement status, even when the proposal never becomes a saved
structure. Record which stage failed and why.

Use [compare_sampled_access](../elastnetmt/access.py) for two views of
the same lineage. The [worked example](../docs/contents/user/cookbook/pocket_access.ipynb)
retains an unknown partner in a pair. The [3PGF replay](validation/2026-12-31-development-cycle.md#7-paired-access)
keeps ring, probe, view and stage separate. The analysis consumes matched
observations. TopoMT determines geometric correspondence between sites.
The [deposited check](validation/2026-12-31-mobility-followup.md#7-deposited-3pgf-access)
identifies one shared opening for two ring points in each capture.
Compare views by the transferred points. Local feature numbers cannot
establish a match across captures.

For a fixed site, view, probe and cohort, let O, Z and U be the counts of
open, closed and unknown observations. Let N = O + Z + U. Report all three
counts, coverage `(O + Z)/N`, conditional open fraction `O/(O + Z)`
and bounds `[O/N, (O + U)/N]`. Leave a fraction undefined if its
denominator is zero. An entirely unresolved nonempty cohort has bounds
[0, 1]. These are bounds on missing outcomes, separate from sampling
uncertainty.

| Branch control | O | Z | U | Coverage | Conditional open fraction | Bounds for all four |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| Complete | 2 | 2 | 0 | 4/4 | 2/4 | [1/2, 1/2] |
| Structure 2 failed | 2 | 1 | 1 | 3/4 | 2/3 | [1/2, 3/4] |

The failure alone raises the conditional fraction. For C minus B, subtract
the upper bound for B from the lower for C to obtain the lower bound.
The upper bound is the upper for C minus the lower for B. The second row
minus the first gives [0, 1/4]. This comparison cannot establish an
increase. For paired views also report the paired transitions and which
member of each pair is missing.

Keep successful openings per requested proposal and per compute budget as
separate efficiency measures. An ungenerated proposal has no geometry.
A discarded or unmeasured structure within the declared cohort remains
unknown. For persistence after refinement, start with the structures
confirmed open before refinement and report retained, lost and unresolved
openings separately. Show convergence and exclusions by condition. If the
archive omits discarded proposals, restrict conclusions to the recorded
cohort and state which yields cannot be calculated.

Repeat independent runs. Resample entire runs or paired seed blocks,
preserving branches, shared parents and matched views. Counts from a single
tree describe that tree. For physical trajectories preserve independent
replicas and correlated blocks. Do not pool probes, siblings or mouths
as independent replicates.

## From sample to tracked observation

**ElastNetMT** supplies modes, signed mixtures, amplitudes, reconstruction
and sampling provenance. Start with the reference, symmetric single-mode
displacements and a small signed mixture grid. Compare generational
sampling and relaxed representatives at matched proposal and compute
budgets with independent seeds. Record both requested and realized motion.
Preserve structures before and after relaxation to test whether an apparent
opening survives. Track side-chain and local loop geometry explicitly.
A global mode basis can miss local rearrangements
([CryptoSite](https://pmc.ncbi.nlm.nih.gov/articles/PMC4794384/)).

The existing `SampledConformations` archive preserves `atom_indices`,
`structure_indices`, `parents`, `generations`, seed, parameters and
attribution. Keep the source structure and chemical state. Record each
proposal's fate in `proposal_history`, including the parent and generation,
draw, scaled coefficients, cluster assignment when evaluated, selection,
and node RMS before and after any proposal refinement. Older archives may
lack this history. The [MBP replay](validation/2026-12-26-mbp.md) saves
selected structures before and after a separate elastic relaxation.
Intermediate and discarded coordinates remain unavailable in the general
ensemble archive. Preserve convergence reports for physical refinements. Report
unconfirmed outcomes separately and exclude them from the primary
converged subset. Geometric controls have no minimization test.
[ElastNetMT #12](https://git.uibcdf.org/MolI/elastnetmt/issues/12) ·
[Convergence policy](anm_sampling_plan.md#require-convergence-before-integration)

**MolSysMT** owns molecular assembly, extraction, alignment, selections,
coordinate access and atom correspondence. Freeze assembly copies, chemical
state, alignment anchors, radii, probe, periodic treatment and units. Require
an explicit map when ordering or composition changes. Reject unsupported
comparisons and record missing coverage.

**TopoMT** owns per-structure detection, feature identity and geometric
observations. Its DFND `match_results` supports pairwise support or lining
overlap. `assign_tracks` follows an ordered list. Test correspondence on
each parent edge for branching ensembles, against a common reference for
unordered experiments and within each continuous segment for trajectories.
An ordered modal path has a path coordinate. Only a trajectory with known
physical timing supplies time. For a newly discovered site retain its first
support and check the earlier structures retrospectively. Lack of an
earlier detection by itself leaves the closed state unverified.
[TopoMT #154](https://git.uibcdf.org/MolI/topomt/issues/154) ·
[Comparing pocket breathing #155](https://git.uibcdf.org/MolI/topomt/issues/155)

The following information should survive the handoff. These are study
requirements, with no shared serialization format implied.

| Record | Information to retain |
| --- | --- |
| Source | System, condition, assembly copy, structure_index, atom map, preparation, partner view, method and software versions |
| Sampling | Proposal, parent, generation, seed, mode basis, refinement and status, or replica, segment, time and weight provenance where applicable |
| Site | Site and component IDs, mapped lining and local anchor, correspondence evidence, competing matches and split or merge edges |
| Measurement | Probe and radii, local volume, mouth area, limiting clearance, exterior access, units, uncertainty and supporting atoms |
| Decision | Open, closed or unknown with reason, feature presence, eligibility and comparison rule. Preserve failed, missing, ambiguous and threshold-sensitive cases |

Keep one statistical observation per structure, site, view and probe. Keep
multiple mouths as child measurements. Count requested, generated, selected,
measured, interpretable and open structures separately. Classify a verified
absence according to the prespecified site criterion. A missing feature ID
or failed call cannot establish closure.

## Discovery and calibration

The [sealed two-family pilot](validation/2026-12-31-development-cycle.md#10-blind-localization)
failed the lining criterion on both ligand-deleted holo controls.
Keep the frozen rankings. Use separate calibration positives and
negatives to qualify the detector before extending the blind panel.
The [independent chamber controls](validation/2026-12-31-mobility-followup.md#8-blind-detector-calibration)
identified a neighboring candidate near a blocked target. Report
localization and access to a specified point separately. Qualify both
on independent biological controls before selecting a new threshold.
The [benzene controls](validation/2026-12-31-representation.md#6-test-known-sites-at-fixed-geometry)
gave a rank-two hit after deleting benzene in both 181L and 1L83.
Retention occluded the center in each structure. Both belong to one
family. Use [separate observations](../docs/contents/user/models/analysis_workflows.md#measure-access-along-branches-of-a-sampled-ensemble)
for the ranked site, probe margin and a mapped path. The latter remains
unknown in all four views. In the [ATP control](validation/2026-12-31-transfer.md#8-separate-ranking-and-access-for-atp)
the first three candidates missed the site after deletion, while a
straight ray and the shared-face query both showed access. Retention
excluded the probe center. Preserve 1HCK as a calibration family.
Compare the ranked candidate and mapped global feature on the same
atoms and probe. A failed ray search alone cannot exclude a curved path.

1. **Known site.** The [181L calibration](anm_sampling_plan.md#experimental-calibration-of-the-181l-cavity)
   uses the benzene site. In the [probe check](anm_sampling_plan.md#fitted-mixtures-and-held-out-crystal-structures),
   one of three open complexes has an exterior link at 1.4 Å. At 1.0 Å
   all three and the intermediate 7LOF have a link. A single exterior
   link therefore cannot define the experimental state. Retain clearance,
   local lining and gate geometry even when the link disagrees. When that study resumes,
   keep 1.4 Å primary, 1.0 Å as sensitivity, and the existing (3, 13)
   mixture at 0.40 Å with 1.20 Å as an amplitude control. Compare helix F
   and local side chains before and after relaxation.
2. **Blind search.** Split calibration and evaluation by protein family.
   Withhold holo coordinates, ligand positions and site labels from
   preparation, mode selection, sampling, ranking and threshold choices.
   Search the entire receptor. Freeze the ranked, deduplicated sites before
   scoring against independently mapped holo contacts and local geometry.
   Check other apo structures for constitutively accessible sites.
   [TopoMT #203](https://git.uibcdf.org/MolI/topomt/issues/203) ·
   [PocketMiner apo/holo study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9977097/)
3. **Comparison.** Include static apo, a matched-budget alternative ensemble,
   and accessible and sealed controls. Predeclare rank, overlap, distance
   and probe tolerances. Report per-target localization, top-k recovery,
   reproducibility across seeds, excluded coverage and cost. Count false
   positives only on independently labelled negatives. Separate failure
   to sample, recognize and rank. Test the incremental value of ESSA or
   APOP scores against geometry alone. Retain null and adverse results.

### Blind pocket benchmark

**Proposed pilot settings.** These choices make the first comparison
testable. Check feasibility on calibration data and freeze them in a
[comparison record](templates/research_comparison.md) before scoring.
The panel and thresholds have not yet been qualified.

1. **Set aside targets.** Consider the linked PocketMiner apo/holo pairs
   as a candidate pool. Group homologues, alternate structures and related
   constructs before splitting by family. Exclude inspected families from
   evaluation. Register one index site per target, additional apo evidence,
   assembly, mapping quality and independent closure labels with the
   evaluator. Use constitutively exposed and sealed sites as negative
   controls for cryptic opening. An exposed site can still be localized.
   Withhold the holo files, contacts and site labels from the analysis.
2. **Compare like with like.** Run the same DFND settings on the static apo
   structure, a signed single-mode ensemble and a mixed-mode ensemble
   matched to the single-mode budget and receptor RMS range. Record costs
   for all three. Freeze a geometry-only ranking and the deduplication
   rule on calibration data. Compare rescoring with ESSA or APOP on the
   same candidates separately from changing the sampling strategy.
3. **Score localization.** Save the ranked, deduplicated candidates with
   their representative structures before opening the evaluation labels.
   In the pilot, a hit requires a top-three site whose spatial support
   centroid lies within 5 Å of the aligned ligand heavy-atom centroid
   and whose mapped lining has Jaccard overlap of at least 0.30 with
   receptor residues within 4.5 Å of a ligand heavy atom. Use a common
   residue map and a fixed alignment. Count each target once.
   A completed search returning no sites is a miss. Missing maps and
   failed searches stay unresolved.
4. **Score access separately.** A static method can localize a closed
   site. A claim of cryptic opening also needs independent closure in apo
   and a supported change of local access at the same probe in a mapped
   candidate. Report both outcomes and opening survival after refinement.
   Keep unmatched regions unlabelled unless a negative is established.
5. **Explain failure.** After scoring, check whether any proposal reached
   the reference region with suitable gate geometry, whether the detector
   recognized it and whether the ranker retained it. Preserve the original
   score. Use these diagnostics for a future panel.

For the proposed primary test, compare mixed modes with signed single
modes on top-three localization. Use the [paired evaluation rule](integrated_research_plan.md#paired-evaluation-rule)
with a proposed practical gain of five percentage points. Report the
static baseline, access endpoint, coverage, false positives on controls and cost
alongside the primary result. A localization gain alone cannot establish
an improvement in opening recovery.

## Populations, time and allostery

[LandscapeMT #3](https://git.uibcdf.org/MolI/landscapemt/issues/3) owns
a receiving example under [LandscapeMT #1](https://git.uibcdf.org/MolI/landscapemt/issues/1).
Treat ENM hits as **coverage of the sampling design**. Short independent
relaxations, cluster sizes and frequencies of selected parents give no
equilibrium weights. For a separately justified ensemble, carry the target,
temperature, `source_indices`, `weights` and `weight_source` into
`basin_populations` or a continuous `free_energy_profile`. Preserve gaps
and estimate uncertainty by independent replicate or suitable blocks.

A closed weight of 3 and an open weight of 1 give an open fraction of 1/4
and a basin difference F(open) − F(closed) of kT ln(3). Adding an unresolved
weight of 2 leaves the conditional fraction at 1/4. Without further
assumptions, the overall open fraction lies between 1/6 and 3/6.

Keep the motion of the receptor separate from probe transport on a fixed
geometry. Future studies cover [ordered passage](https://git.uibcdf.org/MolI/topomt/issues/187),
[projection onto supplied molecular states](https://git.uibcdf.org/MolI/topomt/issues/192)
and [adaptive sampling](https://git.uibcdf.org/MolI/topomt/issues/193).
For two sites, preserve paired coverage, check common hinge motion and
replicate dependence, and compare access with volume. AlloMT can join
same-structure site and route evidence through `compare_ensemble_site_availability`.
Test the functional interpretation against independent measurements.

## Method names and scientific credit

Use the published names for the papers. Reserve exact implementation names
for a documented reproduction of the complete published protocol. Until
then identify the executed ElastNetMT operation and each adaptation.

| Reference | Evidence required before claiming reproduction |
| --- | --- |
| [Kurkcuoglu, Bahar and Doruker, ClustENM (2016)](https://doi.org/10.1021/acs.jctc.6b00319) | Reproduce preparation, the mode combinations and scaling, clustering, representative choice, energy minimization of the selected structures and rebuilding of each generation. Minimizing every proposal before clustering changes the algorithm. |
| [Kaynak et al., ClustENMD (2021)](https://doi.org/10.1093/bioinformatics/btab496) | Reproduce stochastic deformations, clustering, selected-structure preparation, short MD and propagation of the endpoints. Pin the implementation and compare initialization, stopping and seeds. |

The [current replay](anm_sampling_plan.md#short-dynamics-of-cluster-representatives)
compares selected stages. The pinned ProDy heating procedure and direct
thermal initialization in ElastNetMT differ. Compare proposal sets, cluster
partitions, parentage, minimization outcomes, energy and motion under
matched initialization. Use repeated seeds and prespecified tolerances for
stochastic stages. Report the scope and remaining discrepancies.

Follow the [Ackredit guide](../ACKREDIT_GUIDE.md) for each operation.
Identify the scientific source, adaptations, reference implementation and
executed software independently. A selection rule alone cannot establish
that MD ran. Capture actual ANM or GNM, interpolation, relaxation, detection,
ranking and statistical methods in the branches that use them. Keep detached
references and versions on saved results, with or without Ackredit installed.
Reopening a result must preserve the original credit without recording a
new calculation. Apply the same rule to [partner models](binding_partner_effects_plan.md#method-specific-evidence).

New `sample_conformations` results store these roles in `attribution["uses"]`.
The [geometric sampling checks](../tests/physical/test_mode_sampling.py)
cover the ProDy selection rule, a single proposal and archive replay. The
[physical checks](../tests/physical/test_representative_convergence.py)
distinguish minimization before clustering from representative dynamics.
