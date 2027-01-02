# ElastNetMT Roadmap

Start with the [development checkpoint](CHECKPOINT.md) for the source
revision, environment, commands and [validation records](validation/README.md).

## Priorities toward 0.4.0

The development line after the `0.3.1` source tag includes MolSysMT
dynamics and optimizer history, crystal copy provenance and the
MolSysViewer `View` migration. Work currently targets Linux and Python 3.14.
The [31 December review](validation/2026-12-31-development-cycle.md),
[second cycle](validation/2026-12-31-mobility-followup.md),
[third cycle](validation/2026-12-31-representation.md),
[fourth cycle](validation/2026-12-31-transfer.md) and
[fifth cycle](validation/2027-01-01-assembly-and-refinement.md) connect
the milestones with implementation evidence and open questions. The
[checkpoint priorities](CHECKPOINT.md#where-to-resume) account for the
later archive, pocket access and FKBP reconstruction cycles.

1. **Verify ClustENMD convergence decisions.** Preserve the [short 181L replay](anm_sampling_plan.md#two-generations-with-dynamics-on-the-selected-representatives),
   the [HP35 seed comparison](anm_sampling_plan.md#hp35-convergence-and-seed-sensitivity)
   and the [cutoff controls](anm_sampling_plan.md#hp35-cutoff-diagnostics).
   The [opt-in stop](anm_sampling_plan.md#require-convergence-before-integration)
   and Studio generation table are implemented. Bounded restarts at 1 nm
   left both gradients above tolerance. The [three matched replicas](validation/2026-12-31-mobility-followup.md#9-hp35-initialization)
   retain differences across protocols. [Equal elapsed time](validation/2026-12-31-representation.md#9-match-hp35-elapsed-time)
   narrowed the differences for two seeds. Keep the defaults and evaluate
   independent proposals at times fixed before heating.
2. **Protect the provider interfaces.** Keep crystal mappings and minimizer
   reports intact across saved results. Preserve the [MolSysMT group
   contact controls](molecular_reuse_audit.md#group-contact-receipt) on
   provider updates. Check the demo and figure export
   when changing the [viewer pair](pending_proposals/adopt_required_python_314.md#view-integration-2026-12-25).
3. **Preserve the [2175c0a Linux checks](validation/2027-01-01-fkbp-reconstruction-cycle.md#linux-qualification)**
   on each new candidate. Verify the OpenFF Toolkit dependencies when
   qualifying a fresh environment with the
   [current Forgejo inputs](../devtools/requirements/forgejo_py314.txt).
   Track source and installed results separately under
   [ElastNetMT #15](https://git.uibcdf.org/MolI/elastnetmt/issues/15).
   Other platforms, interpreter versions and package publication remain
   future distribution work.

## Research priorities across MolSysSuite

The [weighted spanning-tree model](validation/README.md#weighted-spanning-trees-on-29-december-2026)
now measures GNM contact inclusion, tree entropy and path probabilities.
[Bounded searches and mapped comparisons](validation/README.md#bounded-path-searches-on-29-december-2026)
cover F47G in 1VII and two receptor regions with and without a peptide
in 1ATP. Preserve both the probability outside the search and any
unmapped routes. Use the [matched controls](validation/2026-12-31-mobility-followup.md#3-matched-mbp-reporters)
for site separation and contact degree. Test an independent functional
reporter in AlloMT.
For atomistic ligands, qualify [RESPEC and uANM](binding_partner_effects_plan.md#residue-specific-and-unified-networks)
against their respective experimental and numerical observables.
The [3UUO comparison](validation/2026-12-31-representation.md#5-transfer-between-3uuo-copies)
provides a baseline for alternate laws. The [three-target transfer](validation/2026-12-31-transfer.md#3-transfer-across-families)
favored inverse degree on two targets and the spectrum on one. The
[assembly and cutoff study](validation/2027-01-01-assembly-and-refinement.md)
reversed the uniform Cα ordering in 1STP, found cutoff sensitivity
at Fab-site A165 and recovered the Phe→Thr edit on one PDZ3 template.
The reciprocal Thr→Phe preparation still needs a different geometric
treatment. Preserve the 1HCK localization miss and confirm the
physical wall through [TopoMT #154](https://git.uibcdf.org/MolI/topomt/issues/154).
Prioritize additional independent observations before extending the
crystallographic findings to functional or equilibrium quantities.
The [nine-complex deletion panel](validation/2026-12-31-ligand-panel.md)
finds raw increases in five complexes. Recentring on the same receptor
removes them in every case. The [origin decomposition](validation/2026-12-31-ligand-origin-terms.json)
isolates the role of the covariance with the receptor mean.
The [PDZ3 profiles](erman_mutation_binding_review.md#two-readings-of-figure-4)
retain two published triad choices. Recover the original figure data
before attributing a difference to a change in mechanism.
The [1ATP and 3AKE controls](validation/README.md#mixed-resolution-atomic-distance-springs-on-30-december-2026)
establish a common mixed-resolution baseline with a specified
exponential distance kernel.
The [configurational work calculation](validation/README.md#configurational-work-after-site-restraints-on-30-december-2026)
adds the site restraints and local mode intensities of Guarnera and
Berezovsky. The 1ATP replay recovered the sign and exposed sensitivity
to the site definition and mode window. Matching the published value
needs the original site list and normal-mode setup.

The development API now [compares receptor responses with and without
one partner](../docs/contents/user/models/analysis_workflows.md#remove-one-partner-at-fixed-geometry)
while keeping other components mobile. It also [compares that effect
across receptor variants](../docs/contents/user/models/analysis_workflows.md#compare-partner-effects-across-receptor-variants)
on common source–receiver pairs. [Partner representations](integrated_research_plan.md#comparing-partner-representations)
now share a deletion control and can match total interface weight or
[effective stiffness](validation/README.md#effective-stiffness-on-28-december-2026).
[Local perturbations](integrated_research_plan.md#local-changes-and-substitutions)
track gains, losses and changes in weight across variants.
The [partner fluctuation comparison](integrated_research_plan.md#partner-effects-on-relative-motion)
keeps these changes alongside the four measurements on receptor pairs.
The [mutation cycle](integrated_research_plan.md#double-substitution-cycles)
now covers two substitutions and the [GNM stiffness checks](validation/README.md#mutation-cycle-decomposition-on-29-december-2026)
before and after relaxation. The [robustness comparison](validation/README.md#mutation-cycle-robustness-on-29-december-2026)
keeps missing predictions separate from measured zeros. [Edit visibility
and Cartesian cycles](validation/2026-12-31-development-cycle.md#3-mutation-visibility-and-cartesian-cycles)
now identify insensitive contact laws and allow an ANM decomposition on
shared geometry. The [backbone comparison](validation/2026-12-31-mobility-followup.md#6-preparation-sensitivity-of-single-edits)
preserves each failed preparation. Obtain a second complete independent
quartet before interpreting sign stability. The [workflow inventory](integrated_research_plan.md#reusable-workflows)
tracks which calculations still live in individual studies.

The [research priorities](integrated_research_plan.md#start-here) run
alongside release work. Keep the [P0 controls](integrated_research_plan.md#p0-common-controls)
and reserve independent families. The [P1 calibration record](validation/2026-12-26-p1.md)
covers PDZ3 and the branching DFND chamber. The [peptide comparison](validation/2026-12-27-pdz3-resolution.md)
adds matched-stiffness and common-edge controls. [1TCD-R1](validation/2026-12-27-1tcd-interface.md)
applies these to both sides of an interface. [3PGF-R1](validation/2026-12-27-3pgf-antibody.md)
tests the antibody response at both sugar occupancies and transfers
weights from 1TCD. The [paired MBP controls](validation/2026-12-31-development-cycle.md#7-paired-access)
cover straight rays. [TopoMT captures](validation/2026-12-31-mobility-followup.md#7-deposited-3pgf-access)
confirm deposited access. Transformed structures remain open. The P3
[remote and projection controls](validation/2026-12-31-development-cycle.md#8-remote-observations)
need an independent intervention and justified weights for physical inference.
Before enlarging the [blind panel](validation/2026-12-31-development-cycle.md#10-blind-localization),
keep [point access separate from localization](validation/2026-12-31-mobility-followup.md#8-blind-detector-calibration)
and qualify both on independent biological controls. The [P4 amide
order pilot](validation/2026-12-27-amide-order.md) found a higher error
with explicit ligands. [Repeating the comparison](validation/2026-12-27-amide-repeatability.md)
preserved that result across structures of both primary families.
The [free-protein pilot](validation/2026-12-27-amide-free.md) found
higher ANM error and weaker site ordering in all four primary families.
[Changing the reference axes](validation/2026-12-27-amide-orientation.md)
reduced the FCCH error. The primary mean still favours inverse degree.
[Local rotations](validation/2026-12-27-amide-direction.md) followed
deposited N–H directions better on average than a fixed vector.
[Linearization](validation/2026-12-27-amide-linear.md) increased
mean error at full displacement, especially at chain ends.
[Signed ANM samples](validation/2026-12-27-amide-modal.md) gave a
small mean gap at 0.25 Å RMS but a 50° gap at one internal site.
[Local inspection priorities](validation/2026-12-27-amide-screen.md)
recovered most large gaps, with many checks below the threshold.
[Mixed modes](validation/2026-12-28-amide-mixtures.md) showed why
equal inspection counts can take different times. The [fit timing
question](integrated_research_plan.md#cost-of-local-checks) stays in
the research track. Keep ligand weights fixed.

## Implementation history

The [modernization plan](modernization_plan.md) defines the local acceptance
criteria for the Rust core, ENM methods and the 1TCD workflow. Its
[November baseline](modernization_plan.md#combined-development-checkpoint-2026-11-29)
records the earlier AlloMT handoff.

The [scientific development plan](scientific_development_plan.md) records
local implementations of directional response, dynamic domains, empirical
comparison, interaction laws and internal-coordinate sampling. Its
[December 2026 checkpoint](scientific_development_plan.md#local-implementation-checkpoint)
records the local controls and open provider work.

The [ProDy and APOP implementation checkpoint](prody_apop_followup_plan.md#local-implementation-checkpoint)
records all nine accepted deliveries, including automatic membrane lattices
and the mechanical bridging reference replay.

## Modernization review of 2026-10-10

The following milestones describe the October review. Consult the
[open reports](pending_proposals/README.md) for outstanding qualification.

1. **Establish a measured baseline.** Inspect current suite policy, exact CI
   jobs and scientific assertions. The baseline is structurally conformant,
   but four Python 3.11/3.12 cells fail in LinDelInt's automatic fallback.
   TcTIM reference inputs must come from installed local data in tests.
2. **Repair core numerical and value contracts.** Stabilize GNM calibration,
   plot and cutoff state (#21); preserve application unit policy; activate
   ArgDigest value contracts and lazy DepDigest engine boundaries (#14).
   Protect symmetry, zero modes, rotation/translation invariance and physical
   trajectory amplitude. PR #22 at f3e6456 passed the eight-cell source matrix,
   viewer contract, suite policy and distribution governance, and was merged
   into main as 83293db on 2026-10-10. Report #21 is resolved and archived.
3. **Qualify the consuming routes.** Use one published Pytest Receptor pin in
   full scientific CI and independent governance, exercise Numba parity with
   Numba installed, and inspect all eight source cells plus viewer contract.
   Track the vectorized interpolation default as a consumer workaround for
   lindelint#8, rather than claiming the provider automatic route is repaired.
4. **Complete scientific edge-case contracts.** Specify disconnected or
   underconstrained networks, duplicate/empty selections, absent or constant
   experimental B factors, and unavailable physical stiffness. Add mechanism
   tests and convergence/performance measurements before expanding solvers.
   The correction for #23 implements node/spectrum/profile contracts, explicit
   failures, candidate filtering and state preservation. It is integrated;
   report #23 is resolved and archived. Complete hosted qualification is
   recorded in PR #22. Performance and larger solver work remain separate
   follow-up work.
5. **Refresh the complete documentation and add-on review.** The core GNM/ANM
   examples, API navigation, public NumPy docstrings and offline executable
   tutorials now pass a strict forced-execution Sphinx build and 130 local
   tests (#8/#25). Report #25 is resolved and archived. Remaining work includes
   deployed documentation (#13) and viewer/export contract review.
6. **Qualify installed delivery.** Resolve compatible public sibling routes,
   commit a real release plan, qualify the exact candidate bytes outside the
   checkout across Python 3.11–3.14 on Linux/macOS arm64, and verify public
   installation before advertising support (#18/#19). Source CI alone does
   not complete this milestone.

## Rust performance evaluation (#26)

The first serial PyO3 construction prototype passed 108 fresh-process
comparisons on Linux/Python 3.14. On the measured 497-node ANM, NumPy
`eigh` dominated the warm solve. The [integrated Rust crate](../rust/README.md)
provides matrix construction and optional dense and sparse solvers.
The default dense path uses Rust construction and NumPy LAPACK.

The ABI3 Conda recipe passed declaration review against the example plan.
The [local wheel replay](validation/README.md#source-tag-031-on-12-december-2026)
covers the recorded Linux build. Hosted qualification and native Conda
delivery remain open. Noarch publication is suspended under #18 and
MolSysSuite #113.
See [the measured proposal](pending_proposals/rust_enm_kernels.md)
and [the reproducible samples](benchmarks/rust_enm_2026_10_10.md).

## Phase 1: Structural Foundations & Suite Alignment
*Status: IMPLEMENTED IN PART; qualification and contract review remain open.*

- [x] **Inheritance Refactoring:** `ElasticNetworkModel` base class unifies `GNM` and `ANM`.
- [x] **Contact Map Centralization:** Moved to `_private/contacts.py` with unit-aware normalization.
- [x] **Suite Integration:** 
    - ArgDigest value registry and optional-engine DepDigest boundaries.
    - Integrated `lindelint` for full-atom trajectory generation.
- [x] **SMonitor Diagnostics:** Deep instrumentation for network integrity and spectral health.
- [x] **Tiered Testing:** Basic `smoke`, `physical` and `integration` tests implemented.
- [ ] **Complete Qualification:** All required source and installed routes reviewed.

## Phase 2: Performance & Physics Refinement
*Status: IN PROGRESS*

- [x] **Hessian Vectorization:** Implemented Level 1 (NumPy) and Level 2 (Numba).
- [x] **GPU Acceleration:** Level 3 (CuPy) implemented for spectral decomposition.
- [ ] **Lazy Evaluation Engine:** Refine dormant state triggers (Mostly done in Phase 1).
- [x] **B-Factor Engine:** Separate raw predictions and fitted scale; protect repeated fitting and final cutoff state (#21).

## Phase 3: Drug Discovery & Pocket Dynamics

Use the [research sequence and completion criteria](integrated_research_plan.md#start-here)
for these studies. The historical phase numbers refer to the broader roadmap.

- [ ] Verify the [common controls](integrated_research_plan.md#p0-common-controls) and record the comparison, uncertainty and decision rule for each study.
- [ ] Run the [representation benchmark](binding_partner_effects_plan.md#representation-benchmark) across ligands, peptides, interfaces, antibody fragments and mutations. Compare experimental error, cost and coverage before recommending a model. Evaluate the proposed `model.add_ligand()` convenience operation against explicit MolSysMT assembly and node selection.
- [ ] Verify [sampling and reconstruction](integrated_research_plan.md#2-sampling-and-reconstruction) with matched budgets and retained convergence evidence.
- [ ] Track [pockets and interface geometry](integrated_research_plan.md#3-cryptic-pockets-and-interfaces) with TopoMT and BindingMT. Include an interface without a pocket.
- [ ] Test [remote responses and state estimates](integrated_research_plan.md#4-allostery-and-conformational-landscapes) with AlloMT and LandscapeMT on appropriate inputs.
- [ ] Evaluate [blind site recovery and functional predictions](integrated_research_plan.md#5-independent-evaluation) on held-out families.

Longer-term applications include the following.

- [ ] **Dynamic Pharmacophores:** Define tolerance ellipsoids for pharmacophoric points based on local flexibility.
- [ ] **AI-Binder Ensembles:** Create standard exporters for conformational ensembles compatible with BindCraft and RFdiffusion.

## Phase 4: Scaling & Advanced Biology
*Focus: Supramolecular Scale and AI-Readiness.*

- [x] Implement sparse low-mode solves with [shift-invert and Lanczos](../rust/README.md#kernel-contract).
- [ ] Measure memory, runtime and certified mode counts on larger systems.
- [ ] Extend the [two-state controls](scientific_development_plan.md#local-implementation-checkpoint) to additional transitions.
- [ ] **Elastic Descriptors:** Build the featurization engine to extract "mechanical fingerprints" for ML models.
- [ ] **Quaternary Assembly:** Develop mechanical complementarity metrics for predicting protein-protein association.

## Cross-Cutting Track: MolSysViewer Add-on
*Status: IN PROGRESS*

- [x] **Add-on Skeleton:** `molsysviewer_elastnetmt` exists in-tree and is discoverable by MolSysViewer.
- [x] **Viewer Runtime:** Cached runtime for ENM state, overlays, and parameters is implemented.
- [x] **Overlay Adapters:** Contact links, normal mode vectors, and anisotropy ellipsoids are rendered through MolSysViewer shape primitives.
- [x] **Recipe Metadata:** Runtime snapshots and export helpers capture the parameters used by the original overlay workflows.
- [x] **Studio Foundations:** Local 181L verification covers the display title, bound results, HTML delivery and separation from scientific archives.
- [x] **Interactive Analysis:** Model spectra and perturbation response are available in the Studio interface with mapped selections.
- [x] **Ensembles and Comparison:** Signed mode mixtures, independent result views, mapped comparisons and portable handoff are implemented.
- [x] Use the paired `molsysviewer.View` form in the demo and figure export.
- [ ] **Advanced Qualification:** Evaluate prepared atomistic cases and end-to-end downstream consumers on the current local stack.

See [ElastNetMT Add-on Plan](elastnetmt_addon_plan.md) for the execution order and scope boundaries.

## Future Horizons
- **Mechanopharmacology:** Force-responsive drug design.
- **Environment-Aware ENM:** Temperature and pH-dependent elasticity.
- **QM/ENM Hybrids:** Quantum-level precision for ligand pockets.
- **Haptic Dynamics:** Real-time interactive manipulation in MolSysViewer.
