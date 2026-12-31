# ElastNetMT capability audit

**29 December 2026 · Linux x86_64 · Python 3.14.10**

ElastNetMT already supports building a network, solving it, perturbing it,
sampling structures and comparing mapped results. The largest delivery
gap is the new work on binding and mutations. The main scientific gap is
knowing when the network can distinguish the change under study, and when
the measured effect predicts an independent observation.

[Models](#model-inventory) · [Analyses](#analysis-and-sampling) ·
[Binding and mutations](#binding-mutations-and-site-access) ·
[Issues](#issue-review) · [Outstanding work](#outstanding-work) ·
[Checks](#checks-for-this-audit)

## Which source contains the feature?

| Source inspected | Top-level exports | Result readers | Cookbook notebooks |
| --- | ---: | ---: | ---: |
| [Development tag 0.3.1](https://git.uibcdf.org/MolI/elastnetmt/src/tag/0.3.1) at `cd0d983` | 119 | 30 | 1 |
| [Forgejo main](https://git.uibcdf.org/MolI/elastnetmt/commit/ef376ef07f1d6bdc6edf22191d323d86a8744622) and local HEAD at `ef376ef` | 120 | 30 | 1 |
| Local development tree at audit start | 144 | 38 | 16 |

Counts use unique names in [`__all__`](../elastnetmt/__init__.py),
distinct reader classes in [`load_result`](../elastnetmt/archives.py)
and `.ipynb` files in the user cookbook. There are 48 schema entries in
the local dispatcher. The 144 exports include 71 classes other than
exceptions, seven exception classes, 65 functions and one module.
Counting these as separate models would overstate the catalogue.

Four commits after the tag added `crystal_environment`, integrated MolSysMT
dynamics and optimizer history, preserved crystal mappings and switched
to the paired MolSysViewer `View` interface. See the [checkpoint](CHECKPOINT.md).
The local import still reports `0.3.1`. At entry, `git status --porcelain --untracked-files=all` showed 45 modified and 264 untracked files, including
12 untracked Python modules in `elastnetmt/`. A clean clone at the audited
commit lacks the 24 additional exports, the new strict convergence option
and 15 cookbook recipes. Preserve the source, tests, records and recipes
together before a receiving team tries to reproduce this work.

**Reading the assessment.** “Tested” means public code and an executable
control for the stated operation. “Bounded” means a specific representation,
provider, preparation or protocol limits the claim. A “pilot” is an example
or a developer study. “Proposed” marks work for which the audit found no
matching supported end-to-end operation. The tables describe `main` unless
marked **local**. The [test record](#checks-for-this-audit) distinguishes
new checks from prior evidence. Predictive accuracy and installed package
qualification require their own evidence.

## Model inventory

The [user catalogue](../docs/contents/user/models/catalogue.md) has eleven
entries. These include two core models, reductions, environmental variants
and specialized inputs. [`ElasticNetworkModel`](../elastnetmt/model/elastic_network_model.py)
owns nodes, contacts and weights. GNM and ANM inherit the common
[analysis methods](../elastnetmt/_private/network_analysis.py).

| Model or representation | What users can do | Maturity and boundary |
| --- | --- | --- |
| [GNM](../elastnetmt/model/gaussian_network_model.py) | Solve a weighted Laplacian, calculate scalar profiles and correlations, fit experimental B factors and choose a cutoff. | **Tested.** [Calibration](../tests/physical/test_gnm_calibration.py) and [degeneracy](../tests/physical/test_degenerate_networks.py) checks. Scalar amplitudes alone do not specify Cartesian directions. |
| [ANM](../elastnetmt/model/anisotropic_network_model.py) | Solve a Cartesian Hessian, project displacements, sample modes, calculate force response and directional fluctuations. | **Tested.** [Invariants](../tests/physical/test_network_invariants.py), [spectra](../tests/physical/test_spectral_contract.py) and independent [ProDy comparisons](modernization_plan.md#current-implementation-priority). Normalized results require a separately specified physical scale. |
| VSA and subsystem reduction | Keep the environment fixed or relax it by a Schur complement. Include environmental inertia with masses. Compare with the isolated graph. | **Tested.** [Sparse relaxation](../tests/physical/test_sparse_modes.py) has narrower support than dense reduction. A fixed environment already covers one form of tethering. |
| [RTB](../elastnetmt/variants.py) | Project ANM onto block translations and rotations and sample finite block motions. | **Tested, bounded.** Requires a valid partition. Check local motion against the full model before selecting block size. |
| Generalized ANM | Add harmonic distances, angles, torsions and curvature with `HarmonicTerm`. | **Tested, bounded.** Nonperiodic geometry and assigned peptide paths for backbone terms. |
| Tensorial network | Combine stretching, contact-angle bending and backbone twist. | **Tested.** [Energy and connectivity checks](../tests/physical/test_network_analysis.py). Parameters still need target-specific calibration. |
| Implicit membrane ANM | Apply an oriented anisotropic membrane model. | **Tested, bounded.** The membrane geometry and scaling are inputs. |
| Explicit environments, exGNM and exANM | Couple mapped surroundings, prepare or import a [membrane lattice](../elastnetmt/membrane.py), or include fixed crystal contacts. | **Tested, bounded.** Depends on placement and provider capabilities. The crystal helper is post-tag. |
| [Internal coordinates](../elastnetmt/torsion.py) | Project onto torsions, set a kinetic metric and sample finite rotations. | **Tested, bounded.** Acyclic axes, assigned covalent state and Cartesian spatial fit. Mass-weighted spatial fitting remains open. |
| [Prepared ENCoM](../elastnetmt/encom.py) | Assemble typed interactions from supplied directed areas or a prepared coefficient matrix. | **Bounded.** [Reference comparisons](scientific_development_plan.md#local-implementation-checkpoint) on 2VVO and 181L. Automatic contact areas await [TopoMT #157](https://git.uibcdf.org/MolI/topomt/issues/157). |
| [Hi-C GNM](../elastnetmt/chromatin.py) | Solve genomic bin graphs with coverage masks and optional Cooler import. | **Tested, bounded.** [Prior regional comparison](prody_apop_followup_plan.md#local-implementation-checkpoint). The direct graph ran here. The Cooler reader was skipped. |

**Interaction laws.** [Springs](../elastnetmt/springs.py) support uniform,
inverse-power, all-pairs parameter-free, sequence, secondary structure,
ED-ENM, typed radii, multiscale and user-defined weights. **Local**
`AtomicContactSpring` and `FootprintSpring` add atom-contact multiplicity
or presence and reinforcement of existing edges. [Heterogeneous fitting](../elastnetmt/heterogeneous.py)
has dense recovery controls. [Empirical comparisons](../elastnetmt/empirical.py)
can compare laws on matched inputs. Selecting one universal law remains
unsupported by the measurements.

**Numerical scope.** [Rust assembly and solver selection](performance_and_scalability.md)
support dense LAPACK or Faer and sparse low modes with residual and
cluster checks, shift-invert and Lanczos. [CPU and GPU routes](performance_optimization.md)
include optional NumPy, Numba and CuPy paths. GPU work concerns
diagonalization. No million-node capacity or generic speedup was established.
`AnisotropicNetworkModel(stiffness=...)` still [rejects non-null values](../elastnetmt/_private/arguments.py).
Use `thermal_covariance` or [`vibrational_modes`](../elastnetmt/vibrations.py)
with explicit physical inputs on supported models.

## Analysis and sampling

Use the [analysis workflows](../docs/contents/user/models/analysis_workflows.md)
for runnable entry points and [examples](examples.md) for the corresponding
tests and controls. The five [scientific deliveries](scientific_development_plan.md#local-implementation-checkpoint)
and nine [ProDy and APOP work items](prody_apop_followup_plan.md#local-implementation-checkpoint)
already have implementations. Their older planning sections should be
read alongside the dated evidence.

| Task | Implemented surface | Assessment |
| --- | --- | --- |
| Mechanics and response | Covariance, cross-correlations, relative and distance fluctuations, two pair-stiffness definitions, collectivity, hinge candidates, projection, force response, PRS, DFI and DCI. | **Tested.** Explicit axes, null modes, mode windows, partial mappings and undefined normalizations matter. The two stiffness definitions answer different questions. |
| Inverse forces | [Directional scans, target fits and balanced contact-force fits](../elastnetmt/directional.py). | **Tested.** A fitted linear response is conditional on the selected sites, basis and rank. Designing a mutation that realizes it remains proposed. |
| Empirical and family comparisons | [External covariance or ensemble PRS](../elastnetmt/covariance_response.py), empirical PCA comparisons, convergence, mode overlap, [family signatures](../elastnetmt/signatures.py), subfamilies, mapped PRS and [robustness](../elastnetmt/robustness.py). | **Tested.** Mapped comparisons require compatible preparation and support. Independent simulation replicates are still needed to promote a law. |
| Domains and communication | [Dynamic domains and mechanical bridging](../elastnetmt/domains.py), [first-passage and commute steps, GNM entropy transfer](../elastnetmt/communication.py). | **Tested, bounded.** Partition, graph, lag and dynamical assumptions are explicit. Graph steps have no automatic time calibration. |
| Residues and pockets | [ESSA and APOP-style scans](../elastnetmt/scans.py), [ESSA2 and rotamer preparation](../elastnetmt/rotamers.py), [pocket aggregation and ranking](../elastnetmt/pocket_ranking.py). | **Tested, bounded.** Supply pocket membership. Record the matching rule, weighting and optional hydrophobic term. Pocket detection and tracking belong to TopoMT. |
| Prescribed motion | [`traverse_modes`, `sample_modes` and `fit_mode_samples`](../elastnetmt/sampling.py), [force-driven samples](../elastnetmt/force_sampling.py), [scalar GNM fields](../elastnetmt/scalar_sampling.py), [adaptive ANM](../elastnetmt/dynamics.py). | **Tested.** One to three selected modes, signed mixtures, grids and seeded draws, reconstruction including cached interpolation and SciPy radial, one-way and bidirectional paths. A minimum-energy interpretation needs a separate test. |
| Refinement and biased sampling | [Restrained minimization](../elastnetmt/refinement.py), [moving restraint centers](../elastnetmt/guided_dynamics.py), [fixed umbrella windows](../elastnetmt/umbrella.py), [density-map ranking](../elastnetmt/density.py). | **Bounded.** MolSysMT and OpenMM handle atomistic mechanics. The [umbrella controls](anm_sampling_plan.md#local-implementation-of-fixed-umbrella-windows) support the data handoff. Molecular free energies need convergence, overlap and sampling diagnostics. |
| Generational sampling | `sample_conformations` with rebuilt networks, clustering, selection, optional refinement and short representative dynamics. | **Bounded.** [ClustENM and ClustENMD adaptations](../docs/contents/user/models/analysis_workflows.md#which-sampling-methods-should-i-cite) and ANMD comparisons have stage-specific evidence. A complete published-protocol equivalence claim would exceed that evidence. |
| Persistence, attribution and visualization | Versioned NPZ, [Ackredit](../elastnetmt/_ackredit.py), [Studio](elastnetmt_addon_plan.md#implementation-status) Model, Modes, Response, Sampling, Results, Compare and Figures. | **Tested, bounded.** Many analyses run in Python and open in Results. Keep method, adaptation, comparator and executed software distinct. Repeat visual and prepared-system checks on the current provider pair. |

Two sampling details affect reproducibility.

* `sample_conformations` with fixed coefficients chooses the sign of each
  local mode from its largest absolute component. Reuse the saved signed
  traversal basis or project actual displacements before comparing APIs.
  In the [187L receiving check](https://git.uibcdf.org/MolI/elastnetmt/issues/13)
  the first positive coefficient reproduced the **negative** 0.40 Å
  traversal endpoint for the saved mode 0. The appropriate comparison for
  a degenerate block uses its subspace. Record per-parent signs or a
  reproducible mapping in the handoff example.
* **Local** `require_convergence=True` stops before integration on an
  unconfirmed minimization. The default still permits continuation.
  [HP35](anm_sampling_plan.md#hp35-cutoff-diagnostics) had two early stops
  near a GBSA energy step at 1 nm. The all-pairs control changed the
  force model. A same-model bounded restart remains an experiment.

## Binding, mutations and site access

These are **local, reusable operations**. They can be exercised without
importing study scripts. In the [comparison design](integrated_research_plan.md#a-common-comparison),
A is an independent free receptor, B removes only the selected partner
from the bound graph and C includes it. C − B measures the fixed-geometry
mechanical effect. B − A also depends on structures and preparation.

| Operation | Present scope | Remaining question |
| --- | --- | --- |
| [`compare_partner_response`](../elastnetmt/partners.py) and [`compare_partner_effects`](../elastnetmt/partner_effects.py) | Matched PRS with and without a mobile partner, additional mobile components, and four-condition comparisons across variants. | Separate centering, mapping and geometry effects. Obtain an independent A and remote readout. |
| [`compare_partner_representations`](../elastnetmt/partner_representations.py) | Compare detailed and reduced partners with a local reinforcement model. Match interface weight or relaxed stiffness. | Test transfer of both parameters and spatial placement. A matching total can hide different local effects. |
| [`compare_contact_changes` and `perturb_contacts`](../elastnetmt/contact_changes.py) | Map gained, lost and reweighted contacts and replay defined network edits. | MolSysMT prepares a physical variant. A spring edit alone tests a mechanical hypothesis. |
| [`compare_partner_fluctuations`](../elastnetmt/partner_fluctuations.py) and [`compare_partner_mutation_cycle`](../elastnetmt/partner_mutation_cycle.py) | Compare pair motion on four graphs, or WT, both singles and the double in B and C on eight graphs. | Show whether each single change is visible in each sequence background. Preserve missing pairs and preparation differences. |
| [`decompose_mutation_cycle`](../elastnetmt/mutation_cycle_decomposition.py) and [`summarize_mutation_cycle_robustness`](../elastnetmt/mutation_cycle_robustness.py) | Separate spring, relaxation and inversion terms for full-mode GNM. Compare signs, zeros and coverage across settings. Measured ANM cycles can be summarized. | ANM decomposition needs a common rigid-motion treatment. Missing predictions can change the apparent sign range. Mechanical cycles cannot be interpreted as binding ΔΔG. |
| [`summarize_sampled_access`](../elastnetmt/access.py) | Count open, closed and unknown states on parent edges for one mapped site, view and probe. Preserve unresolved observations and report coverage bounds. | Join TopoMT results by structure, probe and identity. Retain alternative matches, splits, merges and exclusions. Sample fractions do not establish equilibrium populations or rates. |

**A concrete failure of sensitivity.** In the [PDZ3 record](validation/README.md#reversals-and-loss-of-sensitivity),
the prepared 5 Å binary GNM changed zero edge weights for H372A on both
WT and G330T. All 6,786 pair cycles vanished. Counting contacts on the
same support changed five weights in each background and produced 6,433
cycles outside the study tolerance. These pairs share a network. The
result motivates a sensitivity diagnostic and gives no independent
evidence that one law predicts biology better.

**Evidence across systems.** The [representation benchmark](binding_partner_effects_plan.md#evidence-for-a-methods-paper)
has calibration data for a small molecule in MBP, peptides in PDZ3,
both sides of the 1TCD interface and an antibody in 3PGF. Rankings vary
with the observable and load sites. The [amide pilots](integrated_research_plan.md#first-experimental-pilot)
include higher errors with explicit ligands and weak free-protein ANM
performance against simple baselines. Keep the negative results, reserve
independent families and report cost, coverage and effect size together.

## Issue review

The [internal Forgejo tracker](https://git.uibcdf.org/MolI/elastnetmt/issues)
returned **15 issues, 11 open and four closed**. All 37 issue comments
matched per-issue counts. Six other comments belonged to pull requests.
The [public GitHub inventory](https://github.com/uibcdf/elastnetmt/issues)
returned **nine issues, six open and three closed**, plus two excluded
pull requests. All nine correspond to [imported issues](ISSUE_TRACKING.md).
Count each request once. Tracker state below is the observed state on
29 December. Assessments in the last column are audit judgments.

| Forgejo | Public origin | Status and remaining work |
| --- | --- | --- |
| [#10](https://git.uibcdf.org/MolI/elastnetmt/issues/10) | Internal | **Open, substantially implemented.** All seven groups have code, from reduction and PRS to pocket scans and sampling. The [1TCD comparison](modernization_plan.md#fixed-1tcd-pockets-across-mechanical-contexts) covers A+B and both chains. Reconcile the unchecked list with evidence and separate the AlloMT interpretation. |
| [#12](https://git.uibcdf.org/MolI/elastnetmt/issues/12) | Internal | **Open, geometric milestone implemented.** Signed sampling, reconstruction, fitted coefficients, atom maps and reopened archives exist. Review the acceptance checklist separately from ongoing refinement and representative dynamics. |
| [#13](https://git.uibcdf.org/MolI/elastnetmt/issues/13) | Internal | **Open, pilot.** The [181L site export](anm_sampling_plan.md#181l-archive-site-projection-and-exclusion-pilot) covers four structures and 35 mapped atoms. The [mixtures](anm_sampling_plan.md#fitted-mixtures-and-held-out-crystal-structures) had zero exterior links at 1.4 Å for all 24 proposals. Record the null result, exclusions, sign convention and replay in one receiving example. The handoff can succeed even with a null observation. Keep the wider 181L screen deferred. |
| [#15](https://git.uibcdf.org/MolI/elastnetmt/issues/15) | Internal | **Open, partial.** The source stabilization has a tag. Further archive and convergence checks are local. A fresh full Linux run, isolated install, native artifact checks and provider validation remain. |
| [#18](https://git.uibcdf.org/MolI/elastnetmt/issues/18) | Internal | **Open, fix proposed in [PR 19](https://git.uibcdf.org/MolI/elastnetmt/pulls/19).** [Current configuration](../elastnetmt/_depdigest.py) still uses `conda_channel` in library entries. Verify the actual Ackredit and Cooler hints with `channel`. |
| [#3](https://git.uibcdf.org/MolI/elastnetmt/issues/3) | [#20](https://github.com/uibcdf/elastnetmt/issues/20) | **Open.** Credit capture and reopening exist. Reconcile synchronized guidance, supported Ackredit versions, completed operations and optional dependency behavior. |
| [#4](https://git.uibcdf.org/MolI/elastnetmt/issues/4) | [#28](https://github.com/uibcdf/elastnetmt/issues/28) | **Open.** [Cache tests](../tests/integration/test_addon_model_cache.py) exist. Qualify independent MolSysMT snapshots, edits, invariance and invalidation against a specified provider revision. |
| [#5](https://git.uibcdf.org/MolI/elastnetmt/issues/5) | [#31](https://github.com/uibcdf/elastnetmt/issues/31) | **Open.** Structure-specific torsion, peptide and Studio checks exist. Verify absent, ambiguous and known-empty states elsewhere. [MolSysMT #714](https://git.uibcdf.org/MolI/molsysmt/issues/714) is closed. Recheck batched torsion behavior before simplifying the consumer. |
| [#6](https://git.uibcdf.org/MolI/elastnetmt/issues/6) | [#32](https://github.com/uibcdf/elastnetmt/issues/32) | **Open.** Reconcile the latest suite guidance, support tools and Recorda review. [PR 16](https://git.uibcdf.org/MolI/elastnetmt/pulls/16), [PR 17](https://git.uibcdf.org/MolI/elastnetmt/pulls/17) and [PR 20](https://git.uibcdf.org/MolI/elastnetmt/pulls/20) were open at inspection. |
| [#1](https://git.uibcdf.org/MolI/elastnetmt/issues/1), [#2](https://git.uibcdf.org/MolI/elastnetmt/issues/2) | [#1](https://github.com/uibcdf/elastnetmt/issues/1), [#2](https://github.com/uibcdf/elastnetmt/issues/2) | **Open, historical.** Learning Projects, forks and branches. Review their continuing relevance separately from science. |
| [#7](https://git.uibcdf.org/MolI/elastnetmt/issues/7), [#8](https://git.uibcdf.org/MolI/elastnetmt/issues/8), [#9](https://git.uibcdf.org/MolI/elastnetmt/issues/9) | [#4](https://github.com/uibcdf/elastnetmt/issues/4), [#6](https://github.com/uibcdf/elastnetmt/issues/6), [#8](https://github.com/uibcdf/elastnetmt/issues/8) | **Closed.** Developer tools, first ENM class and docstrings. |
| [#14](https://git.uibcdf.org/MolI/elastnetmt/issues/14) | Internal | **Closed.** Optional SciPy radial reconstruction has [controls](anm_sampling_plan.md#optional-radial-reconstruction) and a Studio option. |

The [four proposal records](pending_proposals/README.md) and
[one defect record](pending_bugs/README.md) reference **historical GitHub
numbers** outside the nine issues returned. Retain the local evidence for
support-library review (#14), full CI and skipped-push recovery (#17),
native Conda delivery (#18), Python 3.11–3.14 and installed qualification
(#19), and Rust validation and distribution (#26). Their remote closure
status is unknown. For example, Forgejo issue 18 concerns installation
hints and Forgejo pull request 19 concerns their fix. Neither establishes
the delivery status of GitHub issues 18 or 19.

**Inventory limits.** Forgejo REST used `state=all` and `type=issues`
through the empty page, checked distinct numbers and server totals, and
read pull requests separately. After a 403 from the GitHub connector,
the public REST endpoint returned one page through MolSysSuite's
`acquire_inventory` validator. The public comment endpoints returned
four of ten reported comments for #20 and zero of one for #8, consistent
with the seven gaps at import. The issue lists cover the responses
available on this date. Other repositories were checked only for
selected linked requests. No tracker entries were changed.

## Outstanding work

These are recommended priorities from the [engineering roadmap](roadmap.md)
and [research plan](integrated_research_plan.md#start-here).

1. **Make the current tool reproducible.** Preserve a reviewed development
   revision with all new modules and notebooks. Test a clean checkout,
   the installed native package and compatible providers separately.
   Reconcile the open issues with their acceptance criteria. Exercise
   cache invalidation on molecular changes and measure time to first
   feedback in Studio. Retain the HP35 restart experiment with a fixed
   force model and total budget.
2. **Detect when a substitution is invisible to the network.** Compare
   WT → single A and single B → double, then the two corresponding
   contrasts for substitution B. Report site coverage, changed weights,
   operator changes and observable changes separately in the receptor
   and complex. Include exact zeros, cancellation and unresolved cases.
   Start with the analytical controls and PDZ3. Repeat on independent
   preparations before promoting a representation. Reuse the existing
   cycles and contact tables.
3. **Use the measurements already available from providers.** [MolSysMT
   #790](https://git.uibcdf.org/MolI/molsysmt/issues/790) reports experimental
   `structure.get_group_contacts` on main. The four small checks below
   agree with the local spring law. Verify threshold boundaries, overlapping
   populations, atom and group order, real complexes and supported provider
   versions before replacing the local reduction. Keep spring weighting in
   ElastNetMT. [#791–794](molecular_reuse_audit.md#open-measurements) still
   describe proposed distance statistics, peptide connectivity, virtual
   N–H directions and orientational order.
4. **Connect sampling to mapped observations.** [TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204)
   already demonstrates synthetic paired access. Use the public query on
   a mapped 3PGF sugar-site anchor, with and without occluding atoms on
   the same receptor. Then compare receptor-only views of independently
   sampled conditions. Retain probe, parent, mapping uncertainty and
   rejected proposals. The [branching chamber](validation/2026-12-26-p1.md#branching-chamber-results)
   passed at two probes. The [blind benchmark](cryptic_pocket_tracking_plan.md#blind-pocket-benchmark)
   remains open with [TopoMT #203](https://git.uibcdf.org/MolI/topomt/issues/203).
   Compare static, single-mode and mixed-mode results with fixed budgets.
5. **Test independent outcomes.** Include an interface without a cavity.
   Use the same mapped evidence for [BindingMT #101](https://git.uibcdf.org/MolI/bindingmt/issues/101)
   and [#102](https://git.uibcdf.org/MolI/bindingmt/issues/102), placement
   controls in [PeptideMT #20](https://git.uibcdf.org/MolI/peptidemt/issues/20)
   and remote measurements in [AlloMT #41](https://git.uibcdf.org/MolI/allomt/issues/41).
   AlloMT has paused further footprint redistribution for HiSiaP and SBD2
   pending discriminating evidence. Require justified weights and sampling
   for [LandscapeMT #3](https://git.uibcdf.org/MolI/landscapemt/issues/3).
   Keep receptor transport in [BindingMT #103](https://git.uibcdf.org/MolI/bindingmt/issues/103)
   and enrichment in [PharmacophoreMT #194](https://git.uibcdf.org/MolI/pharmacophoremt/issues/194).

### Models and tools still at study or proposal stage

| Origin | Existing starting point | Still to develop or qualify |
| --- | --- | --- |
| [Two-state motion](scientific_development_plan.md#local-reference-inputs-and-observations) | A [developer comparator](../devtools/pnm_reference.py) on 4AKE → 1AKE. | Additional transitions, geometric and convergence checks and a supported two-state path API. |
| [Sequence and structure laws](modernization_plan.md#sequence-and-secondary-structure-controls) | Peptide paths, DSSP-based springs and multiscale kernels. | The signed mGNM of Lezon and Bahar needs hydrogen-bond assignment and an operator stability check. Keep it distinct from multiscale GNM, also abbreviated mGNM. |
| [Ligand and site models](binding_partner_effects_plan.md#method-specific-evidence) | Mixed-node ANM, multiple resolutions and footprints on existing springs. | RESPEC, the published unified ANM (uANM) and the Guarnera–Berezovsky allosteric potential each need their own terms, observables and reference checks. A shared representation alone establishes no equivalence. |
| [Mutation and binding review](erman_mutation_binding_review.md) | Dynamic distance through `get_relative_fluctuations`, Schur reduction, contact counts and overdamped GNM entropy transfer. | Reconcile the published PDZ3 fourth-order peak and anchor convention. Separate nucleotide, ligand and variant controls in KRAS. Evaluate higher-order observables, weighted spanning-tree metrics and sequence/co-evolution GNM-TE as distinct extensions. |
| [Partner literature](binding_partner_effects_plan.md#method-specific-evidence) | Explicit partner and deletion comparisons, typed and custom weights. | Reproduce exact preparation and normalization before using the Erman or Kumar–Jernigan protocol name. Benchmark interaction-specific chemical springs, binding entropy and resistance claims independently. |
| [External factors](environmental_and_external_factors.md) | `respond_to_force`, implicit and explicit membranes, fixed surroundings and thermal scaling. | General tethering, electric-field coupling, calibrated force-dependent responses and pH- or temperature-dependent spring laws. |
| [Inverse design](inverse_dynamic_design.md) | Linear force fitting, local perturbations, harmonic derivatives and spring fitting. | Target-specific eigenpair sensitivity, connectivity optimization and validated site or binder suggestions. |
| [Longer-term ideas](future_plans.md) and [scaling](roadmap.md#phase-4-scaling--advanced-biology) | Family comparisons, rotamer scans, ensembles, density ranking, sequence weights and `get_collectivity`. | SAXS/FRET-constrained ensembles, dynamic pharmacophore tolerances, assembly prediction, standard ML descriptors and binder exporters, QM/ENM, live manipulation and larger certified solver benchmarks. |

Several early API names describe tasks that already have other entry
points. Use `get_collectivity`, `respond_to_force`, `ImplicitMembraneANM`
and the molecular systems carried by sampled results before proposing
aliases. Evaluate `add_ligand` only if MolSysMT assembly, explicit node
selection and current comparison tools leave a recurring user need.

## Checks for this audit

The local import resolved all 144 exports without duplicates. Tests ran
serially with one numerical thread, the existing `_rust.abi3.so`,
MolSysMT checkout `950998d1e` and MolSysViewer checkout `a35d909f`.
No package was built or published. The last [full source and installed
record](CHECKPOINT.md) predates the audited tree. The earlier [527 selected
passes and 23 executed notebooks](validation/README.md#robustness-validation-scope)
overlap with this review and are excluded from the audit totals.

### MolSysMT contact comparison

Using the three-group fixture and model helper in
[`test_atomic_contacts.py`](../tests/physical/test_atomic_contacts.py),
call `msm.structure.get_group_contacts` on the original system with
`selection=model.spring_parameters["contributing_atom_indices"]`, one
structure index, a 4.1 Å threshold and `include_atom_pairs=True`. Retain
group-pair counts in the order (0,1), (0,2), (1,2), filling absent pairs
with zero for this fully mapped example.

| Structure index | Periodic | Counts | Total contributors |
| ---: | --- | --- | ---: |
| 0 | No | 2, 0, 3 | 5 |
| 1 | No | 1, 0, 3 | 4 |
| 0 | Yes | 2, 2, 3 | 7 |
| 1 | Yes | 1, 3, 3 | 7 |

Counts matched the weighted network and half the symmetric weight sum.
Positive counts matched binary edges. Differences of atom-pair offsets
matched each count. The tiny networks emitted expected low-degree warnings.
This check covered one population with group order equal to node order.
[`AtomicContactSpring`](../elastnetmt/springs.py) still uses the neighbor
list and an internal group reduction.

### Focused tests

**748 distinct selected cases passed across the completed runs.**
One additional case, the optional Cooler reader, was skipped because
Cooler was unavailable. Count the MembraneMT and Studio retries only
once each. These results do not qualify a full suite or a distribution.

| Selection | Result in the development tree | Pytest time |
| --- | --- | ---: |
| Core, spectra, variants, interaction laws, domains, families, ESSA2, ProDy follow-up | 203 passed, two optional providers skipped | 62.21 s |
| MembraneMT recipe from sibling source | One of the two skipped cases passed | 5.12 s |
| Convergence, sampled access, partner effects, contacts, cycles, PRS and molecular reuse | 347 passed | 32.95 s |
| Mode sampling | 63 passed | 122.33 s |
| Network analysis, excluding the three sparse 181L cases selected below | 61 passed | 88.80 s |
| Remaining sparse 181L cases | 3 passed | 132.41 s |
| 181L site pilot, providers, Studio, cache, example catalogue and PDZ3 robustness | 69 passed, one Studio timeout in the sandbox | 112.69 s |
| Isolated Studio source-change test outside the sandbox | Passed with the original five-second limit | 6.01 s |

A combined selection and the unsplit network module each reached the
audit's initial 155 CPU-second limit. Both ended with exit 137. The
disjoint blocks above cover every selector from those attempts. The
three sparse cases had a 240 CPU-second allowance. The longest was
the [181L ESSA comparison](../tests/physical/test_network_analysis.py)
at 104.42 s including the dense comparator. These timings include the
specific local native extension and serve only to reproduce this audit.

The [Studio source-change test](../tests/integration/test_addon_studio.py)
also timed out in isolation in the sandbox. An independent `asyncio`
control scheduled a worker callback after 40 ms. The sandbox denied
a socket-pair send with `EPERM` and the callback arrived at the next
timer wakeup at 401 ms. Outside it, the send succeeded and the callback
arrived at 41 ms. The original test then verified the rejection of the
obsolete result and clearance of the pending job. This agrees with the
[previous diagnosis](prody_apop_followup_plan.md#stabilization-and-allomt-receiving-check-2026-12-03).

The integration run reported five region overlap warnings and three
bioassembly identifier collisions. The first block emitted a NumPy
deprecation warning. The isolated sandbox retry also logged an unrelated
OpenCASTp add-on import warning for the old `MolSysView` name. The 181L
site and exclusion checks used BindingMT `69d88cc5` and PharmacophoreMT
`7f9907e`. The native ElastNetMT extension had SHA-256
`0af3a8168f86540a06598e55db39ca2360256bee46c46f4c4cb2293f000cf449`.

These commands identify the final selections. Use the
[development environment](README.md#installation-for-development) and
run the blocks separately. The MembraneMT check adds the sibling source
at `605a7d5` to the path for one process.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export RAYON_NUM_THREADS=1 NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python -m pytest --receptor=llm \
  tests/smoke/test_gnm_basics.py tests/physical/test_network_invariants.py \
  tests/physical/test_gnm_calibration.py tests/physical/test_matrix_kernels.py \
  tests/physical/test_native_matrix_kernels.py tests/physical/test_degenerate_networks.py \
  tests/physical/test_spectral_contract.py tests/physical/test_sparse_modes.py \
  tests/physical/test_interaction_laws.py tests/physical/test_prody_followup.py \
  tests/physical/test_torsional_modes.py tests/physical/test_contact_weights.py \
  tests/physical/test_directional_response.py tests/physical/test_dynamic_domains.py \
  tests/physical/test_empirical_dynamics.py tests/physical/test_family_dynamics.py \
  tests/integration/test_essa2_preparation.py
PYTHONPATH="$PWD/../membranemt/src${PYTHONPATH:+:$PYTHONPATH}" \
  python -m pytest --receptor=llm \
  tests/physical/test_prody_followup.py::test_membranemt_recipe_rebuilds_the_archived_environment

python -m pytest --receptor=llm \
  tests/physical/test_representative_convergence.py tests/physical/test_sampled_access.py \
  tests/physical/test_contact_changes.py tests/physical/test_atomic_contacts.py \
  tests/physical/test_footprint_spring.py tests/physical/test_partner_effects.py \
  tests/physical/test_partner_fluctuations.py tests/physical/test_partner_mutation_cycle.py \
  tests/physical/test_partner_representations.py tests/physical/test_partner_response.py \
  tests/physical/test_mutation_cycle_decomposition.py \
  tests/physical/test_mutation_cycle_robustness.py tests/physical/test_prs_robustness.py \
  tests/physical/test_molecular_reuse.py

python -m pytest --receptor=llm tests/physical/test_mode_sampling.py
python -m pytest --receptor=llm tests/physical/test_network_analysis.py -k 'not (sparse and 181l)'
python -m pytest --receptor=llm tests/physical/test_network_analysis.py -k 'sparse and 181l'
python -m pytest --receptor=llm \
  tests/integration/test_181l_site_pilot.py tests/integration/test_provider_contract.py \
  tests/integration/test_addon_model_cache.py tests/integration/test_addon_studio.py \
  tests/documentation/test_example_catalogue.py devtools/tests/test_pdz3_cycle_robustness.py
```

The Studio retry used the same command and original timeout in both
environments.

```bash
python -m pytest --receptor=llm \
  tests/integration/test_addon_studio.py::test_studio_discards_worker_completion_after_source_change
```
