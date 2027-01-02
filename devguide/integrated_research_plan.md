# Integrated research plan for mutations, binding and cryptic pockets

**ElastNetMT · Revision 7 · 1 January 2027**

How do mutations and binding alter receptor motion, pocket access and
interfaces? Which changes help explain an independently measured response?
A study can start from a known contact, a domain motion or a search over
the whole receptor. An interface or allosteric response can be studied
even when there is no cavity.

The [representation benchmark](binding_partner_effects_plan.md#representation-benchmark)
asks how much molecular detail each prediction requires. In P1 and P2
compare mechanical effects on the same mapped system. In P3 specify
which measurement can test each prediction. In P4 score every option
against independent observations, including the most detailed model.

This plan sets the order of the scientific work. The linked studies hold
the protocols and the [validation records](validation/README.md) hold the
measurements. The [0.4.0 engineering priorities](roadmap.md#priorities-toward-040)
and [HP35 experiment](CHECKPOINT.md#hp35-restart-result) continue separately.
The [31 December report](validation/2026-12-31-development-cycle.md)
summarizes the ten milestones and lists replay commands.
The [fourth cycle](validation/2026-12-31-transfer.md) records cross-family
transfer, interface derivatives, peptide chemistry, a point reached by a
probe despite a localization miss and pre-refinement proposal tracking.
The [fifth cycle](validation/2027-01-01-assembly-and-refinement.md)
tests assembly and cutoff sensitivity, verifies the deposited 3PGF probe
observations and reports a structural control from independent crystals.
The [181L screen](modernization_plan.md#current-implementation-priority)
remains deferred.

## Start here

Start from the [operation a user needs](#reusable-workflows). The
calibration systems below supply controls for that operation. Keep
the scientific comparison and the delivery of a usable tool separate
when reviewing progress.

Apply the P0 controls to the two P1 studies independently. Priorities
P0–P4 indicate when to do the work. Sections 1–5 describe the scientific
questions.

| Priority | Work and current evidence | Decision before advancing |
| --- | --- | --- |
| P0 | [Common controls](#p0-common-controls). The 1TCD and PDZ3 reference calculations are available. | Replay the analytical examples, agree on what counts as a sample and record the primary comparison before inspecting new results. |
| P1 | [PDZ3 variants and peptides](#1-mutations-and-binding-partners). The [resolution study](validation/2026-12-27-pdz3-resolution.md) crosses five peptide models with four variants. [Two preparations](validation/2026-12-31-representation.md#8-repeat-pdz3-edits-on-a-second-backbone) retain the direction of count-based responses. | Separate peptide identity from receptor geometry. Report the reinforced edges and both cycles. |
| P1 | [Synthetic pocket tracking](#3-cryptic-pockets-and-interfaces). [DFND recovered both openings](validation/2026-12-26-p1.md#branching-chamber-results) at two probes. | Preserve the mapped parent edges, occlusion and unresolved observations when moving to sampled structures. |
| P2 | [Sampling](#2-sampling-and-reconstruction) and the [MBP demonstration](#first-joint-demonstration). The [ligand](validation/2026-12-27-ligand-resolution.md), [interface](validation/2026-12-27-1tcd-interface.md) and [antibody](validation/2026-12-27-3pgf-antibody.md) comparisons use matched effective stiffness. | Check chemical preparation. Track the global route at the sugar site through [TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204). |
| P3 | [AlloMT and LandscapeMT](#4-allostery-and-conformational-landscapes). The [MBP controls](validation/2026-12-31-development-cycle.md#8-remote-observations) compare mechanical and geometric projections and preserve unresolved analytic weight. | Find an intervention that tests a route and independently sampled data with justified weights. |
| P4 | [Independent evaluation](#5-independent-evaluation). The [NH-R1](validation/2026-12-27-amide-order.md) loss persisted in [NH-R2](validation/2026-12-27-amide-repeatability.md). [NH-R3](validation/2026-12-27-amide-free.md) failed both free-state endpoints. [NH-R4](validation/2026-12-27-amide-orientation.md) through [NH-R7](validation/2026-12-27-amide-modal.md) tested reference axes, local directions, linearization and mode amplitudes. [NH-R8](validation/2026-12-27-amide-screen.md) and [NH-R9](validation/2026-12-28-amide-mixtures.md) tested local checks on single modes and mixtures. | [Account for fit calls](#cost-of-local-checks). Keep the baselines and unused families. |

Prepare the family split and reserve evaluation labels during P0. P4 is
when the labels become available for scoring. Each study can progress
when its own prerequisites hold. A negative scientific result is useful.
A failed numerical control requires diagnosis before interpreting its output.

## Reusable workflows

An ElastNetMT user should be able to bring a molecular system and
selections, obtain a mapped mechanical result and reuse it in another
analysis without importing `devtools` or editing a study script. Start
with the [existing public operations](../docs/contents/user/models/analysis_workflows.md).
Extend the library where the user would otherwise have to reconstruct
a scientific calculation or its correspondence rules.

| User task | Available in the development tree | What is still specific to a study |
| --- | --- | --- |
| Transfer a crystal B-factor calibration and inspect changes in frequency | [Predict unmeasured profiles, compare paired errors and vary crossing springs](../docs/contents/user/models/analysis_workflows.md#compare-measured-b-factors-and-frequency-shifts) with per-site derivatives on both sides. | The [tetramer and cutoff controls](validation/2027-01-01-assembly-and-refinement.md) show where assembly context changes the prediction and where A165 depends on the cutoff. The magnitude of the loop contrast still needs external validation on more crystals. |
| Test whether a localized site admits a probe | [Localization and access](../docs/contents/user/models/analysis_workflows.md#measure-access-along-branches-of-a-sampled-ensemble) keep the joint rank criterion, point clearance and path state separate. | The [ATP control](validation/2026-12-31-transfer.md#8-separate-ranking-and-access-for-atp) proves access geometrically after deletion. Compare candidate and global site mappings before testing more blind families. |
| Compare the same receptor with and without a partner | [Partner response](../docs/contents/user/models/analysis_workflows.md#remove-one-partner-at-fixed-geometry) removes just the selected nodes. [Subsystem response](../docs/contents/user/models/analysis_workflows.md#compare-a-subsystem-in-three-mechanical-contexts) also gives a statically relaxed control. [Paired PRS](../docs/contents/user/models/analysis_workflows.md#find-robust-receiver-changes-across-configurations) summarizes changes across settings. | Choosing structures, poses, alternative preparations and independent free-state controls. |
| Compare partner resolution | [Partner representations](../docs/contents/user/models/analysis_workflows.md#compare-partner-representations) compares two mobile models and a local reinforcement with one deletion control, at prepared weights, equal interface weight or equal effective stiffness. | Choosing observables, transferring a calibrated weight without the full partner and testing predictive accuracy. |
| Compare the partner effect across receptor variants | [Partner effects](../docs/contents/user/models/analysis_workflows.md#compare-partner-effects-across-receptor-variants) uses two saved or in-memory responses, original atom maps and finite observations shared across four conditions. | Reviewing the molecular correspondence and separating preparation, geometry and sequence effects. |
| Identify local contact changes and measure motion elsewhere | [Contact changes and perturbations](../docs/contents/user/models/analysis_workflows.md#compare-contact-changes-and-local-perturbations) separates edge gains, losses and changed weights on mapped atoms, then replays edits at fixed geometry. | Choosing the substitution, side-chain preparation, comparable weight scales and independent reporter pairs. |
| Measure how a variant changes a partner's effect on a receptor pair | [Partner fluctuations](../docs/contents/user/models/analysis_workflows.md#compare-partner-effects-on-pair-fluctuations) retains four graphs, contact changes in B and C, signed effects and common support. | Selecting reporter sites independently and testing alternate preparations. |
| Measure how binding changes mobility at a site | [GNM and ANM mobility](../docs/contents/user/models/analysis_workflows.md#compare-fluctuation-origins-and-anchored-sites) distinguish receptor and complex origins. [Match controls](../docs/contents/user/models/analysis_workflows.md#match-controls-before-comparing-profiles) by site distance and degree. | Identifying the original preparation and plotted scale of each literature comparison. |
| Compare third and fourth sites across variants | [Anchored scans](../docs/contents/user/models/analysis_workflows.md#compare-anchored-scans) join original atom axes and rank shared sites with a fixed anchor. | Selection of independent functional reporters and resolution of the [PDZ3 figure readings](validation/2026-12-31-mobility-followup.md#5-mapped-scans-across-pdz3-variants). |
| Test the additivity of two substitutions | The [mutation cycle](../docs/contents/user/models/analysis_workflows.md#measure-a-double-substitution-cycle) measures the eight graphs. The [GNM and Cartesian ANM decomposition](../docs/contents/user/models/analysis_workflows.md#separate-the-sources-of-a-mutation-cycle) tests additivity of springs, effective receptor stiffness and fluctuations. | Assessing sensitivity to preparation, contact law and common sites, then evaluating the response against independent data. |
| Compare cycles across model settings | [Mutation cycle robustness](../docs/contents/user/models/analysis_workflows.md#check-mutation-cycles-across-model-settings) preserves eight measurements per pair, mapped sites and the support of each prediction. [Mutation sensitivity](#double-substitution-cycles) checks each edit in both backgrounds. | Choosing comparable scales and separating model sensitivity from uncertainty across independent structures. |
| Sample motions and inspect local changes | [Mode sampling](../docs/contents/user/models/analysis_workflows.md#traverse-or-sample-selected-modes) retains structures, coefficients and atom maps. [Local tracking](../docs/contents/user/models/analysis_workflows.md#follow-retained-motion-through-refinement) pairs the original and final bond, contact and projection measurements with the saved parent. | Choice of projection and fit anchors, convergence evidence, NH-R9 inspection quotas and fit timings. The 5° threshold and 5% budget are pilot settings. |
| Associate motion with access to a site | [Site scoring](../docs/contents/user/models/analysis_workflows.md#compare-pocket-scores-from-essa-essa2-and-apop) and [access summaries](../docs/contents/user/models/analysis_workflows.md#measure-access-along-branches-of-a-sampled-ensemble) consume supplied regions or matched states. Paired comparisons report persistence, missing observations and bounds. | Matching TopoMT observations to sampled structures by site, probe, view and structure identity. |

### First reusable comparison

Use [`compare_partner_response`](../elastnetmt/partners.py) for the
[fixed-geometry contrast C − B](#a-common-comparison) on a prepared
nonperiodic GNM or central-spring ANM. The [1ATP recipe](../docs/contents/user/cookbook/partner_response.ipynb)
removes the peptide while ATP and two ions remain mobile. The result
keeps both PRS matrices, receptor and partner identities, the mode
windows and the method credits. Its receiver means use only finite
non-self pairs shared by B and C. An independent structure is needed
for A. The [controls](validation/README.md#partner-response-on-28-december-2026)
include a shift of the rigid-motion reference with unchanged internal
fluctuations.

Use [`compare_partner_effects`](../elastnetmt/partner_effects.py) for
`D(variant) − D(reference)`. It maps the two axes independently, checks
the model settings and computes the contrast per pair before averaging.
Only finite non-self pairs shared by all four conditions contribute.
The [1TCD recipe](../docs/contents/user/cookbook/partner_effects.ipynb)
shows why an unmatched source can change an estimate even at a mapped
receiver. The [controls](validation/README.md#partner-effects-on-28-december-2026)
test identity, reversed roles, weighted graphs and missing observations.
For a mutation study, review the atom correspondence and partner identity
before interpreting the sign. Repeat the control on a fixed graph.

### Comparing partner representations

Use [`compare_partner_representations`](../elastnetmt/partner_representations.py)
to compare one prepared complex with a reduced mobile partner and a
local reinforcement. The deletion removes all partner nodes. The local
control by default adds the original total interface weight to existing receptor
contacts in the selected site. Other components stay mobile. Compare
the reduced partner first with prepared weights and then with equal
total receptor–partner weight. Record the actual contacts and shared
sources at every receiver. The [1ATP recipe](../docs/contents/user/cookbook/partner_representations.ipynb)
and [controls](validation/README.md#partner-representations-on-28-december-2026)
illustrate how equal weight can leave different coverage.

For the third arm of the [representation benchmark](binding_partner_effects_plan.md#representation-benchmark),
use [effective stiffness matching](../docs/contents/user/models/analysis_workflows.md#match-effective-stiffness-after-relaxation).
Relax all non-receptor nodes in each graph. Keep other components mobile
in both the detailed and deletion models. The [1ATP control](validation/README.md#effective-stiffness-on-28-december-2026)
checks the fit and evaluates the receptor response separately. Keep
the prepared and nominal comparisons alongside this result.
For variant studies, compare like representations across the two
preparations and report local edge gains and losses separately.

### Local changes and substitutions

Use [`compare_contact_changes`](../elastnetmt/contact_changes.py) on the
two complete prepared graphs. Retain incomplete correspondence as its own
category. On the reference geometry use `perturb_contacts` to apply just
the lost edges, the changed surviving weights or the entire comparable
change. Keep the signed difference in pairwise relative fluctuations.
Changing the set of reporters leaves the model and edge counts intact.

The [villin example](../docs/contents/user/cookbook/contact_changes.ipynb)
and [1VII measurements](validation/README.md#local-contact-changes-on-28-december-2026)
verify an unchanged Cα graph and an exact replay of the heavy-atom
count changes on the same backbone. An ANM can respond to altered
spring directions even with identical scalar weights. Capture any
difference between the prepared variant and replay, including changes
in geometry and unmatched nodes.

### Partner effects on relative motion

[`compare_partner_fluctuations`](../elastnetmt/partner_fluctuations.py)
measures R in B and C on each native graph. It keeps both sets of
contact changes, both partner effects and their signed difference on
mapped receptor pairs. All other components stay mobile. ANM fits out
the infinitesimal rigid motion of the mapped receptor, independently
of the reporters. Use the [PRS comparison](#first-reusable-comparison)
for directed responses. Keep each observable in its own units.

The [1ATP example](../docs/contents/user/cookbook/partner_fluctuations.ipynb)
holds the retained geometry fixed. The [independent checks](validation/README.md#partner-pair-fluctuations-on-28-december-2026)
cover a zero positional control, a nonzero contrast with the same
spring changes in B and C, and an ANM partner that follows the receptor
without constraining it.

### Double substitution cycles

[`compare_partner_mutation_cycle`](../elastnetmt/partner_mutation_cycle.py)
uses the reference, each single and the double in B and C. Three
direct atom maps preserve each variant's measurements. Restrict the
cycle and ANM rigid-motion fit to common support. The [numerical controls](validation/README.md#partner-mutation-cycles-on-29-december-2026)
check exchange of the singles, the identity Δ²D = Δ²C − Δ²B, zero
interaction in a series network and a nonzero cycle under additive
stiffness. The [1ATP recipe](../docs/contents/user/cookbook/partner_mutation_cycle.ipynb)
checks each spring. The [PDZ3 replay](validation/2026-12-29-pdz3-mutation-cycle.json)
verifies reporter coverage and the original 16 measurements.

[`decompose_mutation_cycle`](../elastnetmt/mutation_cycle_decomposition.py)
tests those three steps on a shared receptor with all positive modes.
For Cartesian ANM supply the original reference model. All mapped
coordinates must agree exactly across the four complexes. The
[five-node controls](../docs/contents/user/cookbook/mutation_cycle_decomposition.ipynb)
isolate each term. The [molecular checks](validation/README.md#mutation-cycle-decomposition-on-29-december-2026)
show when only two terms can be separated. Keep negative predicted
springs and incomplete correspondence visible. In particular, an
unavailable term gives no evidence for a zero contribution.

[`summarize_mutation_cycle_robustness`](../elastnetmt/mutation_cycle_robustness.py)
compares the same reporter pairs across preparations and contact laws.
Use the [coverage example](../docs/contents/user/cookbook/mutation_cycle_robustness.ipynb)
to compare contributions on common support. Inspect the range of the
observed cycle before excluding settings without predictions. Keep
deposited and prepared panels distinct. A parameter sweep alone does
not measure sampling uncertainty.

The [PDZ3 sensitivity study](validation/README.md#mutation-cycle-robustness-on-29-december-2026)
found a measured zero at all pairs when one substitution stopped changing
the binary graph. Apply `summarize_mutation_sensitivity` to the cycle
or its decomposition. Compare each single with the reference and the
double with the opposite single. The [PDZ3 replay](validation/2026-12-31-development-cycle.md#3-mutation-visibility-and-cartesian-cycles)
distinguishes unchanged graphs from a cancellation of nonzero reporter
responses. Keep incomplete correspondence distinct from equality.
The [Cartesian controls](../tests/physical/test_mutation_sensitivity.py)
test rotations, atom permutations, negative weights and the direct
pseudoinverse. Use independent backbone and side-chain preparations
before interpreting the PDZ3 results as sequence effects. Interpret
functional cycles with independent measurements in AlloMT.

## P0 common controls

Use one [comparison record](templates/research_comparison.md) per question.
Choose the primary measurement and its scale before comparing variants.
Check the [reference arithmetic](validation/README.md#research-controls-on-26-december-2026)
and then verify the relevant operations with actual study inputs.

| What could mimic a signal? | Control and expected result |
| --- | --- |
| Node labels, order or coordinate frame | Relabel a site without changing the network, reorder atoms and rotate the structure. Recover invariant scalar observables after mapping back. Rotate vector responses with the structure. |
| Choice of origin or boundary condition | Recover the [single-contact and bridge results](binding_partner_effects_plan.md#first-numerical-control). Compare receptor-centred covariances and distinguish mobile, clamped and absent partners. |
| Nonlinear response to additive stiffness | Recover the [independent spring controls](binding_partner_effects_plan.md#additive-stiffness-control). A nonzero variance contrast can occur with exactly additive stiffness. |
| Forced normalization of motion | [Double all spring constants](anm_sampling_plan.md#matched-motion-and-matched-load). At a fixed load the displacement halves. A normalized displacement keeps its direction. |
| Missing or repeated observations | [Remove one closed observation](cryptic_pocket_tracking_plan.md#coverage-and-missing-observations). Coverage falls and the conditional open fraction rises while the number of detected openings stays fixed. Two mouths still count once. |

For each molecular contrast, vary preparation, node resolution, cutoff,
interface strength and mode window one at a time, then test a prespecified
combination of the most influential choices. Use the same mapped cases.
Report the range, sign reversals and changes in site rank. Keep this
model sensitivity separate from uncertainty across independent samples.
If a plausible setting reverses a conclusion, report it as conditional
and identify the setting.

### First two calibration records

| Decision | PDZ3 with T-2F | Branching pocket |
| --- | --- | --- |
| Input | [Four deposited variants](erman_mutation_binding_review.md#pdz3-panel), reference node sets and hashes from the [PDZ3 record](validation/2026-12-26-pdz3-partners.json) | [Five structures](cryptic_pocket_tracking_plan.md#first-replay) with prescribed parents and known access. Exclude structure zero from counts. |
| First outcome | B, C and the change in the R(330,372) cycle in reduced units. Replay the exponential GNM before changing the contact law. | Site identity and the open, closed and unknown counts with one observation per proposal at each probe. |
| Check | Match the stored unrounded pair responses within absolute 10⁻⁸. A label change alone must preserve the result. Record both node sets. | Recover four edges, two openings and one closure event on branch 1 → 4. When structure 2 is missing, both incident transitions are unknown. |
| What stays open | One prepared backbone gives an exploratory result. Additional preparations and independent measurements are needed. | Move from synthetic support to molecular assemblies and test access after relaxation. Keep the family benchmark independent. |

These are deterministic calibration cases. Neither the four variants
nor the sibling structures supply independent biological replicates.

## What each library receives

ElastNetMT supplies elastic networks, modes, perturbation responses,
mapped displacements and sampled structures with their history. Each
consumer owns its interpretation. The following are proposed uses under
[ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10) and
[#12](https://git.uibcdf.org/MolI/elastnetmt/issues/12). The linked issues
track work in each library.

| Consumer | Input from ElastNetMT | Scientific question and result |
| --- | --- | --- |
| [TopoMT](https://git.uibcdf.org/MolI/topomt/issues/154) | Structures, parent edges, matched displacements and mechanical scores for supplied regions | Which gates open, which interface patches form a shared cleft, and which changes survive relaxation? Return mapped walls, access, mouths and uncertainty for each probe. |
| [BindingMT](https://git.uibcdf.org/MolI/bindingmt/issues/101) | Paired receptor and complex responses, per-chain maps and changes along a declared motion | How do contact retention, burial and relative domain motion change? Test the added value of mechanical evidence for [interface hotspots](https://git.uibcdf.org/MolI/bindingmt/issues/102). BindingMT owns binding energetics. |
| [PeptideMT](https://git.uibcdf.org/MolI/peptidemt/issues/20) | Responses for an observed peptide, its contact footprint and comparison poses on the same receptor | Does an explicit peptide explain a specified response better than footprint or placement alone? Keep sequence, pose and missing residues distinct. |
| [AlloMT](https://git.uibcdf.org/MolI/allomt/issues/41) | Local perturbations, site and residue responses, variant contrasts and their sensitivity | Does a remote response agree with an independent measurement after controlling for proximity, occlusion and shared domain motion? Report support, disagreement or insufficient evidence. |
| [LandscapeMT](https://git.uibcdf.org/MolI/landscapemt/issues/3) | Mapped mode projections, gate or interface coordinates, sampling history and valid sample identifiers | Do these coordinates distinguish states in independent data? Estimate populations, free energies or kinetics only where sampling supports the requested inference. |

Use public **MolSysMT** operations for molecular preparation, assembly,
topology, selection, correspondence and coordinates. Use **LinDelInt**
for supported interpolation and **MolSysViewer** to inspect structures,
interfaces, modes and missing observations. Keep the evidence usable
without a viewer. **Ackredit** records the methods and experimental
sources actually used. These exchanges describe study inputs and outputs.
They leave public APIs, file formats and dependency decisions with their
owners.

The [molecular measurement inventory](molecular_reuse_audit.md) records
which inputs already come from MolSysMT. Its five linked requests cover
atomic multiplicities, distance statistics, peptide paths, virtual N–H
directions and order from aligned structures. Use the
[replay checks](validation/README.md#molecular-reuse-on-27-december-2026)
to separate changes in measurement from changes in the model.

## A common comparison

For each construct and partner, compare the following conditions on the
same mapped receptor axis. Hold any other partners and chemical conditions
fixed where possible. Record unavoidable differences.

| Condition | Meaning | Contrast for an observable X |
| --- | --- | --- |
| A | Independently observed receptor without the partner of interest | Reference for the unbound preparation, when comparable |
| B | Remove only the selected partner and its incident springs from C. Keep all other nodes at their bound coordinates without relaxation | B − A includes geometry and any remaining preparation differences |
| C | Same receptor coordinates with the mobile partner coupled to the network | C − B measures the partner effect in this model, including any shift in the rigid-motion reference. C − A gives the combined change |

For each variant v, compute the partner effect `D(v) = X(C,v) − X(B,v)`.
Compare `D(variant) − D(reference)`. Leave missing comparisons
unavailable. Use the same projection, units, contact convention and
normalization. Report observed and shared atom sets separately. Preserve
distinct poses and distinguish modelled structures from experimental ones.

There are two different ways to remove a partner. **Remove its nodes
and incident springs** to measure its mechanical contribution while keeping
the other weights fixed. **Hide the partner from geometric
detection** on the same sampled structure to measure direct obstruction.
To test whether coupling changes which gates the receptor visits, compare
receptor-only views of separately sampled B and C under matched budgets.
A change of access on a single fixed structure cannot answer that question.

## 1. Mutations and binding partners

Start with the [PDZ3 panel](erman_mutation_binding_review.md#pdz3-panel).
Use the existing [seven-complex check](validation/README.md#pdz3-peptide-control-on-26-december-2026)
as a baseline. Follow the [Erman and Jernigan comparisons](binding_partner_effects_plan.md#method-specific-evidence)
with one model change at a time.

1. **Sequence.** A change of residue name with identical Cα coordinates,
   edges and weights must leave the GNM unchanged. Compare the observed
   structures with separately prepared side chains on a common backbone.
   Keep alternate side-chain placements and unresolved atoms explicit.
2. **Contacts.** Compare the Cα network with a binary residue graph from
   atomic contacts and the same graph weighted by contact counts. Record
   edges gained or lost separately from weight changes. Compare with
   [prepared ENCoM](../elastnetmt/encom.py) where directed atomic contact
   areas and a compatible observable are available.
3. **Partner.** Keep receptor springs fixed within each B/C pair. For a
   small ligand compare explicit atoms with a reduced representation.
   For PeptideMT compare the same pose as a footprint and an explicit
   peptide, then vary pose at fixed sequence. For a protein binder keep
   the complete assembly and compare isolated, mobile and clamped cases.

Use the relative fluctuation R(330,372) as the first PDZ3 readout. For
T-2F calculate `D(double) − D(G330T) − D(H372A) + D(wild type)`.
In the [recorded exponential GNM](validation/2026-12-26-pdz3-partners.json)
this gives −37.21160 on observed nodes and −35.04135 on shared nodes
in reduced units. The receptor-only term dominates this difference. Follow
the [variant comparison](erman_mutation_binding_review.md#variant-comparison)
and keep B, C and C − B visible. Both positions are mutated in the panel.
Use a separate measurement outside these sites for a remote functional
claim. Report new contact laws separately. The CRIPT cycle is incomplete
and the published [fourth-order amplitude](erman_mutation_binding_review.md#fixed-coordinate-peptide-check)
remains unresolved.

In [PDZ3-R1](validation/2026-12-27-pdz3-resolution.md#primary-comparison)
the matched backbone and Cα peptide models gave cycle errors of 0.001625
and 0.003260 in reduced GNM units. Their largest individual variant
errors were both near 0.008. The [prepared comparison](validation/2026-12-27-pdz3-resolution.md#why-a-fixed-site-can-still-change-the-stiffness-cycle)
separates the effect of dividing weight among different numbers of
contacts from the effect of inverting an additive stiffness matrix.
Keep the original [contact study](validation/2026-12-26-p1.md#pdz3-results)
with its unsuccessful 5HED preparation alongside this result.

For protein interfaces the [1TCD comparison](validation/2026-12-27-1tcd-interface.md#primary-anm-comparison)
uses a common rotational reference within each receptor, then exchanges
the subunit labels. On 595 shared pair distances, keeping the interchain
contact map with a single matched weight gave a smaller RMS error than
choosing contacts by Cα distance. The ranking by the mean changed for
the 10 Å GNM. Keep both scores. In [3PGF](validation/2026-12-27-3pgf-antibody.md#local-and-distant-responses)
the binary model also had the smaller error on a distant domain load
with either sugar occupancy at 12 and 14 Å. Both models used the
same target stiffness from the detailed reference.

**Completion evidence.** Recover the unchanged-network control. With all
positive GNM modes, match full and relaxed receptor pair fluctuations
within the recorded tolerance. When added springs are positive and the
receptor graph stays fixed, pair fluctuations can decrease or remain
unchanged. Test the spatial pattern against matched control sites before
interpreting a specific remote response. Show which differences
survive atom matching, cutoff, representation and
interface stiffness controls. Use the [partner protocols](binding_partner_effects_plan.md)
for small ligands, peptides and protein binders. Retain inconclusive cases.

## 2. Sampling and reconstruction

Compare the starting structure, signed ANM displacements and small mode
mixtures first. Use [matched motion and matched load](anm_sampling_plan.md#matched-motion-and-matched-load)
as separate experiments. Then compare [generational sampling and refinement](anm_sampling_plan.md#short-dynamics-of-cluster-representatives)
at matched proposal and compute budgets. Validate the accessible directions
against independent structural ensembles. Test local side-chain and loop
motion where a global basis misses a gate.

**Completion evidence.** Reopen a small archive in a fresh process.
Recover source mappings, parents, selected proposals, seeds, displacements
and convergence status. Account for discarded proposals and missing
intermediate coordinates before comparing yields. Report contact retention,
clashes and the change in each observable before and after refinement.
Separate geometric proposals, converged structures and unconfirmed outcomes.
The [HP35 controls](validation/README.md#clustenmd-on-26-december-2026)
cover specific stages. Exact ClustENM and ClustENMD names require the
[full protocol and credit checks](cryptic_pocket_tracking_plan.md#method-names-and-scientific-credit).

## 3. Cryptic pockets and interfaces

Start [the synthetic control](cryptic_pocket_tracking_plan.md#first-replay)
in parallel with step 1. Use **TopoMT DFND** first. OpenCASTp can provide
an independent comparison. Keep the probe fixed within a comparison.
Track a site by mapped walls and local geometry across actual parent edges.
Keep multiple mouths, splits, merges and alternative matches. An absent
detection alone leaves access unknown.

For a mapped gate, compare [coverage and bounds](cryptic_pocket_tracking_plan.md#coverage-and-missing-observations)
between B and C for each variant, using receptor-only views. Record the
open, closed and unknown counts by independent run. Repeat on a second
probe as a separate sensitivity check. Compare the access change with the
mechanical response of the same gate, retaining cases where they disagree.

For a protein interface, start from the partners and contact footprint
declared by BindingMT. Compare separation of the domains, distances across
the original contacts, gained and lost contacts, and burial. Ask TopoMT
whether the opposing patches create, occlude or expose a cleft. Report a
contact change even if no cavity exists. Compare each original subunit
with the assembly at identical coordinates.

**Completion evidence.** Recover four parent edges and two openings among
four proposals. After one forced failure recover two openings among three
measured proposals and one unknown. Reproduce both results
after reordering siblings or atoms and after a rigid transformation.
Preserve an unknown transition across a failed parent. Demonstrate
[direct occlusion and a shared cleft](https://git.uibcdf.org/MolI/topomt/issues/204)
separately. On sampled structures, report how many openings survive
relaxation and how many cannot be evaluated. Label openings from this
exercise as candidates until independent evaluation.

## First joint demonstration

Use the [MBP comparison](binding_partner_effects_plan.md#protein-binder-calibration-with-mbp)
as a calibration case for steps 1–3. At fixed receptor coordinates compare
MBP alone, MBP with maltose, MBP with the antibody and the full complex.
Test whether the effect of the antibody on a prespecified interdomain
observable differs from the [additive stiffness prediction](binding_partner_effects_plan.md#mbp-null-comparison)
when maltose is present. Inspect the antibody interface and the
sugar cleft separately. Then repeat the geometric measurements on matched
samples before and after refinement.

Deliver one table keyed by condition and source structure, a linked
record of the two regions, and a replay from saved inputs. Verify that
removing only the antibody keeps maltose in place. Compare the remote
mechanical response with the measured binding effect only through a stated
hypothesis. The maltose site is known and cannot count as blind discovery.

**First result.** The [3PGF study](validation/2026-12-26-mbp.md) reopens
four archives and follows eight signed proposals through intrachain elastic
relaxation. The binder reduced the full-spectrum variance at both cutoffs.
All eight retained the same local access. Global connectivity and a
chemically prepared refinement remain open.

**Location control.** The [matched comparison](validation/2026-12-26-footprint.md#location-and-representation-results)
separates the amount of added stiffness from the response along the
interdomain force. At equal effective trace the 26-residue footprint
underestimates the effect of the mobile binder. Six other patches exceed
the mobile effect at unit weight in each condition.

**Antibody resolution.** [3PGF-R1](validation/2026-12-27-3pgf-antibody.md#primary-comparison)
compares all four states against a reference weighted by atomic contacts.
The full and distant domain loads gave opposite reference cycle signs,
both compatible with additive stiffness. The [exploratory transfer](validation/2026-12-27-3pgf-antibody.md#matching-and-transfer-from-1tcd)
from 1TCD reproduced a single domain response to within 0.009 percentage
points for the 12 Å Cα model while reversing the cycle. Keep both
occupancies and both loads in the comparison.

**Geometry control.** On [357 common positions](validation/2026-12-26-mbp-geometry.md#results-on-matched-positions),
the receptor geometry and explicit sugar each reduce the variance between
domain centres in the 1OMP to 1ANF comparison. Retaining only the common
edges reversed the geometry effect. [Restoring direct interdomain contacts](validation/2026-12-26-mbp-geometry.md#restoring-contacts)
recovered its original sign even on the 370-position pair. Keep the
antibody on its observed 3PGF pose.

**Spring weights.** All [eleven receptor models](validation/2026-12-26-mbp-laws.md)
recover the domain ordering when restoring direct N–C weight on the
370-position pair. In three atomic models, restoring the other contacts
alone also recovers the wall ordering. Evaluate the pocket and domain
measurements separately. The [range control](validation/2026-12-26-mbp-laws.md#distant-pairs)
finds that even at the same fraction beyond 12 Å the distribution among
those pairs matters. Retain the singular networks on the 357-position
axis in the calibration record.

**Distance and interdomain controls.** In [MBP and adenylate kinase](validation/2026-12-27-distant-springs.md#primary-comparison)
matching weight by distance brings the two radial laws closer than
matching the interdomain fraction alone. Both laws can agree on very
different responses as the target distribution changes. Carry the
original and matched effects together. Matching distance also reduces
differences in bridge weight. The [signed transfers](validation/2026-12-27-bridge-weight.md)
redistribute equal amounts inside each distance interval. Strengthening
direct bridges reduced compliance on both primary domain loads. In MBP,
the similar changes in the two receptor structures nearly cancel in the
geometry contrast under the mean target. The sugar wall responds
differently. Report individual responses, the mobile ligand comparison
and the fraction of existing bridge weight transferred. Before choosing
a default, freeze the weight profiles, partner representation, error
measure and mapping to an independent experimental observation.

**Ligand resolution.** In the [first benchmark](validation/2026-12-27-ligand-resolution.md#results)
matching effective stiffness left domain discrepancies of 0.50 points
for maltose and 15.09 points for Ap5A position A with carbon nodes.
At [equal node count](validation/2026-12-27-ligand-resolution.md#which-five-additional-nodes)
the location of the additional nodes mattered. Preserve the full
and reduced models as separate choices. See the [comparison across
ligands and peptides](binding_partner_effects_plan.md#evidence-for-a-methods-paper)
for the shared hypothesis and limits of this calibration.

| Additional calibration system | Question to isolate |
| --- | --- |
| [4AKE and 1AKE](validation/2026-12-27-ligand-resolution.md#which-five-additional-nodes) | How much of the change between equal-size models is explained by internal ligand connectivity at fixed node positions and effective stiffness? |
| [KRAS](erman_mutation_binding_review.md#what-elastnetmt-already-computes) | Can a mutation and an inhibitor be evaluated separately while holding nucleotide state fixed within each comparison? |
| [Aurora A and TPX2](https://git.uibcdf.org/MolI/allomt/issues/30) | Does an explicit peptide add information after matching the observed segment and phosphorylation state? |
| [181L](anm_sampling_plan.md#experimental-calibration-of-the-181l-cavity) | Does a known opening survive probe and relaxation controls? Retain the prior evidence until the molecular screen resumes. |

## 4. Allostery and conformational landscapes

For a ligand modeled by site restraints, use the
[configurational work profile](validation/README.md#configurational-work-after-site-restraints-on-30-december-2026)
at fixed Cα positions. Declare the site and mode count. Keep modal
intensities and signed work alongside the global spectral value.
Use the same site controls when comparing with an explicit ligand
and evaluate either prediction against an independent reporter.

For GNM routes, [measure spanning-tree probabilities](../docs/contents/user/models/analysis_workflows.md#compare-routes-in-a-weighted-spanning-tree-ensemble)
on each prepared graph. Choose endpoints and either an explicit list or
a [search bound and eligible sites](../docs/contents/user/models/analysis_workflows.md#find-and-compare-routes-between-two-sites)
before looking at either response. Keep absolute support, omitted probability
and conditional entropy together. In a comparison between the bound
and partner-deleted graphs, start with routes entirely on the shared
receptor. Report any lost contact or mapping failure. A change of path
weight is a graph prediction that needs a separate functional test.
The [1ATP calculation](validation/README.md#receptor-routes-in-1atp)
checks this comparison on a fixed triangle at the peptide interface.
The [automatic searches](validation/README.md#bounded-path-searches-on-29-december-2026)
compare paths on both graphs. Separate topological losses, missing
atom correspondence and redistribution within the shared paths. Check
entropy on both the native and the shared sets at successive bounds.
Convergence of a conditional quantity alone gives no guarantee that
the omitted paths carry little probability.

**AlloMT.** Define the perturbed site, remote region, expected measurement
and controls before scoring. Compare geometry and contact baselines with
perturbation response scanning, directional ANM response and matched
residue fluctuations. Test whether the relationship survives controls for
distance, shared hinge motion and sample coverage. Link route evidence and
site access on the same structures. Compare a mutation cycle to matched
[functional assays](https://git.uibcdf.org/MolI/allomt/issues/14) on the
assay scale. Keep mechanical nonadditivity, affinity and functional rescue
as separate results.

For a two-site hypothesis, measure joint access and route support only on
paired structures. Compare the joint result within ranges of common hinge
motion and against matched remote sites. Test whether the same conclusion
survives changes in the mode window, contact law and the removal of one
candidate route at a time. Report alternative routes and unstable rankings.
Correlated descriptors derived from the same network count as one source
of evidence.

**LandscapeMT.** First test whether mode projections, gate clearance or
interface separation resolve states in independent samples. Within a
mapped system fit a common reference and mode basis on calibration inputs.
For a new family derive its basis from permitted input structures using
the frozen procedure. Project independent structures onto the corresponding
basis and compare with geometry alone. Preserve
source indices, mappings, replicates, gaps and the origin of weights.
The [weighted control](validation/2026-12-31-development-cycle.md#9-coordinates-and-equilibrium-weights)
recovers a conditional open fraction of 1/4 and overall bounds of 1/6 to
3/6 with the unresolved weight. With ENM proposals alone report sampling
coverage. For populations or free energies require a justified target
distribution, support and uncertainty. For rates require continuous timed
segments and validated dynamics. Generation order carries no elapsed time.

**Completion evidence.** Replay the joins after reordering input rows.
Reject mismatched maps, duplicate observations and weights with lost
source identities. Show how missing observations affect the conclusion.
Withhold unsupported estimates. Each consumer can test its own controls
before the molecular demonstration is complete.

## 5. Independent evaluation

Separate calibration and evaluation by protein family. Freeze structures,
preparation, eligible regions, model settings, seeds, budgets, primary
measures and practical improvement thresholds before revealing evaluation
labels. Keep every inspected system above in calibration.

| Claim | Comparison | Primary evidence |
| --- | --- | --- |
| [Blind pocket recovery](cryptic_pocket_tracking_plan.md#blind-pocket-benchmark) | Static apo, signed single modes and mixed modes. Test rescoring separately. | Top-three localization per target. Report verified opening, localization error and calls on known negatives separately. |
| Partner or mutation representation | Compare explicit, reduced and local models with deletion or unchanged-network controls. Match input information within a task. | Paired error in a prespecified experimental reporter by family, intervention and observable. Report computational cost and coverage separately. |
| Interface motion | Predict a declared interdomain distance or contact change on a held-out complex. Compare with unchanged geometry and footprint controls. | Absolute error on the experimental scale, by complex. Keep burial and contact loss separate. |
| Peptide or binder response | Compare an explicit partner to its matched footprint and alternative poses. Separate partner classes. | Absolute error for an independent structural reporter in its measured units. An affinity claim needs a separate BindingMT endpoint. |
| Remote functional response | Compare against proximity and common motion on matched constructs. Require a specified link to the measured response. | Directional agreement outside the assay's neutral range. Report neutral, missing and unresolved outcomes separately. |
| State populations | Compare qualified estimates against independent replicates or measurements. | Absolute population error, uncertainty, support and unresolved weight by condition. |

### First experimental pilot

The [fixed design](validation/2026-12-27-amide-order-protocol.md)
uses ubiquitin for scaling and compares changes in solution NMR amide
order on two primary families. The [first evaluation](validation/2026-12-27-amide-order.md#results)
found a mean error increase of 0.01353 S² at 12 Å on including the
ligand. A zero-change prediction had the lowest error. Keep the two
families and the lysozyme sensitivity case for diagnostic work only.

The [structural repeats](validation/2026-12-27-amide-repeatability.md#sensitivity-to-the-structure)
show why a local change needs a repeatability check. At 12 Å the
range across the four predicted changes exceeded the measured magnitude
at 36/70 FKBP12 and 53/122 HBP sites. Adding the ligand increased
the overall error on each of the four pairs in each primary family.
The [free-protein comparison](validation/2026-12-27-amide-repeatability.md#absolute-order-in-the-free-proteins)
found that inverse degree gave lower absolute error and higher rank
correlation in the two primary families. [NH-R3](validation/2026-12-27-amide-free.md)
used the same ubiquitin calibration on 306 sites in four new primary
proteins. At 12 Å the ANM had mean MAE 0.15982 and Spearman ρ 0.07144.
Inverse degree gave 0.06511 and 0.13543. Omitting any one protein
preserved the direction of both differences. Both shortened constructs
favoured ANM in ranking. Keep them separate. Four primary families
support a descriptive pilot. The other P4 claims remain open.

### Orientation controls before new partner weights

In [two FCCH structures](validation/2026-12-27-amide-free.md#why-fcch-is-sensitive-to-the-softest-mode)
the lowest internal mode moves the measured triplets almost rigidly
and supplies over 99.5% of their angular variance. The
[NH-R4 protocol](validation/2026-12-27-amide-orientation-protocol.md)
varied the reference while keeping every mode. The synthetic tests
recovered the expected response to a global rotation, a hinge and
a weak terminal attachment. MolSysMT finite fits checked the derivative.
In [the same six proteins](validation/2026-12-27-amide-orientation.md)
the interior reference reduced the primary MAE to 0.09555 at 12 Å.
Inverse degree retained lower error and stronger site ordering.
Keep both alternative fits as diagnostics. Preserve whole axes as the
original control and leave the ligand springs unchanged.

### Local direction control

The [NH-R5 comparison](validation/2026-12-27-amide-direction.md)
used the deposited Cα and N–H coordinates in the known six proteins.
Carrying the direction with a local triplet reduced the mean error
from 17.52° to 9.43° across the four complete proteins. The remaining
error averaged 29.89° near chain ends. The [small notebook](../docs/contents/user/cookbook/local_direction.ipynb)
shows which motions a Cα triangle misses. Keep the modelled H coordinates
distinct from virtual directions and experimental order estimates.

### Finite and infinitesimal rotations

The [NH-R6 study](validation/2026-12-27-amide-linear.md) repeated
the NH-R5 comparison using the derivative with the deposited initial
direction. The mean target error increased from 9.43° to 12.89° in
the four complete proteins. The mean angular gap between estimates
was 7.49° at full displacement and 0.48° at a quarter displacement.
The [recipe](../docs/contents/user/cookbook/linear_rotation.ipynb)
distinguishes reducing a rigid turn from shortening a chord.

### Mode amplitudes and local rotations

The [NH-R7 protocol](validation/2026-12-27-amide-modal-protocol.md)
fixed five physical amplitudes, both signs and a window of three slow
positive modes with complete ties. The [comparison](validation/2026-12-27-amide-modal.md)
used each structure's own N–H directions. With 0.25 Å nodal RMS the
primary mean gap was 0.064°. The largest gap was 50.03° at an internal
site. The projected-load control changed the achieved RMS, especially
in two FCCH structures. The [Cookbook](../docs/contents/user/cookbook/modal_amplitudes.ipynb)
shows how to set a peak limit and verify the sampled coordinates.

### Local checks on sampled structures

The [NH-R8 protocol](validation/2026-12-27-amide-screen-protocol.md)
set a 5° threshold and a 5% review budget within each starting structure.
The [pilot](validation/2026-12-27-amide-screen.md) recovered 1,403 of
1,405 primary events by ranking changes in side lengths. This improved
mean recall by 12.43 percentage points over central displacement.
The secondary vector rule caught all events. At equal modal load,
only 4.60% of vector reviews reached the threshold. The [recipe](../docs/contents/user/cookbook/inspect_triangles.ipynb)
compares the two scores on a signed pair. The panel was already known.

### Inspection of mixed modes

The [NH-R9 protocol](validation/2026-12-28-amide-mixtures-protocol.md)
retained the seven NH-R8 rules and the single-mode controls. Each
network supplied 100 signed mixtures of two or three modes. At 5%
inspection the [shared budget](validation/2026-12-28-amide-mixtures.md)
for directed side changes recovered all 5,119 primary events. Mean
recall improved by 4.96 percentage points over separate budgets per
proposal, below the preset five-point margin. The shared budget used
2,115 fit calls and 53.62 s versus 614 calls and 27.52 s. Keep both
as calibration controls. The [recipe](../docs/contents/user/cookbook/mode_mixtures.ipynb)
shows how to match the RMS and split a tied cutoff.

### Cost of local checks

1. Before testing another ranking, measure the cost of grouping
   proposals by site. Use the archived NH-R9 choices to vary the
   number of sites and the number of targets per call separately.
   Repeat the timed controls in balanced order on the same machine.
   Include transfer, ranking, triplet preparation and public MolSysMT
   fits. Verify the original gaps and counts before comparing timings.
2. For a comparison at matched time, set the budget and the treatment
   of ties before scoring. Report missed events, yield and time by
   protein. Keep the NH-R9 margin and record sensitivity to omitting
   each protein. Any revised strategy needs independent validation.
3. Keep this diagnostic separate from S² predictions and binding
   contrasts. There is no independent N–H target for a proposed structure.
   Use the [MolSysMT requests](molecular_reuse_audit.md#open-measurements)
   for virtual directions and independent structural order. Reserve
   fresh families for frozen predictions and CRBP-I and calmodulin for
   a later signed-change test. Continue the [MBP demonstration](#first-joint-demonstration)
   independently. Never use an angular discrepancy to label an opening.

### Paired evaluation rule

1. Register one primary comparison per claim, a practical margin in its
   units, a minimum acceptable coverage and limits on cost and false
   positives on labelled negatives. Use calibration variability to plan
   the number of independent families and runs for the desired precision.
   If those inputs are unavailable, label the exercise a pilot.
2. Orient the paired difference so positive means improvement. Use
   method minus baseline for recovery and baseline minus method for
   error. Average repeated runs per target, targets within family and
   then families with equal weight. Keep pairs intact. Show all target
   results, including exclusions, and coverage for both methods.
3. For a sufficiently large independent family panel, use a paired
   family bootstrap with a recorded seed and resample count. Keep related
   structures together. Report a 95% interval and the effect of omitting
   each family. For bounded outcomes repeat with worst and best assignments
   of unresolved observations. Keep these bounds separate from the
   bootstrap interval. If support is inadequate, report descriptive
   results and the missing evidence.
4. Claim improvement only when the lower interval limit exceeds the
   margin, the coverage, cost and negative-control limits hold and
   unresolved cases cannot reverse the decision. An interval wholly
   below the negative margin indicates a loss. An interval wholly within
   the two margins supports practical equivalence. Otherwise report an
   inconclusive comparison. If coverage, controls or unresolved cases
   undermine a decision, retain only a descriptive result. Retain the
   simpler baseline when additional complexity has no demonstrated gain.

Keep secondary endpoints and parameter searches exploratory. Freeze
the predictions and their hashes before scoring. After examining labels,
reserve a new independent panel for any revised rule.

## Evidence for each delivery

Keep the source revision, input hashes, assembly copies, variant and
partner identities, atom and residue maps, `structure_index` or
`structure_indices`, model settings, units, view and probe. For samples
retain the proposal and parent, generation or physical segment, seed,
selection and failure reasons. Preserve one observation per structure,
site, view and probe within a condition. Count mouths separately from sites.

Record the example, replay command, tolerances, measured result and
remaining limitations in the [validation records](validation/README.md).
Use [Ackredit](../ACKREDIT_GUIDE.md) for each executed method, separating
the scientific criterion, adapted implementation, experimental inputs
and executed software. Verify that saved references survive reopening
without claiming a new calculation. Update the [checkpoint](CHECKPOINT.md#pocket-and-binding-partner-studies)
with the next decision and link the evidence from the relevant owner issue.
