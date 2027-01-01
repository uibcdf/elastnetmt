# Effects of ligands, peptides and protein partners on elastic networks

**Research plan · 28 December 2026**

See the [integrated research plan](integrated_research_plan.md) for the
order of work and the comparisons shared with other libraries.

Which changes in receptor motion arise from receptor geometry, which
depend on mechanical contacts to a partner, and which observations reflect
simple obstruction? Compare these effects in general ENM analyses, at
interfaces and in the [pocket tracking study](cryptic_pocket_tracking_plan.md).
A prespecified receptor region or an interdomain coordinate is enough to
study the first two questions even when there is no cavity.

**Current evidence.** The synthetic controls, 1TCD, [PDZ3](erman_mutation_binding_review.md),
[maltose and an antibody](validation/2026-12-26-mbp-geometry.md)
and [Ap5A](validation/2026-12-27-bridge-weight.md) provide calibration
cases. Full method reproductions and tests of functional relevance remain
open under
[ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10) and
[AlloMT #41](https://git.uibcdf.org/MolI/allomt/issues/41).

## Representation benchmark

The [representation API](../docs/contents/user/models/analysis_workflows.md#compare-partner-representations)
supports prepared weights, matched direct interface weight and matched
effective stiffness as separate comparisons. Use
`contacts(name)` to recover the original atom pairs and weights.
The [1ATP record](validation/README.md#partner-representations-on-28-december-2026)
and [relaxed comparison](validation/README.md#effective-stiffness-on-28-december-2026)
check mechanical fidelity on one pose. With `match_effective_stiffness=True`
the [implementation](../elastnetmt/_private/partner_stiffness.py) fits
one multiplier to the half-trace increment on the whole receptor. Other
mobile components relax with the partner in the complex and on their own
in the deletion. For a receptor footprint the total added weight equals
the target. Keep the receptor selection fixed when changing the PRS axes.
Use the [matching rules](validation/2026-12-27-ligand-resolution.md#matching-rules)
and [interface controls](validation/2026-12-27-1tcd-interface.md) for the
scope of this calibration. The default footprint uses the total interface
weight. A unit increment per edge is a separate study control.

For the PRS contrast across variants, use [`compare_partner_effects`](../docs/contents/user/models/analysis_workflows.md#compare-partner-effects-across-receptor-variants)
with a reviewed receptor atom map. Report the number of shared sources
per receiver. The [1TCD control](validation/README.md#partner-effects-on-28-december-2026)
tests the effect of a gap in a pair of copies of the same protein.
Other observables below require their own matching rules.

**How much detail does an elastic network need to predict the change in a
specified receptor motion when a partner binds or a residue changes?**
Test whether the answer depends on the intervention, the observable and
the part of the protein being measured. A model that reproduces domain
closure may still miss a local or distant response.

Separate two questions. **Mechanical fidelity** measures how closely a
simpler model reproduces a declared detailed model on the same input.
**Predictive accuracy** measures each model, including the detailed one,
against independent observations. A low discrepancy on the first test
can coexist with poor predictive accuracy. The detailed model can lose
the second test.

| Calibration panel | Options to compare on matched inputs | First observable and control |
| --- | --- | --- |
| [Maltose and Ap5A](validation/2026-12-27-ligand-resolution.md) | Mobile heavy atoms, selected atoms, local footprint and deletion | Interdomain compliance, then the sugar wall and individual domain–core loads. Retain both Ap5A positions. |
| [Peptides](validation/2026-12-27-pdz3-resolution.md) | Mobile heavy atoms, backbone, Cα and two site proxies on the same pose | PDZ3 pair fluctuation. Match the resolved segment and termini before varying pose or sequence. |
| [Protein interfaces](validation/2026-12-27-1tcd-interface.md) | Two mobile subunits, residue contacts weighted by atomic counts and a footprint on each subunit in turn | Internal relative fluctuations and ANM distance changes. Exchange copy labels. Keep cross-interface observables limited to conditions with both sides present. |
| [Antibody fragments](validation/2026-12-27-3pgf-antibody.md) | Mobile heavy and light chains together, local footprint and seven control patches | Full and distant MBP loads with and without maltose. Compare the four conditions to the additive stiffness prediction. |
| [Mutations](validation/2026-12-27-pdz3-resolution.md#why-a-fixed-site-can-still-change-the-stiffness-cycle) | Relabelled fixed graph, local weight change, prepared side-chain contacts and observed variant structures | Report each variant in B and C, then the change in the partner effect. Repeat on a common backbone. Keep stiffness and response cycles together. |

For mobile partners compare unit springs, equal total cross weight and
equal effective stiffness added to the receptor in separate runs. Keep
receptor springs fixed and vary only the cross weight within each mobile
representation. Measure the spatial distribution of the resulting
response under identical loads. A static Schur reduction of the same
mobile network is an equivalence check. Selecting fewer atoms changes
the network. Clamping the partner changes the boundary condition.
Mutations can remove as well as add stiffness. Record losses and gains
separately and never normalize a signed change by a near-zero net trace.
For [local contact changes](integrated_research_plan.md#local-changes-and-substitutions),
compare the prepared graphs and replay mapped changes on one geometry.
Record the effect on a specified R(i,j) for the full intervention and
each subset of interest. The [villin control](validation/README.md#local-contact-changes-on-28-december-2026)
shows why adding separate fluctuation differences can miss the combined
effect even when the weight changes add exactly.

For a substitution in a complex, use the [four-network comparison](integrated_research_plan.md#partner-effects-on-relative-motion)
with a declared partner, background and receptor. Retain both contact
tables and the signed difference between the two partner effects on
each pair. In the [1ATP control](validation/README.md#partner-pair-fluctuations-on-28-december-2026)
the same six springs changed in B and C, yet the effect of the peptide
on the terminal pair depended on the variant. Recheck the contrast
with alternative geometries and contact laws before assigning it to
the substitution. A shift in ANM's rigid-motion reference can itself
change R. Project each condition on the same mapped receptor sites.

For two substitutions, run the [mechanical cycle](integrated_research_plan.md#double-substitution-cycles)
on the complete panel. Report each variant's response even when a
missing site prevents a particular cycle. The [PDZ3 replay and 1ATP control](validation/README.md#partner-mutation-cycles-on-29-december-2026)
separate changes in graph coverage from the response to additive
spring changes. For a full-mode GNM, [test the reduced operator](../docs/contents/user/models/analysis_workflows.md#separate-the-sources-of-a-mutation-cycle)
on a fixed receptor axis. Report both prediction statuses in B and C.
When the raw spring prediction fails, the combined stiffness and
inversion terms may still be measurable. The [PDZ3 calibration](validation/README.md#mutation-cycle-decomposition-on-29-december-2026)
illustrates why a negative predicted weight and a missing atom map
need separate diagnostics. Neither invalidates the measured cycle.

Use the [robustness comparison](../docs/contents/user/models/analysis_workflows.md#check-mutation-cycles-across-model-settings)
on the same reporter pairs across settings. Check how many measurements
survive the requirement for valid predictions in both B and C. Report
sign reversals, zero versus nonzero responses and missing entries
separately. Compare magnitudes on comparable spring scales. When a
cycle vanishes, check whether the network was sensitive to both edits
on their own. In the [PDZ3 control](validation/README.md#mutation-cycle-robustness-on-29-december-2026),
H372A changed contact counts but preserved all binary edges at 5 Å on
the shared backbone.

For each panel freeze the atom map, preparation, admissible inputs and
primary observable using the [comparison record](templates/research_comparison.md).
Record failed cases, mode stability, model size, execution cost and
sensitivity to pose and cutoff. Give each option a separate result for
each observable. Test matched control sites before attributing an effect
to a particular location. Use independently sampled structures for
[pocket access](integrated_research_plan.md#3-cryptic-pockets-and-interfaces).

For prediction, define the experimental reporter, its units, conditions
and the mapping from model output before inspecting evaluation labels.
Include a zero-change baseline and a geometry or contact baseline that
uses the same available information. A bound pose used to define a site
limits the claim to that known pose. Keep all variants, homologues,
alternate positions and partners of each receptor family in one split.
Report errors per family and intervention under the [paired evaluation
rule](integrated_research_plan.md#paired-evaluation-rule). Recommend an
option for a specified use only after testing coverage, cost and practical
gain or equivalence. Leave the choice open when the result is inconclusive.

### Evidence for a methods paper

The [ligand comparison](validation/2026-12-27-ligand-resolution.md#results)
and [PDZ3-R1](validation/2026-12-27-pdz3-resolution.md#results) ask a
common question. Once the total effective stiffness is fixed, how much
of a binding response depends on where the force is transmitted? For
ligands, moving five retained sites changed the interdomain response.
For T-2F, the backbone recovered the reference mutation cycle more closely
than either site proxy. Keep the ANM domain load and GNM pair response
in separate panels with their own units and effect scales.

For each comparison present the signed responses before the discrepancy
score. Include the zero-change control. Show the pairing of structures,
receptor laws and variants and give each family a single place in the
evaluation split. For any normalized site model report the site residues,
the reinforced pairs and their individual increments. In PDZ3 the
[intersection and union](validation/2026-12-27-pdz3-resolution.md#how-much-depends-on-the-site-definition)
even gave opposite signs for one cycle. In [1TCD](validation/2026-12-27-1tcd-interface.md#primary-anm-comparison)
restricting the local proxy to the shared site and then the shared
edges changed the mean very little. Track the spatial distribution of
errors alongside the mean. The [GNM comparison](validation/2026-12-27-1tcd-interface.md#matching-and-choice-of-observable)
shows that these scores can favour different models.

The [3PGF antibody comparison](validation/2026-12-27-3pgf-antibody.md#local-and-distant-responses)
shows the same distinction for a 12 Å ANM. The Cα cutoff gave the
closest interface mean. Binary contacts gave the closest individual
distances and distant response at matched effective stiffness. The
reference cycle reversed sign on changing the domain anchors, with
additive stiffness in both calculations. For AlloMT, specify exactly
which residues carry a load and whether they contact either partner.

Keep the article's claims tied to the [method roles and adaptations](validation/2026-12-27-pdz3-resolution.md#method-provenance)
in the archived Ackredit captures. Include the input and code revisions,
failed preparations and the exploratory decisions alongside the numerical
supplement. Evaluate any new weight rule without fitting to the
detailed model of the test family.

### Experimental test of ligand models

Use [MolSysMT-backed preparation](molecular_reuse_audit.md#migration-and-reproducibility)
for new structures. A [binary footprint and an atomic contact count](molecular_reuse_audit.md#why-distinct-pairs-and-counts-both-matter)
can give different comparisons on the same complex. Specify which enters
each spring law. Keep predicted order, order from aligned structures and
experimental NMR order separate in the evaluation.

[NH-R1](validation/2026-12-27-amide-order.md) tested a separate claim
using measured changes in amide S². It used the same unit cross weight
for each mobile ligand and a conversion calibrated only on ubiquitin.
With equal weight for FKBP12 and HBP D24R, the 12 Å mean absolute
errors were 0.0233 for zero change, 0.0317 for inverse coordination,
0.0380 for geometry and 0.0515 for explicit ligand plus geometry.
The explicit model also lost to geometry in both families at 14 Å.
The [paired comparison](validation/2026-12-27-amide-order.md#where-the-discrepancy-appears)
shows how geometry and positive coupling can both contribute to the
discrepancy. Treat lysozyme separately. Retain this result alongside
the mechanical studies in any methods communication.

[NH-R2](validation/2026-12-27-amide-repeatability.md) crossed two free
and two bound structures per family. The site-level variation often
matched or exceeded the measured change. All four combinations still
favoured geometry alone in each primary family at both cutoffs. In
free FKBP12 and HBP the ANM gave larger absolute errors and poorer
site rankings than inverse degree. Retaining only the softest modes
increased the error in the predicted change. Report the lysozyme
exception in site ranking and the dependence between crystal copies.
The [paired data](validation/2026-12-27-amide-repeatability.csv)
and [figure](validation/2026-12-27-amide-repeatability.svg) preserve
those comparisons for the methods study.

[NH-R3](validation/2026-12-27-amide-free.md) compared the unchanged
free-state predictors on six new proteins. The four complete constructs
favoured inverse degree on both primary endpoints. Both shortened cases
favoured ANM in site ordering. For FCCH, two exceptionally soft modes
in different structures rotate the measured region almost as a whole.
Keep the [prospective comparison](validation/2026-12-27-amide-free-protocol.md)
separate from this subsequent diagnostic.

[NH-R4](validation/2026-12-27-amide-orientation.md) held every mode
fixed and changed the nodes used to measure rotation. Both alternative
fits reduced the extreme FCCH errors. In the four complete proteins the
average MAE and site ordering still favoured inverse degree at both
cutoffs. These known cases cannot select a preferred reference. Keep
the original calibration and partner weights for comparisons.

## Compare three structures on the same receptor axis

| Condition | Construction | Question |
| --- | --- | --- |
| A, free receptor | Independently observed apo structure with a compatible construct, assembly and chemical state | Which motions are supported in this free structure? |
| B, receptor at bound coordinates | Extract the receptor from C without relaxation and rebuild its network | How much changes simply by using the bound geometry? |
| C, complex | Include the explicit partner at the same receptor coordinates as B | What does coupling to the mobile partner change? |

For a common observable report B − A, C − B and C − A with the same
units, ordering, alignment, projection and normalization. The first
includes all remaining differences between preparations. The second is a
fixed-geometry model comparison. Treat each as a contrast with stated
assumptions. With only B and C, leave the free-state comparison unavailable.
Record modelled poses separately from deposited structures.

Use public MolSysMT operations for construction, correspondence,
extraction, contacts and coordinates. Preserve `structure_index`, source
atom and group indices, assembly copy, chain, alternate location, construct,
caps, covalent links, protonation, modifications, cofactors, ions, solvent
and periodic policy. Keep nonintervening partners identical. Compare each
plausible pose separately. Report incomplete maps and symmetry ambiguity.
An interpartner separation is undefined when that partner is absent.

## Mechanical models and controls

1. **Define the nodes and springs.** Start with a unit-spring GNM. For a
   small ligand compare explicit atoms with a declared reduced representation.
   Record the hydrogen policy. For a peptide retain the observed sequence,
   missing positions and chain ends. For a protein binder retain both
   subunits and the biological assembly. Keep cross-chain contacts distinct
   from covalent backbone springs. Compare flexible and rigid-block models
   only where each has a well-defined mechanical interpretation.
2. **Control contact density.** Keep the springs between receptor nodes
   unchanged between B and C. Report receptor, interface and internal
   partner edge counts and weights separately. Change cross-interface spring
   strength, cutoff and node resolution one at a time. A ligand represented
   by many nodes can add many springs. Compare a matched footprint and a
   matched total interface stiffness. Remove uncoupled partner nodes for
   the isolated control. A disconnected zero-coupling network has extra
   null modes.
3. **Separate boundary conditions.** For C compare full-complex analysis
   projected onto the receptor, a mobile partner eliminated by
   `reduce(nodes, environment_motion="relaxed")`, and a clamped partner
   using `environment_motion="fixed"`. For a nonsingular partner block the
   relaxed operator is Hrr − Hrp Hpp⁻¹ Hpr. The clamped operator is Hrr and
   retains the interface diagonals. In a two-component system B retains
   only receptor springs. `compare_subsystem_response` compares full,
   relaxed and isolated PRS on compatible networks. For C − B with other
   mobile components, use [`compare_partner_response`](../docs/contents/user/models/analysis_workflows.md#remove-one-partner-at-fixed-geometry).
   The [1ATP example](../docs/contents/user/cookbook/partner_response.ipynb)
   keeps the ATP and ion nodes while removing the peptide and its incident
   springs. Check singularities and certify each mode
   window separately. A static reduction need not reproduce a truncated
   complex spectrum or its frequencies.
4. **Compare compatible observables.** Retain raw mean-square fluctuations
   for literature replay. Also compare receptor-centred covariance, relative
   fluctuations of receptor pairs and, in ANM, distance variances, balanced
   force responses and low-mode subspaces. Remove the same rigid motions
   on the same receptor axis. Keep degenerate mode clusters intact and test
   sensitivity to the mode window. Report calibrated physical scales
   separately from dimensionless network units. A GNM variance has no
   direction. An unsigned fluctuation change cannot identify activation.
5. **Connect to the sampled structures.** Use [equal receptor RMS motion
   and equal load](anm_sampling_plan.md#matched-motion-and-matched-load)
   for separate questions. Match proposal and refinement budgets, seed
   schedules and temperature where applicable.
   Preserve the partner coordinates when reconstructing C and check contact
   retention and clashes. Quantify motion lost on relaxation. Keep signs of
   chosen mode directions reproducible and evaluate both signs. Mixing
   separately normalized mode ranks across models can change the comparison.

## First numerical control

[Regression test](../tests/physical/test_network_analysis.py)

`test_mobile_partner_separates_gnm_centering_from_internal_response`

A unit-spring receptor has edges 0–1 and 1–2. At fixed positions attach a
mobile fourth node either to 0 alone or to both endpoints. The first
addition can move with 0. The second supplies a parallel two-spring path.
Use all positive GNM modes. For covariance C, relative fluctuation is
C₀₀ + C₂₂ − 2C₀₂. These are exact dimensionless expectations.

| Network | Raw fluctuation at node 2 | Relative fluctuation of 0 and 2 |
| --- | ---: | ---: |
| Receptor | 5/9 | 2 |
| One contact at 0 | 7/8 | 2 |
| Bridge between 0 and 2 | 5/16 | 1 |

Both cases passed on 26 December 2026. The raw diagonal uses the mean of
all nodes. Adding one node changes that reference. Project the receptor
covariance block with P = I − **1** **1**ᵀ/3 on both sides, where **1**
is the column of ones. It agrees with the
relaxed operator's pseudoinverse in both cases, and with the isolated
receptor for the single contact. The raw increase at the far node in that
case needs no change in internal compliance. This example motivates a
control for molecular comparisons. It makes no claim about a specific
protein or published result.

## Additive stiffness control

The [spring regression](../tests/physical/test_atomic_contacts.py) exercises
the independent additions through GNM and relaxed reduction. A similar
effect occurs on the [prepared PDZ3 backbone](validation/2026-12-26-p1.md#pdz3-results).

Two independent additions to a network can give a nonzero interaction
contrast in a fluctuation. Use two receptor nodes joined by a unit spring.
Each additional mobile node connects to both endpoints with springs of
weight 2. There are no springs between these extra nodes. Eliminating one
node adds one unit of stiffness. Use all positive GNM modes in reduced
units and omit absent nodes.

| Number of added nodes | Effective stiffness K | Relative fluctuation X = 1/K |
| ---: | ---: | ---: |
| 0 | 1 | 1 |
| 1 | 2 | 1/2 |
| 2 | 3 | 1/3 |
| 3 | 4 | 1/4 |

For two additions the contrast `X(2) − 2 X(1) + X(0)` is **1/3**.
For two simulated substitutions and a third addition representing the
partner, the change in that contrast on adding the partner is
`X(3) − 3 X(2) + 3 X(1) − X(0)`, or **−1/4**. Both contrasts vanish
on the stiffness scale. These exact examples explain why a raw double
difference alone cannot establish cooperation between partners or a
functional mutation effect. Use the [arithmetic check](validation/README.md#research-controls-on-26-december-2026)
before comparing the corresponding molecular quantities.

For site specificity, compare with control regions matched for patch
size, exposure, distance to the reporter, contact degree and total added
stiffness. Declare the matching tolerances and candidate pool in advance.
Report the attainable matches and the response distribution. If no control
is comparable, leave specificity unresolved. A clamped partner tests a
boundary condition and cannot serve as the negative site control.

## 1TCD protein partner control

Use each chain of the deposited A+B complex as receptor in turn. The
isolated chain keeps its bound geometry. Read the [replay and data](validation/README.md#1tcd-partner-control-on-26-december-2026)
for the exact Cα selection, source hash and Ackredit evidence. The two
cutoffs test contact sensitivity. This comparison uses all positive modes
and no periodic images.

| Cutoff | Receptor | Nodes | Raw increases | Increases after centring | Centred trace / isolated trace |
| --- | --- | ---: | ---: | ---: | ---: |
| 7.5 Å | A | 248 | 188 | 0 | 0.9123 |
| 7.5 Å | B | 249 | 190 | 0 | 0.9101 |
| 10 Å | A | 248 | 185 | 0 | 0.9025 |
| 10 Å | B | 249 | 185 | 0 | 0.9051 |

The raw diagonal in the complex refers to the dimer mean. Subtract the
mean displacement of the retained chain in both models before comparing
internal fluctuations. At 7.5 Å this removes all 378 apparent increases.
No relative pair variance increased above the 10⁻⁹ tolerance at either
cutoff. Reversing the order of retained nodes for the relaxed reduction
recovered the same centred covariance after mapping back.

This provides a useful check for AlloMT. On a connected unit-spring GNM
with a fixed receptor graph, minimizing the added spring energy over the
mobile partner gives a nonnegative addition to receptor stiffness. On the
common zero-mean subspace, the full-spectrum covariance therefore cannot
increase in any fixed direction. Changes in receptor geometry, internal
springs, normalization or a truncated mode window require separate tests.
This result concerns one protein interface and carries no functional or
binding-energy assignment.

The [interface benchmark](validation/2026-12-27-1tcd-interface.md)
extends this control to ANM. On the primary 12 Å network, replacing
98 contact counts with a uniform weight calibrated to each chain's
effective stiffness gave mean discrepancies of 0.12 and 0.58 percentage
points. Replacing the interchain support with a Cα cutoff gave 3.59 and
4.17 points. The [transfer check](validation/2026-12-27-1tcd-interface.md#exploratory-results)
uses one dimer for both responses. These numbers are conditional on the
known pose, reference graph and weight target.

## Protein binder calibration with MBP

**Calibration experiment.** [Rizk et al.](https://doi.org/10.1038/nsmb.2002)
measured how conformation-selective synthetic antibodies affect maltose
binding. Use maltose-binding protein (MBP) to ask whether a binder changes
a remote mechanical response when the sugar is present. Keep the entire
antigen-binding fragment together. Inspect the antibody interface and
sugar cleft as distinct regions.

| Reference | Use | Check before comparison |
| --- | --- | --- |
| [1OMP](https://www.rcsb.org/structure/1OMP) | Unliganded MBP | Match the open receptor construct and domain anchors. |
| [1ANF](https://www.rcsb.org/structure/1ANF) | MBP with maltose | Verify the sugar and receptor map before using this as A for the binder comparison. |
| [3PGF](https://www.rcsb.org/structure/3PGF) | MBP with maltose and a synthetic antibody | Resolve the biological assembly, both antibody chains and the complete sugar before making any selection. |

Use MolSysMT to verify entity identities and map author (`auth_asym_id`)
and archive (`label_asym_id`) chain IDs. In 3PGF the antibody heavy chain
has archive ID B and author ID H. The sugar has archive ID D and author
ID B. A selection by the letter B alone is ambiguous across conventions.
Check missing residues, tags, alternative sites and additives before
comparing receptor coordinates.

Start from the same 3PGF coordinates for all four network calculations.
Let R denote the receptor, S the sugar and F the antibody fragment. Retain
the same background and receptor springs. Keep both sugar units together.

| Model | Components retained | Interpretation |
| --- | --- | --- |
| R | MBP | Both partners removed at the deposited geometry |
| RS | MBP and maltose | Binder removed at fixed sugar occupancy |
| RF | MBP and antibody | Sugar removed while retaining the binder pose |
| RSF | All three | Deposited complex after the common preparation |

For the first mechanical observable X use the ANM variance of the distance
between two mapped domain centres. Freeze the anchor groups and the
projection along their separation before comparing networks. Check for
extra null modes. Compare `X(RSF) − X(RS)` with `X(RF) − X(R)`. Their
difference measures dependence on sugar occupancy in the model. The
deletion models are constructed controls. For an independent geometry
comparison use 1OMP and 1ANF only after verifying comparability.

For each sample containing the binder, remove any sugar from the geometry
used to measure cleft access. Compare that view with a second view after
also removing the binder. Keep the intact assembly as an occupation
control. Compare receptor-only views across all four sampled conditions.
Measure binder contacts, burial and any joint cleft at the antibody interface.
Repeat after relaxation and record contact loss. Use a matched contact
footprint and a similarly sized control patch to test specificity.

**Readout.** Report whether the binder effect persists across matched
representations and whether it changes with sugar occupancy. The published
affinity measurements provide context for AlloMT and BindingMT. An ANM
variance has no direct conversion to affinity. Verify the exact binder,
construct and assay conditions before associating a measurement with a
model. In the [first fixed-coordinate experiment](validation/2026-12-26-mbp.md#fixed-coordinate-result)
the independent stiffness model reproduced the raw cycle at both cutoffs.
The [contact and exposure measurements](validation/2026-12-26-mbp.md#geometry-and-interface)
use signed samples with an intrachain elastic control. The [location study](validation/2026-12-26-footprint.md)
tested seven other patches and separated the R–F sum from the effective
trace. With `FootprintSpring` use source Cα indices, preserve all receptor
contacts and report both normalizations. At effective trace the heavy-atom
footprint alone captured 32–92% of the mobile response at unit weight.
The [geometry comparison](validation/2026-12-26-mbp-geometry.md) repeated
the same patch locations in 1OMP and 1ANF. Six or seven of seven controls
gave a larger domain effect than the transferred antibody footprint in
every condition. The 1ANF RS to 3PGF RS contrast changed sign on matching
positions. Preserve both axes and the separate within-3PGF estimate.
Keep chemical preparation and experimental specificity open.

The [four-condition study](validation/2026-12-27-3pgf-antibody.md#primary-comparison)
retained both chains and compared atomic counts, binary support, Cα
distance and a local footprint. With maltose at 12 Å the respective
domain effects at equal effective stiffness were −1.265%, −1.335%,
−1.357% and −0.788%. The [transfer from 1TCD](validation/2026-12-27-3pgf-antibody.md#matching-and-transfer-from-1tcd)
uses the mean of the two subunit weights per model and cutoff.
It requires no fitted stiffness from 3PGF. The same binary contact
information enters both the simpler mobile model and its reference.

The [spring comparison](validation/2026-12-26-mbp-laws.md) varies receptor
weights and keeps the partner springs fixed. For a new mobile partner
report its cross contacts and the trace increment after eliminating its
degrees of freedom. Use `model.contact_weights` to check the active
receptor graph, the sum over unique pairs and the distribution across
distances. Record the raw responses before equalizing the receptor
traces. Exclude a singular receptor from paired response estimates even
when a partner stabilizes it. A drop in variance under positive coupling
is expected. Compare its magnitude with other locations and with an
experimental observable chosen independently of the calibration.

### MBP null comparison

At the same 3PGF geometry, retain the same receptor nodes, axes and
background in each model. Eliminate the mobile partners separately for
RS and RF. Let H denote each resulting receptor stiffness matrix in
the same units. Form the independent prediction
`H_add = H_RS + H_RF − H_R`. Check the common rigid motions, rank,
symmetry and stability before evaluating a variance. Use one displacement
metric, fixed scale and the full positive subspace.

1. With all direct sugar–antibody springs disabled, identical component
   springs and no shared eliminated nodes, verify that the relaxed joint
   operator agrees with H_add. Failure indicates a mapping, reduction or
   model-definition issue. Resolve it before interpreting the interaction.
2. Compute the same domain-distance variance X for H_add as for each
   observed operator. Report the raw cycle `X(RSF) − X(RS) − X(RF) + X(R)`,
   its independent prediction with `X(H_add)` replacing `X(RSF)`, and
   their difference `X(RSF) − X(H_add)`. Inverting H_add can already
   give a nonzero raw cycle.
3. Restore any direct partner contacts. If there are none and the
   component blocks remain unchanged, expect a zero residual within
   numerical tolerance. A residual calls for an accounting of changed
   springs, direct contacts and preparation. Test separately whether
   sampling and relaxation change the receptor geometry.

This control asks how far stiffness addition explains the mechanical
response. A vanishing residual is compatible with a remote response
through the receptor. Neither outcome determines thermodynamic linkage.

## From an interface to a remote response

| Owner and request | Comparison and decision |
| --- | --- |
| [BindingMT #101](https://git.uibcdf.org/MolI/bindingmt/issues/101) and [#102](https://git.uibcdf.org/MolI/bindingmt/issues/102) | Keep partner roles, burial, gained and lost contacts, distance across original contacts and domain separation. In the [MalK control](https://git.uibcdf.org/MolI/bindingmt/src/commit/5d3dcfb946a296bf442a23c47557de44314820c8/devguide/checkpoints/2026-12-14_malk_motion.md) domain closure and original-contact distances moved in opposite directions. Evaluate both. BindingMT owns any binding-specific energetic endpoint. |
| [PeptideMT #20](https://git.uibcdf.org/MolI/peptidemt/issues/20) | Compare the same pose represented as a footprint and as an explicit peptide. Include a geometry-only baseline and control placements. If sequences give identical nodes, springs and geometry, expect identical predictions. Retain the sequence limitation. |
| [TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204) | Redetect with and without the partner on every sampled C structure, with an identical receptor and probe within each pair. Distinguish direct occupation, a gate that remains closed after extraction, and a joint cleft supported by both partners. Compare receptor-only views across B and C ensembles for changes in sampled geometry. |
| [LandscapeMT #3](https://git.uibcdf.org/MolI/landscapemt/issues/3) | Preserve each condition, target distribution and valid support. Estimate populations or free energies only for appropriately sampled data. Keep thermodynamic linkage distinct from a change in mechanical compliance. |
| [AlloMT #41](https://git.uibcdf.org/MolI/allomt/issues/41) | Specify the remote reporter, intervention, expected observable and independent measurement before scoring. Compare direct occlusion, contact-only and explicit-partner models on the same receptor. Test matched control sites and preserve discordant outcomes. |

**Mutations and partner identity.** Cross each receptor variant with each
partner. Compare B and C within each structure before comparing those
changes across variants. In [PDZ3 with T-2F](erman_mutation_binding_review.md#mutation-contrast-and-allomt)
the four available receptor variants permit a double-mutant comparison.
Matching the observed atoms changed the magnitude of the contrast. Keep
both results. For CRIPT the double mutant is missing in this panel.

**Next molecular comparisons.** Treat 1TCD and 3PGF as calibration.
[NH-R5](validation/2026-12-27-amide-direction.md) found a geometric
advantage for local rotations. [NH-R6](validation/2026-12-27-amide-linear.md)
found that linearization increased the primary mean target error by
3.46° at full displacement. [NH-R7](validation/2026-12-27-amide-modal.md)
identified large local discrepancies on signed ANM samples even at
small global RMS. [NH-R8](validation/2026-12-27-amide-screen.md)
identified most large discrepancies by ranking local shape changes.
[NH-R9](validation/2026-12-28-amide-mixtures.md) compared two ways to
allocate checks on mixed modes. Sharing inspections across proposals
increased detection and fit time. The criterion has no independent
N–H or binding target. [Measure the cost of grouping fits](integrated_research_plan.md#cost-of-local-checks)
while keeping ligand springs fixed. Retain the separate absolute error
and site ordering criteria. Keep CRBP-I and calmodulin aside. Freeze new weights and
the observable conversion before evaluating another binding pair.
Record whether the test supplies a bound pose or a contact map and
give the same information to the baselines. If only binding affinities
are available, retain the system for a separate thermodynamic question.
For [KRAS](erman_mutation_binding_review.md#what-elastnetmt-already-computes)
separate mutation, nucleotide state and the addition of an inhibitor.
The [4AKE/1AKE control](validation/2026-12-27-distant-springs.md)
maps 214 receptor Cα atoms and both alternate positions of the 57
Ap5A atoms in the chain-A complex. Reuse the mmCIF source for ligand
calculations. The previously used ProDy target file contains only the
protein. The [signed weight controls](validation/2026-12-27-bridge-weight.md)
test whether the effect of adding Ap5A changes when the receptor has
more direct NMP–LID stiffness. Keep the NMP–core and LID–core results
separate because a transfer can change these responses in opposite
directions to the primary load.
Use the [ligand benchmark](validation/2026-12-27-ligand-resolution.md)
to separate node placement from the nominal and effective stiffness.
For a peptide, consider the
[AlloMT Aurora A and TPX2 comparison](https://git.uibcdf.org/MolI/allomt/issues/30)
only after matching the observed segment and phosphorylation state. Treat
those inspected reporters as calibration. Reserve another system or
independent measurement to test a prediction.

**Acceptance for AlloMT.** Supply the named comparison, per-subunit maps,
raw and common-axis estimates, partner roles, sensitivity to resolution,
pose, cutoff and spring weights, and missing evidence. On ensembles join
access and route support on the original structure indices. Test whether
the explicit partner improves agreement with a compatible independent
reporter over geometry and contact controls. Report agreement, disagreement
or insufficient evidence. Structural recovery, a proposed communication
route, binding affinity and a measured functional response answer different
questions.

## Method-specific evidence

| Source | What to reproduce or use as a comparison |
| --- | --- |
| [Szarecka, Xu and Tang (2007)](https://doi.org/10.1529/biophysj.106.102780) | Compare resolutions within a ligand. They tested three, four and six nodes for n-decanol in luciferase. Their heavy-atom control also changes the protein representation. |
| [Guarnera and Berezovsky (2016)](https://doi.org/10.1371/journal.pcbi.1004678) | [The configurational work implementation](validation/README.md#configurational-work-after-site-restraints-on-30-december-2026) adds harmonic restraints on all pairs in the binding site and evaluates modal intensities. The 1ATP control varies the site and mode window. The published magnitude remains to be reproduced. |
| [Kaynak, Findik and Doruker (2018)](https://doi.org/10.1021/acs.jpcb.7b10325) and [Kaynak and Doruker (2019)](https://doi.org/10.1021/acs.jcim.8b00946) | RESPEC motivates a separate residue-specific model with atomistic ligands. Evaluate B-factor agreement and frequency shifts on their respective scales. Static compliance is a different observable. |
| [Kumar and Jernigan (2021)](https://doi.org/10.3389/fmolb.2021.733148) | The [1V4S deletion control](validation/2026-12-31-development-cycle.md#4-ligand-and-higher-order-measurements) uses Cα and glucose atoms, a 7.5 Å cutoff and uniform springs. The full GNM gives 448 decreases. Figure 1 still needs the original inputs and plotted scale. Report trace-normalized shares separately. |
| [Erman (2022)](https://doi.org/10.1088/1478-3975/ac50ba) and [Senguler Ciftci and Erman (2026)](https://doi.org/10.1002/prot.70188) | Compare networks informed by atomic contact counts with explicit peptide atoms and a relaxed reduction. The [review and local results](erman_mutation_binding_review.md) distinguish the two models and the unresolved Figure 4 comparison. |
| [Huang, Lai and Liu (2022)](https://doi.org/10.1021/acs.jcim.2c00138) | The unified ANM includes side-chain information and ligand heavy atoms. Compare the effect of resolution. A generic mixed-node ANM needs separate qualification before using the published uANM name. |
| [De Los Rios et al. (2005)](https://doi.org/10.1529/biophysj.104.055004) | PDZ normal modes motivate an independent peptide-binding comparison with a remote experimental reporter. |
| [Zen et al. (2010)](https://doi.org/10.1186/1472-6807-10-26) | Compare interfacial mobility of the isolated subunit and the subunit coupled to its partner. Test the relaxed reduction against an independent block calculation. |
| [Dasgupta and Tiwari (2022)](https://doi.org/10.1007/s12551-022-01026-5) | Review of explicit and implicit protein partners. Use it to define comparisons and cite primary sources for any implemented method. |

Record the method actually used through [Ackredit](../ACKREDIT_GUIDE.md).
For each implemented protocol keep its DOI, authors, method role, settings,
reference revision, actual software versions and tests. Credit generic
GNM, ANM, reduction and perturbation methods on their own branches.
A literature survey creates no runtime credit. The
[naming criteria](cryptic_pocket_tracking_plan.md#method-names-and-scientific-credit)
also apply to ligand and interface methods.

### Residue-specific and unified networks

Use the [F47G and 1ATP comparisons](validation/README.md#bounded-path-searches-on-29-december-2026)
as controls for representation and atom mapping. They exercise binary
and count springs, Cα nodes, mobile ATP atoms and peptide deletion.
Two additional models need independent reference calculations.

The [3UUO baseline](validation/2026-12-31-representation.md#5-transfer-between-3uuo-copies)
uses [B-factor transfer and ordered frequency shifts](../docs/contents/user/models/analysis_workflows.md#compare-measured-b-factors-and-frequency-shifts).
Retention increased correlation for both laws, but increased prediction
error with uniform springs. Test the published definitions separately
against these frozen controls. The [independent curvature checks](../tests/physical/test_partner_frequencies.py)
cover central springs, including finite differences for all three blocks.

The [three-target transfer](validation/2026-12-31-transfer.md#3-transfer-across-families)
now compares both laws with inverse weighted degree. Preserve both
observations and the calibration digest. Test assembly context on 1STP
before changing the fitted scale. The [dimer and Fab scans](validation/2026-12-31-transfer.md#6-compare-a-dimer-and-an-antibody-complex)
locate frequency sensitivities on both sides. Test the segment missing
after A165 in 3PGF. The [PDZ3 peptide edits](validation/2026-12-31-transfer.md#7-edit-the-peptide-on-each-pdz3-template)
support a within-template comparison to Ala. The reciprocal edits
require a new, independently specified preparation.

The [atomic distance spring](validation/README.md#mixed-resolution-atomic-distance-springs-on-30-december-2026)
now supplies a working baseline with virtual sites in each protein
residue and atomistic ligand nodes. Its exponential kernel can be
compared to future implementations on exactly the same node axis.
The RESPEC supplement provides the complex panel and parameter sweeps.
The uANM supplement provides B-factor comparisons for RESPEC and uANM
in CASF-2016 and a PDE10A example with PDB 3UUO. Save both papers'
definition of the effective B factor and ligand interactions as soon
as the main methods sections are available.

1. **RESPEC.** [Kaynak, Findik and Doruker](https://pubmed.ncbi.nlm.nih.gov/29268615/)
   define virtual heavy-atom sites within each residue, cumulative
   distance-dependent force constants and an effective experimental B
   factor. Recover the pair kernel, its units, exclusions, normalization
   and rule for aggregating experimental values. Check the receptor,
   receptor–ligand and ligand–ligand blocks separately on a small
   example. Compare predicted and experimental values for the same sites
   in the free protein and intact complex. Keep the frequency-shift
   experiment separate from the B-factor fit.
2. **Unified ANM.** [Huang, Lai and Liu](https://doi.org/10.1021/acs.jcim.2c00138)
   include side-chain information and ligand heavy atoms. Recover the
   directional blocks and fitted parameters. Test their Hessian against
   independent energy differences, then use the authors' supplementary
   B-factor comparison to choose a matched reference. Hold receptor
   geometry fixed when varying ligand occupancy. An allosteric free
   energy requires a separate derivation and check of the cycle.

For each model, use public MolSysMT operations for atom membership,
distances, B factors and source identities. Keep the mechanical kernels
in ElastNetMT. Report whether the reference equations and numerical
checks are available before attaching the published name or recording
its method through Ackredit.
