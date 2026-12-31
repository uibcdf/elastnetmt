# Mutation and binding in Erman's elastic networks

**Literature review and local PDZ3 check · updated 31 December 2026**

The [integrated research plan](integrated_research_plan.md#1-mutations-and-binding-partners)
uses this check to prioritize the next mutation and peptide comparisons.

For the [partner study](binding_partner_effects_plan.md), start with a
paired measurement on a named receptor contact or residue pair. Ask how
each mutation changes the response to adding a partner at fixed receptor
coordinates. Then ask whether this change tracks a separately measured
functional effect. The PDZ3 panel below permits the mechanical comparison
for one peptide. A published fourth-order peak remains unresolved.

## Which model responds to which change?

| Source | What it adds to the study |
| --- | --- |
| [Erman, 2022](https://doi.org/10.1088/1478-3975/ac50ba) | Atomic contacts in a coordination shell inform the Kirchhoff matrix. The paper treats PDZ mutations and nucleotide-dependent KRAS dimerization. Check how side-chain packing changes both the edge set and the number of contacts per edge. |
| [Hacisuleyman, Yuret and Erman, 2025](https://doi.org/10.1016/j.jmb.2025.169075) and [Erman, 2025](https://doi.org/10.1088/1478-3975/ae1dc1) | Separate MD estimates of coupling and entropy for KRAS G12D from the extension of GNM correlations with local, allosteric and structural terms. Use comparable observables and retain their time and ensemble assumptions. |
| [Erman, February 2026](https://doi.org/10.1088/1478-3975/ae3e49) | Compare KRAS G12D, Q61H and adagrasib using dynamic distance, contact centrality and entropy sensitivity. All three derive from the same network response. Count them as related evidence. |
| [Erman on pathway redundancy](https://doi.org/10.1103/wsf9-5b8b), [Senguler Ciftci and Erman on nucleotides](https://doi.org/10.1002/prot.70146) and [the KRAS G12D analysis](https://doi.org/10.1088/1478-3975/ae9e79), 2026 | Spanning trees describe the distribution of connections in a weighted graph. Compare local redistribution with global summaries. A tree probability alone gives neither a structure population nor a transition rate. |
| [Senguler Ciftci and Erman, October 2026](https://doi.org/10.1002/prot.70188) | Include a mobile peptide explicitly, eliminate its nodes by a Schur complement, then compare two-, three- and four-residue observables. The quartet depends on the choice of anchor. |
| [Demirtaş, Erman and Haliloğlu, November 2026](https://doi.org/10.1073/pnas.2612667123) | Sequence-based GNM-TE integrates coevolution and transfer entropy across 29 cases. Test any added value against a structure-only baseline. ElastNetMT's [entropy_transfer](../elastnetmt/communication.py) uses overdamped GNM correlations. A sequence alignment, coevolution model and their controls would be additional inputs. |

A residue label change at unchanged Cα positions, edges and weights leaves
the GNM invariant. For the 2022 study, obtain contacts through MolSysMT.
Test a binary Cα network, a binary residue graph from atomic contacts and
a contact-weighted graph on that same support. A Cα cutoff applied first
can remove side-chain contacts. Check the paper's full contact definition,
atom policy, exclusions and normalization before using its method name.
This is distinct from adding explicit partner nodes as in
[Kumar and Jernigan](https://doi.org/10.3389/fmolb.2021.733148) or the
2026 PDZ3 calculation. Carry mutation and binding as independent factors.

## What ElastNetMT already computes

For a connected scalar GNM in reduced units, let C be the pseudoinverse
of the Laplacian. With all positive modes,
`R(i,j) = Cii + Cjj − 2 Cij` is the dynamic distance in the February
study. [get_relative_fluctuations](../elastnetmt/_private/network_analysis.py)
returns that quantity. It measures mean-square relative displacement.
For an existing edge of weight w, its probability of inclusion in a
weighted spanning tree is `w R(i,j)`. The probabilities sum to N − 1 over
undirected edges. [Spanning-tree statistics](../elastnetmt/spanning_trees.py)
now calculates these marginals, the log partition, tree entropy and
probabilities of supplied routes. [Numerical controls](validation/README.md#weighted-spanning-trees-on-29-december-2026)
verify this identity and the full tree distribution on five nodes.
Preserve raw values alongside any within-structure standardization.

Use the [Trp-Cage example](../docs/contents/user/cookbook/spanning_trees.ipynb)
to check route coverage before using the same paths on variants. Match
the endpoints and intermediate nodes by atom identity. Report lost
contacts separately. Dropping an unavailable route and renormalizing
the others changes the question. The analysis uses a complete molecular
GNM on the chosen graph, so a change of partner can change a route
probability even if every spring on that route has its original weight.
See the [1ATP peptide deletion](validation/README.md#receptor-routes-in-1atp)
for a control with fixed ATP and manganese membership.
The [bounded searches](validation/README.md#bounded-path-searches-on-29-december-2026)
now retain every eligible simple route through the declared node count.
The [villin comparison](../docs/contents/user/cookbook/tree_path_changes.ipynb)
shows how an entropy difference can change sign when the comparison
is restricted to surviving paths. The published KRAS comparisons,
probability-based pruning, signal-to-noise analysis and thermal scans
remain separate work.

For the next small-molecule comparison, keep GDP present in both
[6MBU](https://www.rcsb.org/structure/6MBU) and
[9O0R](https://www.rcsb.org/structure/9O0R). Separate receptor geometry
from the effect of removing adagrasib at the coordinates of 9O0R. Resolve
the February paper's reference choice first. Section 3.3.2 describes E31
and the Figure 4 caption specifies G12. Retain both profiles explicitly.
For mutation use [6GOD](https://www.rcsb.org/structure/6GOD) and
[6GOF](https://www.rcsb.org/structure/6GOF) with the same GTP analogue
(GppNHp). Verify construct, missing residues, ions and nucleotide identity
for each comparison. Do not pool the nucleotide and inhibitor contrasts.

## PDZ3 panel

Check the deposited chains for the eight structures associated with
[Raman, White and Ranganathan](https://doi.org/10.1016/j.cell.2016.05.047).
Seven include a peptide. 5HET is free G330T. Add the older
[1BFE reference](https://doi.org/10.1016/S0092-8674%2800%2981307-0)
separately. Its receptor has 110 observed Cα nodes, fewer than the other
structures. A dash indicates a missing comparison in this panel.

| PSD-95 PDZ3 | Free | CRIPT | T-2F |
| --- | --- | --- | --- |
| Wild type | [1BFE](https://www.rcsb.org/structure/1BFE) | [5HEB](https://www.rcsb.org/structure/5HEB) | [5HED](https://www.rcsb.org/structure/5HED) |
| G330T | [5HET](https://www.rcsb.org/structure/5HET) | [5HEY](https://www.rcsb.org/structure/5HEY) | [5HF1](https://www.rcsb.org/structure/5HF1) |
| H372A | — | [5HFB](https://www.rcsb.org/structure/5HFB) | [5HFC](https://www.rcsb.org/structure/5HFC) |
| G330T/H372A | — | — | [5HFF](https://www.rcsb.org/structure/5HFF) |

**Residue identity.** The [October abstract](https://onlinelibrary.wiley.com/doi/10.1002/prot.70188)
calls the proposed pivot Thr332. All nine files give Asp at chain A
position 332, also described in an [independent PDZ3 experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC3935999/).
Keep the PDB residue number and observed name. A name discrepancy alone
cannot change this coordinate-based calculation.

## Fixed-coordinate peptide check

The [replay and numerical record](validation/README.md#pdz3-peptide-control-on-26-december-2026)
use the defaults from [FOURTHS.ipynb](https://github.com/fatmasenguler/laplacian-minor-hierarchy/blob/990c1cbdee23cf979dcf32204037f672f51dcc7e/FOURTHS.ipynb)
linked through the [authors' archive](https://doi.org/10.5281/zenodo.22172172).
Use chain A Cα nodes and chain B heavy atoms, no periodic images and
`w = exp(−d / 1 Å)` for distances up to 7.8 Å. B is the receptor at the
deposited coordinates. C adds the observed peptide and retains its effect
through `reduce(..., environment_motion="relaxed")`. Use the full spectrum.
All entries below are in reduced network units. The count is for the
observed peptide alone.

| Complex | Atoms | R(330,372) B | R(330,372) C | χ B | χ C |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5HEB | 49 | 26.608 | 21.113 | 0.09043 | 0.12398 |
| 5HED | 68 | 61.422 | 15.584 | 0.15525 | 0.08566 |
| 5HEY | 68 | 60.544 | 22.948 | 0.14156 | 0.11890 |
| 5HF1 | 60 | 37.053 | 13.798 | 0.10158 | 0.07877 |
| 5HFB | 47 | 26.570 | 20.618 | 0.09483 | 0.12815 |
| 5HFC | 63 | 26.592 | 18.139 | 0.09645 | 0.12177 |
| 5HFF | 63 | 37.137 | 14.056 | 0.10276 | 0.08794 |

In every complex R(330,372) fell on adding the peptide. No receptor pair
variance increased beyond tolerance, consistent with the
[1TCD control](binding_partner_effects_plan.md#1tcd-protein-partner-control).
The normalized quartet index can move in either direction. The two wild
type comparisons even give opposite signs for the change in χ. Crystal
geometry, peptide sequence and atom coverage all differ between them.

For χ fix i = 320 and take a,b from (330, 372, 332). Construct the
three-by-three Gram matrix `K(a,b) = (R(i,a) + R(i,b) − R(a,b)) / 2`.
Divide det K by the product of its diagonal entries. An independent check
uses principal minors of the full complex Laplacian L. With M(S) the
determinant after deleting rows and columns in S, and Q the quartet,
`χ = M(Q) M({i})² / ∏ₐ M({i,a})`. Use log determinants to avoid underflow.

The [public implementation](../docs/contents/user/models/analysis_workflows.md#compare-fluctuation-origins-and-anchored-sites)
accepts three or four nodes and records the original atom identities.
The [31 December replay](validation/2026-12-31-anchored-pdz3.json)
checks the normalized determinant against independent principal minors
for the deposited systems and the common-node comparison.

**Figure 4 remains open.** At 332 the 5HEB and 5HED values give
`χ(5HED) − χ(5HEB) = −0.03832`. Neither raw value nor this difference
recovers the reported peak near 0.40. The [other fourth-order notebook](https://github.com/fatmasenguler/laplacian-minor-hierarchy/blob/990c1cbdee23cf979dcf32204037f672f51dcc7e/compute_Rijkl.ipynb)
uses a Cα selection and a complementary index. Preserve the exact node set,
anchor and convention. Check the original figure data and plotting
transformation before naming a reproduction. The 25-model 5HED supplement
concerns a second-order profile.

### Two readings of Figure 4

The [article text and Figure 4 caption](https://doi.org/10.1002/prot.70188)
specify different fixed triads. The text sweeps j with i = 330, k = 372
and l = 322. The caption sweeps l with i = 320, j = 330 and k = 372.
The index distinguishes i. The order of the three other sites leaves
the normalized determinant invariant. We therefore compared the two
readings and two intermediate choices at unchanged network settings.

The [seven-complex scan](validation/2026-12-31-pdz3-quartets.json) includes
all five plotted transitions. In each column the first position is the
anchor. Each cell gives χ at mediator 332 in the second complex minus
χ at 332 in the first. The caption column preserves the original test.

| First → second | 320, 330, 372 (caption) | 330, 320, 372 | 322, 330, 372 | 330, 322, 372 (text) |
| --- | ---: | ---: | ---: | ---: |
| 5HEB → 5HED | −0.03832 | +0.02213 | +0.00608 | +0.06533 |
| 5HEB → 5HEY | −0.00509 | −0.03123 | +0.06283 | +0.02611 |
| 5HEB → 5HF1 | −0.04521 | +0.03707 | −0.02003 | +0.06779 |
| 5HFC → 5HFF | −0.03383 | +0.07303 | −0.02809 | +0.16360 |
| 5HEB → 5HFB | +0.00417 | +0.00115 | +0.01241 | −0.00565 |

Changing the anchor alone reverses the 5HEB → 5HED sign. With the
anchor held at 330, replacing 320 with 322 further changes the magnitude.
For the caption and text conventions, the absolute contrast at 332 ranks
55th and 113th respectively among 113 shared positions (300–415 excluding
the three fixed sites). Across all twenty contrasts the largest absolute
change occurs elsewhere. Taking the complement or reversing the subtraction
leaves those absolute ranks unchanged.

The 28 values at mediator 332 agree with independent principal minors of
the unreduced Laplacian to within 6.5 × 10⁻¹³. Other mediator values use
the Gram determinant on the relaxed receptor. This checks the stated
mathematical choices. The original figure data, molecular preparation
and plotting operations are still required to reconcile the profiles.
Retain both readings without fitting any new scale to the peaks.

Run [the scan](../devtools/pdz3_quartets.py) with
`python -m devtools.pdz3_quartets /data/structures`. Its
[offline checks](../devtools/tests/test_pdz3_quartets.py) replay every
contrast by residue identity, verify the input hashes against the first
study and exercise reordered and missing mediator positions.

## Mutation contrast and AlloMT

For T-2F compute `X(5HFF) − X(5HF1) − X(5HFC) + X(5HED)` separately in
B and C. Repeat after intersecting receptor residue numbers and peptide
(residue number, atom name) pairs across the four structures. The shared
set has 117 Cα nodes and 58 peptide atoms. This sensitivity check removes
observed atoms from some structures and leaves some side chains partial.

| Node set | R contrast B | R contrast C | χ contrast B | χ contrast C |
| --- | ---: | ---: | ---: | ---: |
| As observed | +34.91493 | −2.29666 | +0.05997 | −0.02694 |
| Shared | +34.91493 | −0.12641 | +0.05997 | −0.00583 |

For R(330,372), subtracting B from C gives −37.21160 on observed
nodes and −35.04135 on shared nodes, using unrounded values from the
[saved record](validation/2026-12-26-pdz3-partners.json). In the latter
case B contributes +34.91493 before subtraction and C contributes only
−0.12641. The large difference therefore depends mainly on the behaviour
of the four extracted receptors. B retains their distinct bound geometries.

The complex contrast depends strongly on atom coverage. The change in
the χ contrast on adding peptide (C minus B) is −0.08692 as observed
and −0.06580 on the shared set. Each construct still has its own
receptor geometry. The [fixed-backbone control](validation/2026-12-26-p1.md#pdz3-results)
shows that the mutation cycle is sensitive to this choice.

In the [MBP comparison](validation/2026-12-26-mbp-laws.md) the same
receptor contacts receive binary weights or counts of heavy-atom pairs.
At 5 Å both weightings retain the domain response on 370 nodes and both
lose a constraint in 1ANF on the shared 357-node axis. Check atom and
residue coverage, graph stability and weight normalization separately
before interpreting a mutation at an interface.

For [AlloMT #41](https://git.uibcdf.org/MolI/allomt/issues/41) carry the
two scales, node maps, missing comparisons and sensitivity together. Use
the observed quartet for calibration. Reserve an independent remote
reporter and matched experimental conditions for a prediction.
[AlloMT #14](https://git.uibcdf.org/MolI/allomt/issues/14) handles
functional mutation cycles through `assess_mutation_epistasis` on measured
`FunctionalVariant` records. Keep these mechanical contrasts separate
from assay values, binding free energies and functional rescue. The CRIPT
cycle is incomplete here.

For pocket tracking, use the same comparison on a prespecified gate pair.
Join it to [paired TopoMT observations](cryptic_pocket_tracking_plan.md)
with and without the partner for each sampled structure. A decrease in
relative fluctuation alone gives no opening direction or probability.
Record only the criteria and structures actually used via
[Ackredit](../ACKREDIT_GUIDE.md).

## Variant comparison

**First implementation.** [AtomicContactSpring](../elastnetmt/springs.py)
and the [PDZ3 script](../devtools/pdz3_contact_comparison.py) implement the
[contact comparison](validation/2026-12-26-p1.md#pdz3-results). With raw
4.5 Å counts, the C − B cycle is −0.011366 for the shared deposited
nodes and +0.002039 for the same identities prepared on 5HF1. In the
latter case the stiffness cycle vanishes to numerical precision. Further
backbones and side-chain preparations remain necessary.

Keep the recorded exponential GNM as a replay
control. Use R(330,372) on the shared receptor and peptide node set as the
primary mechanical readout for T-2F and the deposited coverage as a
sensitivity check. Record both sites as intervention sites. A remote test
needs a different reporter chosen before scoring.

| Change one factor | Hold fixed | Diagnostic |
| --- | --- | --- |
| Residue label only | Coordinates, nodes, edges and weights | Recover identical matrices and pair fluctuations. |
| Side-chain packing | Backbone, peptide pose, preparation rule and contact definition | Compare matched variant preparations. Record missing atoms, alternative placements, clashes and exclusions. |
| Contact support | Prepared coordinates and unit edge weights | Compare the Cα graph with a residue graph built from atomic contacts. Retain gained and lost edges. |
| Contact multiplicity | The same atomic-contact graph | Compare unit and count-based weights at a declared scale. Include a common total stiffness control to separate global scaling from redistribution. |
| Receptor geometry | Sequence, partner treatment and mapping rule | Compare compatible backbones prepared for the same variant. Leave this effect unresolved if only unmatched crystal structures exist. |
| Partner | Each prepared receptor and its internal springs | Compare B and C, then the four T-2F variants. Keep other bound species identical. |

Use the common node map to compare outputs. Retain the actual side-chain
chemistry when building contacts, including atoms unique to a substitution.
If matching by truncation removes relevant atoms, identify that model as
a coverage control. Document the contact rule and exclusions independently
of the 2022 paper until the full published convention has been verified.

Save the four B and C values and their differences before calculating
the cycle. Compare with the [additive stiffness control](binding_partner_effects_plan.md#additive-stiffness-control).
The [GNM decomposition](validation/README.md#pdz3-contact-count-replay)
recovered the 4.5 Å fluctuation cycle on 5HF1 through inversion alone.
At 5 Å changes in the raw springs partly offset this term. On the
deposited common nodes the additive raw prediction would assign
negative weights. Only the combined stiffness and inversion terms could
be separated there.

Across [twelve matched settings](validation/README.md#mutation-cycle-robustness-on-29-december-2026),
the 5 Å prepared binary GNM assigned identical weights before and
after H372A on both sequence backgrounds. The count law detected five
changes on each. This identifies a loss of sensitivity to the edit in
one representation. The comparison uses the project's contact rules.

Repeat across the prespecified preparation and network choices. Report
unstable signs and any loss of support. A cycle with a missing arm remains
unavailable. Only independent matched assays can test a functional
interaction. The Figure 4 discrepancy stays open independently of these
second-order checks.
