# Peptide representation and the PDZ3 mutation cycle · 27 December 2026

**PDZ3-R1 · Calibration design** for the [representation benchmark](../binding_partner_effects_plan.md#representation-benchmark).
ElastNetMT owns the mechanical comparison under [#10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
The intended readers include AlloMT, BindingMT and PeptideMT. The
[first contact comparison](2026-12-26-p1.md#pdz3-results) and the
[ligand benchmark](2026-12-27-ligand-resolution.md) informed this design.
All four structures and the common backbone belong to one inspected family.

## Question and primary comparison

Does a reduced representation of T-2F preserve the effect of both PDZ3
substitutions on the mechanical response to the peptide? A small error
on the combined contrast could hide large errors on individual variants.

At each deposited geometry define B by removing the peptide without
relaxing the receptor coordinates. In C include a mobile peptide or
its stated mechanical proxy. For the scalar Gaussian network model
(GNM) let X = R(330,372) = G₃₃₀,₃₃₀ + G₃₇₂,₃₇₂ − 2G₃₃₀,₃₇₂ where G
is the pseudoinverse of the Kirchhoff matrix in reduced units. Use all
positive modes. Record B, C and D = X(C) − X(B) for each variant. For any
quantity Y use the same signed contrast

```text
Δ²Y = Y(G330T/H372A) − Y(G330T) − Y(H372A) + Y(WT)
```

The primary score is |Δ²D(model) − Δ²D(heavy)| with the shared nodes,
7.8 Å unit Cα receptor and matched effective stiffness. Report Δ²B,
Δ²C, Δ²D and the maximum absolute D error over the four variants
alongside it. Use raw reduced units throughout. Keep the zero-change
prediction D = 0 as a baseline. Expect D ≤ 0 for positive additions.
The cycle can have either sign. There is no experimental equivalence
margin, independent functional reporter or complete free-state panel.

## Inputs and controls

- Use the [source hashes](2026-12-26-pdz3-partners.json) and
  [P1 maps and preparation receipts](2026-12-26-pdz3-contacts.json)
  in the order 5HED, 5HF1, 5HFC and 5HFF. Take structure 0, chain A
  for the receptor and B for T-2F, blank or A alternate positions,
  without periodic images. Omit solvent, ions, caps and hydrogens.
  Keep deposited residue numbers. No protonation or charge parameters
  enter the model.
- Intersect the receptor Cα and peptide heavy atom keys across the four
  deposits, keeping 117 and 58 nodes respectively. Repeat with each
  deposit's observed nodes. Rebuild the four P1 variants on 5HF1 as a
  separate control. Retain the previous incomplete 5HED preparation in
  P1. Use only a complete quartet. No additional side chains are filled
  on the peptide.
- Compare the mobile heavy reference with the backbone (N, Cα, C, O)
  and one Cα per represented residue. Use unit springs within the
  peptide and across the interface within 7.8 Å before matching.
  Also compare two receptor-only proxies. Define the site by receptor
  heavy atoms within 4.5 Å of the retained peptide heavy atoms, restricted
  to retained receptor residues. Reinforce existing edges inside it or
  add a restraint to every unordered site pair. Use the same site for
  both proxies and freeze the 5HF1 site across prepared variants.
- Repeat on a receptor weighted by raw heavy-atom contact counts within
  4.5 Å, preserving the 7.8 Å peptide rule. Separately use a uniform
  7.5 Å network for all three edge classes. Compare raw cycles only
  within a receptor law. Keep the same B in every comparison within a
  law, geometry and variant.

## Matching and rejection rules

Run unit, equal total cross weight and equal T = tr(L_eff − L_B) / 2
as separate comparisons. L_eff is the Schur complement after relaxing
the mobile peptide. Fit a single positive factor on cross springs up
to 64. For site proxies distribute the target uniformly as extra weight
over the specified pairs. Keep every receptor spring unchanged before
adding the perturbation. The reference supplies both targets and site
information. No R value enters matching.

Check the two 7.8 Å heavy references against P1. Compare full and
relaxed receptor pair fluctuations, and independently solve the intact
network under a balanced load at 330 and 372. Require one null mode,
nonincreasing pair fluctuations and absolute error at most 10⁻⁸ in the
responses and matched targets. On 5HF1 check stiffness cycles as well
as response cycles. The common Cα networks must be invariant across
labels. Preserve failures and withhold the affected comparison on
missing variants, disconnected graphs, changed mappings or unmet targets.
Use one numerical thread, no sampling, and a 3 GiB memory limit per run.
No inference over families or replicate-based confidence interval is
available. A new family split and a prespecified independent measurement
are required for the [prediction test](../integrated_research_plan.md#paired-evaluation-rule).

## Method provenance

The [Ackredit export](2026-12-27-pdz3-resolution.bib) comes from the
[calculation](2026-12-27-pdz3-resolution.json). Keep the usage roles
in the JSON beside the bibliography. A citation in the manuscript
needs the following qualifications.

| Contribution | What entered PDZ3-R1 | Limit of the attribution |
| --- | --- | --- |
| [Raman, White and Ranganathan, 2016](https://doi.org/10.1016/j.cell.2016.05.047) | X-ray structures, residue identities and T-2F comparison | Experimental structures. No binding data enter the score. |
| [Bahar, Atilgan and Erman, 1997](https://doi.org/10.1016/S1359-0278%2897%2900024-2) | Scalar GNM and thermal covariance | Reduced units. No experimental scale fitting. |
| [Woodcock and colleagues, 2008](https://doi.org/10.1063/1.3013558) and [Senguler Ciftci and Erman, 2026](https://doi.org/10.1002/prot.70188) | Relaxed subsystem reduction and its use for a mobile PDZ3 peptide | The pair study uses different spring weights. The [fourth-order peak](../erman_mutation_binding_review.md#fixed-coordinate-peptide-check) remains unresolved. |
| [Erman, 2022](https://doi.org/10.1088/1478-3975/ac50ba) | Atomic contact projection into residue weights | Adaptation with a 4.5 Å heavy-atom cutoff, raw counts including adjacent groups, and separate peptide edges. |
| [Kumar and Jernigan, 2021](https://doi.org/10.3389/fmolb.2021.733148) | Bound-coordinate deletion with a common 7.5 Å unit network | Adaptation to T-2F and a relative pair fluctuation. The weight-matched extensions are local controls. |
| [Guarnera and Berezovsky, 2016](https://doi.org/10.1371/journal.pcbi.1004678) | Harmonic restraint of every pair of binding-site residues | Adaptation to a scalar network. No published allosteric potential is computed. |
| [AlloMT partner comparison](https://git.uibcdf.org/MolI/allomt/issues/41) | Uniform addition to existing internal site edges only | Adapted reference implementation with the original source digest. AlloMT is not an execution dependency. |

MolSysMT supplies structures, selections, coordinate correspondence,
contact searches and prepared variants. Its own capture retains the
amino-acid reference data and alignment method used during preparation.
ElastNetMT supplies the mechanical operators. The choice of nested peptide
subsets, the two matching rules, the error comparisons and the joint
panel are study decisions. Method credit does not establish novelty.

## Exploratory controls chosen after the first run

The initial analysis checked for a zero stiffness cycle on every prepared
network. That assumption failed for the two weight-matched footprints
on the receptor with atomic contact counts. Their largest absolute matrix
entries were 0.188462 and 0.084861. The same 19 residues had 39, 40, 38
and 39 internal edges respectively. Keep these observations. Freezing
the site leaves the support of the increment free to change.

1. Reconstruct the predicted stiffness cycle from the actual edge lists
   and the weight per edge, independently of the response. Require the
   predicted and measured maxima to agree within 10⁻⁸. Repeat the two
   matches with the intersection of these edge lists on the prepared
   models. Check for a zero stiffness cycle when all four increments
   coincide. The response cycle may persist after inversion.
2. In the deposited shared panel, 5HFC alone excluded residue 330 from
   the footprint. Repeat the two site proxies at matched T on the primary
   receptor graph using either the intersection or the union of the
   four residue sets. Keep every receptor graph and variant target
   unchanged. Use this as a sensitivity check for the site definition.
   Neither set is available from a single unobserved pose.

For these additional controls solve the balanced load on the receptor
matrix directly. First recover the original proxy responses using that
same calculation. Keep the primary scores and all follow-up results
separate.

## Results

**On the shared deposited structures, 28 backbone atoms recovered the
heavy-atom cycle most closely at matched effective stiffness.** Seven
Cα atoms had a similar maximum error on any one variant. Reinforcing
the binding site gave a much larger error for H372A. These comparisons
are conditional on a known pose and the reference stiffness of each
complex.

### Primary comparison

![Signed errors by variant and mutation cycles for four representations at matched stiffness](2026-12-27-pdz3-resolution.svg)

**Figure 1.** A shows D(model) − D(heavy) on the 7.8 Å Cα receptor.
The colour scale is symmetric about zero. B gives Δ²D with a common
heavy-atom reference. Each row uses the same four complexes. The
discrepancies are deterministic differences between models.

| Variant | B | C heavy | D heavy | D backbone | D Cα | D existing edges | D all site pairs |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| WT | 0.207818 | 0.067961 | −0.139857 | −0.145957 | −0.137121 | −0.135336 | −0.130902 |
| G330T | 0.187039 | 0.063825 | −0.123214 | −0.128877 | −0.129522 | −0.123742 | −0.110393 |
| H372A | 0.170915 | 0.081303 | −0.089612 | −0.097791 | −0.081521 | −0.046571 | −0.041738 |
| Double | 0.185675 | 0.063256 | −0.122419 | −0.128536 | −0.120111 | −0.123691 | −0.114121 |

For this panel Δ²B = +0.035539. Columns headed T use matched effective
stiffness. Matching the cross sum and T are separate operations. The last
two columns are absolute errors at matched T relative to the mobile heavy
model. The no-change prediction has cycle error 0.049449 and maximum
variant error 0.139857.

| Peptide model | Δ²D unit | Δ²D cross sum | Δ²D at T | Δ²C at T | Cycle error | Max variant error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Heavy | −0.049449 | −0.049449 | −0.049449 | −0.013911 | 0 | 0 |
| Backbone | −0.043561 | −0.047393 | −0.047825 | −0.012286 | 0.001625 | 0.008179 |
| Cα | −0.017727 | −0.045621 | −0.046189 | −0.010650 | 0.003260 | 0.008091 |
| Existing edges | −0.043747 | −0.110068 | −0.088714 | −0.053175 | 0.039264 | 0.043041 |
| All site pairs | −0.089239 | −0.113024 | −0.092892 | −0.057353 | 0.043443 | 0.047875 |

Each heavy entry repeats the same reference. The heavy models had
270–295 cross edges and T from 121.50 to 132.91. At matched T the
backbone needed cross weights of 2.10–2.19 on 131–147 edges. The Cα
models needed 8.76–9.22 on 33–37 edges. Thus a reduced node selection
with unit weights and the same selection after calibration can give
very different answers. Comparing only the cycle also conceals large
errors. With unit additions on existing edges the cycle error was
0.005702 despite a WT error of 0.069009.

### Coverage and sensitivity

The [crystallization peptide](https://doi.org/10.1016/j.cell.2016.05.047)
has sequence TKNYKQFSV. The common segment runs from Asn3 through Val9.
Asn3 and Lys5 have incomplete side chains on this axis. The heavy model
keeps Val9 OXT. The backbone model uses four atoms per residue. The
observed heavy selections have 68, 60, 63 and 63 atoms respectively,
with a partial Lys2 in WT and the double. The observed comparison also
adds one receptor Cα to WT. It measures the combined effect of coverage
changes.

Each row gives Δ²D at matched T. Read across each receptor law separately.
The last row uses the four prepared variants on the single 5HF1 backbone.

| Geometry and receptor | Heavy | Backbone | Cα | Existing edges | All site pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Deposited observed, 7.8 Å | −0.057934 | −0.054331 | −0.049890 | −0.094047 | −0.089217 |
| Deposited shared, 7.5 Å | −0.077904 | −0.073357 | −0.067359 | −0.115857 | −0.117226 |
| Deposited observed, 7.5 Å | −0.087956 | −0.080250 | −0.070763 | −0.122368 | −0.112817 |
| Deposited shared, counts | −0.011366 | −0.011497 | −0.010203 | −0.013055 | −0.012761 |
| Deposited observed, counts | −0.013533 | −0.012949 | −0.011106 | −0.012845 | −0.012353 |
| Prepared, counts | +0.002039 | +0.002076 | +0.001947 | +0.001290 | +0.001680 |

Across the six deposited comparisons, the backbone had the smallest
matched T cycle error among the four alternatives. All six comparisons
reuse the same four deposits. On the prepared backbone both Cα receptor
laws gave identical responses across variants, including zero cycles for
every model. Raw receptor contact counts reversed the sign of Δ²D when
moving from deposited to prepared structures for every representation.
This dependence on preparation limits a sequence-specific interpretation.

### How much depends on the site definition?

The four primary sites contain 17, 19, 15 and 17 residues. At matched T
the largest individual error for both site proxies occurs in H372A.
Changing which residues are allowed into the proxy changes Δ²D even
when the mobile reference remains fixed at −0.049449.

| Site definition on the deposited structures | Existing edges | All site pairs |
| --- | ---: | ---: |
| Contacts in each structure | −0.088714 | −0.092892 |
| Intersection of all sites, 15 residues | +0.005098 | −0.002775 |
| Union of all sites, 19 residues | −0.029756 | −0.030678 |

The intersection excludes 330 and the union includes it. Positions
318, 332 and 400 also differ between these sets. The comparison cannot assign
the change to residue 330 alone. The site definition can even determine
the sign for the existing-edge proxy. The two common sets use information
from all four complexes and are exploratory controls.

### Why a fixed site can still change the stiffness cycle

On 5HF1 the prepared contact-count networks have 38 common edges within
the 19-residue site. The other two possible edges are 330–400 and
331–372. If variant v has mᵥ existing edges and the total addition is W,
each gets W/mᵥ. Thus even a shared edge can receive a different increment
in each variant. In contrast the unscaled addition is one per edge.

Reconstruction from the four edge lists recovered both nonzero matrix
cycles. Restricting the reinforcement to the 38 common edges made the
four increments identical. The table reports the maximum absolute entry
in Δ²L_eff and the corresponding fluctuation cycle. All values use the
prepared contact-count receptor. Values displayed as zero were below
10⁻⁸.

| Additional weight | Matrix cycle on available edges | Matrix cycle on common edges | Δ²D on available edges | Δ²D on common edges |
| --- | ---: | ---: | ---: | ---: |
| Cross sum, 294 | 0.188462 | 0 | +0.001976 | +0.002314 |
| T, 132.382814 | 0.084861 | 0 | +0.001290 | +0.001504 |

Two effects can therefore coexist. Normalizing a changing set of springs
can introduce nonadditivity in the operator. Even with an additive
operator, inversion can yield a nonzero cycle in the response. The heavy
mobile control has a maximum matrix residual of 7.11 × 10⁻¹⁵ and Δ²D
of +0.002039. A cycle in this pair fluctuation alone cannot establish
functional coupling or thermodynamic epistasis.

## Evidence and decision

All 36 combinations of receptor law, variant and preparation were complete.
They gave 468 C measurements, including 252 mobile models checked against
full projections. All spectra passed the single-null-mode requirement.
The largest projection discrepancy was 1.22 × 10⁻¹³. Independent grounded
solves for 36 B and 468 C values agreed within 2.50 × 10⁻¹⁶. All 288
matching targets agreed within 9.66 × 10⁻¹¹. No receptor pair increased
beyond tolerance. The exploratory checks add 16 common-site and eight
common-edge responses. The [execution record](README.md#pdz3-peptide-resolution-on-27-december-2026)
gives costs, commands, software and replay.

**Claim suitable for a methods communication.** For this PDZ3 family,
matching scalar stiffness alone left the mutation cycle sensitive to
the placement and support of peptide contacts. A mobile backbone was
the closest reduced representation on the primary comparison. A
different reporter, receptor family or experimental score could change
that result. Both 330 and 372 define the intervention and the measured
pair. No remote allostery, affinity, cavity opening or functional
outcome was measured.

**Decision.** Carry the backbone and the seven-node Cα model
forward as separate candidates with the heavy, deletion and site
controls. Fewer nodes describe model size. Runtime savings per model
remain unmeasured. Test a weight rule that can be specified without
the detailed test complex, then evaluate an independently defined
reporter outside the intervention sites. Keep the whole PDZ3 family
in calibration. For interfaces and antibody fragments record the edges
as well as the site before interpreting an interaction between partners.
