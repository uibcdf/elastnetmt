# How antibody representation affects MBP mechanics · 27 December 2026

**3PGF-R1 · Calibration design** for the [representation benchmark](../binding_partner_effects_plan.md#representation-benchmark).
ElastNetMT owns the comparison under [#10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
The intended readers include AlloMT and BindingMT. The original
[MBP study](2026-12-26-mbp.md), [location controls](2026-12-26-footprint.md)
and [1TCD interface comparison](2026-12-27-1tcd-interface.md) informed
this design. Keep all MBP structures and partners together in calibration.

## Question and decision

After matching the effective stiffness added by a synthetic antibody
fragment, does the representation that best preserves the local response
also preserve the effect on MBP domain motion? Does the answer change
when maltose is present?

Use a full-spectrum anisotropic network (ANM) at 12 Å first and 14 Å for
sensitivity. Let R denote MBP at the deposited geometry, S maltose and
F the fragment. Compare R, RS, RF and RSF without coordinate relaxation.
For an observable X, keep the signed effects D₀ = X(RF) − X(R) and
D₁ = X(RSF) − X(RS). Record the raw interaction D₁ − D₀ in inverse
model spring units. Express each individual effect also as a percentage
of its own baseline, R or RS.

The primary score is the absolute discrepancy in **percentage points**
from the count-weighted mobile reference for the interdomain effect
with maltose present, at matched effective stiffness and 12 Å. Keep
the same score without sugar, both raw effects and the raw cycle
separate. Deletion predicts zero effect. No equivalence margin,
experimental calibration or expected ranking has been set.

## Inputs and measurements

- Reuse the [original maps and contact lists](2026-12-26-mbp.json)
  on [3PGF](https://www.rcsb.org/structure/3PGF), structure 0, assembly
  1, alternate A, no periodic images. Retain the 358 observed receptor
  Cα nodes on archive chain A. Keep both antibody chains together,
  B and C (author H and L, 222 and 214 Cα nodes), with their internal
  and mutual springs unchanged. Use all 23 heavy atoms of the two
  linked sugar units in D (author B). Exclude solvent, additives,
  unobserved residues and hydrogens. Keep the original construct
  and its missing positions explicit in the [preparation](2026-12-26-mbp.md#protocol).
- Use the [previous domain and sugar-wall loads](2026-12-26-mbp-geometry.json).
  For each pair of groups calculate the compliance to equal and
  opposite unit loads along the line joining their centres, distributed
  uniformly within each group. The full 155 and 188 domain anchors
  include antibody contacts. The wall has seven anchors on each side
  and shares position 330 with the antibody site.
- To separate direct contacts from a more distant load, exclude from
  both domain groups all residues contacting either partner by the
  4.5 Å heavy-atom rule or the 14 Å network rule. Keep the resulting
  83 and 115 positions for all four conditions and both cutoffs.
  This changes the load only. All receptor nodes remain in the network.
- For the local comparison measure the variance of each first-order
  distance change among the 26 MBP residues in the original antibody
  footprint. Report the mean and the RMS error over the same 325 pairs
  divided by the corresponding isolated mean, in percent. Retain
  individual variances. These distances share residues and one structure.

## Models and controls

1. Keep intracomponent and sugar springs at unit weight inside the
   selected cutoff. The detailed reference replaces only R–F springs
   by the number of heavy-atom pairs within 4.5 Å per residue pair.
   The input audit found 412 atomic contacts on 54 residue pairs.
   Compare a binary graph on these 54 pairs with a mobile Cα cutoff
   graph and with reinforcing existing edges inside the local site.
2. Measure unit weights, equal nominal total R–F weight and equal
   T = tr(H_RF − H_R) / 2 separately. Here H denotes the effective
   MBP operator after eliminating mobile partners. Vary a single cross
   weight from above zero through 64. Fit it once per cutoff and
   representation in RF, then use it unchanged in RSF. Never fit X.
   Distribute the specified weight uniformly over the edges of a local
   proxy. Keep the 26-residue site identical in both occupancies.
3. At matched T repeat the footprint comparison with only the edges
   shared between cutoffs and with position 330 excluded from the
   reinforcement. Include the [seven previously selected sites](2026-12-26-footprint.json)
   as location controls without re-ranking. They test local reinforcement
   at other sites. They supply no alternative antibody poses.
4. Require zero direct F–S springs. Check receptor edges, partner
   interiors, six rigid motions, positive internal spectrum, positive
   variances, nonincreasing responses on adding springs and unchanged
   weights across occupancies. Compare intact force balance to relaxed
   loads, recover the earlier Cα results, and check the
   [additive stiffness prediction](../binding_partner_effects_plan.md#mbp-null-comparison)
   for the joint operator and variance cycle. Use absolute tolerance
   10⁻⁸. Retain unmet matches as unavailable. Withhold a cycle with any
   missing condition. Stop on unexplained numerical or mapping failures.
5. Use one numerical thread and at most 3 GiB per run. There is no
   sampling or estimation of biological uncertainty. The detailed
   model supplies both the site and the weight target. Independent
   testing requires an observable and weights fixed without the test
   reference, and a different receptor family.

## Exploratory checks added after the first comparison

1. Omit one of the 26 positions at a time from the **scoring** of
   interface distances. Recompute both local error measures on each
   set of 300 pairs. Keep the network and the fitted weights unchanged.
2. For each of the three simpler representations and each cutoff, use
   the arithmetic mean of the two [1TCD](2026-12-27-1tcd-interface.json)
   per-edge weights fitted at the same ANM cutoff. For a footprint use
   the mean increment per reinforced edge. Apply this number unchanged
   to the 3PGF graph with and without sugar. Compare the resulting T,
   primary error, sign of the raw cycle and pair RMS with unit weights
   and with a fit to 3PGF. Keep every rule, regardless of performance.
   This transfer uses two previously inspected calibration systems.
   The transferred weight needs no 3PGF reference measurement. The
   binary model and the footprint still need the 3PGF contact map.

## Results

**The binary contact model came closest to the reference interdomain
response in all four conditions of the matched comparison.** With maltose
at 12 Å the gap was 0.070 percentage points for the binary model, 0.092
for the Cα cutoff and 0.478 for the footprint. The difference between
the two mobile models was small on this measure. At the same cutoff
the Cα model recovered the **mean** local response more closely, while
the binary model recovered the **individual** distance responses more
closely. Both scores use exactly the same 325 distances.

![Errors on full and distant domain loads and on the mean and individual interface distances](2026-12-27-3pgf-antibody.svg)

The first three panels show absolute gaps in percentage points. The
last shows the RMS of the individual errors as a percentage of the
baseline mean. Each column has a separate scale. Distant anchors
exclude the direct contacts defined above.

### Primary comparison

The reference used 339 heavy-chain and 73 light-chain atomic contacts
on 26 receptor and 22 fragment residues. The binary model used the same
54 residue pairs at one weight per pair. At 12 Å the Cα graph used
319 cross edges and the footprint reinforced 126 internal edges. At
14 Å the corresponding numbers were 678 and 167. The matched effective
stiffness T was 85.986 at 12 Å and 96.338 at 14 Å in model spring units.

The following effects use the full domain anchors. The last column gives
the raw cycle multiplied by one million, in inverse model spring units.
Subtracting percentages from different baselines would change the question.

| ANM | Representation | Without maltose (%) | With maltose (%) | Gap with maltose (points) | 10⁶ × cycle |
| --- | --- | ---: | ---: | ---: | ---: |
| 12 Å | Contact counts | −0.6293 | −1.2652 | 0 | −14.22 |
| | Binary | −0.6314 | −1.3347 | 0.0696 | −23.28 |
| | Cα cutoff | −1.5066 | −1.3568 | 0.0917 | +196.51 |
| | Footprint | −0.4351 | −0.7876 | 0.4776 | +2.19 |
| | Deletion | 0 | 0 | 1.2652 | 0 |
| 14 Å | Contact counts | −0.3138 | −0.7385 | 0 | −13.65 |
| | Binary | −0.3129 | −0.7316 | 0.0069 | −13.32 |
| | Cα cutoff | −0.7013 | −0.8011 | 0.0626 | +21.21 |
| | Footprint | −0.3896 | −0.6685 | 0.0700 | −1.82 |
| | Deletion | 0 | 0 | 0.7385 | 0 |

At 12 Å the reference values for R, RS, RF and RSF were 0.025462866,
0.013789715, 0.025302628 and 0.013615254. The gap between D₁ and D₀
is small relative to either response. The matched Cα model came close
to D₁ but overestimated the magnitude of D₀ and reversed the cycle.
This reversal persisted at 14 Å.

### Local and distant responses

The local changes below are for the **mean** distance variance. The
last two columns retain the errors for individual distances. A model
can overestimate the local change for some pairs and underestimate it
for others.

| ANM | Representation | Without maltose (%) | With maltose (%) | RMS without (%) | RMS with (%) |
| --- | --- | ---: | ---: | ---: | ---: |
| 12 Å | Contact counts | −21.03 | −20.20 | 0 | 0 |
| | Binary | −22.79 | −22.00 | 7.25 | 7.51 |
| | Cα cutoff | −20.34 | −19.76 | 11.77 | 12.05 |
| | Footprint | −19.57 | −19.28 | 19.74 | 19.38 |
| | Deletion | 0 | 0 | 31.88 | 31.17 |
| 14 Å | Contact counts | −13.65 | −13.30 | 0 | 0 |
| | Binary | −14.84 | −14.51 | 6.03 | 6.24 |
| | Cα cutoff | −11.93 | −11.75 | 8.17 | 8.27 |
| | Footprint | −17.08 | −16.85 | 11.60 | 11.54 |
| | Deletion | 0 | 0 | 19.50 | 19.38 |

In the exploratory omissions the ordering by pair RMS survived removal
of each reporter in turn at both cutoffs and both sugar occupancies.
At 12 Å with maltose the ranges were 3.26–8.00% for binary, 10.54–12.39%
for Cα and 16.55–20.26% for the footprint. These are sensitivity ranges
on one structure. They provide no estimate of sampling uncertainty.

**Distant anchors.** Removing the contacting positions from the load
changed the sign of the reference cycle. At 12 Å the distant effects
were −2.490% without sugar and −0.654% with sugar. D₀ was −0.00105490
and D₁ was −0.00017008, giving a **positive** cycle of 0.00088482.
The distant cycle stayed positive at 14 Å (0.00015312). Changing the
anchors changes the direction between the two centres and the load per
residue as well as the distance to the partner. This control establishes
sensitivity to the measurement. It cannot identify a transmission path.

| ANM | Distant response with maltose | Reference | Binary | Cα cutoff | Footprint |
| --- | --- | ---: | ---: | ---: | ---: |
| 12 Å | Effect (%) | −0.6541 | −0.6284 | −1.2434 | −0.0583 |
| 14 Å | Effect (%) | −0.4109 | −0.3953 | −0.8794 | −0.0605 |

**Control sites.** At equal T with maltose, six of seven alternative
patches reduced the full domain response more than the reference at
both cutoffs. The corresponding counts for the distant response were
six and seven. None reduced the local interface mean as much as the
reference in any of the four settings. The reference location therefore
stands out on its own residues. The domain effect alone gives little
evidence of location specificity among these controls.

**Shared position and edges.** At 12 Å, removing position 330 from
the reinforcement changed the footprint response at the sugar wall
with maltose from −1.061% to −0.133%. The domain response changed from
−0.788% to −0.795%. The removed edges and the redistribution of weight
among the 115 remaining edges both contribute. Restricting the 14 Å
footprint to the 126 edges also present at 12 Å changed the domain
response with maltose from −0.669% to −0.484% and reversed the small
cycle from −1.82 to +3.01 in the table's scaled units. The site alone
does not specify the proxy.

### Matching and transfer from 1TCD

At 12 Å, equal nominal weight of 412 gave T of 110.25 for binary,
176.61 for Cα and 412 for the footprint, against 85.99 for the
reference. The choice of matching rule changed which representation
came closest to the domain effect. This table reports absolute gaps in
percentage points for the domain response **with maltose**. Unit
weights and transfer use no target stiffness from 3PGF. The other two
columns use the 3PGF reference.

| ANM | Model | Unit | Nominal | Matched T | Transferred |
| --- | --- | ---: | ---: | ---: | ---: |
| 12 Å | Binary | 0.5889 | 0.1703 | 0.0696 | 0.0360 |
| | Cα cutoff | 0.4414 | 0.6291 | 0.0917 | 0.0088 |
| | Footprint | 0.2234 | 0.7936 | 0.4776 | 0.5281 |
| 14 Å | Binary | 0.4735 | 0.0755 | 0.0069 | 0.0992 |
| | Cα cutoff | 0.8994 | 0.5097 | 0.0626 | 0.0949 |
| | Footprint | 0.2733 | 1.0153 | 0.0700 | 0.1186 |

The exploratory transfer gave an especially close match to the
12 Å domain response for Cα. Its cycle still had the opposite sign
to the reference. The transferred binary model preserved the sign at
both cutoffs and gave smaller pair RMS errors than the other transfers.
The weights, effects and errors below use both copies of the same
[donor dimer](2026-12-27-1tcd-interface.md#exploratory-results)
to set one weight per rule and cutoff.

| ANM | Model | Donor weight | Resulting T | Domain effect with maltose (%) | 10⁶ × cycle | Pair RMS with maltose (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 12 Å | Binary | 4.1670 | 67.26 | −1.2292 | −25.45 | 6.80 |
| | Cα cutoff | 0.5407 | 76.40 | −1.2740 | +181.46 | 12.27 |
| | Footprint | 0.6264 | 78.92 | −0.7371 | +1.82 | 19.70 |
| 14 Å | Binary | 4.2560 | 74.24 | −0.6393 | −11.89 | 5.90 |
| | Cα cutoff | 0.3226 | 101.89 | −0.8334 | +22.32 | 8.12 |
| | Footprint | 0.5254 | 87.73 | −0.6199 | −1.73 | 11.33 |

## Checks and interpretation

All 44 comparisons were available, including six transfers. They used
the same two baseline states per cutoff. The intact and reduced load
responses agreed within 8.33 × 10⁻¹⁶. The earlier Cα domain and wall
results were recovered. The largest error in a matched T was below
6.37 × 10⁻¹¹. The [replay instructions](README.md#3pgf-antibody-resolution-on-27-december-2026)
give the commands, dependencies, cost and input hashes.

The joint operator agreed with H_RS + H_RF − H_R within 2.14 × 10⁻¹⁴.
Independently inverting that sum on the internal subspace recovered
all four joint observables within 1.95 × 10⁻¹⁶ and individual distance
variances within 2.11 × 10⁻¹⁵. Because the other three states are
identical, the joint prediction error is also the cycle residual.
The two partners have no direct springs. Inversion of the additive
operator accounts for the nonzero cycles, including both signs.

**Decision for the benchmark.** Keep both mobile representations,
a local proxy and deletion for external testing. Preserve the full
and distant loads, the signed cycle and the distribution across pairs.
The binary model inherits the exact residue contact map of the
reference. Its close agreement here cannot establish its predictive
accuracy. The comparison has one known pose and no independent
functional readout. Neither an affinity change nor a thermodynamic
coupling energy can be inferred from this calculation.

## Method provenance

The [Ackredit record](2026-12-27-3pgf-antibody.json) preserves the roles
and contexts behind the [BibTeX export](2026-12-27-3pgf-antibody.bib).
Keep the following distinctions when using the results in a manuscript.

| Source | Contribution |
| --- | --- |
| [Rizk et al., 2011](https://doi.org/10.1038/nsmb.2002) | Experimental 3PGF structure. The four modeled states share the same deposited geometry. |
| [Evenäs et al., 2001](https://doi.org/10.1006/jmbi.2001.4695) | Domain assignment underlying the MBP loads. The distant subset and the loads are choices of this study. |
| [Maldonado et al., 1998](https://doi.org/10.1006/jmbi.1998.2094) | The 1TCD structure used in the earlier calibration. The transferred weights come from that calculation. |
| [Zen et al., 2010](https://doi.org/10.1186/1472-6807-10-26) | Motivation for comparing mobile and isolated partners at fixed geometry. We changed the network and response measures. |
| [Atilgan et al., 2001](https://doi.org/10.1016/S0006-3495%2801%2976033-X) | Anisotropic network model with Cartesian edge directions. |
| [Erman, 2022](https://doi.org/10.1088/1478-3975/ac50ba) | The reference adapts atomic contact weighting to the R–F block of the ANM. The original GNM and mutation analysis are outside this calculation. |
| [Woodcock et al., 2008](https://doi.org/10.1063/1.3013558) | Static subsystem reduction by Schur complement. The checks address compliance. They establish no equivalence of frequencies. |
| [AlloMT partner mechanics](https://git.uibcdf.org/MolI/allomt/issues/41) | Reference implementation for adding weight to existing edges in a footprint. |
| [MolSysMT](https://doi.org/10.5281/zenodo.1298752) | Executed software for structure preparation, atom maps, coordinates and neighbour lists. |

The choice of matching rules, the site exclusions, the four-condition
scores and the transfer from 1TCD belong to this calibration.
