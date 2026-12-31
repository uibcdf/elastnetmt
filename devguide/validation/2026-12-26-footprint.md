# MBP antibody footprint controls · 26 December 2026

The [first joint demonstration](../integrated_research_plan.md#first-joint-demonstration)
found a smaller interdomain distance variance X with the mobile antibody.
How much of the effect survives when the antibody is represented by extra
stiffness at the same site? Can other surface regions give comparable
responses? This is a calibration on [3PGF](2026-12-26-mbp.md). The four
unit-weight responses and geometric feasibility of candidate pools were
known when setting the following protocol. Fix these choices before
evaluating any new responses.

## Mechanical comparison

- Reuse the deposited structure, preparation, R, S, F, domains, force,
  cutoff pair (12 and 14 Å) and six-mode nullity test from the first
  study. Use all positive modes. At each cutoff repeat with R–F springs
  of weight 0.5, 1 and 2. Keep all other springs at one. Require zero S–F
  contacts. Compare with and without mobile maltose. Check independent
  stiffness addition, the old unit-weight values and invariant R edges
  to absolute tolerance 10⁻⁸.
- Use the [AlloMT control](https://git.uibcdf.org/MolI/allomt/issues/44)
  of distributing a total added weight uniformly over existing internal
  edges of a patch. Use the Cα of each receptor residue with a heavy atom
  within 4.5 Å of F as the primary footprint. Separately omit any sugar
  contact residues from the reinforcement only. Also use the footprint
  defined by all R–F network edges at each cutoff, following the local
  AlloMT partner comparison.
- Match the sum of R–F weights in the first comparison. In the second
  match half the trace of the relaxed receptor stiffness increment.
  Each internal central spring of unit weight adds two to the trace.
  Check both budgets directly. Only the second matches the trace after
  partner relaxation. Neither matches a full matrix or a directional
  response by construction.
- Report signed changes in X and percentage reductions against the
  corresponding baseline. Separately resolve the softest mode if its
  eigenvalue gap exceeds 10⁻⁸. Compare its contribution to X with the
  distance span of the previous ±0.3 Å RMS proposals before relaxation.

## Location controls

Use R alone for the search. Compute per-residue solvent-accessible area
with a 1.4 Å probe and 240 sphere points. Include residues with at least
1 Å². Place one or two centres on these Cα positions, at most 24 Å apart.
For each centre pair take the 26 nearest eligible residues outside the
antibody contact set, by either the nearer centre or the midpoint. Break
ties in source order. Deduplicate sets. The single-centre pilot alone
gave insufficient coverage. Keep a connected patch at 12 Å with diameter
at most 120% of the observed diameter.

Match the following against the 26-residue footprint, inclusively.

- Within 20% each for mean area, mean receptor degree at both cutoffs
  and mean Cα pair distance.
- Within 5 Å each for the mean distances to the two domain centres and
  the mean distance to the nearest maltose atom per Cα.
- Within five residues for each domain count and within one residue for
  the number of maltose contacts at 4.5 Å.

Rank by the sum of squared deviations divided by their respective squared
tolerances, then by ordered residue positions. Keep up to ten sets, skipping
any sharing more than half their residues with a previously kept set.
Reuse the exact same locations for both occupancies, cutoffs and all
weights. Record all eligible matches and the selected distribution.
Fewer than five retained locations leave the comparison underpowered
even as a descriptive control. Overlap and a single bound structure preclude
a population test. Do not infer binding affinity or independent evidence
for a distant allosteric site.

## Diagnostic added after the first run

Keep the original controls and ranking. Count reinforced edges joining
the N and C anchors. To distinguish contact count from sensitivity to the
applied force, evaluate each additional stiffness matrix D on the
unperturbed response u = H⁺f for the corresponding baseline. Report
uᵀDu per unit of half-trace. For a patch this is the mean squared
extension of its internal springs along u. The slope of X(H + tD) at
t = 0 is −uᵀDu on the common rigid complement. For positive D, uᵀDu
bounds the magnitude of the decrease at t = 1 from above. Test this
inequality separately from the measured finite change. This diagnostic
uses the same load as the outcome and cannot serve as an independent
predictor validation.

## Location and representation results

The [record](2026-12-26-footprint.json) contains 52 eligible alternatives
from 35,869 unique candidate sets on 324 exposed residues. Of those sets
34,582 passed the diameter limit. Seven alternatives remained after
ranking and overlap control. At 4.5 Å the two partners touch distinct MBP
atoms but share residue 330. The antibody footprint spans 15 N anchors,
nine C anchors and two other residues. Removing the reinforcement at
330 leaves that position in the receptor, its domain and the sugar site.

The table gives **percentage reductions in X** relative to R or RS at
unit R–F weight. The patch columns match the effective half-trace after
relaxation of F. The atomic definition uses 26 residues. The exclusive
definition uses 25. The network definition uses 60 at 12 Å and 81 at
14 Å, covering 25 and 26 of the atomic positions respectively.

| Cutoff | Baseline | Mobile F | Atomic | Exclusive | Network | Other patches, median [range] |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 12 Å | R | 1.959 | 0.623 | 0.564 | 0.934 | 4.927 [0.693, 9.728] |
| 12 Å | RS | 1.707 | 1.110 | 1.118 | 1.272 | 3.261 [0.850, 4.700] |
| 14 Å | R | 1.552 | 0.894 | 0.821 | 1.721 | 6.816 [0.868, 10.019] |
| 14 Å | RS | 1.638 | 1.500 | 1.501 | 2.035 | 4.532 [1.429, 7.431] |

In each row six of the seven control patches reduce X more than the mobile
antibody. At least six reduce it more than the atomic patch across **all**
weights, cutoffs and occupancies with either matching rule. This reporter
offers little support for an unusually strong effect at this interface.
The controls replace the partner by internal receptor springs. They do
not compare the same mobile antibody at seven physically realizable poses.

The effective half-trace was 138.25 for 319 cross edges at 12 Å and
308.93 for 678 at 14 Å with unit weight. Only 42.0–46.3% of the nominal
sum appeared as relaxed half-trace across all six settings. The maximum
absolute error of stiffness addition was below 1.6 × 10⁻¹⁴.

| Cutoff | R–F weight | Mobile R / RS | Atomic, nominal R / RS | Atomic, relaxed R / RS |
| --- | ---: | ---: | ---: | ---: |
| 12 Å | 0.5 | 1.338 / 1.222 | 0.688 / 1.221 | 0.372 / 0.677 |
| 12 Å | 1 | 1.959 / 1.707 | 1.062 / 1.822 | 0.623 / 1.110 |
| 12 Å | 2 | 2.651 / 2.218 | 1.498 / 2.458 | 0.960 / 1.663 |
| 14 Å | 0.5 | 1.004 / 1.110 | 0.944 / 1.581 | 0.568 / 0.968 |
| 14 Å | 1 | 1.552 / 1.638 | 1.350 / 2.201 | 0.894 / 1.500 |
| 14 Å | 2 | 2.230 / 2.253 | 1.766 / 2.773 | 1.282 / 2.100 |

With matched effective trace, the atomic patch yields a smaller reduction
than mobile F in all 12 comparisons. At unit weight it reproduces 32–92%
of the mobile effect depending on occupancy and cutoff. Matching nominal
weight reverses this ordering in several sugar-containing models. Omitting
330 changes the effective-trace result by at most 0.104 percentage points.
The choice of representation has a larger impact here than that single
shared residue.

## Signed proposals and the full spectrum

At 12 Å and unit weight, compare the reconstructed distances at matched
RMS with the [saved proposals](2026-12-26-mbp.json) before relaxation.
The span is the absolute difference between the two distances. X sums
the squared projections divided by their individual eigenvalues.

| Model | Span (Å) | Softest contribution | Remaining contributions | X |
| --- | ---: | ---: | ---: | ---: |
| R | 0.3187 | 0.007004 | 0.018459 | 0.025463 |
| RF | 0.4190 | 0.009025 | 0.015939 | 0.024964 |
| RS | 0.0820 | 0.000306 | 0.013484 | 0.013790 |
| RSF | 0.1118 | 0.000435 | 0.013120 | 0.013554 |

The softest mode spans a larger change in domain distance with F. Its
contribution to X also rises. The remaining terms decrease by more, so
the total falls. This illustrates why a signed mode excursion alone cannot
establish a larger ensemble variance or an increased pocket population.

## Directional sensitivity

The repeat with the additional diagnostic reproduced every existing
field exactly. At 12 Å with R, controls 3 and 7 each have six internal
edges between domain anchors. Their mean squared spring extensions under
the reference load are 1.696 × 10⁻⁶ and 13.133 × 10⁻⁶ in reduced units.
At the same effective trace with unit R–F weight they lower X by 0.693%
and 5.107%, respectively. The antibody footprint has 22 such edges
but a mean squared extension of only 1.650 × 10⁻⁶ over its 126 internal
edges. The mobile antibody gives 6.397 × 10⁻⁶ per unit of effective
half-trace. The count alone misses how strongly the original force
stretches each spring.

Keep this distinction when passing results to AlloMT or BindingMT.
The primary effect is the finite change in X. The sensitivity helps
interpret that change. Test the same sites on a common observed receptor
axis across structures before attributing the comparison to partner
identity. The [global access request](https://git.uibcdf.org/MolI/topomt/issues/204)
is independent of this calculation.

See [execution and replay](README.md#mbp-footprint-controls-on-26-december-2026).
