# Moving stiffness between domains at fixed distance totals · 27 December 2026

This is a calibration under the [integrated plan](../integrated_research_plan.md#first-joint-demonstration).
The [earlier comparison](2026-12-27-distant-springs.md#how-much-the-matching-changes-the-laws)
found that matching distant weight by distance also brought the
interdomain shares much closer. Here the question is how sensitive the
same responses are to a change in that share at a fixed distribution
over distance intervals. The earlier results and histograms were known
when setting the following protocol.

## Fixed comparison

Use the previous four inputs, structure 0, atom maps, three forces per
receptor, both Ap5A positions, partner springs and relaxed reductions.
Keep the original A (open receptor), B (isolated receptor at bound
coordinates) and C (same receptor with the mobile ligand). Keep 15% of
the original receptor weight beyond 12 Å and the remaining 85% on the
same inverse-square near springs. Compare the two distant laws I
(inverse square) and G (Gaussian) starting from the previous joint match.
The primary setting uses the arithmetic mean target in 2 Å intervals.
The other settings use 1 and 4 Å intervals with the mean target and
2 Å intervals with each law's own target. Carry the remaining
within-group variation of I and G through all comparisons.

In each interval let b and o be the fractions of the **entire distant
budget** on bridges and other pairs. A bridge connects the N and C
anchors in maltose-binding protein (MBP) or the NMP and LID segments
in adenylate kinase (AdK). Secondary loads never redefine the bridges.

1. Set c to the smaller of b and o. For a signed transfer t, add
   t × c / Σc to b and take that amount from o. Preserve weight ratios
   inside each class. Both directions move the same amount of weight
   in each interval. Single-class intervals are unchanged.
2. The symmetric capacity Σc is the largest such transfer if zero
   weights are allowed at the boundary. Require |t| strictly below
   capacity to retain every edge. Compare both signs to zero. For
   unique pairs, half the absolute weight change summed across pairs
   equals |t| in distant units and 0.15 × |t| in receptor units.
3. Use ±1% of the distant budget for the main comparison, equivalent
   to ±0.15% of the receptor total. Use ±0.005% of the distant budget
   for a common comparison across all targets. Retain infeasible
   settings explicitly. Do not clip the step or discard an available
   within-structure comparison when the other structure is ineligible.

## Attainable range before projection

These percentages of distant weight come from the saved 1 Å histograms.
The first two bounds are the total donor weights in mixed intervals
of the primary comparison. The remaining columns are symmetric capacities.

| Input | From bridges | To bridges | Mean 2 Å | Mean 1 Å | Mean 4 Å | I 2 Å | G 2 Å |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1OMP | 18.1021 | 81.5869 | 13.9187 | 13.9187 | 14.0825 | 19.1715 | 8.6658 |
| 1ANF | 20.1711 | 79.7578 | 15.9735 | 15.9126 | 15.9820 | 21.8736 | 10.0734 |
| 4AKE | 1.6377 | 28.2548 | 1.6377 | 1.6377 | 1.6377 | 3.2665 | 0.0088 |
| 1AKE | 6.2530 | 93.6976 | 6.2530 | 6.2530 | 6.2530 | 7.2279 | 5.2781 |

The 4AKE Gaussian target cannot support the main step. Its 1AKE
counterpart can still support both directions for ligand coupling.

## Control and readout

At the primary setting repeat ±1% with identical transferred mass in
each interval while holding both class sums fixed. Split each class
by ordered distance into a shorter and a longer half by count, breaking
ties in source-pair order. Use the smaller half-weight as the capacity
of that class and allocate the interval transfer in proportion to those
capacities. Positive moves weight toward shorter pairs. Negative moves
it toward longer pairs. Preserve the weight ratios inside each half.
Check feasibility before projection. This control changes the distance
distribution within intervals while preserving the bridge share.

Measure full-spectrum compliance X on the primary interdomain loads,
the MBP wall and common-position loads, and both AdK core loads. For
each state record the signed response 100 × (X(t)/X(0) − 1). Recompute
geometry 100 × (B/A − 1) and ligand coupling 100 × (C/B − 1) at each
step. Compare both with zero in percentage points. For a signed
sensitivity use half the difference between positive and negative
steps. Compare absolute sensitivities for the two transfers. Report
any reversed ordering or direction. Keep the two ligand positions
separate. The systems have been inspected and supply no independent
test of prediction.

Require normalized interval sums, class transfers and total variation
within 10⁻¹². Check half-trace, six rigid modes, force balance and
agreement with the saved zero responses within 10⁻⁸. Independently
solve the intact complexes at both signs of the main bridge step.
Apply the convexity check X(+) + X(−) ≥ 2X(0) within numerical tolerance
for a fixed force and symmetric stiffness perturbation on the same
internal subspace. The ratios of different responses have no such
bound. Use deterministic calculations and one numerical thread.

## Follow-up on the size of the transfer

In the first pass the open AdK response differed greatly between
directions. At the primary setting the fixed transfer is about 61% of
its initial bridge weight, compared with about 5% for MBP. Repeat at
±5% of each structure's **own initial distant bridge weight**, including
the other interval widths and reference distributions. Use the same
allocation over mixed intervals and preserve the same class ratios.
Compare both signed changes in X and the two paired effects. The
absolute amounts moved can now differ between A and B. Report this
follow-up separately from the original equal-variation test.

## Results

**Transferring weight to bridges reduced interdomain compliance for
every evaluable receptor under both laws.** This applied to the
isolated and ligand-coupled receptors in the main experiment.
For the tested domain loads the same transfer made the additional
relative reduction on adding the ligand smaller. A small change in a
ratio can hide large movements of both the numerator and denominator.

### Equal amounts in both directions

In each cell the first number removes weight from the bridges and the
second adds weight. Both moves transfer 1% of the distant budget.
I and G refer to the two laws after matching the joint sums to the
mean in 2 Å intervals. A, B and C give changes in X as percentages of
their individual baselines. Geometry and ligand give the **change**
in the earlier signed effects in percentage points. The table uses the
primary interdomain load and the first Ap5A position.

| Protein | Law | A | B | C | Geometry | Ligand |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| MBP | I | +2.296 / −2.146 | +2.299 / −2.149 | +1.621 / −1.541 | +0.002 / −0.002 | −0.571 / +0.536 |
| MBP | G | +2.276 / −2.128 | +2.277 / −2.129 | +1.602 / −1.522 | +0.001 / −0.001 | −0.570 / +0.535 |
| AdK | I | +66.360 / −28.120 | +7.353 / −6.291 | +5.795 / −5.104 | −8.904 / +7.624 | −1.039 / +0.907 |
| AdK | G | +66.848 / −28.204 | +7.278 / −6.229 | +5.718 / −5.038 | −8.879 / +7.612 | −1.040 / +0.908 |

In open AdK the transfer moves 4.0395 units of receptor weight either
way. This is 61.1% of the weight initially on distant NMP–LID pairs.
The large increase on removing weight is asymmetric with the decrease
on adding it. In 1AKE the same step is only 16.0% of the initial
bridge weight. MBP moves 8.538 units in both 1OMP and 1ANF, or 5.43%
and 4.94% of bridge weight. The near cancellation in the MBP geometry
contrast follows from nearly equal fractional changes in A and B.

### Matched distance control

Each pair below gives half the signed difference between directions
for **bridge transfer / within-class distance control**. Negative values
indicate lower X, or a more negative contrast, when shifting weight
toward bridges or toward shorter pairs, respectively. The first three
columns of measurements are percentages and the last two are percentage
points. Half differences summarize finite steps. They can hide the
asymmetry in the preceding table.

| Load | Law | A | B | C | Geometry | Ligand |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| N–C | I | −2.221 / +0.099 | −2.224 / +0.048 | −1.581 / +0.054 | −0.002 / −0.045 | +0.554 / +0.006 |
| N–C | G | −2.202 / +0.094 | −2.203 / +0.054 | −1.562 / +0.059 | −0.001 / −0.035 | +0.552 / +0.004 |
| Sugar wall | I | −1.583 / +0.016 | −1.429 / −0.033 | −0.558 / −0.013 | +0.112 / −0.036 | +0.429 / +0.010 |
| Sugar wall | G | −1.580 / +0.020 | −1.442 / −0.029 | −0.567 / −0.013 | +0.101 / −0.036 | +0.432 / +0.008 |
| Common anchors | I | −2.216 / +0.101 | −2.242 / +0.046 | −1.580 / +0.053 | −0.023 / −0.049 | +0.565 / +0.006 |
| Common anchors | G | −2.197 / +0.095 | −2.221 / +0.052 | −1.561 / +0.057 | −0.021 / −0.038 | +0.564 / +0.005 |
| NMP–LID | I | −47.240 / +0.327 | −6.822 / +0.047 | −5.450 / +0.039 | +8.264 / −0.070 | +0.973 / −0.006 |
| NMP–LID | G | −47.526 / +0.372 | −6.754 / +0.052 | −5.378 / +0.043 | +8.245 / −0.080 | +0.974 / −0.006 |
| NMP–core | I | −1.194 / +0.042 | +0.162 / +0.075 | +0.235 / +0.067 | +0.918 / +0.022 | +0.051 / −0.006 |
| NMP–core | G | −1.222 / +0.038 | +0.163 / +0.077 | +0.235 / +0.069 | +0.929 / +0.027 | +0.050 / −0.006 |
| LID–core | I | +2.371 / +0.539 | +0.276 / +0.124 | +0.304 / +0.122 | −1.022 / −0.210 | +0.020 / −0.002 |
| LID–core | G | +2.267 / +0.671 | +0.276 / +0.132 | +0.306 / +0.129 | −0.961 / −0.270 | +0.022 / −0.002 |

- For the two primary domain loads the absolute response of A, B and C
  to bridge transfer exceeds the response to the distance control. This
  comparison applies to the specified redistribution within intervals.
  It does not rank arbitrary rearrangements of the same total weight.
- For MBP geometry the distance control gives the larger change on
  both versions of the interdomain load. The sugar wall has the
  opposite ordering. Its ligand effect changes by about 0.43 points
  under bridge transfer, compared with 0.01 or less under the control.
- In AdK the LID–core response changes in the opposite direction to
  NMP–LID. The NMP–core sign also differs between the open and closed
  receptor. With the second Ap5A position, the NMP–LID ligand change
  is +0.859 and +0.862 points for I and G. The LID–core ligand change
  is close to zero and switches sign between laws (−0.00081 and
  +0.00081 points). Retain this lack of sign agreement.

### Sensitivity to intervals and reference weights

Cells give half differences for the bridge transfer in percentage
points, in **I / G** order. The primary domain loads use the same
absolute transfer as the first table. The missing 4AKE comparison
leaves the within-1AKE ligand test available.

| Width and target | MBP geometry | MBP ligand | AdK geometry | AdK ligand |
| --- | ---: | ---: | ---: | ---: |
| 1 Å · Mean | +0.000 / +0.001 | +0.553 / +0.552 | +8.278 / +8.229 | +0.976 / +0.975 |
| 2 Å · Mean | −0.002 / −0.001 | +0.554 / +0.552 | +8.264 / +8.245 | +0.973 / +0.974 |
| 4 Å · Mean | +0.015 / −0.002 | +0.554 / +0.552 | +8.197 / +8.101 | +0.969 / +0.994 |
| 2 Å · I | −0.008 / −0.006 | +0.296 / +0.294 | +5.475 / +5.470 | +0.846 / +0.851 |
| 2 Å · G | −0.221 / −0.232 | +1.271 / +1.265 | — / — | +1.034 / +1.028 |

At fixed mean target, changing interval width leaves the two primary
ligand responses close to their 2 Å values. The choice of target is
more consequential for MBP. Its geometry sensitivity can change sign.
At the small common step (0.005% of distant weight), the ligand
sensitivity remains positive for both systems across all targets.
With 2 Å mean matching it is about +0.00276 points for MBP and +0.00485
for AdK. Under the Gaussian target even this small step moves more than
half of the original distant bridge weight in 4AKE.

### Same fraction of existing bridge weight

For this follow-up each transfer moves 5% of the structure's initial
distant bridge weight. The two numbers in each cell again refer to
removal and addition in that order. Use the same mean target and 2 Å
intervals. A, B and C give percentages. Geometry and ligand give changes
in percentage points.

| Protein | Law | A | B | C | Geometry | Ligand |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| MBP | I | +2.108 / −1.981 | +2.328 / −2.174 | +1.641 / −1.559 | +0.191 / −0.175 | −0.578 / +0.543 |
| MBP | G | +2.090 / −1.964 | +2.306 / −2.154 | +1.622 / −1.540 | +0.187 / −0.171 | −0.577 / +0.541 |
| AdK | I | +3.344 / −3.130 | +2.172 / −2.069 | +1.731 / −1.664 | −0.285 / +0.275 | −0.309 / +0.296 |
| AdK | G | +3.359 / −3.143 | +2.151 / −2.049 | +1.708 / −1.642 | −0.291 / +0.281 | −0.310 / +0.297 |

The relative step moves just 0.0819% of the distant budget in 4AKE and
0.3127% in 1AKE. In 1OMP and 1ANF it moves 0.9207% and 1.0121%,
respectively. Open AdK still shows the larger primary response in this
setting. The two directions now differ in magnitude by about 0.22
points, compared with over 38 points in the original test. Comparing a 66%
rise in open AdK with a 2% rise in open MBP without reporting the
original bridge shares would overstate how differently the systems
react to comparable proportional changes.

Both primary ligand sensitivities remain positive across all targets.
For AdK the signed geometry sensitivity depends on the target. I and G
give +0.280 and +0.286 points with the mean target in 2 Å bins, but
−0.033 and −0.032 with the Gaussian target. The two structures move
different absolute amounts under this convention. This sign change
does not imply that the isolated closed receptor has become more
compliant than the open receptor.

### Numerical checks and scope

The [saved result](2026-12-27-bridge-weight.json) includes 514 spectra
with six rigid modes each. All paired changes pass the convexity check.
The largest absolute error in 36 projections on the intact complexes
was below 8.68 × 10⁻¹⁷. An independent reconstruction of the two
distance laws, using explicit interval masks and a constrained equilibrium
solve for the four receptors at zero and the two primary bridge steps,
agreed with the 72 spectral projections within 2.20 × 10⁻¹⁵.

These are constructed mechanical interventions. The interpretation is
conditional on the force, initial weights, positions and partner model.
Opening a cavity, affinity and functional allostery still require
independent measurements. Compare different ligand resolutions at
equal nominal and effective stiffness before interpreting the observed
ligand sensitivities. Preserve both transfer conventions, both Ap5A
positions and the separate MBP wall measurement.

See the [execution and replay instructions](README.md#interdomain-weight-transfers-on-27-december-2026).
