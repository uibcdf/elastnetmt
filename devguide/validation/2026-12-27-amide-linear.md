# Linearizing the triplet rotation · NH-R6, 27 December 2026

**The linearized estimate missed the deposited N–H direction by 12.89°
on average, compared with 9.43° for the finite fit and 17.52° for a
fixed direction.** These are equal-protein means across four previously
studied complete proteins. FCCH accounts for 86% of the mean increase
from linearization. In OST the linear estimate was slightly closer to
the target.

[Cookbook example](../../docs/contents/user/cookbook/linear_rotation.ipynb) ·
[Protocol](2026-12-27-amide-linear-protocol.md) ·
[Per-site records](2026-12-27-amide-linear.json) ·
[Summary CSV](2026-12-27-amide-linear.csv) ·
[Plot script](../../examples/amide_linearization.py) ·
[Replay](README.md#offline-nh-r6-replay) ·
[Ackredit bibliography](2026-12-27-amide-linear.bib)

![The finite estimate has lower mean target error than the linear estimate in five proteins. The gap between estimates falls as displacement decreases and is largest at chain ends.](2026-12-27-amide-linear.svg)

## What was measured

[NH-R5](2026-12-27-amide-direction.md) used the actual Cα displacement
between structure zero and each target to carry the initial N–H
direction with a finite rotation. Here we also applied the linear
rotation derivative from the amide model to that displacement, using
the same explicit starting direction. We normalized the resulting vector
before measuring angles. No network amplitudes were predicted.

- **Target error** measures the angle to the deposited N–H vector.
  It is available only at the actual endpoint.
- **Gap** measures the angle between finite and linear estimates.
  It is available at any prescribed fraction of the displacement.
- **Change** is linear target error minus finite target error. The gap
  bounds the absolute change. The direction of the discrepancy determines
  whether it brings the estimate closer to the target.

We retained all 569 eligible positions across six proteins. The 104
target structures supplied 9,981 site comparisons per fit. We reproduced
both the unchanged and finite NH-R5 errors at every site to within
10⁻⁶ degrees with both choices of global axes. We first averaged sites
within each structure pair, then pairs per protein. The repeated use of
structure zero precludes treating all pairs as independent observations.

## Full displacement

Primary calculations use the entire Cα axis for alignment. The last
two rows cover shortened constructs and stay outside the mean. All
entries are in degrees.

| Protein | Fixed | Finite fit | Linearized | Change | Gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| OST · 2JUO | 8.94 | 8.20 | 7.67 | −0.53 | 1.52 |
| FCCH · 2LZJ | 36.39 | 13.30 | 25.16 | +11.86 | 20.38 |
| CsPin · 2RQS | 14.34 | 7.63 | 9.21 | +1.57 | 4.21 |
| EVH1 · 9QUX | 10.43 | 8.59 | 9.52 | +0.93 | 3.84 |
| **Primary mean** | **17.52** | **9.43** | **12.89** | **+3.46** | **7.49** |
| NR1C · 2L6B | 27.45 | 20.52 | 22.52 | +2.00 | 12.44 |
| Sigma 1.1 · 5MWW | 20.77 | 14.54 | 18.14 | +3.61 | 10.86 |

The 7.49° gap between predictions translated into a 3.46° mean error
increase. OST illustrates cancellation. Its finite estimate and the
target already differ by 8.20° on average. The linear estimate differs
from the finite estimate by 1.52° and reduces target error by 0.53°.
As a descriptive check, omitting FCCH leaves a 3.19° gap and a 0.66°
increase in error across the other three complete proteins.

### Fitted nodes and scored positions

The interior fit omits the outer ⌈0.10 N⌉ modelled nodes at each end
when aligning. The terminal stratum scores eligible sites within the first
and last five modelled positions. The internal stratum scores the rest.
These settings vary independently. The two strata contain 31 and 363
primary sites respectively. Means still give each protein one vote.

| Fit | Sites | Fixed | Finite fit | Linearized | Change | Gap |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Whole | Terminal | 51.67 | 29.89 | 46.07 | +16.18 | 40.33 |
| Whole | Internal | 14.68 | 7.70 | 10.15 | +2.45 | 4.80 |
| Interior | All | 14.58 | 9.43 | 12.54 | +3.11 | 6.71 |
| Interior | Terminal | 51.51 | 29.89 | 46.93 | +17.04 | 41.38 |
| Interior | Internal | 11.51 | 7.70 | 9.69 | +1.99 | 3.87 |

A different global fit rotates the finite prediction and target together.
The linear estimate depends on the Cartesian displacement after that fit.
At full displacement the terminal gap exceeds 40° for both references.
This is a warning about carrying a local direction through large changes.
It supplies no basis for removing ends or modes from a network.

## What happens as displacement decreases?

At every site we interpolated the aligned Cα positions along a straight
line, repeated the finite fit and scaled the initial derivative. These
points are geometric controls. An intermediate point can deform a
triangle even if its two endpoints are related by a rigid rotation.

| Primary mean gap in degrees | 1/16 | 1/8 | 1/4 | 1/2 | Full |
| --- | ---: | ---: | ---: | ---: | ---: |
| Whole fit, all sites | 0.024 | 0.104 | 0.485 | 3.342 | 7.488 |
| Whole fit, terminal | 0.126 | 0.552 | 2.676 | 20.064 | 40.328 |
| Whole fit, internal | 0.016 | 0.067 | 0.305 | 1.972 | 4.798 |
| Interior fit, all sites | 0.021 | 0.090 | 0.428 | 3.175 | 6.712 |
| Interior fit, terminal | 0.126 | 0.552 | 2.680 | 20.671 | 41.376 |
| Interior fit, internal | 0.012 | 0.052 | 0.244 | 1.740 | 3.870 |

At a quarter displacement the overall mean gap fell below 0.5°, while
the terminal mean was still 2.68° in the whole fit. The fractions refer
to different absolute lengths in different targets. They cannot specify
a universal sampling amplitude or a per-site error bound.

### Analytic controls

The [two prescribed paths](2026-12-27-amide-linear-protocol.md#synthetic-checks-first)
separate a rigid turn from a deformation. The difference for the 30°
rigid turn was 3.43495°. At 15° it was 0.48918°. At the smallest
amplitudes, halving the rigid turn reduced the discrepancy by a factor
of 7.995. Halving the deformation parameter reduced it by 3.951.
Both agree with their respective cubic and quadratic leading terms.
Pure translation produced zero within tolerance. The predictions rotated
with the input axes. Independent central differences and the NH-R1
Jacobian provide [additional tests](../../devtools/tests/test_amide_linear.py).

## Decision

Keep the derivative for infinitesimal responses. For comparisons
between known structures retain the finite fit as a control, especially
at chain ends. This experiment cannot assign the NH-R3 S² error to
linearization. The starting probes, displacements and observables differ
between studies. The coordinates include modelled H atoms and the six
proteins were already known.

The [next comparison](../integrated_research_plan.md#mode-amplitudes-and-local-rotations)
should establish how large the approximation error is for actual ENM
proposals with declared physical amplitudes. Keep the existing ligand
springs, reserved families, CRBP-I and calmodulin unchanged.

The [method record](2026-12-27-amide-linear-protocol.md#geometry)
links the original least-squares and reference-selection literature.
Ackredit recorded the two Kabsch papers, the fit-selection background,
six structure records, their six associated papers and MolSysMT.
The [manifest](2026-12-27-amide-linear.sha256) identifies the final
archive, code, tests and figure. The original NH-R5 evidence is intact.
