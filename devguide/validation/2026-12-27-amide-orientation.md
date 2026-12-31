# Reference axes and predicted amide order · NH-R4 results, 27 December 2026

**The reference explains most of the excess structural sensitivity in
FCCH. Substantial prediction error remains.** At 12 Å a fit to the
sequence interior reduced the mean absolute error (MAE) of predicted
S² from 0.15982 to 0.09555. Inverse contact degree still gave 0.06511
and better site ranking. Changing the fitted nodes leaves the Hessian,
all its modes and the scored amides unchanged.

[Protocol and literature](2026-12-27-amide-orientation-protocol.md) ·
[Measurements](2026-12-27-amide-orientation-measurements.json) ·
[Scores](2026-12-27-amide-orientation-results.json) ·
[Ackredit bibliography](2026-12-27-amide-orientation.bib) ·
[Replay](README.md#orientation-references-on-27-december-2026)

![A weak terminal attachment increases apparent angular variance in whole axes. In FCCH, using interior or packed nodes for the fit stabilizes the errors across 20 structures. Inverse degree retains the advantage in four primary proteins at 12 Å.](2026-12-27-amide-orientation.svg)

**Reading the figure.** Panel A uses the same two central probes for
each terminal length. The whole and centre values coincide at length
zero. In B, vertical segments join scores for the same structure.
Shading marks indices 8 and 15. Circles and crosses nearly coincide.
C and D give equal weight to proteins in the mean. In every protein we
score each structure first and average across structures.

## Scope

[NH-R3](2026-12-27-amide-free.md) identified the two extreme structures.
We wrote the [orientation protocol](2026-12-27-amide-orientation-protocol.md)
before running these new fits. The six families and their experimental
outcomes were already known. Treat the comparisons as diagnostics.
The original evaluation, the two shortened constructs and all unused
families keep their prior status.

We used the NH-R1 three-Cα derivative and the same 110 coordinate
structures at each of 12 and 14 Å. We chose three reference sets on
each full network before applying any experimental mask.

- **Whole** uses every Cα. In a free network its internal modes are
  orthogonal to the rigid motions, giving the original prediction.
- **Interior** omits the first and last ⌈0.10 N⌉ nodes from the fit.
- **Packed** includes nodes with degree at least the median of all N
  degrees. It includes ties. This use of degree selects axes. The
  **inverse degree** baseline directly predicts mobility from 1/degree.

For each mode, subtract the translation and infinitesimal rotation fitted
on those nodes from the displacements of **all** nodes. Then compute the
angular derivative of each local direction. Squaring the residual keeps
the cross term. A region moving with the reference loses its common
rotation. A region moving relative to that reference retains it.

## Controlled motions

For a unit rotation of the right body about z, the two x-directed probes
gave the expected y components. Rigid translation gave zero in all four
calculations.

| Axes | Common rotation | Hinge |
| --- | --- | --- |
| Fixed laboratory | (1, 1) | (0, 1) |
| Left body | (0, 0) | (0, 1) |
| Right body | (0, 0) | (−1, 0) |
| Whole | (0, 0) | (−½, ½) |

The difference between hinge responses stays at one. Across the original
and rotated, translated coordinates the largest component error for the
exact solutions was below 1.8 × 10⁻¹⁵. Independent finite fits using
MolSysMT at ±10⁻⁵ agreed within 8.9 × 10⁻¹¹, including an internal
deformation. These tests check the derivative, its sign and the choice of
axes. They give no biological criterion for choosing the reference.

### Effect of a weakly attached extension

The eight central nodes, their springs and both probes remain fixed.
The number of appended nodes and the strength of each of 16 connecting
springs vary between rows. Each row compares two fits on a single
operator with exactly six null modes. Stiffness and angular variance
are in the model's reduced units. The condition number uses positive
eigenvalues only. The last two columns average the probes.

| Appended nodes | Link strength | Lowest stiffness | Condition | Whole variance | Centre variance |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | — | 0.35509 | 22.5 | 0.60057 | 0.60057 |
| 4 | 1 | 0.18630 | 53.8 | 0.55873 | 0.52329 |
| 4 | 0.1 | 0.03189 | 253.0 | 0.97610 | 0.58437 |
| 4 | 0.01 | 0.00334 | 2394.7 | 4.59538 | 0.59873 |
| 8 | 1 | 0.08566 | 127.2 | 0.66244 | 0.52308 |
| 8 | 0.1 | 0.01722 | 471.0 | 1.63367 | 0.58436 |
| 8 | 0.01 | 0.00192 | 4168.2 | 10.77192 | 0.59873 |
| 12 | 1 | 0.05497 | 256.1 | 0.75237 | 0.52301 |
| 12 | 0.1 | 0.01012 | 1194.8 | 2.25600 | 0.58436 |
| 12 | 0.01 | 0.00111 | 10803.4 | 16.69492 | 0.59873 |

The centre responds to the extra mechanical support. With four nodes
and unit links its variance drops to 0.52329. At weak support its variance
approaches the isolated value even as the whole-reference signal grows
with length. This is a schematic elastic extension with strong internal
connectivity. Its purpose is to vary rotational leverage in a controlled
way. The largest values exceed the range where small angular excursions
would be a credible physical description.

## FCCH on the original experimental sites

All 220 receptor networks and both donor networks passed the six-mode
check. Across receptor structures, the largest relative deviation from
the NH-R3 angular variances with whole axes was below 8.88 × 10⁻⁸.
The lowest internal mode was isolated in all 220 networks. We retained
each mode, including those with the lowest stiffnesses of 3.34 × 10⁻⁷
and 3.75 × 10⁻⁷ in [2LZJ](https://www.rcsb.org/structure/2LZJ).

Each row below uses the same 71 measured sites of the 104 eligible
triplets at 12 Å. The share is the sum of the first mode's contributions
divided by the sum from all modes on those sites. The variance column
gives the average over sites. The final column uses the fixed NH-R1
scale. Indices start at zero.

| Structure index | Reference | Fitted Cα | Mean variance | First mode share | MAE |
| ---: | --- | ---: | ---: | ---: | ---: |
| 8 | Whole | 112 | 60.57583 | 99.520% | 0.84843 |
| 8 | Interior | 88 | 0.06314 | 0.00000527% | 0.12650 |
| 8 | Packed | 60 | 0.06313 | 0.00000381% | 0.12646 |
| 15 | Whole | 112 | 78.17555 | 99.777% | 0.84845 |
| 15 | Interior | 88 | 0.06404 | 0.00017619% | 0.12710 |
| 15 | Packed | 59 | 0.06352 | 0.00000098% | 0.12658 |

With interior axes, MAE across all twenty structures spans **0.11851
to 0.13100**, compared with 0.12314 to 0.84845 for whole axes. At
14 Å, the first mode supplies 54.58% and 59.09% for the same structures
in whole axes. Interior axes reduce these to 0.000165% and 0.15587%.
The mode remains in the spectrum. The fit changes how much of its
angular displacement is common to the reference and local probes.

## Accuracy and stability across proteins

All methods use the same masks. The four complete proteins cover 306
measured amides across 70 structures. NR1C and Sigma 1.1 add 159 sites
and 40 structures as a separate sensitivity check. Entries are MAE and
Spearman ρ at 12 Å with the fixed scale. The last two columns are the
mean range of predicted S² across structures at a site.

| Protein | Whole MAE / ρ | Interior MAE / ρ | Packed MAE / ρ | Inverse degree MAE / ρ | Whole range | Interior range |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| OST | 0.09290 / 0.27554 | 0.09277 / 0.27759 | 0.09303 / 0.27653 | 0.06885 / 0.32015 | 0.07688 | 0.07692 |
| FCCH | 0.32630 / 0.08478 | 0.12449 / 0.16438 | 0.12428 / 0.16510 | 0.09494 / 0.19188 | 0.85917 | 0.07402 |
| CsPin | 0.10210 / 0.17837 | 0.06221 / 0.22902 | 0.06230 / 0.22798 | 0.04547 / 0.24968 | 0.52718 | 0.04729 |
| EVH1 | 0.11797 / −0.25291 | 0.10273 / −0.25778 | 0.10336 / −0.25454 | 0.05119 / −0.21999 | 0.30411 | 0.05352 |
| **Primary mean** | **0.15982 / 0.07144** | **0.09555 / 0.10330** | **0.09574 / 0.10377** | **0.06511 / 0.13543** | **0.44184** | **0.06294** |
| NR1C | 0.09100 / 0.61177 | 0.09463 / 0.62209 | 0.09469 / 0.62206 | 0.08652 / 0.48715 | 0.14922 | 0.13293 |
| Sigma 1.1 | 0.22693 / 0.53626 | 0.22824 / 0.54028 | 0.22800 / 0.54006 | 0.27043 / 0.47213 | 0.20807 | 0.19885 |

The whole-to-interior reduction in primary MAE was 40.2% at 12 Å.
FCCH contributed 78.5% of that reduction, calculated from its change
divided by the sum of changes across the four proteins. Removing FCCH
leaves MAEs of 0.10432, 0.08590 and 0.08623 for whole, interior and
packed axes, versus 0.05517 for inverse degree. The corresponding ranks
are 0.06700, 0.08295 and 0.08333 versus 0.11661.

In EVH1, the mean site range fell sharply while the rank correlation
remained negative. For both shortened constructs, changing the reference
slightly improved site ranking and increased mean error. The
[NH-R3 caveat on zero observations](2026-12-27-amide-free.md#endpoint-values-and-floating-point-ties)
still applies to Sigma 1.1. Structural ranges depend on the ensemble size.
Each protein has one experimental list shared across structures.

### Scale and cutoff

We retained the NH-R3 mapping S² = exp[log(0.851) × variance / scale].
For the second comparison we recalculated each denominator on the same
63 amides in ubiquitin. At 12 Å the whole, interior and packed medians
were 0.056482, 0.056078 and 0.056192. At 14 Å they were 0.036427,
0.036220 and 0.036180. These changes were under 1%. The signed bias is
predicted minus measured S². Rankings use negative variance and remain
unchanged under recalibration. No scored prediction underflowed to zero.

| Cutoff | Method | Fixed MAE | Fixed bias | Recalibrated MAE | Recalibrated bias | ρ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Both | Constant 0.851 | 0.06392 | −0.00879 | — | — | Undefined |
| 12 Å | Inverse degree | 0.06511 | 0.00101 | — | — | 0.13543 |
| 12 Å | Whole | 0.15982 | −0.10874 | 0.15982 | −0.10874 | 0.07144 |
| 12 Å | Interior | 0.09555 | −0.02590 | 0.09593 | −0.02692 | 0.10330 |
| 12 Å | Packed | 0.09574 | −0.02605 | 0.09601 | −0.02678 | 0.10377 |
| 14 Å | Inverse degree | 0.06521 | 0.00011 | — | — | 0.11518 |
| 14 Å | Whole | 0.11964 | −0.06360 | 0.11964 | −0.06360 | 0.07629 |
| 14 Å | Interior | 0.09362 | −0.02782 | 0.09395 | −0.02865 | 0.09123 |
| 14 Å | Packed | 0.09378 | −0.02806 | 0.09418 | −0.02905 | 0.09169 |

At 14 Å the FCCH rank improves to 0.15707 in interior axes versus
0.14170 for inverse degree. The four-protein mean still favours the
baseline. Excluding FCCH gives MAE 0.08337 and ρ 0.06928 for interior
axes versus 0.05485 and 0.10634 for inverse degree at this cutoff.
The [score archive](2026-12-27-amide-orientation-results.json) retains
all combinations for each family.

## Decision

Keep the original whole-reference control, inverse degree and the
constant. Neither alternative reference warrants promotion to a default.
The synthetic hinge shows why removing a rotation can be useful or can
suppress a real domain motion, depending on which region the observable
should follow. These static networks specify no relaxation times. The
analysis cannot identify the experimental axes, establish physical
coupling to overall tumbling, or determine a ligand spring strength.

Next, test whether the **local three-Cα rotation** follows a backbone
direction measured directly from atomic coordinates under the same fit.
Preserve an explicit distinction between observed hydrogens, modelled
hydrogens and virtual directions. Use structures with known prescribed
motions before returning to the previously seen proteins. The
[research plan](../integrated_research_plan.md#local-direction-control)
defines the comparison and what would justify an independent evaluation.
Keep the new families, CRBP-I and calmodulin aside.

## Attribution and reproducibility

The [method notes](2026-12-27-amide-orientation-protocol.md#scientific-basis)
describe how the literature informed the controls. Ackredit records the
two Kabsch papers for the finite fits and four articles as scientific
background. The two anchor rules are diagnostics designed here. The
measurement capture also preserves the original ANM, S², contact and
orientation references, coordinate sources and donor attribution.
A separate evaluation capture records the six experimental deposits
and associated papers. The [manifest](2026-12-27-amide-orientation.sha256)
binds the method, protocol, evidence and tests after the diagnostic.
The original NH-R3 freeze remains separate.
