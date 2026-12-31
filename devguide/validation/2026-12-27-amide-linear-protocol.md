# NH-R6 · How much does linearizing a local rotation cost?

**27 December 2026** · [Question](../integrated_research_plan.md#finite-and-infinitesimal-rotations)
· [NH-R5](2026-12-27-amide-direction.md)
· [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)

NH-R5 supplied both structures and measured the error of carrying a
deposited N–H direction by a finite three-Cα fit. NH-R1 through NH-R4
used the derivative of that rotation. Fix this diagnostic before running
the new comparisons. Keep the six known proteins, the NH-R5 site and
structure pairs, both reference fits, the two shortened constructs and
the split of terminal sites. Reserve all new families, CRBP-I and
calmodulin. Use no experimental S² values, model tuning or partner weights.

## Geometry

Use the same deposited initial direction u for every estimate. Measure
the angle between directed vectors in degrees as in
[NH-R5](2026-12-27-amide-direction-protocol.md#predictions-and-controls).
Use public MolSysMT operations for alignments, directions, coordinate
access and structure construction. Use equal weights and proper rotations
([Kabsch 1976](https://doi.org/10.1107/S0567739476001873),
[1978](https://doi.org/10.1107/S0567739478001680)). As in NH-R4, varying
the fitted atoms is motivated by [Abseher and Nilges](https://doi.org/10.1006/jmbi.1998.1807).

Align the target onto structure zero. The primary fit uses all Cα nodes.
Repeat with the outer ⌈0.10 N⌉ nodes at each end removed from the fit.
Within each triplet let q be the initial positions about their centroid
and d the displacement to the aligned target. Apply the NH-R1 angular
derivative to this displacement with the explicit N–H direction in
place of its virtual probe.

    I = Σ (‖q‖² 1 − q qᵀ)
    I ω = Σ q × d
    δu = ω × u
    linear(a) = (u + a δu) / ‖u + a δu‖

Here 1 is the identity matrix. Reject a condition number above 10⁸,
degenerate fits and nonfinite inputs. A common translation cancels
because the q sum to zero. Verify tangency and unit length. The final
normalization defines our finite prediction from the first derivative.
Its angle from u cannot reach 90° for finite δu. No exponential map
or higher order correction is included.

Fit the triplet at q + a d back to q and carry u forward by the transpose
of the fit. Call this the finite estimate. Fit each amplitude independently.
Report the angle between linear and finite estimates, called the gap.
At full displacement also compare each estimate and the unchanged direction
with the aligned target N–H. A positive error difference means that
linearization worsened the target error. Cancellation can reverse this
sign even when the gap is large.

## Synthetic checks first

Use the planar triangle (−1, 0), (0, 1), (1, 0) in Å and a unit probe
along x. At successive halvings from 1 through 1/32 use two paths.

1. A rigid z turn θ starting at 30°. The linear estimate turns by
   atan(sin θ) for the **chord displacement**. The finite fit recovers θ.
   The gap in radians has leading term θ³/2.
2. A deformation (x, y) → ((1 + s)x − sy, sx + y) starting at s = 0.5.
   The centred second moments of x and y are 2 and 2/3. The exact
   least-squares angle is atan2(s, 1 + 3s/4). The linear estimate turns
   by atan(s). The leading gap in radians is 3s²/4.

Check the predicted angles and gaps within 10⁻⁶ degrees, including
after a common proper rotation and translation. Require the last two
gaps to have ratios within 5% of 8 and 4 respectively. The different
orders apply to these two paths. A third check uses pure translation.

## Known structures and endpoint

Use structure zero against every subsequent structure. Freeze fractions
1, 1/2, 1/4, 1/8 and 1/16 of the **aligned Cartesian displacement**.
These interpolations can deform a triangle even for a rigid endpoint.
At intermediate fractions measure only the gap. No intermediate amide
observation exists. At fraction 1 require unchanged and finite errors
to reproduce the archived NH-R5 values for every site within 10⁻⁶ degrees.
Require the absolute difference in target errors to be bounded by the gap.

The primary comparison uses the whole fit, all sites and full displacement.
Average over sites within a structure pair, over pairs per protein,
then equally over the four complete proteins. Report gap and signed
change in target error separately. Retain the unchanged control. Report
each protein, the two shortened constructs separately, both fits, all
fractions, and the first and last five modelled positions versus the
rest. Retain per-site errors so that a mean can be audited. No rejection
or selection by displacement is allowed. Bound each run to one numerical
thread, 3 GiB address space and 165 s wall time.
