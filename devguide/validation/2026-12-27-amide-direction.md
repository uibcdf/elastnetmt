# Can a Cα triplet follow an amide direction? · NH-R5, 27 December 2026

**Carrying a bond direction with its three neighbouring Cα positions
reduced the mean angular error from 17.52° to 9.43°** in the four
complete proteins. The residual was much larger at the ends of the
modelled chains. Every protein had a lower mean error over all eligible
sites using triplet transport, including the two shortened constructs.

[Try the small notebook](../../docs/contents/user/cookbook/local_direction.ipynb) ·
[Protocol](2026-12-27-amide-direction-protocol.md) ·
[Raw errors](2026-12-27-amide-direction.json) ·
[Summary CSV](2026-12-27-amide-direction.csv) ·
[Plot script](../../examples/amide_directions.py) ·
[Replay](README.md#offline-nh-r5-replay) ·
[Ackredit bibliography](2026-12-27-amide-direction.bib)

![Mean direction errors with fixed and local estimates. The triplet improves the whole-protein mean in every case. Residuals are largest near the chain ends.](2026-12-27-amide-direction.svg)

## What the comparison tests

[NH-R4](2026-12-27-amide-orientation.md) checked the derivative of a
three-node fit. The present comparison tests whether a bond follows
that fit. We supply the actual Cα positions in both structures. The
task isolates the geometric approximation from predicting the motion
with a network. The outcome is a directional error in degrees.

Use the N–H direction of structure zero. Align each target structure
using all Cα atoms. The baseline leaves the initial direction unchanged
in these common axes. The triplet estimate carries it forward with the
rotation of the preceding, central and following Cα atoms. Compare both
estimates to the target N–H direction. Repeat the common fit omitting
the outer 10% at each end, rounded up. **Interior fit** changes the
reference axes. **Internal sites** changes which errors we average.

We used the six [NH-R3 coordinate deposits](../../devtools/amide_free_inputs.json).
Their explicit H coordinates are treated as part of the deposited models.
There is no claim of independent experimental localization of each H.
No hydrogens were built. No NMR order measurements, site masks, virtual
bisectors or elastic amplitudes enter the angle comparison. The shared
preparation code checks the NH-R3 Cα and peptide mapping.

### Known rotations

The synthetic system separates the reference atoms, the Cα triangle
and the directed probe. A common rotation and translation act on the
whole system in each case. Residual errors after removing that motion
agreed with the prescribed results within 10⁻⁶ degrees.

| Triplet turn | Probe turn | Unchanged error | Triplet error |
| ---: | ---: | ---: | ---: |
| 0° | 0° | 0° | 0° |
| 35° | 35° | 35° | 0° |
| 0° | 55° | 55° | 55° |
| 20° | −15° | 15° | 35° |

The last case is a counterexample. Following the triangle can increase
the error when the direction turns the other way. A direction moving
independently at fixed Cα positions is invisible to this approximation.

## Results across the deposits

All 569 eligible internal non-proline sites had a unique deposited
N–H pair. Using structure zero as the starting point left 104 targets
from 110 structures and 9,981 site comparisons per method. Each site
has equal weight within a target, each target within its protein, and
each complete protein within the primary mean. P10–P90 describes the
spread of target means within a deposit. The common starting structure
and shared structure determination limit independence.

| Protein | Sites × targets | Unchanged, whole fit | Unchanged, interior fit | Triplet | Triplet P10–P90 |
| --- | ---: | ---: | ---: | ---: | ---: |
| OST · 2JUO | 83 × 9 | 8.94° | 8.78° | 8.20° | 5.90–9.77° |
| FCCH · 2LZJ | 104 × 19 | 36.39° | 27.42° | 13.30° | 11.86–14.47° |
| CsPin · 2RQS | 92 × 19 | 14.34° | 12.12° | 7.63° | 6.00–10.67° |
| EVH1 · 9QUX | 115 × 19 | 10.43° | 9.99° | 8.59° | 7.74–9.26° |
| **Primary mean** | | **17.52°** | **14.58°** | **9.43°** | |
| NR1C · 2L6B | 101 × 19 | 27.45° | 25.86° | 20.52° | 18.73–22.53° |
| Sigma 1.1 · 5MWW | 74 × 19 | 20.77° | 19.67° | 14.54° | 11.38–17.31° |

The same proper rotation acts on the triplet prediction and target
direction when we change the common axes. Their angle is invariant.
We verified this identity for every comparison. The unchanged baseline
depends on the common fit. FCCH accounts for 71% of the summed primary
gain against the whole fit. Excluding it leaves a mean gain of 3.09°
across the other three complete proteins. This omission is descriptive.

### Chain ends

The terminal stratum is the intersection of eligible sites with the
first and last five modelled residue positions. It contains 31 of
the 394 sites in the four complete proteins. The remaining 363 sites
form the internal stratum. We keep shortened constructs separate.

| Primary mean | Unchanged, whole fit | Unchanged, interior fit | Triplet |
| --- | ---: | ---: | ---: |
| Terminal | 51.67° | 51.51° | 29.89° |
| Internal | 14.68° | 11.51° | 7.70° |

OST shows a small reversal at the ends. Its terminal error with triplet
transport was 26.976° against 26.898° with the unchanged direction in
interior axes. In NR1C the triplet terminal error remained 79.99°.
The [CSV](2026-12-27-amide-direction.csv) includes all strata, signs
of the gains and target percentiles.

## What follows

Retain the triplet as a geometric control. The relative advantage in
these known structures cannot validate predicted S² or a binding effect.
The comparison uses a finite rotation, while NH-R1 through NH-R4 used a
small-displacement derivative. The [next control](../integrated_research_plan.md#finite-and-infinitesimal-rotations)
can separate the cost of that linear approximation from the error already
present with the finite fit. Preserve the original weights and reserve
new families, CRBP-I and calmodulin.

MolSysMT supplies peptide checks, vectors and rotations. The
[protocol](2026-12-27-amide-direction-protocol.md#predictions-and-controls)
links the two Kabsch papers. Ackredit preserves both method references,
the background on fitted nodes, six coordinate records and their six
associated publications, MolSysMT and the amino-acid code reference.
The [manifest](2026-12-27-amide-direction.sha256) records this diagnostic
after calculation. The original NH-R3 freeze remains unchanged.
