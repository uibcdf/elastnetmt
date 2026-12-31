# NH-R8 · Which local rotations should we inspect?

**27 December 2026** · [Question](../integrated_research_plan.md#local-checks-on-sampled-structures)
· [NH-R7](2026-12-27-amide-modal.md)
· [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)

This is a retrospective pilot. We already know the NH-R7 summaries
and the 2JUO position 71 example. Fix the rules before comparing their
performance. There are no experimental labels, new families or fitted
parameters. An event means that the finite and linearized estimates of
the same modelled N–H direction differ by **at least 5°**. This working
threshold defines an inspection task. It has no claim to chemical or
experimental significance.

## Units of review

Recreate the [NH-R7 design](2026-12-27-amide-modal-protocol.md) on all
110 starting structures. Keep the same Cα axes, eligible positions,
three positive modes, two signs and five amplitudes. Keep fixed nodal
RMS as primary. Score equal projected load separately, including the
shared mode zero in each design. Preserve the two soft FCCH structures
and both shortened constructs. One review is one signed proposal at one
sequence position. Reviewing a site in another proposal costs another
review. Keep all observations regardless of amplitude and strain.

Within each starting structure and design, rank all mode × amplitude ×
sign × site combinations together. Allocate **5%** of them to a finite
check. This lets a global score rank proposals even though it cannot
distinguish sites in one proposal. Give equally ranked observations
the same probability of review at the boundary. Use the exact remaining
budget divided by the number tied, including fractional budgets.
Report expectations under random tie breaking, without drawing samples.
Round every score to eight decimal places in the units below before
ranking. Never break a tie by sign, sequence, file order or outcome.

## Frozen ranking rules

Larger values have priority. Use MolSysMT for molecular construction,
directed vectors, distances and central angles, with PBC disabled.
Use all three sides of each ordered triangle (i−1, i, i+1).
An unprimed quantity refers to the starting structure.

| Rule | Quantity | Role |
| --- | --- | --- |
| strain | Maximum of abs(L′ / L − 1) over side lengths L | Primary shape change |
| node | Length of the central Cα displacement in Å | Primary comparator |
| bend | Absolute change in the central Cα angle in degrees | Secondary shape change |
| vector | Maximum of ‖v′ − v‖ / L over directed sides v | Secondary, sensitive to turns and shape |
| rms | Realized nodal RMS in Å | Global control |
| peak | Largest realized node displacement in Å | Global control |
| end | One in the first or last five modelled positions, zero elsewhere | Location control |

These are study-specific ranking choices. No N–H direction, label, finite
fit or derivative enters a ranking. Stop if any starting side vanishes,
a direction or angle is undefined, a window or coordinate hash differs,
or any site cannot be scored. Require reproduction of the archived
NH-R7 eigenvalues, achieved RMS and peak within the previous tolerances.
Freeze the protocol, code and per-observation decisions with SHA-256
before joining the NH-R7 site records. Preserve previous evidence.

## Controls before scoring

Use a right triangle with its middle node at the origin, one arm on x
and one on y. A rigid translation leaves all the local relative scores
zero. A rigid 60° turn about z leaves length and angle unchanged while
the vector score is 1. With an initial x-directed probe, the NH-R6
gap is 60° − atan(sin 60°), converting the arctangent to degrees.
A uniform 25% expansion has strain 0.25 and no angular gap. Test a
change in opening angle, common changes of axes, tied cutoffs, swapped
units or roles, empty strata and an independent count from site flags.

## Evaluation and decision

Pool counts within a protein. Recall is the expected share of events
inspected. False positive rate is the share of non-events inspected.
A rate with no denominator is undefined. Report counts, expected misses,
inspection fraction and rates by protein, sign and terminal versus
internal region. Record both soft FCCH structures separately. Charge one
unit per inspection and 20 for every missed event. Report expected cost
per 1,000 opportunities and the cost of no checks. This illustrative
penalty values one missed discrepancy like 20 finite checks. Exclude
feature computation time from this decision cost.

For the primary comparison subtract **node recall from strain recall**
within each complete protein and average equally over 2JUO, 2LZJ, 2RQS
and 9QUX. Use a practical margin of 10 percentage points, complete
coverage, at least 90% recall, at most 5% false positives and lower cost
than no inspection in each complete protein as pilot targets. Leave
one whole protein out of the mean in turn. Report the results without
2JUO explicitly. Keep 2L6B and 5MWW separate. With only four known
complete families, use descriptive comparisons without a bootstrap
or a claim of independent validation. Reserve revised rules for a new
test. Leave S², partner weights, CRBP-I and calmodulin untouched.

Use a single numerical thread, at most 3 GiB address space and 165 s
wall time per job. Save the executed ANM, MolSysMT, fit controls and
structure sources through Ackredit. Retain the NH-R7 attribution for
the precomputed angular gaps.
