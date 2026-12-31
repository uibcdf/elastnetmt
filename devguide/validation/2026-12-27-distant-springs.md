# Distance and domain contacts in two receptor pairs · 27 December 2026

This ElastNetMT calibration follows the [MBP range experiment](2026-12-26-mbp-laws.md#distant-pairs)
in the [joint plan](../integrated_research_plan.md#first-joint-demonstration).
The original MBP effects, the adenylate kinase endpoint comparison, the
source maps and the alternate positions were available when setting
the protocol. Both structures of each protein have been inspected.
Adenylate kinase tests transfer to another protein. An independent test
against withheld experimental responses remains open.

## Question and decision

With equal total weight beyond 12 Å, what accounts for the difference
between inverse-square and Gaussian springs? Compare matching the
distribution over distance intervals with matching the proportion that
joins the two measured domains. Use a crossed comparison with neither
constraint, each alone and both together.

Use the [A, B, C definition](../integrated_research_plan.md#a-common-comparison).
X is the full positive-mode compliance along a unit pair of opposed
forces distributed over the two sets of Cα anchors. Its scale is the
inverse of the model spring unit. Compare geometry as 100 × (B/A − 1)
and mobile ligand coupling at fixed geometry as 100 × (C/B − 1).
A, B and C in these ratios denote their respective X values. Keep
the signed effects. For each contrast score the absolute difference
between the two distant laws in percentage points. The smaller
remaining gap identifies the more informative control on that contrast.
These effects can interact. Do not sum the two gap reductions or
interpret them as independent physical contributions.

The primary comparison uses 15% distant weight, 2 Å intervals and the
domain loads below. Repeat the four controls at 1, 5, 30 and 50%.
At 15% also test 1 and 4 Å intervals and use each original distribution
as a separate target for the 2 Å comparison. Report all outcomes,
including any reversals in the order of the controls.

## Molecular inputs

- Use structure 0 of the [original MBP pair](2026-12-26-mbp-geometry.md#comparison-protocol).
  Retain all 370 receptor positions, the original N and C anchors, the
  sugar wall, the additional common-position force and the 23 maltose
  nodes in 1ANF. Only direct N–C pairs count as bridges. Keep unassigned
  residues in the other set.
- Use structure 0 of the RCSB mmCIF inputs for [4AKE](https://www.rcsb.org/structure/4AKE)
  and [1AKE](https://www.rcsb.org/structure/1AKE). Match all 214 Cα nodes
  of chain A by residue number and identity. Retain the core from the
  [previous calibration](../scientific_development_plan.md#validation-and-delivery)
  at 1–29, 68–117 and 161–214. Take the two remaining segments as
  operational NMP (30–67) and LID (118–160) anchors. Measure NMP–LID
  first. Only direct NMP–LID pairs count as bridges. Also measure each
  segment against the core with the same weights.
- Use the 57 heavy atoms of the Ap5A inhibitor (AP5, archive chain C,
  author chain A, residue 215) only at its observed 1AKE position.
  Select alternate A first and repeat with alternate B. Resolve both
  the seven AP5 sites and five Arg167 side-chain sites consistently.
  The Cα set must be unchanged. Exclude other chains, waters and
  crystal neighbours. The [4AKE paper](https://doi.org/10.1016/S0969-2126(96)00018-4)
  and the [1AKE paper](https://doi.org/10.1016/0022-2836(92)90582-5)
  identify the source structures. The closed model tests the deposited
  inhibitor, with no change in chemical state inferred from the springs.

## Weight controls

1. Use a nonperiodic Cα ANM. The weight sum over unique receptor pairs
   equals the open structure's unit-spring contact count at 12 Å, separately
   for each protein. Within 12 Å retain inverse-square weights multiplied
   by one factor to fit the near budget. Preserve the 12 Å unit springs
   inside and to the mobile ligand. Add its relaxed stiffness to B
   without rescaling C.
2. Beyond 12 Å compute inverse-square and exp[−(d / 8 Å)²] weights.
   Normalize each over the distant pairs. Within each structure define
   the target as their arithmetic mean. Rescale each law within each
   occupied group by target sum divided by original sum. This preserves
   the relative weights inside each group. Multiply by the distant
   budget. Keep the actual endpoints and directions of all springs.
3. Form groups by pooling all distant pairs, by bridge membership, by
   successive intervals starting at 12 Å, or by the intersection of
   interval and bridge membership. Place a boundary pair in the interval
   starting at that boundary. Exactly 12 Å belongs to the near network.
   Each structure has its own target. Matching by distance can change
   the bridge share. The joint control also matches the bridge share
   within each interval.
4. Require equal group sums within 10⁻¹² of the distant budget, total
   half-trace within 10⁻⁸ of the receptor budget, and six rigid modes
   with absolute eigenvalue at most 10⁻⁸. Verify the original MBP
   projections at every fraction. Check intact ligand networks against
   the reduction at the primary fraction. Keep both representations
   of Ap5A separate. Use deterministic full spectra with one numerical
   thread and no sampling. Do not rank models by affinity or infer
   cavity access from these observables.

## Results

**Matching the distribution by distance gave a smaller gap than matching
the bridge share alone.** This held for both contrasts and all three
loads in each protein. The result also held for the alternate Ap5A
position and the sensitivity settings below. The [record](2026-12-27-distant-springs.json)
retains the mapped atoms, weights by interval, full-spectrum projections
and Ackredit sources. These comparisons reuse the same four structures.

### Primary comparison

The 12 Å receptor budgets are 5,692 for maltose-binding protein (MBP)
and 2,693 for adenylate kinase (AdK). The distances between the primary
anchors change from 30.98 to 28.05 Å and from 35.98 to 20.64 Å,
respectively. The table uses 15% distant weight, 2 Å bins and the mean
target. I and G denote inverse-square and Gaussian distant weights.
Signed effects are percentages. Each gap is in percentage points.
The first control matches only the total distant weight.

| Protein | Constraint | Geometry I | Geometry G | Gap | Ligand I | Ligand G | Gap |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MBP | Distant sum | −6.16 | −33.94 | 27.77 | −8.23 | −31.96 | 23.73 |
| MBP | Bridge share | −8.18 | −36.02 | 27.84 | −12.47 | −22.89 | 10.42 |
| MBP | Distance bins | −11.24 | −11.88 | 0.64 | −13.72 | −13.83 | 0.11 |
| MBP | Joint | −11.18 | −11.62 | 0.44 | −13.75 | −13.69 | 0.06 |
| AdK | Distant sum | −62.02 | −97.78 | 35.76 | −25.71 | −32.85 | 7.14 |
| AdK | Bridge share | −73.99 | −91.90 | 17.91 | −26.59 | −31.93 | 5.34 |
| AdK | Distance bins | −74.90 | −75.30 | 0.40 | −28.38 | −28.50 | 0.12 |
| AdK | Joint | −74.90 | −75.13 | 0.24 | −28.38 | −28.49 | 0.11 |

The geometry and ligand percentages use different denominators.
To compare their sizes on a common scale, divide A − B by A − C.
In the distance-only rows, 48.00% and 49.36% of the total drop in
MBP X is present before adding the sugar. For AdK the corresponding
fractions are 91.31% and 91.45%. This descriptive calculation includes
all preparation and geometry differences between the deposited structures.

**The target matters.** At the same distance resolution, choosing I as
the target gives MBP sugar effects of −8.23% and −8.28%. Choosing G
gives −31.74% and −31.96%. The small gap within each pair leaves the
size of the response uncertain. Choosing a law for a new receptor
requires evidence independent of this agreement.

### Fraction and preparation controls

Each cell gives the gaps after matching **bridge share / distance bins /
both**, using 2 Å bins. The ligand comparisons use maltose in 1ANF and
alternate A of Ap5A in 1AKE.

| Distant share | MBP geometry | MBP ligand | AdK geometry | AdK ligand |
| --- | ---: | ---: | ---: | ---: |
| 1% | 8.33 / 0.30 / 0.23 | 4.39 / 0.10 / 0.00 | 3.84 / 0.10 / 0.07 | 1.11 / 0.02 / 0.01 |
| 5% | 20.63 / 0.60 / 0.44 | 10.05 / 0.17 / 0.03 | 11.16 / 0.29 / 0.19 | 3.54 / 0.07 / 0.06 |
| 15% | 27.84 / 0.64 / 0.44 | 10.42 / 0.11 / 0.06 | 17.91 / 0.40 / 0.24 | 5.34 / 0.12 / 0.11 |
| 30% | 30.66 / 0.61 / 0.41 | 8.84 / 0.07 / 0.06 | 21.59 / 0.41 / 0.22 | 5.81 / 0.11 / 0.10 |
| 50% | 32.11 / 0.59 / 0.39 | 7.37 / 0.04 / 0.05 | 23.87 / 0.40 / 0.19 | 5.74 / 0.08 / 0.08 |

At 15% distant weight, each cell below gives **distance bins / both**.
A printed 0.00 denotes a gap below 0.005 points.

| Width and target | MBP geometry | MBP ligand | AdK geometry | AdK ligand |
| --- | ---: | ---: | ---: | ---: |
| 1 Å · Mean | 0.06 / 0.00 | 0.04 / 0.00 | 0.12 / 0.13 | 0.03 / 0.04 |
| 4 Å · Mean | 1.46 / 1.26 | 0.97 / 0.24 | 1.86 / 0.79 | 0.31 / 0.31 |
| 2 Å · Inverse | 0.58 / 0.32 | 0.05 / 0.08 | 0.52 / 0.29 | 0.10 / 0.08 |
| 2 Å · Gaussian | 0.39 / 0.53 | 0.22 / 0.02 | 0.03 / 0.03 | 0.09 / 0.10 |

Adding the bridge constraint sometimes widens the remaining gap. For
example, the MBP wall response to maltose has a gap of 0.055 points
after matching distance and 0.074 after matching both at 15%. The
joint control changes the distribution inside each interval.

The MBP model adds 843 maltose cross springs. The two alternate 1AKE
positions give 2,322 and 2,329 cross springs with relaxed half-trace
increments of 1,096.56 and 1,099.85. For Ap5A alternate B the primary
ligand gap changes from 6.60 to 0.09 points on matching distance.
Across the 60 AdK assignments the largest absolute shift in the
interdomain ligand effect between alternates is 3.30 points. It occurs
at 1% distant weight with G and no additional matching.

The grid contains 30 comparisons per pair with two laws in each.
All 420 spectra have six rigid modes. The largest absolute discrepancy
between the intact and reduced complexes is below 1.29 × 10⁻¹⁶ across
72 projected responses. The near weights and ligand model were held
fixed throughout each comparison. Agreement does not establish a
physical long-range force law, predict the direction of a motion,
or determine binding strength.

### How much the matching changes the laws

After seeing the gaps, we measured the total variation distance
between the normalized distant distributions. This is half the sum of
absolute weight differences across unique distant pairs, expressed as
a percentage of the distant budget. The second execution reproduces
all previous values and adds this diagnostic. The table uses the mean
target and 2 Å bins.

| Structure | Distant sum | Bridge share | Distance bins | Joint |
| --- | ---: | ---: | ---: | ---: |
| 1OMP | 55.52 | 53.04 | 10.89 | 10.88 |
| 1ANF | 55.60 | 53.01 | 10.81 | 10.80 |
| 4AKE | 52.26 | 51.57 | 10.34 | 10.34 |
| 1AKE | 50.08 | 49.97 | 9.91 | 9.91 |

The two laws depend only on distance. Narrow bins make their normalized
weights similar by construction. In 1ANF the share on direct N–C
pairs starts at 30.41% for I and 10.07% for G. Matching distance alone
also brings these shares to 20.35% and 20.03%. Matching the bridge
share alone gives each 20.24% while leaving substantial differences
within the two groups. The two controls therefore remove different
amounts of variation. A smaller gap under the distance control cannot
establish that direct interdomain contacts are unimportant.

**Next test.** At fixed distance histogram, vary bridge weight within
each interval containing both kinds of pair. Conserve the interval
sum and compare changes that move equal amounts of weight. Keep
intervals with only one class fixed. Repeat with the two measured Ap5A
positions and preserve the MBP wall as a separate measurement. Record
the attainable range before evaluating responses. The original
weight distributions and independent measurements remain essential
for any predictive choice.

The [signed bridge comparison](2026-12-27-bridge-weight.md) records the
feasible ranges, experiments in both directions, and a control moving
the same weight within classes while preserving their totals.

See the [execution and replay instructions](README.md#distant-spring-weights-on-27-december-2026).
