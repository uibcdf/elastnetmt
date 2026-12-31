# Representing both sides of a protein interface · 27 December 2026

**1TCD-R1 · Calibration design** for the [representation benchmark](../binding_partner_effects_plan.md#representation-benchmark)
under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
The intended consumers are BindingMT and AlloMT. The [GNM control](../binding_partner_effects_plan.md#1tcd-protein-partner-control)
and [PDZ3 site comparison](2026-12-27-pdz3-resolution.md#why-a-fixed-site-can-still-change-the-stiffness-cycle)
were available when choosing this design. The two chains of the same
dimer form one calibration case.

## Question and primary comparison

How well do simpler representations of an interface reproduce the change
in **internal distances** in either subunit when the partner is allowed
to move? Does the answer depend on which residues and edges carry the
same effective stiffness?

The primary model is an anisotropic network (ANM) with unit intrachain
springs up to 12 Å. B isolates one chain at the deposited geometry.
C couples the same chain to its partner or a stated proxy. For each
pair of distinct residues in the common interface, use the variance
of the first-order change in their Cα distance, in inverse model spring
units. Let X be the mean of these variances. Report X(B), X(C), their
difference and E = 100 × (X(C) / X(B) − 1). The primary score is
|E(model) − E(reference)| in percentage points at matched effective
stiffness, separately for A and B. Also report the root mean square
of the individual pair errors in C, divided by X(B) and multiplied
by 100. This identifies cancellation in the mean. Use E = 0 for the
deletion baseline. No independent experimental endpoint, practical
equivalence margin or direction of ranking has been set.

## Frozen inputs

- Reuse the [archived digest and Cα selection](2026-12-26-gnm-partner.json)
  on the MolSysMT copy of [1TCD](https://www.rcsb.org/structure/1TCD).
  Use structure 0 and the deposited A+B dimer without periodic images.
  Use amino acids only, excluding solvent and other groups. Omit hydrogen
  and deuterium. There are no alternate positions on the protein.
  The GNM and ANM use no masses, charges or fitted scales.
- Keep all observed Cα nodes, A4–251 and B3–251. Match copies by author
  residue number and verify identities. Do not build A3. Exchange the
  chain IDs on a copy using MolSysMT, remap by source indices and check
  both cross contacts and internal responses after reversing the roles.
  The real subunits can give different responses even if relabelling
  leaves each one invariant.
- Count heavy-atom pairs across the interface within 4.5 Å, including
  every interchain residue pair with a positive count. The input audit
  found 495 atom pairs, 98 residue pairs and 36 and 35 residues on A
  and B. Use the 35 positions present in both sets to define all 595
  unordered reporter pairs on each side. Use the identical pairs for
  every representation. Do not include interchain distances in B.
- Repeat with 14 Å ANM and with 7.5 and 10 Å scalar Gaussian networks
  (GNM). For GNM use the mean relative fluctuation of the same pairs
  in reduced units. Report the trace of internal covariance for the
  whole receptor as a separate observable under each law.

## Representations and checks

1. The reference couples two mobile chains. Assign one spring per
   interchain residue pair with weight equal to its heavy-atom contact
   count. Keep the same intrachain springs when changing the cross
   contacts. Compare a binary graph on that support and a mobile dimer
   using the intrachain Cα cutoff also across the interface.
2. Compare a receptor-only footprint that reinforces existing edges
   within that chain's own site. At matched effective stiffness repeat
   using only the 35 common residues, then only the shared intrachain
   edges within those residues. Record the two edge lists before taking
   their intersection. This separates site membership from edge choice.
3. Keep unit weights, equal nominal sum and equal effective stiffness
   T = tr(H_eff − H_B) / 2 separate. For the reference use raw counts.
   T uses the relaxed Schur complement. Match only one positive factor
   on the mobile cross springs within (0, 64]. Fit T independently for
   each receptor. The two fitted factors can describe distinct dimers.
   For proxies distribute the added weight equally over eligible edges.
   No response is fitted. Preserve an unreachable match as unavailable.
4. Use all positive modes. Remove one translation in GNM and the three
   translations and three infinitesimal rotations of the retained
   receptor in ANM. Compare the projected full covariance with the
   pseudoinverse of the relaxed operator. Use the isolated chain's
   rigid subspace in both conditions. Check all pair variances for
   increases and reproduce the four earlier GNM controls. Require the
   original 10⁻⁹ tolerance for those controls and absolute 10⁻⁸ for
   operator, response and target checks. Stop on inconsistent mappings,
   unexpected nullity or failed numerical checks. No random sampling.
   Use one numerical thread and a 3 GiB memory ceiling.

A bound pose defines both the contact map and the measurement region.
Keep this dimer in calibration. Geometric preparation, the off-interface
response, other assemblies and independent experimental accuracy remain
separate questions.

## Exploratory transfer between copies

The initial measurements used a separate effective stiffness target on
each side. For instance, the reference gave T = 127.042 on A and 125.881
on B for the primary ANM. Can the *same* mobile model approximate both
sides? Keep the cross weight fitted to A, evaluate B on that same
dimer, and reverse the assignment. Do this only for the binary and
Cα mobile models. Report both the change from fitting T on the
receiving side and the gap to its reference. Check the second Schur
complement against the other block of the same full covariance. Keep
this exploratory comparison separate from the primary scores. A
receptor-only site has no second mobile chain to evaluate.

## Method provenance

The [BibTeX export](2026-12-27-1tcd-interface.bib) comes from the
[Ackredit capture](2026-12-27-1tcd-interface.json). The JSON retains
the method and software roles. Keep these qualifications with the
citations when preparing a communication.

| Source | Use in this comparison |
| --- | --- |
| [Maldonado and colleagues, 1998](https://doi.org/10.1006/jmbi.1998.2094) | Experimental coordinates of 1TCD. The mechanical reference and the interchain cutoff are study choices. |
| [Zen, Micheletti, Keskin and Nussinov, 2010](https://doi.org/10.1186/1472-6807-10-26) | The comparison of an interface with and without a mobile partner at fixed geometry motivated the design. We use a different network and pair observable, without their dimer classification. |
| [Bahar, Atilgan and Erman, 1997](https://doi.org/10.1016/S1359-0278%2897%2900024-2) and [Atilgan and colleagues, 2001](https://doi.org/10.1016/S0006-3495%2801%2976033-X) | Scalar and anisotropic elastic networks. Full positive spectra with a separate rigid projection on each subunit. |
| [Erman, 2022](https://doi.org/10.1088/1478-3975/ac50ba) | Adaptation of the contact-count idea to the cross block. Intrachain springs remain uniform. The ANM uses Cα edge directions. |
| [Woodcock and colleagues, 2008](https://doi.org/10.1063/1.3013558) | Relaxed subsystem mechanics. Compare the static Schur complement with projected covariance. No frequency equivalence is assumed. |
| [AlloMT partner mechanics](https://git.uibcdf.org/MolI/allomt/issues/41) | Reference implementation for reinforcement of existing local springs. The two common-support controls extend that comparison. |
| [MolSysMT](https://doi.org/10.5281/zenodo.1298752) | Executed software for the source system, selections, atom correspondence, chain relabelling and contact searches. |

The representation choices, weight matching, error scores and transfer
check belong to this calibration. The citations distinguish scientific
background from the work actually executed. They establish no claim
of novelty.

## Exploratory sensitivity to the measured region

The primary pair errors span a wide range. As a descriptive check,
exclude each of the 35 reporter positions in turn from the score,
leaving the networks and fitted weights unchanged. Keep all 561 pairs
among the remaining 34 positions. Recompute the isolated mean on the
same pairs and report the range of mean and RMS errors across the
35 omissions. Do not select a preferred subset or interpret overlapping
subsets as independent observations.

## Results

**Keeping the 98 interchain residue pairs and replacing their contact
counts with one common weight gave the closest primary mean on both
sides.** This used the detailed model's effective stiffness as a target.
The small mean discrepancy coexisted with appreciable errors for
individual distances.

### Primary ANM comparison

The isolated means were 0.486350 on A and 0.493591 on B. All entries
use the same 595 pairs per side. The table gives the coupled mean C,
the difference C − B in model units and the signed effect E. The last
two columns give the absolute mean discrepancy in percentage points
and the RMS discrepancy as a percentage of the isolated mean. Every
alternative below matches T. Deletion would give an error of 43.66
points on A and 43.44 on B.

| Chain | Representation | C | C − B | E (%) | Mean gap | Pair RMS (%) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| A | Mobile counts | 0.274018 | −0.212332 | −43.66 | 0 | 0 |
| A | Mobile binary | 0.273424 | −0.212926 | −43.78 | 0.12 | 3.36 |
| A | Mobile Cα cutoff | 0.256538 | −0.229812 | −47.25 | 3.59 | 15.03 |
| A | Local footprint | 0.357545 | −0.128805 | −26.48 | 17.17 | 48.03 |
| A | Common site | 0.354470 | −0.131879 | −27.12 | 16.54 | 47.18 |
| A | Common edges | 0.354354 | −0.131996 | −27.14 | 16.52 | 47.14 |
| B | Mobile counts | 0.279192 | −0.214400 | −43.44 | 0 | 0 |
| B | Mobile binary | 0.276330 | −0.217261 | −44.02 | 0.58 | 3.35 |
| B | Mobile Cα cutoff | 0.258624 | −0.234967 | −47.60 | 4.17 | 15.82 |
| B | Local footprint | 0.360072 | −0.133519 | −27.05 | 16.39 | 46.31 |
| B | Common site or common edges | 0.360072 | −0.133519 | −27.05 | 16.39 | 46.31 |

The local footprint distributed its weight across 207 edges on A and
197 on B. Restricting both sides to the same 35 positions removed nine
edges from A. Requiring the same edge list removed one more. The small
change on A and the identical result on B show that this mismatch
between copies explains little of the footprint discrepancy here.

![Cumulative distribution of errors for each chain at matched effective stiffness](2026-12-27-1tcd-interface.svg)

**Figure 1.** For each horizontal error limit, the curve gives the
percentage of pairs whose absolute model error falls within that limit.
A higher curve means more pairs agree to that precision. The denominator
is the isolated mean over the entire interface. For example, at 5%,
521 of 595 pairs on each side were within the limit for the binary model,
334 and 324 for the Cα cutoff, and 167 on each side for the local footprint.
This is a descriptive example. No acceptance threshold was fitted.
The horizontal view stops at 60% for readability. Eight Cα pairs per
chain and 73 and 74 footprint pairs respectively exceeded that value.
They remain in the statistics and [individual data](2026-12-27-1tcd-interface.json).

### Matching and choice of observable

The same total cross weight of 495 produced T = 127.04 for the count
model on A, 147.96 for binary contacts and 215.15 for a 12 Å Cα cutoff.
The local proxy directly added 495 to T. The primary scores thus depend
on the normalization. The table gives absolute errors in the mean
effect on A / B, in percentage points.

| Representation | Unit | Matched nominal sum | Matched T |
| --- | ---: | ---: | ---: |
| Mobile binary | 14.05 / 13.60 | 1.75 / 2.34 | 0.12 / 0.58 |
| Mobile Cα cutoff | 11.69 / 12.40 | 10.84 / 11.55 | 3.59 / 4.17 |
| Local footprint | 7.50 / 7.48 | 11.51 / 12.56 | 17.17 / 16.39 |

Matching T improved the mean comparison for both mobile alternatives
and worsened it for the local proxy. At matched nominal sum the footprint
even gave a whole-chain trace effect of −13.36% on A, close to the
reference −13.37%, while missing the interface mean by 11.51 points.

Across the four network laws the binary model always had the smaller
pair RMS error of the two reduced mobile models at matched T. For the
10 Å GNM, the Cα cutoff gave the closer **mean** on both sides. These
are distinct observables with different aggregation rules.

| Law | Binary mean gap | Cα mean gap | Binary pair RMS (%) | Cα pair RMS (%) |
| --- | ---: | ---: | ---: | ---: |
| ANM 12 Å | 0.12 / 0.58 | 3.59 / 4.17 | 3.36 / 3.35 | 15.03 / 15.82 |
| ANM 14 Å | 0.09 / 0.15 | 0.63 / 1.14 | 3.93 / 3.64 | 9.87 / 9.98 |
| GNM 7.5 Å | 2.75 / 3.27 | 4.18 / 3.65 | 5.57 / 6.20 | 9.79 / 10.44 |
| GNM 10 Å | 1.91 / 2.28 | 1.28 / 0.86 | 5.81 / 6.08 | 8.65 / 9.57 |

### Exploratory results

**Transfer.** The 12 Å binary cross weights were 4.195 when fitted on A
and 4.139 on B. Applying the A weight to B gave E = −44.14% compared
with −44.02% after fitting on B. Applying the B weight to A gave
−43.66% compared with −43.78% after fitting on A. In all 16 transfers
across the four laws and two mobile alternatives the effect changed by
at most 0.23 points relative to fitting that side directly. A single
dimer can therefore approximate both side-specific calibrations here.
This test used two copies of the same protein in the same structure.

**Omissions.** On each side, omitting any one reporter position preserved
the primary ordering of binary, Cα and footprint on both scores. The
binary pair RMS ranged from 3.27% to 3.56% on A and 2.94% to 3.53% on B.
The corresponding Cα ranges were 10.16–15.89% and 10.49–16.72%.
The footprint ranges were 41.91–49.63% and 40.28–47.84%. These ranges
describe sensitivity to the measured set. The same residue participates
in many distances, so 595 pairs cannot substitute for 595 independent
observations.

## Checks and decision

All 96 core C measurements and 16 transfers were available. The 72
mobile projections agreed with their relaxed solves within 3.55 × 10⁻¹⁴.
Relabelling recovered all eight Cα covariance blocks within 9.44 × 10⁻¹⁵
and the transposed atomic contact map exactly. The four archived GNM
controls passed at 10⁻⁹. Matched targets agreed within 9.54 × 10⁻¹¹.
No reporter variance increased beyond tolerance. See the [replay record](README.md#1tcd-interface-resolution-on-27-december-2026).

**Scope for a methods paper.** At this interface, the interchain contact
map retained useful information even after replacing multiplicities by
a single calibrated weight. A scalar match could still hide spatial
errors. The reference itself uses those same contacts, so this is a
mechanical fidelity test. It establishes neither a preferred experimental
model nor binding strength, functional coupling or a general rule for
other interfaces.

**Next comparison.** Carry a mobile binary partner, the detailed
reference, a Cα cutoff, deletion and a local footprint into the
[antibody-fragment panel](../binding_partner_effects_plan.md#protein-binder-calibration-with-mbp).
Keep both antibody chains together, check a distant receptor load and
report the four sugar/fragment conditions. A prediction study still
needs weights chosen without the test reference and independent
experimental observations from separate receptor families.
