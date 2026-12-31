# MBP geometry and mechanical coupling · 26 December 2026

How much of the change in MBP compliance is already present in the
geometry of a ligand-bound structure after removing its partners? Use
the [A, B, C comparison](../integrated_research_plan.md#a-common-comparison)
to separate this difference from the effect of adding partner springs at
fixed coordinates. This is a calibration. The [3PGF response](2026-12-26-mbp.md),
[footprint results](2026-12-26-footprint.md), AlloMT protocol and the
sequence and ligand maps were available before this comparison. Fix the
following choices before inspecting the new responses.

## Comparison protocol

Use structure 0 of [1OMP](https://www.rcsb.org/structure/1OMP) and
[1ANF](https://www.rcsb.org/structure/1ANF) from the PDB inputs of
[AlloMT #44](https://git.uibcdf.org/MolI/allomt/issues/44). Both contain
370 Cα positions in chain A. Retain the 3PGF mmCIF, biological assembly
and alternate A from the previous comparison. Check author residue
numbers and identities, require one Cα per position and both complete,
linked glucose units wherever S is present. Keep each partner only at
its observed pose. Use the same receptor positions in all primary models.
Exclude missing 166–174 and 368–370 and the ARG/ASN difference at 367.
Repeat on the observed positions of each entry. Only 1OMP and 1ANF
share the full 370-position axis.

| Contrast | A | B | C | Scope |
| --- | --- | --- | --- | --- |
| Maltose | 1OMP R | 1ANF R | 1ANF RS | Primary comparison on matched constructs |
| Maltose in the second geometry | 1OMP R | 3PGF R | 3PGF RS | Sensitivity to the bound input and construct |
| Antibody with sugar | 1ANF RS | 3PGF RS | 3PGF RSF | B − A includes the two sugar poses and construct differences |

Record B − A, C − B and C − A in reduced units. Report each relative
change against its starting value. Only the signed differences add.
Also compare 3PGF RF with R and RSF with RF. Removing a partner at
fixed coordinates gives a computational baseline. B − A can include
crystal and preparation differences. Neither it nor C − B establishes
the cause of the observed conformations or a binding free energy.

- Use the previous isolated ANM at 12 and 14 Å with unit contact
  weights, mobile partners and all positive modes. Require six rigid
  modes. Rebuild on each source. Preserve receptor contacts within a
  structure and require agreement with previous 3PGF results to 10⁻⁸.
- The primary X is the variance along the distance between the two
  [domain centres](2026-12-26-mbp.md#protocol). Recompute the unit vector
  between the centres for each geometry to give zero net force and torque.
  Use identical loads for each within-structure comparison. Report
  distance and variance separately.
- As a secondary geometric measurement, take the two sets of domain
  anchors within the previously frozen 15-residue 3PGF sugar contact
  set. Each side has seven Cα atoms. Residue 111 belongs to neither
  domain. Measure the distance and variance between these two centres
  throughout. This local distance cannot establish probe access.
- For the receptor alone, repeat on the intersection of the three
  Cα contact graphs at each cutoff. Retain native edge directions in
  each structure. If the common graph has extra null modes leave that
  comparison unresolved. A change in X on this graph can arise from
  directions and the measurement axis even with identical edges.
- In the common models compare all 23 maltose heavy atoms with the 12
  carbons and a local reinforcement of the observed 4.5 Å receptor
  contact set. For this last control distribute the full number of
  receptor–sugar springs, following the nominal AlloMT comparison.
  Check the 23-atom response independently by relaxed reduction.
- Transfer the previous 26-residue antibody footprint and all seven
  controls unchanged to R and to RS where available. Apply the previous
  3PGF unit-weight relaxed half-trace at each cutoff as a **fixed**
  increment across the three geometries. Measure the primary response
  and retain the complete distribution. These sites were matched in
  3PGF only. Their transfer tests the stability of the comparison.

## Diagnostic added after the contact intersection

The receptor comparison changed sign on the shared graph. To investigate
that observation, split the edges present in each native graph and absent
from the intersection into two disjoint sets. One set joins an N anchor
directly to a C anchor. The other includes intradomain edges and edges
with at least one unassigned endpoint. Restore each set alone, then
both. Keep the original directions, forces and coordinates of each
source. Check that adding either set cannot increase X, that restoring
both reconstructs the native graph, and that the original endpoints
agree to 10⁻⁸. Report both orders of addition through the four measured
states. The finite effects need not add.

Repeat with just 1OMP and 1ANF and all 370 positions to check dependence
on the third structure and the reduced axis. The number of springs in
the two sets is unconstrained. Treat the resulting differences as a
diagnostic of the contact convention in these structures.

## Results on matched positions

The [saved comparison](2026-12-26-mbp-geometry.json) retains the
370-position 1OMP and 1ANF axes and the 358-position 3PGF axis as
observed. The common axis has 357 residues, 155 N anchors and 187 C
anchors. On that axis the separation between domain centres is 31.643 Å
in 1OMP, 28.561 Å in 1ANF and 28.663 Å in 3PGF. The wall distances are
15.820, 10.439 and 10.313 Å. Both bound inputs share the 15 sugar-contact
residues. Only 1ANF adds position 344 at 4.5 Å.

Each column shows the signed percentage change from the first named
condition to the second. The middle pair of columns isolates the
mechanical effect of maltose and the combined change in the
matched-construct comparison. The last column isolates the effect of
the antibody at fixed sugar occupancy.

| Positions | Cutoff | Measure | 1OMP R → 1ANF R | 1ANF R → RS | 1OMP R → 1ANF RS | 1ANF RS → 3PGF RS | 3PGF RS → RSF |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Observed | 12 Å | Domains | −24.06 | −46.58 | −59.43 | +1.75 | −1.71 |
| Observed | 12 Å | Wall | −38.35 | −68.05 | −80.30 | +0.58 | −1.00 |
| Observed | 14 Å | Domains | −30.65 | −40.87 | −59.00 | +1.04 | −1.64 |
| Observed | 14 Å | Wall | −46.39 | −51.66 | −74.09 | −2.21 | −1.05 |
| Common | 12 Å | Domains | −24.81 | −48.98 | −61.64 | −3.47 | −1.71 |
| Common | 12 Å | Wall | −40.31 | −69.44 | −81.76 | −2.71 | −1.00 |
| Common | 14 Å | Domains | −32.13 | −42.54 | −61.00 | −2.58 | −1.65 |
| Common | 14 Å | Wall | −48.39 | −52.23 | −75.35 | −4.84 | −1.05 |

At 12 Å the common-axis domain variance falls from 0.037229 to 0.027993
on changing receptor geometry, then to 0.014282 on adding the sugar.
The total reduction is 61.64%. The second step accounts for a larger
absolute change at 12 Å. At 14 Å the first step is slightly larger.
Thus the similar combined reductions do not fix the relative size of
the two contributions. The local wall shows a larger relative change
than the full domain measurement in both steps.

For the antibody comparison, restricting the two bound inputs to the
same positions changes the **sign** of the interdomain RS difference at
both cutoffs. The fixed-coordinate contribution of F is much more stable
at about 1.6–1.7% with sugar. The RS difference mixes receptor geometry,
construct and maltose pose. Avoid assigning it to the antibody.

## Receptor contact graphs

Each pair gives the domain and wall variances in reduced units on the
357-position receptor. All six networks on the intersections retained
only the six rigid modes. Each shared graph removes a different subset
of native edges from each structure.

| Structure | Cutoff | Native edges | Native X | Shared edges | Shared X |
| --- | --- | ---: | ---: | ---: | ---: |
| 1OMP | 12 Å | 5373 | 0.037229 / 0.109593 | 5089 | 0.039982 / 0.131242 |
| 1OMP | 14 Å | 7979 | 0.016027 / 0.049787 | 7580 | 0.016847 / 0.058375 |
| 1ANF | 12 Å | 5430 | 0.027993 / 0.065419 | 5089 | 0.100701 / 0.191048 |
| 1ANF | 14 Å | 8113 | 0.010877 / 0.025693 | 7580 | 0.042034 / 0.081603 |
| 3PGF | 12 Å | 5488 | 0.025517 / 0.059730 | 5089 | 0.106253 / 0.188040 |
| 3PGF | 14 Å | 8238 | 0.010001 / 0.023458 | 7580 | 0.044034 / 0.081090 |

On the shared contacts, both bound geometries have **higher** X than
1OMP. The ordering reverses when each structure supplies its own edges.
This holds for both measurements at both cutoffs. An intersection is a
control on edge membership. It removes contacts made possible by closure
as well as contacts near the cutoff.

## Restoring contacts

The [additional record](2026-12-26-mbp-contacts.json) reports the two
orders of restoration. Common uses the three structures on 357 positions.
Observed uses only the matched pair on 370 positions. The two counts
give the number of added edges. The four X columns again give domains /
wall. Each middle column adds one set to the intersection. Both together
recover the native graph.

| Positions | Structure | Cutoff | N–C | Other | Shared X | Add N–C | Add other | Add both |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Common | 1OMP | 12 Å | 59 | 225 | 0.03998 / 0.13124 | 0.03884 / 0.11634 | 0.03768 / 0.12469 | 0.03723 / 0.10959 |
| Common | 1ANF | 12 Å | 112 | 229 | 0.10070 / 0.19105 | 0.02950 / 0.07093 | 0.09134 / 0.17010 | 0.02799 / 0.06542 |
| Common | 3PGF | 12 Å | 115 | 284 | 0.10625 / 0.18804 | 0.02842 / 0.06749 | 0.09319 / 0.16183 | 0.02552 / 0.05973 |
| Common | 1OMP | 14 Å | 129 | 270 | 0.01685 / 0.05838 | 0.01654 / 0.05182 | 0.01623 / 0.05576 | 0.01603 / 0.04979 |
| Common | 1ANF | 14 Å | 226 | 307 | 0.04203 / 0.08160 | 0.01140 / 0.02712 | 0.03824 / 0.07255 | 0.01088 / 0.02569 |
| Common | 3PGF | 14 Å | 214 | 444 | 0.04403 / 0.08109 | 0.01086 / 0.02544 | 0.03867 / 0.06940 | 0.01000 / 0.02346 |
| Observed | 1OMP | 12 Å | 85 | 135 | 0.03448 / 0.11209 | 0.03404 / 0.10014 | 0.03382 / 0.10985 | 0.03341 / 0.09816 |
| Observed | 1ANF | 12 Å | 109 | 126 | 0.08441 / 0.15701 | 0.02598 / 0.06314 | 0.07849 / 0.14659 | 0.02537 / 0.06052 |
| Observed | 1OMP | 14 Å | 151 | 182 | 0.01518 / 0.05149 | 0.01504 / 0.04726 | 0.01483 / 0.05020 | 0.01470 / 0.04608 |
| Observed | 1ANF | 14 Å | 196 | 198 | 0.03587 / 0.06895 | 0.01049 / 0.02565 | 0.03331 / 0.06295 | 0.01019 / 0.02470 |

At 12 Å in 1ANF, restoring 112 N–C edges lowers domain X from 0.10070
to 0.02950. Restoring the other 229 alone lowers it to 0.09134.
At both cutoffs and on both axes, restoring only the direct N–C edges
recovers the original ordering for domain and wall X. Restoring just
the remaining edges leaves the inverted ordering. This result survives
excluding 3PGF and retaining all 370 positions in the pair. It does
not establish a physical pathway through particular residues. The
[spring comparison](2026-12-26-mbp-laws.md) tests this ordering under
distance and atomic weighting and finds exceptions for the wall.

## Maltose representations

The two counts refer to springs from R to S. Each effect column gives
percentage reductions in X for domains / wall at fixed geometry. The
footprint receives the nominal weight of all heavy-atom cross springs.

| Structure | Cutoff | All edges | Carbon edges | 23 atoms | 12 carbons | Footprint |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 1ANF | 12 Å | 843 | 435 | 48.98 / 69.44 | 41.99 / 60.36 | 17.13 / 46.43 |
| 1ANF | 14 Å | 1380 | 724 | 42.54 / 52.23 | 33.56 / 41.36 | 15.79 / 65.31 |
| 3PGF | 12 Å | 866 | 448 | 45.97 / 67.43 | 38.92 / 58.13 | 14.91 / 44.28 |
| 3PGF | 14 Å | 1417 | 738 | 39.12 / 50.21 | 30.30 / 39.17 | 13.20 / 64.44 |

The carbon model preserves most of the change with fewer springs. Local
reinforcement gives a substantially smaller domain effect. Its wall
effect is smaller at 12 Å and larger at 14 Å than that of the mobile
23-atom ligand. Matching nominal stiffness does not preserve the response
at both length scales.

## Antibody footprint transfer

The first two columns at each cutoff give the percentage reductions of
domain X under the original antibody patch and the median across the
seven controls. The count gives the number of controls with larger
reductions. The same absolute amount of stiffness was applied to all
patches at a given cutoff, including the unliganded geometry.

| Structure | Background | Patch 12 Å | Median 12 Å | Larger | Patch 14 Å | Median 14 Å | Larger |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1OMP | R | 0.89 | 5.18 | 7 | 1.03 | 8.23 | 7 |
| 1ANF | R | 0.61 | 4.32 | 7 | 0.86 | 6.88 | 6 |
| 1ANF | RS | 1.14 | 3.09 | 6 | 1.45 | 4.72 | 6 |
| 3PGF | R | 0.62 | 4.96 | 7 | 0.90 | 6.81 | 6 |
| 3PGF | RS | 1.11 | 3.30 | 6 | 1.51 | 4.59 | 6 |

At least six alternatives exceed the original patch in every comparison.
This result survives transferring the positions. The contrasts concern
local reinforcement of a fixed receptor and cannot rank antibody poses
or binding affinities. The open structure contains no modelled sugar
or antibody.

See [execution and replay](README.md#mbp-geometry-controls-on-26-december-2026).
