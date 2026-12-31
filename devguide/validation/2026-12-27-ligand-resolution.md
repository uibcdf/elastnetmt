# Ligand resolution at matched stiffness · 27 December 2026

First calibration in the [representation benchmark](../binding_partner_effects_plan.md#representation-benchmark)
for [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
The [MBP comparisons](2026-12-26-mbp-geometry.md#maltose-representations)
and the [two-protein controls](2026-12-27-distant-springs.md) were available
when choosing this design. Both families stay in calibration.

## Question and comparison

At fixed geometry, does the same total effective stiffness reproduce the
heavy-atom effect on the distance between domain centres? Does it improve
agreement over the same nominal cross weight? Evaluate each approximation
separately. Let X be the compliance under the previously specified pair of
balanced unit loads, in inverse model spring units. Use all positive ANM
modes and the [A, B, C conditions](../integrated_research_plan.md#a-common-comparison).
Keep A and B unchanged while replacing the model for C.

The primary score is the absolute difference in **percentage points**
between 100 × (X(C) / X(B) − 1) and the same effect with the mobile
heavy atoms. Report the signed effects too. Zero discrepancy means
agreement on this load. No experimental accuracy threshold has been set.

## Fixed inputs and controls

- Reuse the [four sources, mappings and anchors](2026-12-27-distant-springs.md#molecular-inputs)
  at structure 0, without periodic images. Retain 370 Cα atoms for MBP
  and 214 for AdK. The primary loads are N–C and NMP–LID. Retain the
  MBP wall, the additional common-position load, NMP–core and LID–core
  separately. Keep the two 1AKE positions as paired sensitivity checks.
- Use the joint distance and domain matching from the [weight controls](2026-12-27-distant-springs.md#weight-controls)
  with 15% distant weight, 2 Å intervals and the mean target. Use the
  inverse-square law first, then the Gaussian law. Repeat with ordinary
  unit springs through 12 Å. All ligand and footprint edges use 12 Å.
- Include 23 maltose or 57 Ap5A heavy atoms with unit springs as the
  reference. Test the 12 or 20 carbons alone and, for Ap5A, the carbons
  plus the five phosphorus atoms. Carbon selection discards every alternate
  ligand site in 1AKE. Expect identical unscaled carbon effects on both
  positions. Matched weights can carry information from the full model.
- For the footprint take all receptor residues with a heavy atom within
  4.5 Å of any heavy ligand atom. Spread the increment uniformly over
  existing receptor edges inside this set within 12 Å. Record the site
  and the number of edges. The unit control adds one per such edge.

## Matching rules

1. Measure each option with unit weights. Record internal ligand and
   interface edge counts. Leave internal ligand springs at one thereafter.
2. Match the sum of the reference cross weights by applying one factor
   to all cross edges. For the footprint use this sum as added weight.
3. In a separate run match T = tr(H_eff − H_B) / 2 to the heavy-atom
   value. Use the relaxed receptor operator. Solve for a positive cross
   weight without fitting any response. For the footprint T is already
   the added weight. Matching T fixes a scalar and leaves the directions
   and spatial distribution free to differ.
4. Verify each target to absolute 10⁻⁸. Check six rigid modes, positive
   compliance, unchanged receptor edges in the mobile models and no
   increase in X relative to B. Compare reduced responses to a force
   balance solve on the intact complex. Reproduce the joint reference
   projections to 10⁻⁸. Stop on inconsistent maps, unreachable targets
   or failed numerical controls. Use one numerical thread without sampling.

Keep the original and matched comparisons together. These controls use
the detailed ligand to determine the matching target and its footprint.
They test mechanical fidelity under known poses. Independent prediction
with only a site or a reduced ligand available requires a separately
calibrated rule for the weight and a held-out measurement.

## Follow-up at equal node count

After observing that adding the five P positions narrowed the Ap5A
domain gap, test whether five other sites do as well. Use the same 20
carbons and add either O2A, O2B, O2G, O2D and O2E (one oxygen per
phosphate), or the five nitrogen positions on one adenine. Test each end
separately on each alternate, using all three weight conventions. Check
that the two nitrogen controls, like the carbon model, are unchanged
across alternate positions before matching. Compare all four 25-node
models. Equal count still allows different internal edges and different
contacts with the receptor. These are exploratory location controls with
identical spring rules for every element.

## Results

**Matching the effective stiffness left a small domain discrepancy for
maltose and a large one for Ap5A with the same carbon selection rule.**
The table gives signed coupling effects in percent under the primary
receptor law. Negative values indicate a smaller displacement under the
same load. The last column gives the absolute gap to the heavy-atom
response in percentage points after matching T.

| System and pose | Model | Unit | Matched cross sum | Matched T | Gap at matched T |
| --- | --- | ---: | ---: | ---: | ---: |
| MBP | Heavy | −13.75 | −13.75 | −13.75 | 0 |
| MBP | C | −10.13 | −13.21 | −13.25 | 0.50 |
| MBP | Footprint | −0.78 | −3.82 | −2.92 | 10.83 |
| AdK A | Heavy | −28.38 | −28.38 | −28.38 | 0 |
| AdK A | C | −8.32 | −13.20 | −13.29 | 15.09 |
| AdK A | C + P | −16.60 | −22.81 | −22.91 | 5.47 |
| AdK A | Footprint | −5.48 | −18.76 | −13.89 | 14.49 |
| AdK B | Heavy | −26.15 | −26.15 | −26.15 | 0 |
| AdK B | C | −8.32 | −13.22 | −13.31 | 12.85 |
| AdK B | C + P | −15.35 | −21.15 | −21.25 | 4.91 |
| AdK B | Footprint | −5.48 | −18.78 | −13.91 | 12.25 |

Each heavy row repeats one reference. The 843, 2,322 and 2,329 cross
springs give T of 392.81, 1,096.56 and 1,099.85, respectively. Matching
the cross sum assigns the footprint more than twice the effective
stiffness of that reference. This brings it closer on the primary load
than matching T in all three cases. The footprints have 47 edges within
16 residues for MBP and 218 within 37 residues for both AdK positions.

The additional MBP wall load gives −50.76% for heavy atoms, −50.71% for
carbons and −32.62% for the footprint at matched T. For AdK A, switching
from NMP–LID to LID–core reduces the carbon gap from 15.09 to 6.44
points. On that second load the footprint gap is 10.91 points. The
relative ordering of carbon and footprint therefore depends on which
motion is measured.

**Receptor sensitivity.** With the Gaussian control the domain gaps for
carbons at matched T are 0.50, 15.19 and 12.93 points in table order.
The ordinary 12 Å ANM gives 0.77, 18.18 and 15.13 points. The MBP
heavy-atom effect in that last model is −46.59% using all 370 positions.
The [earlier −48.98%](2026-12-26-mbp-geometry.md#maltose-representations)
used a 357-position network. Changing the receptor law has a larger
effect here than changing the two normalization rules for carbon nodes.

**Geometry and coupling.** Under the primary law the share of the
total domain decrease already present in the isolated closed receptor,
(X(A) − X(B)) / (X(A) − X(C)), stays between 91.31% and 98.20% across
all AdK options and both positions. In MBP it ranges from 47.78% to
94.13%. The numerator is fixed within a family. A smaller predicted
ligand contribution raises this share. Preparation differences remain
part of the A to B contrast.

### Which five additional nodes?

Each model below includes the same 20 Ap5A carbons. Entries give
alternate A / alternate B. The discrepancy uses the NMP–LID load at
matched T. The last column gives the signed effect at B minus that at
A. The heavy-atom reference changes by +2.23 points.

| Five extra sites | Cross edges | Internal edges | Gap in points | Pose difference in points |
| --- | ---: | ---: | ---: | ---: |
| Phosphorus atoms | 1,015 / 1,019 | 176 / 176 | 5.47 / 4.91 | +1.66 |
| One O2 per phosphate | 1,011 / 1,012 | 178 / 178 | 5.58 / 4.30 | +0.95 |
| Nitrogens on adenine A | 990 / 990 | 151 / 151 | 15.66 / 13.41 | −0.02 |
| Nitrogens on adenine B | 1,013 / 1,013 | 151 / 151 | 15.52 / 13.27 | −0.01 |

The phosphorus and O2 choices both reproduce more of the reference
effect than either terminal selection across the three receptor laws.
Their order changes with the alternate position. On A the phosphorus
and adenine B models have almost the same number of cross edges but
differ by 10.05 points. The nitrogen models cannot distinguish the
poses under identical unit weights. Their small differences after
matching come from the pose-specific target.

This result motivates testing coverage of the intervening chain when
choosing reduced nodes. Atom identity enters only in selection here.
The model cannot ascribe this effect to phosphorus chemistry. Locations,
edge directions and internal connectivity still covary. The next control
would keep the same node positions and vary internal connectivity at
matched T. A prospective selection rule needs other ligand families.

### Numerical checks

The [saved record](2026-12-27-ligand-resolution.json) includes 147
spectra with six rigid modes each. All 28 stiffness matches agreed
with their targets within 8.58 × 10⁻¹¹. All 324 comparisons with an intact
force balance agreed within 6.22 × 10⁻¹⁶ in inverse model spring units.
These checks share the input geometry. They provide no additional
biological replicates. See the [execution and replay instructions](README.md#ligand-resolution-on-27-december-2026).
