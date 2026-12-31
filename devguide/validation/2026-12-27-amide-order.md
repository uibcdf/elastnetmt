# Does an explicit ligand improve predictions of amide order?

**NH-R1 · 27 December 2026 · Experimental pilot** for
[ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
See the [fixed protocol](2026-12-27-amide-order-protocol.md),
[paired data](2026-12-27-amide-order.csv) and
[replay instructions](README.md#paired-amide-order-on-27-december-2026).

**Adding a mobile ligand increased the prediction error in both primary
families.** At 12 Å the family mean absolute error in ΔS² rose from
0.0380 for the geometry baseline to 0.0515 for the explicit complex.
Predicting zero change gave 0.0233. No alternative in this pilot
improved on zero change across the two families. Retain the negative
result when describing the earlier [mechanical comparisons](../binding_partner_effects_plan.md#evidence-for-a-methods-paper).

![Measured and predicted changes in amide order and absolute errors for each family](2026-12-27-amide-order.svg)

The dashed diagonal indicates perfect agreement. Orange diamonds mark
amides whose residues contact the ligand in the bound structure under
the 4.5 Å heavy-atom definition. Values on the horizontal line correspond
to zero predicted change. Every point uses the same free and bound
residue identity. The bottom bars give mean absolute errors. The third
panel is a sensitivity check because the [1HEW refinement](https://doi.org/10.1016/0022-2836%2892%2990548-X)
reports partial ligand occupancy.

## Experimental comparison

The endpoint is the change in backbone N–H order inferred from solution
NMR relaxation, bound minus free. S² is dimensionless. A larger S²
indicates more restricted reorientation. A uses the free crystal
structure, B the isolated protein at its bound coordinates and C the
complex with a mobile ligand. The principal test compares the prediction
C − A with B − A. Both use the same bound receptor coordinates.
The models have the benefit of a known ligand pose.

The [prediction file](2026-12-27-amide-order-predictions.json) uses
[ubiquitin](https://doi.org/10.1021/ja00155a020) as the only empirical
calibration. On the 63 mapped amides in BMRB 6470 list 1 the median S²
was 0.851. At each cutoff the same mapping converts the mobility of
every amide into an order estimate. This pilot uses the infinitesimal
rotation of a local Cα triplet, a virtual N–H vector and a median-scaled
exponential function. The [protocol](2026-12-27-amide-order-protocol.md#from-an-anm-to-a-prediction)
specifies the calculation. No target value enters the scale.

The [prediction manifest](2026-12-27-amide-order-freeze.sha256) was
written before the first scoring run. The selected target rows had
already been separated and hashed. Data selection used public metadata,
residue identities, availability and coordinate checks. The manifest
allows readers to check the exact files used. It supplies no independent
timestamp. This is a pilot on published observations, with two primary
families and one sensitivity family.

### Pairing and data quality

| Experimental pair | Eligible | Paired | Coverage | Paired at direct site | ΔS² positive / zero / negative |
| --- | ---: | ---: | ---: | ---: | ---: |
| [FKBP12 and rapamycin](https://doi.org/10.1016/j.jmb.2010.10.037) | 98 | 70 | 71.4% | 11 | 55 / 1 / 14 |
| [HBP D24R and histamine](https://doi.org/10.1073/pnas.1621154114) | 165 | 122 | 73.9% | 5 | 45 / 2 / 75 |
| [Lysozyme and chitotriose](https://doi.org/10.1002/pro.2092) | 125 | 84 | 67.2% | 3 | 50 / 1 / 33 |

The 60% coverage rule passed. The two primary families contribute
192 pairs. The sensitivity family contributes 84 more. The same sites
occur at both cutoffs. Missingness can be informative. In particular,
few directly contacting positions were paired in HBP and lysozyme.
Positions outside the contact set include nearby residues.

All 712 selected rows, including calibration, agreed with the
[original NMR-STAR deposits](2026-12-27-amide-order-sources.json).
The bound FKBP12 record for Val55 in
[BMRB 16931](https://bmrb.io/ftp/pub/bmrb/entry_directories/bmr16931/bmr16931_3.str)
has `Order_param_val` of 110.750 and fit error 1.001. We retained that
source row and excluded it from scoring under the fixed [0, 1] rule.
We made no substitution. The order estimate for Gly1 is outside the
structural axis of eligible triplets. A fit error of 1.625 at FKBP12
position 4 and a recorded 0.000 at HBP entity position 141 prevent
those two positions from entering the stricter subset. Both remain
in the main comparison.

## Results

All errors below are MAE in ΔS². Each primary family has weight one
half. The sensitivity family is excluded from that mean. Both cutoffs
use unit weights with no transfer of a fitted ligand stiffness.

| Prediction | FKBP12 12 Å | HBP 12 Å | Primary 12 Å | Primary 14 Å | Lysozyme 12 Å |
| --- | ---: | ---: | ---: | ---: | ---: |
| Zero change | 0.0220 | 0.0246 | 0.0233 | 0.0233 | 0.0572 |
| Geometry B − A | 0.0331 | 0.0429 | 0.0380 | 0.0385 | 0.0613 |
| Inverse coordination | 0.0316 | 0.0319 | 0.0317 | 0.0355 | 0.0572 |
| **Heavy atoms C − A** | **0.0528** | **0.0503** | **0.0515** | **0.0526** | **0.0615** |
| Carbon nodes | 0.0489 | 0.0485 | 0.0487 | 0.0499 | 0.0619 |
| Internal footprint | 0.0326 | 0.0435 | 0.0380 | 0.0370 | 0.0609 |
| Heavy increment C − B | 0.0460 | 0.0313 | 0.0387 | 0.0432 | 0.0616 |

The primary improvement, geometry MAE minus explicit MAE, was
**−0.01353** at 12 Å and **−0.01414** at 14 Å. The 12 Å individual
differences were −0.01966 for FKBP12 and −0.00740 for HBP. The
prespecified pilot rule required an improvement of at least 0.01
in each and no loss to zero change or packing. It failed.
For lysozyme alone the difference changed sign between cutoffs
(−0.00024 and +0.00023). These small differences cannot establish
equivalence.

### Where the discrepancy appears

The entries here are signed means at 12 Å. The last two model
increments sum to the predicted total before rounding.

| Family | Measured | Predicted C − A | Geometry B − A | Ligand C − B |
| --- | ---: | ---: | ---: | ---: |
| FKBP12 | +0.00848 | +0.04221 | −0.00390 | +0.04611 |
| HBP D24R | −0.00870 | +0.02605 | +0.01513 | +0.01093 |
| Lysozyme | +0.01774 | +0.01317 | −0.00381 | +0.01698 |

In FKBP12 the explicit model substantially overestimated the average
increase in order. On the 11 paired contact residues the observed mean
was +0.0250 and the model gave +0.1219. In HBP, the geometry contribution
alone already had the opposite mean sign to experiment. The positive
ligand contribution moved it further away. On the fixed B geometry,
positive coupling can only reduce the angular variance and increase
the inferred order under this mapping. A measured decrease therefore
cannot be recovered through C − B alone.

The fixed subset with changes larger than twice the combined fit error
gave the following results. The last column is an exploratory count
of matching signs for the explicit model, calculated after scoring.
The fit-error filter is descriptive. It omits uncertainty in preparation,
relaxation fitting assumptions and correlated errors.

| Family | Pairs | Zero MAE | Geometry MAE | Explicit MAE | Matching signs |
| --- | ---: | ---: | ---: | ---: | ---: |
| FKBP12 | 19 | 0.0314 | 0.0429 | 0.0699 | 17 |
| HBP D24R | 59 | 0.0378 | 0.0526 | 0.0583 | 24 |
| Lysozyme | 68 | 0.0676 | 0.0723 | 0.0661 | 32 |

In FKBP12 16 of 19 changes were positive. A rule predicting an increase
everywhere would therefore get 16 signs right. The explicit model's
17 correct signs coexist with a large magnitude error. Compare against
this directional baseline before drawing conclusions from sign counts.

## What this changes

Keep the zero and geometry controls. This experiment challenges the
combined use of a crystal structure pair, uniform springs, local Cα
rotation, the full spectrum and a one-protein conversion to S². It
cannot isolate which assumption caused the discrepancy. Crystal
environment, ligand occupancy and construct differences can contribute.
The full spectrum carries no NMR timescale selection. The unavailable
amides and two primary families limit inference. No experimental claim
about affinity, catalytic activity or thermodynamic coupling follows.

**Next diagnostic.** Use these now-inspected families for diagnosis.
First test repeatability of predicted order between independent
structures of the same biochemical state. Compare that spread with the
paired change. Then compare the local orientation proxy and packing
control on absolute order in free proteins using separate calibration
data. Keep the present errors and a zero-change baseline visible.
Before evaluating another family fix a single mapping, a preparation
rule and evidence that the experimental quantity and timescale are
compatible. Keep the unused CRBP-I and calmodulin values separate.

## Attribution

The [Ackredit bibliography](2026-12-27-amide-order.bib) combines
two detached captures. The [prediction capture](2026-12-27-amide-order-predictions.json)
contains the coordinate sources and calibration. The [evaluation capture](2026-12-27-amide-order-results.json)
contains the paired experimental deposits and papers. Together they
record 26 items and 28 uses. Preserve those roles with the citations.

| Source | Role in this pilot |
| --- | --- |
| [Lipari and Szabo, 1982](https://doi.org/10.1021/ja00381a009) | Interpretation of the measured generalized order parameter. We used deposited estimates. |
| [Ming and Brüschweiler, 2006](https://doi.org/10.1529/biophysj.105.071902) | Motivation for predicting orientational dynamics with an elastic network. Our local rotation and empirical conversion differ from their model. |
| [Zhang and Brüschweiler, 2002](https://doi.org/10.1021/ja027847a) | Motivation for a packing comparison. The inverse coordination rule is specific to this pilot. |
| [Atilgan et al., 2001](https://doi.org/10.1016/S0006-3495%2801%2976033-X) and [Woodcock et al., 2008](https://doi.org/10.1063/1.3013558) | ANM mechanics and static subsystem reduction. |
| [AlloMT](https://git.uibcdf.org/MolI/allomt/issues/41), [MolSysMT](https://doi.org/10.5281/zenodo.1298752) and [DDBJ](https://www.ddbj.nig.ac.jp/ddbj/code-e.html) | Reference for reinforcing existing local contacts, executed molecular operations and reference sequence codes. |

The [input table](2026-12-27-amide-order-protocol.md#inputs) links every
PDB and BMRB record. The scores, exclusions and model choices belong to
NH-R1. The experimental papers provide independent observations.
