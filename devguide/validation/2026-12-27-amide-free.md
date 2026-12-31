# Free-protein amide order · NH-R3 results, 27 December 2026

**The full-spectrum angular ANM lost to inverse degree on both endpoints
in all four primary families.** It also had greater absolute error than
the constant ubiquitin median in all four. Two particularly soft FCCH
structures account for part of the loss. Removing the entire FCCH family
from the average still leaves a disadvantage on both endpoints.

[Protocol](2026-12-27-amide-free-protocol.md) ·
[Predictions](2026-12-27-amide-free-predictions.json) ·
[Results](2026-12-27-amide-free-results.json) ·
[Per-site table](2026-12-27-amide-free.csv) ·
[Replay](README.md#free-protein-amide-order-on-27-december-2026)

![Individual errors and correlations for four primary and two sensitivity proteins, followed by a comparison of the lowest stiffness and ANM error in FCCH](2026-12-27-amide-free.svg)

## What was held out

The [local freeze](2026-12-27-amide-free-freeze.sha256) precedes
evaluation. It binds the protocol, predictor, scoring script, sample
metadata, NH-R1 calibration source and all 220 sets of predictions
(110 structures at two cutoffs). The two prediction runs were identical.
The prediction SHA-256 is
`b933a3a56a57f0dc7d382bdc026f8709e1005f9eb7b8a9f673a21750a58be16a`.
The sample definitions include the original mmCIF and NMR-STAR digests.
The 468 selected nitrogen rows matched the original deposits exactly.
The shared mask retained 465 sites. CsPin 97 and Sigma 1.1 positions
1 and 76 were modelled endpoints. All other recorded values passed
the range check. Missing sites and fit errors are retained in the JSON.

We used the [NH-R1](2026-12-27-amide-order-protocol.md#from-an-anm-to-a-prediction)
orientation derivative, equal springs and fixed conversion from mobility
to dimensionless S². The only calibration observations were the original
63 ubiquitin amides. [NH-R2](2026-12-27-amide-repeatability.md) informed
the questions and the half-step diagnostic. Each evaluation protein had
a new sequence and order list. Each family contributes one protein.
The structures within one deposit share the same measurements and may
share experimental information with structure determination. There is
no independent replication across coordinate deposits here.

## Primary endpoints

The primary set covers 306 measured amides out of 394 eligible positions,
across 70 structures. All four proteins passed both coverage thresholds.
Each number is a mean of per-structure scores. The last row gives equal
weight to the four proteins. Lower mean absolute error (MAE) and higher
Spearman ρ are better. Correlation with the constant is undefined.

| Protein | Measured / eligible | Constant MAE | Inverse degree MAE | ANM MAE | Inverse degree ρ | ANM ρ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| OST | 77 / 83 | 0.07036 | 0.06885 | 0.09290 | 0.32015 | 0.27554 |
| FCCH | 71 / 104 | 0.10303 | 0.09494 | 0.32630 | 0.19188 | 0.08478 |
| CsPin | 73 / 92 | 0.05179 | 0.04547 | 0.10210 | 0.24968 | 0.17837 |
| EVH1 | 85 / 115 | 0.03052 | 0.05119 | 0.11797 | −0.21999 | −0.25291 |
| **Mean at 12 Å** | | **0.06392** | **0.06511** | **0.15982** | **0.13543** | **0.07144** |

The MAE gain over inverse degree was **−0.09471 S²** against a target
of +0.010. Rank gain was **−0.06399** against +0.05. Omitting one
family at a time gave MAE gains from −0.11826 to −0.04915 and rank gains
from −0.07434 to −0.04962. Neither endpoint meets the follow-up rule.
EVH1 had negative correlations for both methods. A lower error for
packing gives little reassurance about its usefulness for ranking
individual sites in that protein.

### Scale, site order and choice of structure

| Check | Packing MAE | ANM MAE | Packing ρ | ANM ρ |
| --- | ---: | ---: | ---: | ---: |
| 12 Å, omit first and last five positions from scoring | 0.06097 | 0.15707 | 0.10257 | 0.05838 |
| 12 Å, average predictions at each site before scoring | 0.06489 | 0.15255 | 0.13686 | 0.08036 |
| 14 Å, all measured sites | 0.06521 | 0.11964 | 0.11518 | 0.07629 |
| 14 Å, omit first and last five | 0.06097 | 0.11651 | 0.08670 | 0.07396 |

At 12 Å, signed bias (predicted minus measured) averaged −0.10874
for ANM and +0.00101 for inverse degree. The average interquartile
ranges were 0.10246 and 0.04670. Moving predictions halfway toward
0.851 reduced MAE to 0.10593 and 0.06149 respectively. Even this
contracted ANM remained worse than the unmodified inverse degree.
Moving a prediction toward a common constant changes the scale and
bias together. It preserves ranks in exact arithmetic.

The table below separates *variation across input structures at one
site* from the *distribution across sites*. Range is the largest
minus smallest prediction for a given amide across the deposit,
then averaged across measured amides. IQR is calculated across sites
and averaged over structures for predictions.

| Protein | Packing range | ANM range | Measured IQR | Packing IQR | ANM IQR | ANM MAE range across structures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| OST | 0.01555 | 0.07688 | 0.07670 | 0.05170 | 0.11154 | 0.08063–0.10975 |
| FCCH | 0.02050 | 0.85917 | 0.08100 | 0.03646 | 0.09346 | 0.12314–0.84845 |
| CsPin | 0.01970 | 0.52718 | 0.07000 | 0.05135 | 0.07051 | 0.05765–0.53140 |
| EVH1 | 0.01681 | 0.30411 | 0.04400 | 0.04727 | 0.13431 | 0.09931–0.34672 |

Ranges depend on the number of structures, ten for OST and twenty
elsewhere. They describe input sensitivity. No experimental uncertainty
interval, timescale or equilibrium probability is attached to them.

## Shortened constructs

| Protein | Measured / eligible | Constant MAE | Inverse degree MAE | ANM MAE | Inverse degree ρ | ANM ρ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| NR1C | 85 / 101 | 0.08959 | 0.08652 | 0.09100 | 0.48715 | 0.61177 |
| Sigma 1.1 | 74 / 74 | 0.29912 | 0.27043 | 0.22693 | 0.47213 | 0.53626 |

At 12 Å the ANM ranked sites better in both sensitivity cases. Only
Sigma 1.1 also had lower MAE. The ranking advantages at 14 Å were
0.07333 and 0.00058 respectively. Their separate status was fixed by
their missing terminal residues. Neither case can replace a primary
family. Their results motivate a study of construct boundaries.

## Checks added after scoring

### Why FCCH is sensitive to the softest mode

We recalculated the angular contributions by projecting the Hessian onto
an orthonormal complement of the six rigid motions **before** diagonalizing.
The original calculation diagonalizes the full matrix and uses its positive
subspace. Summing ‖Jᵢvₖ‖²/λₖ reproduced the stored angular variances on
all 220 networks within 9.10 × 10⁻⁸ relative error. The largest absolute
S² difference was 7.50 × 10⁻⁹ or less. This cross-check uses the same
Hessian and local derivatives. It changes how we compute and sum modes.

The two most extreme structures in [2LZJ](https://www.rcsb.org/structure/2LZJ)
are **zero-based indices 8 and 15**. The table uses 12 Å and unit springs.
The angular share sums over the 71 measured sites. The terminal share
is the fraction of the first internal eigenvector's squared norm on
the first and last five Cα nodes.

| Index | Lowest internal stiffness | Internal condition number | Terminal share | Largest displacement at BMRB position | First mode share of angular variance |
| --- | ---: | ---: | ---: | ---: | ---: |
| 8 | 3.344 × 10⁻⁷ | 6.57 × 10⁷ | 65.74% | 112 | 99.520% |
| 15 | 3.755 × 10⁻⁷ | 5.82 × 10⁷ | 45.51% | 110 | 99.777% |

For each mode we took the union of the Cα triplets that contribute
to measured amides. For these two structures the union contains
79 nodes. We projected the displacements on those nodes onto their
own six rigid motions and evaluated the original local derivatives on
the residual. In each case more than 99.999999% of the squared local
displacement lies in this rigid subspace. The residual-to-original ratios
of the summed squared angular changes were 4.00 × 10⁻¹¹ and 7.92 × 10⁻¹².
The end nodes still enter the network when we omit terminal observations
from scoring. That omission alone cannot remove this motion.

Thus a mode that is internal to the whole protein can rotate the measured
region almost as one body. The factor 1/λ strongly amplifies the resulting
change of orientation. This calculation **does not establish** whether
that rotation belongs in an experimental relaxation window. The post-score
region uses measurement availability and must stay out of any prospective
predictor. See the [mode records](2026-12-27-amide-free-spectra.json)
and [analysis code](../../devtools/amide_free_audit.py).

### Endpoint values and floating-point ties

The [audit](2026-12-27-amide-free-audit.json) recalculates per-structure
MAE and Spearman correlations with a second implementation. In FCCH
structures 8 and 15, adding the median in the half step makes some very
small distinct predictions equal at machine precision. The recorded
secondary mean ρ of 0.07230 therefore differs from 0.07144. Use the
original rank for the mathematical transformation. The primary score
is unchanged.

[BMRB 27011](https://bmrb.io/data_library/summary/index.php?bmrbId=27011)
contains 13 eligible S² values of zero with zero fit error. We do not
know if these pairs represent estimates or placeholders. The fixed
analysis kept them. Excluding them leaves 61 sites with ANM MAE 0.12694
and packing MAE 0.15950 at 12 Å, with ρ of 0.67336 and 0.52504. Preserve
both results and the [experimental source](https://doi.org/10.1074/jbc.M117.784074).

## Next test and attribution

Use these six families for diagnosis only. Test the orientation reference
first on synthetic rigid, hinged and flexible-terminal structures with
a predefined reference region independent of measured sites. Compare
the whole-protein and regional definitions on the same modes before
changing network weights. A different observable needs disjoint evaluation
families and its own calibration. Retain the original free-state and
signed-change baselines and leave CRBP-I and calmodulin reserved.

The [Ackredit bibliography](2026-12-27-amide-free.bib) combines the
prediction and evaluation captures. They contain the ANM method, the
[order criterion](https://doi.org/10.1021/ja00381a009), the inspirations
for [local orientation](https://doi.org/10.1529/biophysj.105.071902)
and [packing](https://doi.org/10.1021/ja027847a), calibration, coordinate
and relaxation deposits, their articles and molecular software. The
rotation derivative, mapping, half step and regional projection are
study choices. The comparison makes no claim of an exact reproduction of
the two literature predictors. No ligand, mutation, interface or pocket
prediction follows from this pilot alone.
