# Repeatability of calculated amide order · 27 December 2026

**NH-R2** follows the negative [NH-R1 result](2026-12-27-amide-order.md)
under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
These families have been inspected. This is a diagnostic on those same
observations. Keep the [original protocol](2026-12-27-amide-order-protocol.md),
predictions and evaluation unchanged.

**Changing the input structure often moves an individual prediction
by as much as the measured change.** Across the four structural pairs
per family, adding the explicit ligand increased the mean absolute
error in both primary families at both cutoffs. The model also had
trouble predicting absolute order in the free proteins. This identifies
a problem we can study without fitting a ligand spring.

![Mean within-state differences and errors for every pair at 12 Å](2026-12-27-amide-repeatability.svg)

In panel A the free and bound bars compare structures of the same state
using A and C, respectively. The dark bar measures the full width of
the four predicted changes per site, averaged across sites. The green
bar gives the mean magnitude of the measured change. In panel B each
line links two models on the same pair. Only the horizontal coordinate
encodes error. See the [per-site data](2026-12-27-amide-repeatability.csv),
[all comparisons](2026-12-27-amide-repeatability-summary.json) and
[replay instructions](README.md#amide-repeatability-on-27-december-2026).

## Design

Can a change of crystal structure within one biochemical state move
predicted S² as much as the measured response to ligand binding? Does
the angular model at least reproduce absolute free-state order? How
much of each prediction comes from low-stiffness modes?

Use the NH-R1 full spectrum at 12 Å first and 14 Å for sensitivity.
Use the same unit springs, heavy atoms, local rotation and conversion
of mobility to order. Preserve the ubiquitin calibration, structures
at index 0, alternate A, measured values, exclusions and BMRB numbering.
Keep the original 70, 122 and 84 paired sites respectively. Stop if a
change in the structural axis would lose a paired site. Use no new NMR
data. Keep CRBP-I and calmodulin outside this comparison.

### Structural inputs

Use archive chain IDs. The first free and bound choices reproduce the
original pair, subject to the explicitly checked HBP truncation below.

| Family | Free protein | Bound receptor and ligand | Comparison |
| --- | --- | --- | --- |
| FKBP12 | 1D6O A, [2PPN](https://www.rcsb.org/structure/2PPN) A | 2DG3 A+B, [1FKB](https://www.rcsb.org/structure/1FKB) A+B | Different deposits, 107 residues. Also compare 1D6O B with A as an additional within-crystal control. |
| HBP D24R | [3GAQ](https://www.rcsb.org/structure/3GAQ) A, B | [3G7X](https://www.rcsb.org/structure/3G7X) A+C, B+F | Two copies per crystal. Use crystal positions 2–171 in all four structures, BMRB 4–173. |
| Hen egg-white lysozyme | 1HEL A, [193L](https://www.rcsb.org/structure/193L) A | 1HEW A+B, [1LZB](https://www.rcsb.org/structure/1LZB) A+B | Different deposits, 129 residues. Retain as a sensitivity check because of the 1HEW partial occupancy. |

HBP 3G7X B lacks position 1. First repeat the original A copies at
1–171. Then remove position 1 from both networks and recompute all
loads and spectra. Compare the two A results on matched positions
before comparing A and B. Keep the 1D6O copy comparison outside the
four principal combinations. Differences between deposits can reflect
crystal contacts, preparation, temperature, modelling and refinement.
Two copies in one crystal do not measure between-crystal variability.

Require exact sequence and heavy-atom identities on the matched axes.
Ignore hydrogens, water and crystallization additives. 1FKB has three
explicit ligand hydrogens. Verify 65 rapamycin, 8 histamine and 43
chitotriose heavy atoms. Use the 4.5 Å heavy-atom rule to check each
receptor and ligand pairing. Report receptor Cα RMSD after a least
squares fit and ligand RMSD with the same transformation. Pair ligand
atoms by group order and atom name.

### Measures fixed before the repeat calculations

- At each paired position compare the two free predictions A, two
  isolated bound geometries B and two occupied complexes C. Report
  the mean absolute difference for each state and the fraction of
  positions where it exceeds the absolute measured ΔS². Compare each
  with the mean absolute measured change on the same positions.
- Cross both free and both bound structures. Report all four MAEs for
  C − A and B − A with the same experimental denominator. Keep the
  per-position range across combinations separate from the range of
  their overall MAEs. Report each family separately without treating
  structures, positions or combinations as independent replicates.
- For absolute free order use **all eligible measured free amides**
  on the matched axis. Compare against the ubiquitin median (0.851)
  and the NH-R1 inverse-degree model. Report MAE and bias. No change
  of calibration is permitted between receptor families or structures.
- Diagonalize the effective receptor operator on the internal subspace.
  Order the positive eigenvalues by increasing stiffness. Partition
  after the first 10% and first 50% by rank, rounding up and keeping
  numerical ties together. For each group accumulate the contribution
  to the sum of local angular variances and the trace of Cα displacement
  covariance. Require both sums to recover their full-spectrum values.
- As a diagnostic, compare the lowest 10%, lowest half, upper half
  and upper 90% separately against the full spectrum. Recompute each
  window's scale on the **same** measured ubiquitin amides. Check the
  sign of C − B for every window. The monotonicity requirement applies
  to the full spectrum. These rank intervals carry no physical time
  units. No window will be selected for prediction on these families.
- Use absolute tolerance 10⁻⁸ for mechanical consistency. Retain one
  CPU thread, 3 GiB address space and less than three minutes per
  measurement. Report unavailable comparisons separately.

## Structural checks

The design above preceded the repeat calculations. All 276 original
pairs survived. The original structures reproduced the NH-R1 amplitudes
and explicit-ligand errors at both cutoffs within the specified tolerance.
The [measurement record](2026-12-27-amide-repeatability.json) contains
16 receptor axes including ubiquitin and the controls. Seven also
have a complex model. This gives 46 calculations over the two cutoffs.
Each complex retains the isolated receptor spring weights. The
independent static reduction and the public subsystem calculation
agreed on the effective receptor operator.

| Family | Free Cα RMSD (Å) | Bound Cα RMSD (Å) | Ligand RMSD after protein fit (Å) | Contact residues in bound structures |
| --- | ---: | ---: | ---: | ---: |
| FKBP12 | 0.2876 | 0.2075 | 0.4962 | 14 / 14 |
| HBP D24R | 0.2060 | 0.5957 | 0.2395 | 10 / 10 |
| Lysozyme | 0.1913 | 0.1786 | 0.8371 | 13 / 14 |

All receptor sequences matched on the retained axes. Ligand group
order, atom names and elements matched within each pair. We kept
the ligand in the fitted receptor coordinate system. The lysozyme
interpretation remains limited by the [partial occupancy in 1HEW](https://doi.org/10.1016/0022-2836%2892%2990548-X).
Both complex models use all selected atoms with unit springs.
Neither occupancies nor crystal neighbours enter those weights.

The two free 1D6O copies differ by 0.0733 Å Cα RMSD. Their mean
absolute difference in predicted S² at 12 Å is 0.00410, compared with
0.01281 across the two deposits. For HBP, removing the unmatched first
residue changed predicted S² by an average of 0.000068 in A and 0.000116
in C on the original A chains. Their explicit-ligand mean absolute
error (MAE) went from 0.05025 to 0.05021. This check separates a change
of network size from a change of copy.

## Sensitivity to the structure

Write Aᵢ for the free prediction on structure i, Bⱼ for the isolated
protein at bound geometry j and Cⱼ for that same geometry with a mobile
ligand. The measured change is Δ = S²(bound) − S²(free). For every
amide, the four explicit changes Cⱼ − Aᵢ have range

    max(Cⱼ − Aᵢ) − min(Cⱼ − Aᵢ) = |A₁ − A₂| + |C₁ − C₂|.

This identity follows from taking every combination. It explains why
the last bar in panel A equals the sum of the preceding two. It does
not measure experimental uncertainty. The table gives means of absolute
differences at 12 Å. Parentheses count sites where the corresponding
difference strictly exceeds the magnitude of the measured change.

| Family | Paired | Mean absolute Δ | A | B | C | Range of C − A |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| FKBP12 | 70 | 0.02202 | 0.01281 (27) | 0.01106 (21) | 0.00782 (17) | 0.02063 (36) |
| HBP D24R | 122 | 0.02465 | 0.01116 (32) | 0.01688 (36) | 0.01597 (33) | 0.02714 (53) |
| Lysozyme | 84 | 0.05717 | 0.00736 (6) | 0.00957 (6) | 0.00821 (6) | 0.01557 (12) |

At 14 Å the corresponding mean ranges were 0.01773 (35 sites),
0.02734 (50) and 0.01503 (10). A wide range can occur even if every
prediction misses the measurement. Small observed changes are especially
easy to exceed. No claim of a statistically resolved response follows
from a count.

### Errors in the predicted change

Each cell gives **geometry MAE / explicit MAE** at 12 Å. The numbers
in the headings index free and bound structures in the order listed in
the [input table](#structural-inputs). Predicting zero change gives the
mean absolute Δ above.

| Family | 1 / 1 | 1 / 2 | 2 / 1 | 2 / 2 |
| --- | ---: | ---: | ---: | ---: |
| FKBP12 | 0.03313 / 0.05279 | 0.03309 / 0.05425 | 0.03297 / 0.04983 | 0.03520 / 0.05229 |
| HBP D24R | 0.04281 / 0.05021 | 0.04428 / 0.05188 | 0.04334 / 0.05172 | 0.04522 / 0.05315 |
| Lysozyme | 0.06129 / 0.06153 | 0.05820 / 0.05959 | 0.06090 / 0.06105 | 0.05734 / 0.06120 |

All eight primary comparisons also favoured geometry alone at 14 Å.
The only reversal at that cutoff was 1HEL / 1HEW in the sensitivity
family, with an explicit MAE lower by 0.00023. Structure choice matters
locally, yet no primary pair reverses the original conclusion. All
four combinations share observations, and each structure appears twice.
Counting them as independent tests would exaggerate the evidence.

## Absolute order in the free proteins

These are separate comparisons on all eligible free observations.
Each entry gives MAE and signed bias in S², predicted minus measured.
The constant 0.851, the inverse-degree scale and the angular scale
all come from the same 63 measured ubiquitin amides. The two structural
estimates in each row follow the free structure order above.

| Family | Free amides | Constant | Inverse degree | ANM at 12 Å |
| --- | ---: | --- | --- | --- |
| FKBP12 | 84 | 0.02785 (−0.00012) | 0.03419 (+0.00930), 0.03488 (+0.01075) | 0.06472 (−0.01467), 0.06609 (−0.01148) |
| HBP D24R | 140 | 0.03954 (+0.00424) | 0.04635 (+0.02246), 0.04629 (+0.02233) | 0.07677 (−0.01486), 0.07822 (−0.01557) |
| Lysozyme | 121 | 0.05783 (+0.01031) | 0.05763 (+0.02448), 0.05774 (+0.02563) | 0.07751 (+0.02453), 0.07883 (+0.02521) |

**Exploratory checks added after seeing these errors.** We compared
interquartile ranges (IQR) and Spearman rank correlations with average
ranks for ties. Correlation with a constant is undefined. No parameter
was fitted. Ranges below span the two structural predictions.

| Family | Measured IQR | ANM IQR | ANM ρ | Inverse-degree ρ |
| --- | ---: | ---: | ---: | ---: |
| FKBP12 | 0.04575 | 0.09061–0.09508 | 0.300–0.309 | 0.402–0.404 |
| HBP D24R | 0.06175 | 0.11819–0.12490 | 0.277–0.282 | 0.396–0.401 |
| Lysozyme | 0.10300 | 0.06754–0.07652 | 0.336–0.349 | 0.273–0.281 |

In the two primary families the ANM spreads the middle half of the
sites across about twice the observed interval. A different positive
scale in the exponential could change that width while preserving
every rank. It therefore cannot repair the weaker ordering of sites
relative to inverse degree. Lysozyme shows the reverse ordering of
correlations and a narrower predicted distribution. A universal
correction would be premature.

## What the mode partition measures

For each effective receptor operator take its 3N − 6 positive modes
after removing rigid motion. For mode k with unit eigenvector vₖ and
stiffness λₖ, its contribution to the displacement trace is 1/λₖ.
Its contribution to the local angular variance at amide i is
‖Jᵢ vₖ‖²/λₖ. Here Jᵢ is the [NH-R1 rotation derivative](2026-12-27-amide-order-protocol.md#from-an-anm-to-a-prediction)
on the three neighbouring Cα nodes. The measurement sums these
contributions in three disjoint intervals and checks them against
the full covariance. Adjacent eigenvalues within absolute tolerance
10⁻¹⁰ plus relative tolerance 10⁻⁸ stay together at each cut.

The first 10% of modes contributed the following shares at 12 Å on
the two free structures. The trace covers all Cα nodes. The angular
sum covers all eligible triplets, including those without observations.

| Family | Displacement trace | Angular variance |
| --- | ---: | ---: |
| FKBP12 | 46.71–47.24% | 27.44–28.48% |
| HBP D24R | 44.17–44.68% | 27.38–28.82% |
| Lysozyme | 43.31–43.53% | 33.88–34.87% |

The next table averages the four explicit MAEs for ΔS² within each
family, with the ubiquitin scale recomputed in each interval. The last
column counts negative C − B increments below −10⁻⁸ in FKBP12, HBP
and lysozyme. Each bound structure contributes once, for denominators
of 140, 244 and 168 site–structure combinations, respectively.

| Modes by increasing stiffness | FKBP12 | HBP D24R | Lysozyme | Negative increments |
| --- | ---: | ---: | ---: | ---: |
| Full | 0.05229 | 0.05174 | 0.06084 | 0 / 0 / 0 |
| Lowest 10% | 0.17155 | 0.08748 | 0.08862 | 38 / 114 / 109 |
| Lowest half | 0.10900 | 0.07099 | 0.07429 | 56 / 152 / 123 |
| Upper half | 0.07028 | 0.04605 | 0.06896 | 36 / 42 / 22 |
| Upper 90% | 0.04778 | 0.04542 | 0.05838 | 6 / 4 / 2 |

Discarding the softest tenth lowered explicit error in this panel.
In both primary families it still lost to the geometry model using
that interval (0.03288 and 0.04009) and to zero change. Keeping only
the softest tenth made the discrepancy larger. The full static model
obeys monotonicity when adding the ligand. In a truncated calculation
the selected subspaces for B and C can differ, so a negative increment
alone supplies no evidence of a physical softening. Rank in a static
operator does not identify an NMR relaxation time. We retain all five
calculations as diagnostics.

## Implications for the next experiment

1. **Separate scale from local orientation.** Before changing partner
   weights, define a benchmark on free proteins. Select calibration
   donors and disjoint evaluation families using metadata alone. Fix
   the mapping, allowed fits, structural repeats, exclusions, margins
   and family weights before opening evaluation values. Keep the
   constant and inverse-degree baselines. Test absolute MAE and
   ordering separately. A constant cannot rank sites.
2. **Check transfer across deposits.** Require comparable constructs
   and conditions. Use several deposits per state where possible,
   identify same-crystal copies and report unavailable repeats. Keep
   each protein as the unit for summarizing repeated predictions.
   Separate the choice of crystal input from uncertainty in the NMR
   estimates. No new families were scored here.
3. **Return to binding only after a free-state check.** Preserve
   the NH-R1 zero-change, geometry and packing controls on new pairs.
   Keep CRBP-I and calmodulin values unseen. A stronger free-state
   predictor still needs a separate test of signed changes. The
   current evidence leaves peptide, antibody, mutation, pocket
   accessibility and remote functional predictions open.

## Attribution and scope

The [Ackredit export](2026-12-27-amide-repeatability.bib) records
30 items and 32 uses in the [measurement](2026-12-27-amide-repeatability.json).
The [NH-R1 method roles](2026-12-27-amide-order.md#attribution)
for ANM, static reduction, the order observable, local orientation,
packing, structures, sequence data, molecular operations and NMR
deposits carry over. This run used the explicit heavy-atom ligand.
The footprint comparison remains in NH-R1.

| Source | Contribution |
| --- | --- |
| [Szep et al., 2008](https://doi.org/10.1002/prot.22176) and [Van Duyne et al., 1991](https://doi.org/10.1021/ja00019a057) | Alternate FKBP12 structures 2PPN and 1FKB. |
| [Vaney et al., 1996](https://doi.org/10.1107/s090744499501674x) and [Maenaka et al., 1995](https://doi.org/10.1006/jmbi.1994.0139) | Alternate lysozyme structures 193L and 1LZB. The deposited [1LZB](https://www.rcsb.org/structure/1LZB) sequence matched the original receptor. |
| [Temiz, Meirovitch and Bahar, 2004](https://doi.org/10.1002/prot.20226) | Scientific background for comparing elastic modes with NMR relaxation. The rank partitions, local derivatives and recalibration here belong to this study. We did not implement their mode-coupling analysis. |

The design was recorded locally before calculating the repeats.
The earlier NH-R1 observations were already known. This study tests
the sensitivity of that result and provides no independent validation
of a replacement model.
