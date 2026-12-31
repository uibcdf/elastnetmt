# Predicting changes in backbone amide order · 27 December 2026

**NH-R1** is a pilot for the [partner benchmark](../binding_partner_effects_plan.md#representation-benchmark)
under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
The question is whether including a mobile ligand improves a prediction
of the change in amide order in solution over the same receptor geometry
without its ligand. The [3PGF calibration](2026-12-27-3pgf-antibody.md)
found that agreement in a mean could conceal large errors at individual
sites. Score individual amides here.

This specification precedes inspection of the target values. Selection
used public study metadata, availability of per-position records, matched
temperature, pH, construct and coordinate checks. The studies are public.
This is a local prospective separation of prediction from scoring on
published data. It is neither an external preregistration nor a blinded
challenge. Retain all three results, including failures.

## Inputs

Use backbone nitrogen records from the [BMRB NMR-STAR 3.1 tables](https://bmrb.io/ftp/pub/bmrb/relational_tables/nmr-star3.1/).
The endpoint is the dimensionless generalized order parameter S²
derived from solution NMR relaxation. A positive change means more
orientational order in the bound state. Do not square the supplied S²
values. Use entity 1 and atom N, the indicated list IDs and the sequence
indices of that entity. Check residue names against the crystal structures.

| Family and role | Free structure and BMRB list | Bound structure and BMRB list | Temperature and pH |
| --- | --- | --- | --- |
| Ubiquitin, scale only | [1UBQ](https://www.rcsb.org/structure/1UBQ) / [6470](https://doi.org/10.13018/BMR6470) list 1 | None | 300 K, 4.7 |
| FKBP12, primary | [1D6O](https://www.rcsb.org/structure/1D6O) / [16925](https://doi.org/10.13018/BMR16925) list 1 | [2DG3](https://www.rcsb.org/structure/2DG3) / [16931](https://doi.org/10.13018/BMR16931) list 1 | 298.15 K, 7.0 |
| Histamine-binding protein D24R, primary | [3GAQ](https://www.rcsb.org/structure/3GAQ) / [25728](https://doi.org/10.13018/BMR25728) list 2 | [3G7X](https://www.rcsb.org/structure/3G7X) / [25727](https://doi.org/10.13018/BMR25727) list 1 | 298 K, 7.3 |
| Hen egg-white lysozyme, sensitivity | [1HEL](https://www.rcsb.org/structure/1HEL) / [18304](https://doi.org/10.13018/BMR18304) list 1 | [1HEW](https://www.rcsb.org/structure/1HEW) / [18305](https://doi.org/10.13018/BMR18305) list 1 | 308.15 K, 4.7 |

Use structure 0, archive chain A, alternate location A, no periodic
images, solvent, additives or crystallographic neighbours. Include
all receptor Cα nodes on the common axis. In D24R map crystal positions
1–171 to entity positions 3–173, dropping the unmatched N-terminal
extension in both structures. Use the verified bound heavy atoms of
rapamycin (chain B, 65), histamine (C, 8) and chitotriose (B, 43).
Model a single occupied pose. The [1HEW refinement](https://doi.org/10.1016/0022-2836%2892%2990548-X)
reports partial occupancy. Keep this family separate.

Reject 1FKL for this pair because positions 49, 94 and 98 differ from
the measured FKBP12 sequence. N-TIMP-1 entries 5154 and 5153 differ
in temperature (293 and 307 K). Reserve rat CRBP-I (5330/5331) and
calcium-loaded calmodulin (15188/15186) for a separate preparation
review. Do not use their order values for tuning.

## Input separation and exclusions

1. Record this design, input digests and per-position predictions for
   every eligible structure position before opening the target values.
   Supply only the ubiquitin order rows to the prediction process.
   Seal the prediction file with a SHA-256 digest before scoring.
2. Exclude the first and last position of each common axis and prolines.
   A chain break or degenerate local orientation invalidates a prediction.
   Use the same positions in every method. Reject duplicate observations,
   mismatched identity or incompatible sample metadata.
3. Join by entry, entity, list, residue number and identity. Exclude
   missing, nonfinite or out-of-range S² values outside [0, 1] pairwise.
   Preserve available fit errors separately. Record excluded positions.
   Require at least 60% of structurally eligible positions per primary
   family for a combined descriptive score. No imputation or clipping.

## From an ANM to a prediction

Build a full-spectrum ANM at 12 Å with uniform unit springs. Repeat
at 14 Å as a sensitivity analysis. Keep temperature out of the
mechanical scaling. Use the same cutoff within and between components.
A uses the free receptor, B the isolated receptor at the bound geometry
and C the mobile complex. Eliminate the ligand by static Schur
complement, then remove the six rigid motions of the receptor.
Require a positive environment block, a stable internal spectrum and
unchanged receptor springs.

For each amide i take the negative normalized sum of the unit vectors
from N(i) to C(i−1) and Cα(i) as the proxy N–H direction u. Fit a
local infinitesimal rotation to the displacements of Cα(i−1), Cα(i),
Cα(i+1) by least squares. With centred positions q and displacements d,
solve Iω = Σ(q × d) where I = Σ[(q·q)Id − qqᵀ]. The change in direction
is ω × u. For the corresponding Jacobian J and the internal covariance
G, calculate L = tr(JGJᵀ) using the same length convention throughout.

For each cutoff set z = L / median(L in the calibration set). On the
same observed ubiquitin positions let m be the median experimental S².
Predict S² = exp(log(m) × z). This is a bounded empirical mapping.
The local rotation, median scaling and exponential link are pilot
choices inspired by [reorientational ENMs](https://doi.org/10.1529/biophysj.105.071902).
They do not reproduce that model. The full ANM has no experimental
time window. The [model-free framework](https://doi.org/10.1021/ja00381a009)
motivates the endpoint. No relaxation rates or tumbling times are fitted.

## Comparisons and decision

Predict ΔS² = S²(C) − S²(A) with **all ligand heavy atoms** as the
primary model. Compare with the geometry baseline S²(B) − S²(A).
Keep the following secondary predictions on the same axis.

- Zero change.
- Inverse Cα coordination number in A and C, including ligand heavy
  atoms in C. Use the same exponential mapping with its own ubiquitin
  median of inverse degree. This simple packing control is motivated by
  [Zhang and Brüschweiler](https://doi.org/10.1021/ja027847a).
- Only carbon nodes of the mobile ligand, with the same unit weight.
- Reinforce each existing internal edge between contacting receptor
  residues by one. Define the site by at least one heavy-atom pair
  within 4.5 Å. Use the complete site for both cutoffs.
- Isolate the mechanical increment S²(C) − S²(B) for the heavy model.
  For a fixed receptor, adding positive springs can only reduce L.
  Flag violations beyond 10⁻⁸. Compare this increment separately.

For each prediction calculate mean absolute error (MAE) against the
measured bound minus free S² at each paired site. The primary difference
is geometry MAE minus heavy MAE at 12 Å. Give the two primary families
equal weight. Record signed bias, RMS error, observed changes in both
directions and counts on and off the direct site. A strict subset has
absolute change greater than twice the quadrature sum of two available
positive fit errors. Use it descriptively only. Fit errors do not capture
all experimental uncertainty or establish independence.

Use 0.01 S² as a provisional practical difference in MAE. This is a
design choice without an established equivalence threshold. A useful
signal would need an advantage of at least this size in each primary
family and no loss to zero or packing. With two primary families report
descriptive differences only. Do not treat residues as independent
replicates, promote a secondary model on these results or tune on these
families. Set one numerical thread, a 3 GiB address-space ceiling and
a three-minute wall limit for each measurement.
