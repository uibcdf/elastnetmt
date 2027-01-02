# Assembly, preparation and access controls

Fifth development cycle, starting from `3d20c6b` on 1 January 2027.
The endpoints below were set before evaluating the new contrasts.
Use the [previous cycle](2026-12-31-transfer.md) for the frozen inputs,
training scales and reported failures.

1. Rebuild biological assembly 1 of 1STP with public MolSysMT operations.
   Preserve the deposited identity copy, all 121 Cα observations and
   the four copies of BTN. Retain the operation and source atom mapping.
2. Score the identical chain A sites after adding the rest of the
   tetramer, in the ligand-deleted and ligand-retained conditions.
   Transfer all 16 calibrations from 3UUO A. Preserve the original
   monomer scores and evaluate changes per site, including Ala117 and
   Glu116 with every other site still present.
3. In 3PGF, retain the 10-mode window and the Fab and maltose views.
   Compare the original 12 Å contact network to 11 and 13 Å networks,
   then mask receptor residues 163–164 and 175–176 at 12 Å while
   retaining A165. Use 156–157 and 182–183 as an equal-count control.
   This measures sensitivity to a local perturbation around the gap.
   Record A165 and C53 ranks, slopes and incident crossings.
4. Rebuild reciprocal PDZ3 peptide Thr7/Phe7 substitutions. Sample
   each complete side chain on its fixed template with MolSysMT Top8000
   and a 32-attempt bound. Take the first geometrically ranked output
   that passes the prior generated-atom screen at 0.04 nm. Preserve
   the original and all retained viable placements. Compute the
   GNM reporter only after the screen, and keep the deletion, common
   backbone and prior Ala contrasts.
5. On 1HCK, compare the frozen local-capacity ranking and the
   shared-face feature containing the ATP center. Keep the 1.4 Å probe,
   5 Å and 0.30 Jaccard requirements, true wall source indices and
   the original independent ray. A provider wall that cannot be measured
   remains unresolved. Component identifiers are local to a capture.
6. Receive the eight deposited 3PGF observations from TopoMT #204.
   Verify view sizes, probe, ring centers, correspondence, the fit
   interval and the independent ray against the frozen reference.
   Preserve missing physical walls and transformed observations.
7. Replay the HP35 proposals with an explicit 900-iteration budget per
   draw and 10 kJ/mol/nm force tolerance using the OpenMM Reference
   platform. Keep the 30-iteration diagnostic and the original draw
   identities. Report convergence, signed projected displacement,
   limiting bond and new close pairs at both endpoints.
8. Provide a reusable operation to associate the two stages of a
   retained draw with externally matched access states and local
   motion. Preserve missing observations and parent provenance.
9. Compare published active-loop and background B-factor contrasts
   on the independent 3RY1 and 3RY2 deposits for an external
   structural check. Freeze residues 45–52 as the loop, use the remaining
   common Cα sites for the background and keep deposited chains
   separate. Compare the 12 Å spectral and inverse-degree predictions
   with fixed 3UUO coefficients. Treat crystal copies as related and
   record the temperature, construct and packing limitations.
10. Check the exact development revision, verify user examples and
    run the focused gates. Repeat the complete Linux source,
    documentation and native wheel checks if the shared turn is confirmed.

## 1–2. Verify the tetramer and transfer the calibration

MolSysMT reconstructed the [1STP assembly](https://www.rcsb.org/structure/1STP)
from deposited transforms. The identity copy preserved the coordinates
and experimental B factors of all 121 chain A Cα sites. The complete
system contains four protein copies and 64 selected biotin heavy atoms.
The [compressed record](2027-01-01-1stp-assembly.json.gz) preserves the
maps, original observation arrays, B-factor calibrations by digest and
comparison at every site. Water remains outside the modeled nodes.

| Spring law and predictor | Monomer deleted → retained | Tetramer deleted → retained |
| --- | ---: | ---: |
| Uniform ANM | 81.39 → 70.27 | 13.16 → 13.03 |
| Uniform inverse degree | 29.29 → 26.56 | 15.93 → 13.80 |
| Atomic-distance ANM | 232.32 → 235.29 | 65.36 → 66.06 |
| Atomic-distance inverse degree | 33.93 → 33.27 | 28.07 → 27.53 |

Cα RMSE is in Å². All sixteen monomer scores exactly reproduce the
earlier receipt. The spectral Cα errors at Glu116 and Ala117 shrink
under both laws, with all other sites retained. For the retained uniform
model the errors change from +341 and +443 Å² to +0.43 and +16.09 Å².
Including the assembly reverses the uniform predictors' ordering in this
measurement. The local predictor keeps the lower error with the atomic
law. The deleted views remove all biotins from the observed geometry.
These views provide mechanical controls at fixed geometry.

## 3. Assess the dependence of Fab site ranks

The [3PGF control](2027-01-01-fab-gap.json) preserves both Fab chains.
A165 and C53 rank first at the prespecified 12 Å cutoff with both
occupancies. Nearby and control four-site masks preserve those ranks.
At 11 Å, A165 loses both of its crossing springs and ties at rank 49
with zero slope in both views. At 13 Å its rank is 5, and C53 moves
to rank 2. This is evidence of cutoff sensitivity. The masks perturb
the neighborhood while leaving the missing 166–174 segment unresolved.

## 4. Resample the reciprocal PDZ3 peptide edits

The [rotamer record](2027-01-01-pdz3-peptide-rotamers.json.gz) preserves
search completion, overlap counts, changed atom maps, the provider's
reference library and its Ackredit references. The initial steric
overlap remained visible for each template. In 5HF1 the first ranked
Phe→Thr rotamer cleared the screen. Its relative fluctuation was
0.067282, up by 0.003533 against native Phe under the fixed GNM. The
backbone and bare receptor responses match the previous experiment.
The 5HEY Thr→Phe search completed. Its best score still had six
overlaps above the threshold and all reciprocal alternatives there
remain unmeasured. There is no reciprocal effect estimate across the
two backgrounds. The Ala controls remain in the previous record.

## 5–6. Receive pocket evidence at two scales

The [1HCK point receipt](2027-01-01-atp-owner.json) reproduces the
open result at the ATP center after deletion. The shared-face owner
POC-1 has a topological center 9.20 Å away and 773 carrier atoms, whose
residue Jaccard is 0.0902 against the known ATP wall. Both are outside
the frozen localization thresholds. The carrier calculation takes
28.1 seconds with pinned TopoMT Python source and a matching stock
Rust input tree. The physical wall query timed out at 270 seconds in
the earlier launch. The physical centroid was therefore unreached.
These pending measurements are tracked in [TopoMT #154](https://git.uibcdf.org/MolI/topomt/issues/154).

The [3PGF receiving record](2027-01-01-3pgf-point-receipt.json) recomputes the receptor geometry and checks
the exact four result files in [TopoMT's receipt at 70365b15](https://git.uibcdf.org/MolI/topomt/src/commit/70365b15/devguide/evidence/paired_3pgf_v1).
The two centers and 63 receptor mapping atoms agree with the complete
consumer geometry. All eight queries returned interior, free and open.
The computed limiting radii match the provider intervals to 1e-9 nm.
The independent ray has 0.854–1.018 Å of margin at the 1.4 Å probe.
The provider identifies an owning wet feature and its opening carriers
for the deposited structures. Physical walls and queries on transformed
structures remain pending under [TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204).

## 7–8. Measure motion before and after refinement

Use the [HP35 result](2027-01-01-hp35-refinement.json) together with the
[30-iteration control](2026-12-31-hp35-motion.json). Proposal identities,
mode mixtures and pre-refinement coordinates are unchanged. At the
900-iteration budget, draw zero remained above tolerance at
18.99 kJ/mol/nm. Draw one converged at 5.41 kJ/mol/nm. The N–H
projection for the converged draw reverses its first two Cartesian
components relative to the proposal, using the same fit. Both largest
proposal bond changes are attenuated. A different bond becomes limiting
on both final structures. None introduces a new heavy pair within 1 Å.

`compare_refinement_access` joins external open, closed and unknown
states to local geometry and the original draw. A child in either stage
is compared to the saved final parent. The paired result retains
unknown states, coverage, and unconditional bounds for the available
sample. It validates matching states on the shared reference. The
[HP35 cookbook](../../docs/contents/user/cookbook/sampled_motion.ipynb)
illustrates the input contract with explicitly supplied example labels.

## 9. Compare against a separate deposited apo–holo pair

The [atomic-resolution crystals](https://doi.org/10.1107/S0907444911027806)
contain four deposited apo subunits in 3RY1 and two deposited holo
subunits in 3RY2. Both data collections used 100 K. The deposited
tetramers differ in packing and observed termini. Compare only matched
Cα labels, with residues 45–52 as the binding loop and remaining shared
sites as the background. The [detached profiles](2027-01-01-streptavidin-loop.json.gz)
preserve all eight pairs. Relative to the background, the loop's
observed bound-minus-free shift was −16.28 to −4.62 Å². The frozen
spectral and local predictors agreed with the direction in all eight
pairs and overestimated its magnitude in every pair. These pairs use
two crystals and share their chains across comparisons. The result
tests a structural observable from deposited crystallographic data.

## 10. Reproduce and qualify the cycle

Use the recorded PDB entries and filenames with their SHA-256 checks.
The atomic-resolution pair uses the original PDB files. MolSysMT's
mmCIF route for 3RY1 failed while interpreting a partly resolved
water group. The PDB route read both deposits and recovered their
assembly operators.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export OPENMM_CPU_THREADS=1 NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1
python -m devtools.streptavidin_assembly /data/structures assembly.json.gz
python -m devtools.fab_gap_sensitivity /data/structures/3PGF.cif > fab.json
python -m devtools.pdz3_peptide_rotamers /data/structures > rotamers.json
python -m devtools.atp_owner /data/structures --point-only > atp-point.jsonl
python -m devtools.mbp_access_replay /data/structures/3PGF.cif /data/provider/paired_3pgf_v1 --recompute > received.json
python -m devtools.hp35_local_refinement --iterations 900 > hp35.json
python -m devtools.streptavidin_external /data/structures > strept-loop.json
python -m pytest --receptor=llm tests/physical/test_sampled_motion.py tests/physical/test_sampled_access.py devtools/tests/test_assembly_and_refinement.py
```

### Linux candidate

The [qualification receipt](2027-01-01-linux-qualification.json)
records Linux x86-64 with Python 3.14.10. Source and installed
checks used `c58a347`. The later developer changes used `33da750`.
The package sources, physical tests and Sphinx inputs were identical
across these two revisions. The independently rebuilt wheel matched
byte for byte.

| Check | Result |
| --- | --- |
| Source | 1,008 passed and 2 optional cases skipped. The suite loaded the native extension from the built wheel. |
| Installed wheel | 204 passed. All 106 runtime inventory files matched before and after the selection. |
| Optional replay | Both skipped cases passed with Cooler and the pinned MembraneMT provider in a private overlay. |
| Developer suite | 417 passed at the successor, with 450 JUnit rows including subtests. The pinned SDK was `c866f0aa`. |
| Documentation | Strict Sphinx HTML rendered 32 notebooks. It executed all 134 nonempty code cells without errors. |
| Environment | `pip check` reported missing `openff-forcefields`, `openff-nagl` and `openff-nagl-models` for OpenFF Toolkit 0.19.1. |

The wheel SHA-256 is
`6a2c5a1d83a4c67423a3040f329d8ae2c4837faacf54522deb69624bcbcc1f3e`.
The source and installed results were saved before the host restarted.
Validation resumed within the approved [Ixtlilton turn](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/1)
and the turn was released at 20:39 CDMX after the service exited.
The receipt records local Linux evidence. The full platform matrix
and public delivery stay under [ElastNetMT #19](https://github.com/uibcdf/elastnetmt/issues/19).
