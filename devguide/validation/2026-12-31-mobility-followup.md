# Mobility, mutation and access follow-up

This second cycle follows the [first development review](2026-12-31-development-cycle.md).
The [protocol](2026-12-31-followup-protocol.md) was recorded in `9fc0aa5`.
The nine-complex decomposition below is a retrospective diagnostic on
published local profiles. The point margin in the chamber experiment
was added after observing the occupied-center result. Neither changes
the scoring rules. Treat sites, probe sizes and contact laws within one
protein as dependent observations.

## 1. How much of a raw increase comes from the origin?

For each receptor site write the mode displacement as the sum of the
unweighted receptor mean and the site's residual. Its mean square has
three terms. These are the mean square of the residual, the mean square
of the mean and twice the covariance between them. Averaging the last
term over the receptor gives zero because the residuals sum to zero in
each mode. This also holds in Cartesian coordinates with dot products.

For the signed complex-minus-deletion profiles let `O = delta - centered_delta`.
The average of O is `translation_variance_delta`. The remainder is
`translation_cross_delta`. The [implementation](../../elastnetmt/partner_mobility.py)
derives both from the four original profiles. This preserves existing
GNM archives. `trace_share_delta` instead compares site fractions of
the receptor trace and always sums to zero.

The [nine-complex control](2026-12-31-ligand-origin-terms.json) checks
both original profile hashes and the raw counts from the
[ligand panel](2026-12-31-ligand-panel.md). Among 11,354 Cα nodes, 1,954
raw differences exceeded 1e-10. None did after centering. Removing just
the cross term left 107 increases. Of these, 102 were also positive in
the raw comparison. The other five occurred in 1M8P. The cross term
was therefore necessary for 1,852 of the 1,954 observed increases.
Omitting a term is an algebraic diagnostic, not a different physical
network. The original Ackredit manifests credit
[Kumar and Jernigan](https://doi.org/10.3389/fmolb.2021.733148) for
the GNM question. These additional contrasts are local developments.

## 2. Which Cartesian fluctuations remain after fitting the receptor?

For each isolated ANM, restrict the complete positive spectral factors
to the receptor. Subtract the three translations and project out the
rotational tangents about the same unweighted receptor center. Sum the
squared projected factors over the three components at each site.
`internal_delta` compares those traces. Subtracting it from
`centered_delta` gives the rotational contribution, including cross
terms. A mean subtraction alone leaves rotational motion.

With passive springs, fixed geometry and no extra null modes, the
internal variance of any common rigid-motion-free receptor contrast
can only decrease or stay fixed. Minimizing the added spring energy
over partner displacements adds positive semidefinite stiffness on the
original internal subspace. Inverting the positive operator reverses
that ordering. A separately prepared apo structure can change the
operator and lies outside this argument.

The [Cartesian tests](../../tests/physical/test_partner_mobility.py)
build an independent projector from a six-column rigid design and
apply it to the direct Hessian pseudoinverse. They exercise reordered
nodes, a background node, coordinate rotation and archive recovery.
The [ATP notebook](../../docs/contents/user/cookbook/partner_mobility.ipynb)
shows the full sum of terms.

## 3. Matched MBP reporters

Use MolSysMT to identify the 1ANF 4.5 Å sugar wall and measure the
minimum Cα distance to that wall in 1OMP and 1ANF. Match on the
receptor alone using the [fixed criteria](2026-12-31-followup-protocol.md#common-receptor-and-matched-controls).
Use only shared eligible residue IDs to interpret 1ANF with and without
23 mobile sugar atoms. The [probe experiment](https://doi.org/10.1016/j.bpj.2024.01.033)
motivates the site choices. It observes a distance distribution, which
differs from a single-node ENM variance.

| Model | Residue | Common controls | Internal change | Control median | Controls with a larger decrease |
| --- | ---: | ---: | ---: | ---: | ---: |
| GNM 8 Å | 278 | 22 | −0.005976 | −0.004566 | 7 |
| GNM 8 Å | 322 | 14 | −0.002171 | −0.007014 | 13 |
| ANM 12 Å | 278 | 9 | −0.012046 | −0.035108 | 9 |
| ANM 12 Å | 322 | 2 | −0.010085 | −0.022246 | 2 |

All 370 internal changes are negative in both models. Site 278 changes
its position relative to the median. Both the operator and the control
set change across models. The [site-level record](2026-12-31-mbp-mobility.json)
keeps the control distances, degrees, identities and fluctuations.
The small overlapping pools do not support a test of specificity.

## 4. Reusable anchored scans

`scan_anchored_fluctuations` uses two or three fixed nodes and appends
each eligible final node in turn. It reuses a complete scalar spectrum
and one small Gram block. A relaxed scalar reduction is admissible.
The archive stores the log normalized determinants, the fixed and scanned
atom axes and model provenance. It credits the
[normalized minors study](https://doi.org/10.1002/prot.70188) via Ackredit.
The [API tests](../../tests/physical/test_anchored_fluctuations.py) check
the individual calculation, order, relaxation, stale arrays and invalid
requests. The [worked example](../../docs/contents/user/cookbook/anchored_scans.ipynb)
uses an explicit atom map for F47G in 1VII and measures pair 41–76 separately.

## 5. Mapped scans across PDZ3 variants

Keep the anchor and the set of other fixed nodes. Use the original
atom map to retain one-sided observations without assigning a change
or rank. Count larger signed and absolute differences on shared nodes
with a 1e-12 tolerance. The [scan check](2026-12-31-pdz3-scan-check.json)
recovered 3,164 determinants across seven structures, four triads and
113 fourth sites, plus 2,260 differences across five transitions.
The maximum errors against the [independent record](2026-12-31-pdz3-quartets.json)
were 2.0e-15 and 3.6e-15. Direct minors check site 332. Its signed
5HEB to 5HED contrast is −0.038322 under the caption reading and
+0.065326 under the text reading. The numerical replay cannot resolve
the [figure ambiguity](../erman_mutation_binding_review.md#two-readings-of-figure-4).

## 6. Preparation sensitivity of single edits

`summarize_mutation_sensitivity(..., reporter_atoms=[i, j])` now retains
a signed change for a specified reference pair. The [preparation study](2026-12-31-pdz3-preparations.json)
compares the 330–372 reporter on each usable single-backbone contrast
against the corresponding deposited contrast. The four edits, two
weighting laws, two cutoffs and four templates define 64 cells per
context. Shared backgrounds and repeated settings are correlated.

| Context | Same sign | Opposite sign | Prepared change within 1e-8 | Unavailable |
| --- | ---: | ---: | ---: | ---: |
| Receptor B | 13 | 9 | 2 | 40 |
| Peptide complex C | 18 | 4 | 2 | 40 |
| Difference C minus B | 13 | 9 | 2 | 40 |

5HF1 supplies all four directed edits. 5HED and 5HFF each supply one.
5HFC supplies none. The [original preparation reports](2026-12-31-pdz3-edit-visibility.json)
preserve incomplete mutations, overlap screens and dropped attributes.
Replaying 5HF1 at 5 Å with the public reporter option recovered all
measurements. A sign difference between deposited and prepared inputs
includes geometry and preparation changes. Never impute missing pairs
or treat the deposited ensemble as a sequence-only intervention.

## 7. Deposited 3PGF access

The [consumer check](2026-12-31-mbp-access-replay.json) binds the
[TopoMT evidence](https://git.uibcdf.org/MolI/topomt/src/commit/70365b15b5aa5a07288054e950a71d258a232431/devguide/evidence/paired_3pgf_v1)
to the [local mapped centers](2026-12-31-mbp-mapped-fit.json) by input
hash, ordered source atoms, 63 mapping atoms and six ring atoms per
point. Check each view at 1.0 and 1.4 Å with dry adjacency `face`.
All eight point observations are free and open, consistent with the rays.
Each of the four captures contains one shared component and one opening
for the two points. Never use a local feature number to link captures.

At 1.0 Å, 38 opening atoms are common to R and RF, 34 occur only in R
and 46 only in RF. At 1.4 Å the counts are 38, 34 and 45. No opening
atom belongs to the mapping set. Opening support alone does not identify
the physical lining or a ligand passage. Keep those measurements and
the transformed structures with [TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204).

## 8. Blind detector calibration

The [geometric controls](2026-12-31-pocket-calibration.json) use the
actual TopoMT DFND detector and the same static ranking, deduplication
and joint scoring as the sealed pilots. Each wall sphere has a unique
synthetic key. The decoy remains present in every control. The opening
geometry and negative cases were set before measurement.

| Target | Frozen decision | Rank satisfying both criteria | Centroid distance | Lining Jaccard | Margin at the known center |
| --- | --- | ---: | ---: | ---: | ---: |
| Open | Hit | 2 | 0.569 Å | 0.667 | +1.184 Å |
| Removed | Miss | — | — | — | +10.037 Å |
| Center occupied | Hit | 3 | 2.706 Å | 0.320 | −3.280 Å |

The occupied control is a false positive for the target center.
A neighboring component can satisfy both localization criteria. The
post-scoring diagnostic subtracts the sphere radius and probe radius
from the nearest distance to the known origin. An empty region can
also have a large margin. Neither diagnostic alone establishes a
cavity at the intended site. Keep the blind score unchanged and test
point access separately after ranking. Independent biological positives
and negatives remain necessary before expanding the discovery cohort
tracked in [TopoMT #203](https://git.uibcdf.org/MolI/topomt/issues/203).

## 9. HP35 initialization

The [replica driver](../../devtools/hp35_heating_replicates.py) checks
the exact ProDy checkout, fixture, first proposal and all-pairs system
against the [seed 11 record](2026-12-31-hp35-heating.json). It compares
one representative per seed. The proposal-only control selected index 1
with identical coordinates at seeds 11, 12 and 13. Full execution also
requires convergence and identical minimized coordinates at the first
heating step. ProDy heats until the first threshold crossing with a
4096-step bound, then runs four production steps. The direct thermal
start runs four steps. Their endpoint difference includes elapsed time.

All [three installed replicas](2026-12-31-hp35-heating-replicates.json)
converged in the all-pairs model. Each minimization reported 1,037
iterations and a final reported objective gradient RMS of 4.544
kJ/mol/nm against a 10 kJ/mol/nm target. The proposal and minimized
coordinate hashes agree across seeds. The maximum difference between
the two minimized starts is exactly zero in each pair. Seed 11
reproduces the earlier comparison, including the energies.

| Root seed | Heating steps | Heated energy (kJ/mol) | Thermal energy (kJ/mol) | Endpoint Cα RMS difference (nm) |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 1,306 | −2,862.03 | −3,628.57 | 0.09636 |
| 12 | 1,304 | −2,895.56 | −3,659.27 | 0.13086 |
| 13 | 1,557 | −2,936.27 | −3,636.14 | 0.07906 |

The table uses the common Cartesian axes without refitting. The
integrator seed is the root plus one and the direct thermal velocity
seed is the root plus two. These are paired protocol checks from a
single starting structure. They support neither equilibration nor a
preference for a model. A time-matched arm is needed to isolate the
initialization effect. The 1 nm convergence problem remains separate.

## 10. Reproduce the controls

### Linux qualification

The [machine-readable receipt](2026-12-31-mobility-qualification.json)
identifies clean local source `9b111fe64e55d71c7d21e60a5ddcaac4000e98c1`.
The first run at `fd452db` executed the notebooks but failed strict Sphinx
on four unresolved type references in the two new scan docstrings.
Three docstring edits fixed those references. The corrected run repeated
the entire build, installation, tests and documentation from clean copies.

| Check | Result for 9b111fe |
| --- | --- |
| Source | 981 passed, 2 skipped, 10 warnings. The source suite used the extension from the new wheel. |
| Installed | 179 selected cases passed. The two source skips for Cooler and MembraneMT passed in a separate private installation overlay. |
| Developer checks | 399 tests passed with the reviewed SDK at `c866f0aa`. Declared dependency routes, generated inputs, import, reporting and index checks passed. |
| Documentation | Sphinx HTML with `-n -W` and forced execution rendered 29 notebooks. All 120 code cells in the 26 notebooks with code completed without errors. |
| Scientific replay | Three HP35 replicas passed on the installed wheel. The later [receipt guard](../../devtools/tests/test_clustenm_cutoff.py) passed in a focused five-test run outside the 399 count. |
| Build | All 103 inventory files matched before and after installed tests. Rebuilding the wheel from the same sdist and installing it again reproduced the inventory and the exact bytes. |
| Shared environment | `pip check` exited 1. OpenFF Toolkit 0.19.1 still lacks `openff-forcefields`, `openff-nagl` and `openff-nagl-models`. No shared packages were modified. |

These overlapping selections have separate denominators. Source warnings
concerned bioassembly identifiers, viewer overlaps, a NumPy deprecation
and dropped structure attributes. The optional Cooler test issued a
NumPy timedelta warning. Importing the pinned ProDy checkout also emitted
two syntax warnings for escape sequences in its GUI modules.

The private build used CPython 3.14.10 on Linux x86-64, cached Cargo
inputs, two build jobs, Versioningit 2.3.0 and
`SOURCE_DATE_EPOCH=1798749180`. The provider snapshot taken at build
start includes that override. The later snapshot uses the shared
Versioningit 3.3.0. The wheel metadata still reads `0.3.1`. Its SHA-256
is `1e77cc55726f9112ea5fa0c3d0d06e6dc90daed2993db3cfc132feb1c65d1caf`.
Reproducibility here covers the same build environment and source archive.
No package, tag or public release was published.

Four serial services ran within the approved
[Ixtlilton turn](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/1)
from 14:22 to 14:50 CDMX. The maximum sampled peaks were 1.61 GiB and
109 tasks with zero swap or OOM kills. The previous
[qualification](2026-12-31-qualification.md) belongs to a different
source revision. Track this Linux work in
[ElastNetMT #15](https://git.uibcdf.org/MolI/elastnetmt/issues/15).

### Scientific replay

Use the [development environment](../README.md#installation-for-development).
The notebook catalogue links [1ATP and 1VII](../examples.md#run-a-notebook).
The ligand and preparation summaries read archived inputs. The MBP
and PDZ3 commands require the deposited files named in their records.
Use the same TopoMT receipts and the pinned ProDy Git checkout.

```bash
python -m devtools.ligand_origin_terms
python -m devtools.mbp_mobility /data/structures
python -m devtools.pdz3_quartets /data/structures --check-scans
python -m devtools.pdz3_edit_visibility /data/structures 5HF1 --atomic-cutoff 5
python -m devtools.pdz3_preparation_sensitivity
python -m devtools.mbp_access_replay /data/3PGF.cif ../topomt/devguide/evidence/paired_3pgf_v1
python -m devtools.pocket_calibration
export PYTHONPATH=/path/to/ProDy
export OPENMM_CPU_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m devtools.hp35_heating_replicates --check-proposals-only
python -m devtools.hp35_heating_replicates
```
