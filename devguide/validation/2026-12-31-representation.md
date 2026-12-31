# Crystal calibration, partner effects and occupancy controls

The [protocol](2026-12-31-representation-protocol.md) was committed at
`d48c3a6`, after [the mobility cycle](2026-12-31-mobility-followup.md)
and before collecting these results. The implementation is in `3109ee8`,
the live HP35 comparison in `a03b166` and the other study drivers and
measurements in `6120b79`. All ten milestones concern source development.
The earlier wheel at `9b111fe` predates these APIs.

## 1. Predict site B factors

[compare_b_factors](../../elastnetmt/b_factor_comparison.py) measures the
diagonal of a GNM pseudoinverse or traces of the Cartesian ANM diagonal
blocks. The observable is either the representative atom's B factor or
the arithmetic mean over non-H, non-D atoms of its group. The latter
requires one selected representative per group. The selected subset
affects the observation and fit. It leaves the full graph intact.
The [profile tests](../../tests/physical/test_b_factor_comparison.py)
check independent inversion, GNM agreement, square-length conversion,
group membership, reordered positions and invalid inputs.

## 2. Transfer a scale

The fitted scale minimizes the sum of squared residuals through the
origin. A saved `BFactorComparison` binds site order, counts, observations,
raw traces, model metadata, attribution and applied scale. The reader
checks the digest and recomputes the scale on a self-fit.
`scale_from` uses the original calibration without fitting the target.
It requires matching model family, law, cutoff, observable and requested
positive-mode window. Callable weights lack sufficient information for
transfer. Occupancy and preparation are experimental choices. Keep
them fixed for each transfer. Pearson measures profile shape and RMSE
in Å² also tests the transferred scale.

## 3. Compare frequency ranks

[compare_partner_frequencies](../../elastnetmt/partner_frequencies.py)
compares the same positive ranks of an isolated ANM with and without
a mobile partner. It keeps the remaining edge weights fixed. For equal
node masses, the natural log frequency ratio at rank $i$ is
$[\ln(\lambda_{C,i})-\ln(\lambda_{B,i})]/2$ with $C$ the complex and
$B$ the deletion. The squared overlap is
$\|U_B^T U_{C,R}\|_F^2/k$ over $k$ complete ranks and shared coordinates
$R$. This retains the reduction in norm due to partner motion.
Rank alone cannot establish mode correspondence.

[Huang, Lai and Liu](https://doi.org/10.1021/acs.jcim.2c00138) supply
the frequency-shift motivation. [Kaynak, Findik and Doruker](https://pubmed.ncbi.nlm.nih.gov/29268615/)
motivate the atomic contributions. Ackredit records both as scientific
background on their respective branches. The calculations use central
springs and explicitly chosen observations. The [requirements for
RESPEC and uANM](../binding_partner_effects_plan.md#residue-specific-and-unified-networks)
remain open, including their exact aggregation, interaction rules and
reference parameters. These shifts do not measure binding free energy.

## 4. Check spring blocks

For each selected unit eigenvector, accumulate the squared extension
along each contact direction multiplied by the contact stiffness.
Sum over the window within the receptor, across the interface and
within the partner. The three curvatures must recover the selected
complex eigenvalue sum. The [independent checks](../../tests/physical/test_partner_frequencies.py)
assemble each block from pair operators, compare a projected basis and
use finite changes in spring lengths to check the second derivative of
the energy. Splitting a terminal cluster in either spectrum raises an
error. These sums describe the complex, without assigning a causal
fraction of the frequency shift to a particular contact class.

## 5. Transfer between 3UUO copies

The [driver](../../devtools/ligand_b_factors.py) uses [3UUO](https://www.rcsb.org/structure/3UUO)
with 305 and 315 observed Cα sites in copies A and B. Each complex
includes 23 heavy 0CV nodes. Protein heavy-atom means cover 2,473
and 2,560 atoms respectively. The uniform model uses 12 Å springs.
The atomic model sums $\exp[-(r/4\,\mathrm{Å})^2]$ for atomic distances
up to 10 Å. Each ligand atom represents itself. Both use equal node
masses and representative directions. Independently preparing the
unliganded graph reproduces the first ten deletion eigenvalues.

The [record](2026-12-31-3uuo.json) has every fit, frequency rank,
overlap and block sum. The table uses A's scale on B, separately for
each law, occupancy and observable. Arrows run from deletion to retention.

| Law | B-factor observation | Pearson on B | Transferred RMSE on B (Å²) |
| --- | --- | --- | --- |
| Uniform | Cα | 0.471 → 0.525 | 28.075 → 28.432 |
| Uniform | Group mean | 0.489 → 0.542 | 30.746 → 31.151 |
| Atomic distance | Cα | 0.521 → 0.549 | 24.883 → 24.578 |
| Atomic distance | Group mean | 0.528 → 0.556 | 27.410 → 27.063 |

All ten uniform shifts were positive in each copy. The atomic model
had six positive and four negative shifts in each. The squared overlap
ranged from 0.887 to 0.901. A ligand can improve correlation while
increasing transfer error. One crystal gives no family-level estimate.

**Exploratory check after seeing the site counts.** Restrict B to the
305 matching author residue IDs and names. Keep the original scales.
Cα RMSE changed from 26.555 to 27.039 Å² for uniform weights and
23.869 to 23.595 Å² for atomic weights. The group-mean differences
also kept their signs. The [compressed profiles](2026-12-31-3uuo-profiles.json.gz)
store residue identities, chain-local extracted atom indices, counts,
observations and traces. Their uncompressed digest is in the record.
The [offline checks](../../devtools/tests/test_representation_controls.py)
recompute scales, correlations and transfer errors.

## 6. Test known sites at fixed geometry

The [benzene controls](../../devtools/benzene_pocket_controls.py) use
[181L](https://www.rcsb.org/structure/181L) and
[1L83](https://www.rcsb.org/structure/1L83). Freeze both TopoMT DFND
rankings before measuring the reference. Require one of the first
three candidates to lie within 5 Å of the centroid and reach ligand-wall
Jaccard 0.30. The wall comprises 12 residues within 4.5 Å of benzene
in both cases. [Results](2026-12-31-benzene-occupancy.json) use the
existing local-capacity detector, with the following signed margins
for a 1.4 Å probe.

| System | Candidates per view | Deleted rank | Distance (Å) | Jaccard | Deleted margin (Å) | Retained margin (Å) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 181L | 13 | 2 | 0.92 | 0.80 | +0.344 | −1.745 |
| 1L83 | 15 | 2 | 1.07 | 0.80 | +0.371 | −1.715 |

Neither retained ranking met the joint criterion in the top three.
The related structures are within-family calibration controls. Neither
tests prospective cryptic-site discovery. The environment reported
TopoMT `0.5.0+590.g8567b85.dirty`. Exact provider reproduction needs
the same working tree. No edits were made to TopoMT.

## 7. Distinguish localization, point fit and access

[evaluate_pocket_localization](../../elastnetmt/access.py) accepts
ranked measurements on a common axis. `None` marks an unavailable
ranking. An empty list records a measured miss. The signed margin is
the distance to the nearest atomic surface minus probe radius. Supply
a separately measured path state to use the result with
`summarize_sampled_access`. All four benzene access states remain
unknown. Preserve the earlier [occupied-center counterexample](2026-12-31-pocket-calibration.json)
and the [TopoMT global-path request](https://git.uibcdf.org/MolI/topomt/issues/204).

## 8. Repeat PDZ3 edits on a second backbone

The [two-template driver](../../devtools/pdz3_native_templates.py)
holds 117 receptor Cα positions in common. Each prepared quartet uses
the full observed peptide heavy atoms, 60 in 5HF1 (Phe7) and 68 in
5HEY (Thr7). B is receptor-only and C includes the mobile peptide
with the existing 7.8 Å rule. Each comparison uses the same 330–372
relative fluctuation. The [record](2026-12-31-pdz3-native-templates.json)
retains both backgrounds for Gly330→Thr and His372→Ala. The generated
atoms passed the 0.04 nm overlap screen with no unassessed pairs.
MolSysMT dropped occupancy and B factors during atom generation.
These calculations use positions and contacts only.

With contact counts, Gly330→Thr decreased the reporter and His372→Ala
increased it in every background, preparation and cutoff in B and C.
Absolute changes were smaller in C. With binary weights, Gly330→Thr
was unresolved on 5HEY at both cutoffs. His372→Ala was unresolved on
5HF1 at 5 Å. These differences already occur in B. Changes between
templates in C also include the peptide identities and observed
coverage. An isolated peptide-sequence effect requires a matched
receptor and independently qualified peptide preparations.

## 9. Match HP35 elapsed time

The [replica driver](../../devtools/hp35_heating_replicates.py)
reproduced the [original endpoints](2026-12-31-hp35-heating-replicates.json)
before continuing each live direct trajectory without resetting velocities.
Both OpenMM contexts must have identical step counts and elapsed time.
The [paired record](2026-12-31-hp35-equal-time.json) uses the same
converged NoCutoff model and proposal in each pair. Cartesian Cα
differences use the common axes without a spatial refit.

| Seed | Total steps | Time (ps) | Four-step direct vs heated RMS (nm) | Equal-time RMS (nm) | Direct energy at equal time (kJ/mol) | Heated energy (kJ/mol) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 1310 | 2.620 | 0.09636 | 0.05874 | −2843.89 | −2862.03 |
| 12 | 1308 | 2.616 | 0.13086 | 0.04764 | −2945.38 | −2895.56 |
| 13 | 1561 | 3.122 | 0.07906 | 0.08318 | −2751.40 | −2936.27 |

Matching elapsed time reduces the difference in two seeds and increases
it slightly in the third. The initialization protocols still differ and
the stopping time depends on the heating trajectory. There is no
equilibration claim or change to production defaults. The 1 nm
minimization problem remains separate.

## 10. Reproduce the evidence

Use the [1ATP recipe](../../docs/contents/user/cookbook/ligand_frequencies.ipynb)
and [pocket recipe](../../docs/contents/user/cookbook/pocket_access.ipynb)
with local inputs. Both ran through all code cells. The [analysis guide](../../docs/contents/user/models/analysis_workflows.md#compare-measured-b-factors-and-frequency-shifts)
explains how to apply them to a new system.

For the study drivers supply the original PDB files named in the records.
Use an empty output directory, a single thread per numerical library
and the pinned ProDy Git checkout for the last command. Each HP35
invocation checks the Git revision. The archived PDZ3 file groups the
two JSON results under keys `4.5` and `5`. The HP35 file concatenates
the three replica lists after checking that all other fields agree.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export OPENMM_CPU_THREADS=1 NUMBA_NUM_THREADS=1 RAYON_NUM_THREADS=1
python -m devtools.ligand_b_factors /data/structures profiles.json.gz > 3uuo.json
python -m devtools.benzene_pocket_controls /data/structures > benzene.json
for cutoff in 4.5 5
do
    python -m devtools.pdz3_native_templates /data/structures --atomic-cutoff "$cutoff" > "pdz-$cutoff.json"
done
export PYTHONPATH=/path/to/ProDy
for seed in 11 12 13
do
    python -m devtools.hp35_heating_replicates --matched-seed "$seed" > "hp-$seed.json"
done
```

Focused source checks on Linux with Python 3.14.10 passed 154 library
and documentation tests, 64 developer checks and 20 distribution
inventory and fixture tests. The reporting tests, guide index, Ruff
and local link checks also passed. To repeat the three pytest selections,
use Bash from the repository root with the same thread limits.

```bash
python -m pytest --receptor=llm \
    tests/physical/test_{b_factor_comparison,partner_frequencies,b_factor_contract,gnm_bfactors}.py \
    tests/physical/test_{partner_mobility,sampled_access,partner_effects,partner_response,atomic_contacts}.py \
    tests/smoke/test_argument_contracts.py \
    tests/documentation/test_{public_examples,example_catalogue}.py
python -m pytest --receptor=llm \
    devtools/tests/test_{representation_controls,clustenm_cutoff,blind_pocket_pilot}.py \
    devtools/tests/test_pdz3*.py
python -m pytest --receptor=llm devtools/tests/test_native_wheel.py
```

Sphinx in strict
dummy mode checked the three new functions and the result class in
isolation. The current shared machine was reserved by another project.
These checks exclude the full suite, wheel, installation, complete
documentation build and distribution qualification. Preserve the earlier
[Linux record](2026-12-31-mobility-followup.md#linux-qualification)
under its original revision.
