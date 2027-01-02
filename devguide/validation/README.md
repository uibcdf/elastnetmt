# Development validation records

[Return to the checkpoint](../CHECKPOINT.md). These runs used Linux x86_64
and Python 3.14.10. Counts belong to the indicated source and environment.
Selections overlap across runs.
For the 27 and 28 December manifests use the
[historical attribution source](#replay-of-the-december-manifests).

## FKBP reconstruction and finite torsions on 1–2 January 2027

The [reconstruction cycle](2027-01-01-fkbp-reconstruction-cycle.md)
reuses the PharmacophoreMT FKBP archives to compare geometry gates
for Cartesian and finite torsional proposals. The
[Linux qualification](2027-01-01-fkbp-reconstruction-cycle.md#linux-qualification)
identifies the tested source and wheel, installed replay and shared
artifact location.

## Matched pocket access and benchmark intake on 1 January 2027

The [seventh cycle](2027-01-01-pocket-benchmark-cycle.md) pairs access
with independently relaxed parents, tests gate and occlusion controls,
and replays sealed molecular localization by family.

## FKBP12 consumer and relaxation control on 1 January 2027

The [consumer replay](2027-01-01-fkbp-consumer-refinement.md) verifies
the five archived results in nm and Å and shows how to compare a
proposal's refinement with independently relaxing its parent.

## Archive portability and receiving controls on 1 January 2027

The [sixth cycle](2027-01-01-receiving-cycle.md) covers cross-unit
archives, Studio receiving, strict pocket-point controls, two-site PDZ3
placements and a reference based on measured peptide affinities.

## Assembly and refinement controls on 1 January 2027

The [fifth cycle](2027-01-01-assembly-and-refinement.md) measures
tetramer context, peptide rotamers, Fab cutoff sensitivity, point
access with TopoMT, local changes after refinement and a held-out
crystallographic binding-loop contrast.

## Cross-family and local controls on 31 December 2026

The [fourth cycle](2026-12-31-transfer.md) applies the
[fixed protocol](2026-12-31-transfer-protocol.md) to three ligand complexes,
a dimer, a Fab complex, peptide edits, ATP access and retained HP35
proposals. See the [replay instructions](2026-12-31-transfer.md#10-reproduce-the-evidence)
and [offline checks](../../devtools/tests/test_ligand_transfer.py).

## Crystal and occupancy controls on 31 December 2026

The [third cycle](2026-12-31-representation.md) compares the two 3UUO
copies, benzene deletion and retention, two PDZ3 preparations and
three HP35 endpoints at equal times. Start with the [fixed protocol](2026-12-31-representation-protocol.md)
and the [replay commands](2026-12-31-representation.md#10-reproduce-the-evidence).
The [per-site profiles](2026-12-31-3uuo-profiles.json.gz) permit an
offline check of the fitted scales and transferred errors.

## Mobility and access follow-up on 31 December 2026

The [second cycle](2026-12-31-mobility-followup.md) links the
[fixed comparisons](2026-12-31-followup-protocol.md), receptor controls,
PDZ3 preparation and anchored scans, TopoMT access evidence and the
occupied-center negative. The [HP35 replicas](2026-12-31-hp35-heating-replicates.json)
used the installed wheel. See the [Linux checks](2026-12-31-mobility-followup.md#linux-qualification)
and [qualification receipt](2026-12-31-mobility-qualification.json)
for `9b111fe`, then the [replay commands](2026-12-31-mobility-followup.md#scientific-replay).

## Ten development milestones on 31 December 2026

The [Linux qualification](2026-12-31-qualification.md) and
[receipt](2026-12-31-qualification.json) identify the clean source,
installed and rebuilt wheels, optional provider rerun, developer tests
and 28 rendered notebooks for `95c0108`.

The [cycle report](2026-12-31-development-cycle.md) connects the public
operations to the molecular contact, mutation, ligand, sampling and access
controls. It retains the glucokinase and PDZ3 discrepancies, the limits
of the sealed localization pilot and the MBP observations for AlloMT and
LandscapeMT. Use the [replay commands](2026-12-31-development-cycle.md#replaying-the-measurements)
with the inputs and provider revisions in the individual records.
The [nine-complex panel](2026-12-31-ligand-panel.md) tests the origin
of raw mobility changes. The [PDZ3 scans](../erman_mutation_binding_review.md#two-readings-of-figure-4)
evaluate both descriptions of the fixed triad in Figure 4.

## Five milestone checks on 30–31 December 2026

The [run protocol](2026-12-30-five-milestones-protocol.md) and
[milestone results](2026-12-31-five-milestones.md) record the candidate
packaging checks, edit visibility in PDZ3, the HP35 restart, mapped MBP
observations, the AlloMT and LandscapeMT controls and the sealed
PocketMiner pilot.

## Configurational work after site restraints on 30 December 2026

The [Hinsen spring](../../elastnetmt/springs.py) and
[site-restraint workflow](../../elastnetmt/configurational_work.py)
implement the harmonic construction and configurational-work equations
of [Guarnera and Berezovsky](https://doi.org/10.1371/journal.pcbi.1004678).
The method is available for the [suite allostery study](../integrated_research_plan.md#4-allostery-and-conformational-landscapes)
under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
See the [user contract](../../docs/contents/user/models/analysis_workflows.md#measure-configurational-work-after-restraining-a-site)
and the [executable 1ATP recipe](../../docs/contents/user/cookbook/configurational_work.ipynb).

### Force convention and local partition functions

The [original Hinsen parameterization](https://doi.org/10.1016/S0301-0104(00)00222-6)
and MMTK's version 1 Cα implementation specify the curvature
`w(r) = 860000 r − 239000` for `r < 0.4 nm`, and `128/r⁶` for
`r ≥ 0.4 nm`. With r in nm these give kJ/mol/nm². The numerical ENM
uses one of these units as its reference scale and rejects
nonpositive curvatures. The 2016 allostery construction uses a base
cutoff of 25 Å. The checked MMTK sources are
[CalphaFF.py](https://github.com/khinsen/MMTK/blob/master/MMTK/ForceFields/CalphaFF.py)
and [MMTK_deformation.c](https://github.com/khinsen/MMTK/blob/master/Src/MMTK_deformation.c).
Their retrieved SHA-256 values are
`2cfb5fd605089b735b06195ee2197b62e6f8e39bd774ff81704026e055927b6b`
and `7153021770b007e249e90c18d870c8700f8a2e78db8881ccdd34765411eff691`.

Write the base bond energy as `w (d − d₀)² / 2`, where w is its
curvature. Their equation 7 instead writes `k (d − d₀)²`, so
`k = w/2`. For each pair in a ligand site, equation 8 adds
`α k (d − d₀)² / 2`. The ANM therefore gains the curvature
`α w/2` per pair. This applies to every pair within a site,
including pairs outside the base network cutoff. Repeated pairs
across distinct sites receive one addition per site. The archive
preserves absolute old and new pair weights.

Keep the reference geometry fixed. Define neighborhoods once from
Cα distances strictly below 11 Å. Equation 11 assigns each mode and
node the sum of squared **vector** differences from its neighbors
times 1 kcal/mol/Å². The local configurational work in equation 16 is
`RT/2` times the sum of the log ratios of these intensities. Equation
13 uses the corresponding log ratios of the eigenvalues to obtain
spectral work for the same window. The local calculation follows the
printed equation 11. A projected longitudinal displacement would
define a different intensity.

The two windows use equal positive-mode counts in eigenvalue order.
The current API requires distinct positive eigenvalues within each
window. A repeated eigenvalue permits basis rotations that change
the diagonals entering equation 11. A node with a zero intensity in
either calculation has undefined work. Report it with the support
flag. The result contains both sets of eigenvalues and intensities,
temperature, graph digests and method uses. The [numerical controls](../../tests/physical/test_configurational_work.py)
calculate the original and restrained Hessians independently and
verify the work against separate Gaussian integrals. They also test
the all-pairs convention beyond the base cutoff, site overlap, zero
neighborhoods, units and archive reads.

### 1ATP comparison with the paper

Use the [bundled 1ATP input and hash](#four-measurements-and-their-signs),
the 336 Cα nodes of kinase chain E, no periodic images and no explicit
ligand, peptide or metal nodes. Retain the same coordinates in both
ANMs. A site is any residue with a heavy atom within the listed
distance of an ATP heavy atom. Use stiffening 100, a local
neighborhood below 11 Å and 300 K. Solve the ordered positive modes
with ElastNetMT's dense symmetric solver. The original paper used
MMTK's Fourier approximation and made its source notebook available
upon request.

For the 4.5 Å selection, the 24 residue IDs are 49–55, 57, 70, 72,
104, 120–123, 127, 166, 168, 170, 171, 173, 183, 184 and 327.
There are 276 site pairs. All 336 local work values are defined in
all 16 calculations. Values in the table are site means in kcal/mol.

| ATP heavy-atom cutoff | Site residues | Five modes | Ten modes | 25 modes | 50 modes |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3.5 Å | 17 | −0.6594 | −1.4583 | −3.5840 | −8.7374 |
| 4.0 Å | 24 | −0.7777 | −1.8432 | −4.8549 | −10.6596 |
| 4.5 Å | 24 | −0.7777 | −1.8432 | −4.8549 | −10.6596 |
| 5.0 Å | 25 | −0.8249 | −1.9847 | −5.2225 | −11.5459 |

At 4.5 Å with ten modes, the whole-receptor mean is −0.02052 kcal/mol
and the spectral work is +0.35866 kcal/mol. The two quantities use
different formulas. The published Table 1 reports −4.28 kcal/mol
at the ATP site and −0.10 kcal/mol averaged over 1ATP. The fixed
site recipe recovers the sign and differs in magnitude. Resolving
the numerical gap requires the original residue lists and mode
calculation. The MPD functional site in Table 1 was not scored with
the bundled coordinate file, which lacks an MPD ligand. Treat the
nearby 25-mode values as a sensitivity result. Changing the number of
terms in the sum cannot validate the published ten-mode calculation.

### Compare the shape of the published 1ATP profile

Digitize the red curve from the upper panel of [Figure S3](https://doi.org/10.1371/journal.pcbi.1004678.s003)
as a check on the full profile. The retrieved PDF has SHA-256
`0691e2e4bf3116222e76d4942cef4869a28948663da7c504e39f6d050c18a639`.
Use the original embedded JPEG (1293 × 1809 px). Calibrate the
horizontal ticks at pixel columns 164 and 1153 to positions 0 and 300.
Calibrate the upper and lower ticks at rows 40 and 778 to +4 and
−8 kcal/mol. At each of 336 successive positions, use the median Y
coordinate of red-line pixels within one column of the predicted X
coordinate. Retain pixels where R > 130 and R exceeds each of G and B
by more than 65. This yields 306 positions. The remaining points
are left missing.

Compare with the ten-mode 4.5 Å calculation by the zero-based Cα
position without fitting a shift or scale. Pearson r is approximately
0.771 and the root mean square difference is 1.45 kcal/mol. Both
profiles have their lowest sampled value at position 37. The local
calculation gives −5.00 kcal/mol there and the sampled figure value is
about −5.72 kcal/mol. Shifting the mapping by one residue in each
direction gives correlations of 0.719 and 0.787. These estimates depend
on reading an image with occluded parts of the curve, so retain the
comparison as a check on shape. Figure S3 annotates selected positions
and S1 Table gives averages. Neither provides a machine-readable
definition of the selected ATP site.

### Configurational work validation scope

The development working tree is based on `ef376ef`. Checks used
Python 3.14.10 on Linux x86_64 in `MolI_dev@3.14`, the local native
extension, MolSysMT `a76597dd3`, MolSysViewer `8407a860`,
PyUnitWizard `0185077` and Ackredit `cf7d895`. All 154 exports
resolved. The 1ATP archive was read in a separate process with spring
assembly, the normal-mode solve and neighbor construction disabled.
The stored work, mode settings and 276 restrained pairs were intact.
The output retained the three uses for ANM, the Hinsen spring and the
configurational-work method. Reading registered zero additional uses.
The detached Studio test inspected the work table without the source
molecular system.

**359 selected tests passed in 42.74 s** with one numerical thread.
This is the [atomic distance selection](#atomic-distance-validation-scope)
with the [configurational work tests](../../tests/physical/test_configurational_work.py)
and `tests/physical/test_interaction_laws.py::test_physical_frequencies_with_mass_and_stiffness_scaling`
added. Strict Sphinx with forced notebook execution passed in 190.09 s.
It processed 27 notebooks, including the 20 cookbook recipes. The 24
notebooks with runnable code executed 105 nonempty code cells.
The rendered profile, reference links and new API entries were checked.
The full suite and installed package retain their own validation gates.

## Mixed-resolution atomic distance springs on 30 December 2026

[AtomicDistanceSpring](../../elastnetmt/springs.py) assigns each
protein residue one representative node while retaining individual
ligand atoms. For a pair of atoms at distance r within the atomic
cutoff, add $s\exp[-(r/\ell)^p]$ to the spring between the two owning
nodes. Here $s$ is dimensionless, $\ell$ is a length and $p$ is a positive
exponent. Ignore pairs assigned to the same node. MolSysMT supplies
the positions, atom membership and atomic neighbor distances, including
minimum-image distances when requested. ANM projects each summed
weight along the representative node displacement. Use the full
source and give the model `cutoff="all"` to allow contributing
side-chain contacts across widely separated representatives.

The [analytical fixture](../../tests/physical/test_atomic_distance_spring.py)
builds independent GNM and ANM matrices from a two-residue system with
two ligand atoms and an ion. It checks contacts across coarse residues,
coarse-to-atomistic contacts, and pairs within the same atomistic group.
A third ligand atom, a hydrogen and pairs pooled within one node
do not contribute. A second structure with periodic boundaries checks
that the spring uses the selected geometry. The [previous count and
binary regressions](../../tests/physical/test_atomic_contacts.py) check
the shared neighbor reduction.

### Relation to RESPEC and uANM

The [RESPEC abstract](https://pubmed.ncbi.nlm.nih.gov/29268615/)
describes virtual heavy-atom sites, a cumulative distance-dependent
force constant and an effective experimental B factor. The
[RESPEC supplement](https://doi.org/10.1021/acs.jpcb.7b10325.s001)
lists 3AKE in Table S2 and gives parameter sweeps in Figures S2 and S4–S6.
The retrieved supplement has SHA-256
`5f2c00b9a23644066da944e50a2d58609386223723bffaf7770d0090f065817b`.
The publisher returned HTTP 403 for the main PDF, and the [OpenAlex
record](https://openalex.org/W2775911719) identifies no open manuscript.
The available sources establish the representation. The exact force
law, B-factor aggregation and protocol for reproducing the authors'
reference correlations require the complete methods. The runtime
credits Kaynak, Findik and Doruker as scientific background.

The [uANM supplement](https://doi.org/10.1021/acs.jcim.2c00138.s001)
compares coarse B-factor fits with RESPEC on CASF-2016 under global
and per-protein fits. Figure S2 uses PDE10A (3UUO) to examine cutoff
sensitivity. The main directional terms and calibration protocol
remain open. The local benchmark evaluates the exponential law with
the ordinary GNM and central-spring ANM already in ElastNetMT.

### Fixed-geometry ligand checks

Use structure 0, unwrapped coordinates, all positive modes, an
atomic cutoff of 10 Å and $\ell=4$ Å with $p=2$. Choose the settings
as a demonstration of the kernel. Retain one node per amino acid
at Cα, every selected ligand heavy atom and the stated ions. The
paired control omits the ligand from that same coordinate set.
A separate control built from the retained nodes gives identical
weights on the retained submatrix.

In the [1ATP recipe](../../docs/contents/user/cookbook/atomic_distance.ipynb),
use receptor chain E (336 sites), ATP (31 heavy atoms) and both
manganese ions. Exclude peptide I from both conditions. The mobile ATP
has 407 springs among its atoms and the test model retains 369 nodes.

In [3AKE](https://www.rcsb.org/structure/removed/3AKE), use all 206
observed protein Cα atoms, Mg and all 21 CMP heavy atoms (group
`C5P`). The obsolete entry can still be retrieved from the PDB file
archive. The tested `3AKE.cif` has SHA-256
`e866f68e1ab9d3a75177639193c8b7b09b79d2e1aa52d15fffaef9beb04a3743`.

| Input | Model | Nodes without/with ligand | Cα B-factor Pearson r without ligand | Cα B-factor Pearson r with ligand |
| --- | --- | ---: | ---: | ---: |
| 1ATP | GNM | 338 / 369 | 0.28609 | 0.30587 |
| 1ATP | ANM | 338 / 369 | 0.26451 | 0.28981 |
| 3AKE | GNM | 207 / 228 | 0.60176 | 0.60998 |
| 3AKE | ANM | 207 / 228 | 0.64757 | 0.65420 |

Correlate the full-mode model fluctuations with the deposited Cα
values from the same **bound** structure. The values above describe
agreement with that one profile. The experiment did not use
structural relaxation, scale fitting, or separate apo B-factor data.
A matched apo structure and independent experimental observations
would support a different comparison.

The [current replacement 7CKJ](https://www.rcsb.org/structure/7CKJ)
contains the same 206 observed Cα and 21 CMP atoms but omits Mg.
The tested `7CKJ.cif` has SHA-256
`14c2372c8ae30d49be2857f9c8ff1febe41f88448bb5639f081e519547a40ec9`.
After removing Mg from 3AKE, align receptor sites by residue ID
and atom name and CMP by its atom names. The maximum difference in
a mapped spring weight is 1.87350. The largest unaligned difference
in a model-node coordinate component is 0.2065 nm and the largest
Cα B-factor difference is 4.71 Å². Keep both depositions under their
original identifiers and avoid pooling their measurements.

| Input without Mg | Model | Cα B-factor Pearson r without CMP | Cα B-factor Pearson r with CMP |
| --- | --- | ---: | ---: |
| 3AKE | GNM | 0.60132 | 0.60952 |
| 3AKE | ANM | 0.64713 | 0.65373 |
| 7CKJ | GNM | 0.59561 | 0.60493 |
| 7CKJ | ANM | 0.64771 | 0.65447 |

To repeat the comparison, use the [1ATP recipe](../../docs/contents/user/cookbook/atomic_distance.ipynb)
with `msm.convert("3AKE.cif", to_form="molsysmt.MolSys")` or
`"7CKJ.cif"`. Define `receptor='group_type=="amino acid" and atom_name=="CA"'`
and `atp='group_name=="C5P" and atom_type!="H" and atom_type!="D"'`.
Use `retained=receptor` without Mg or
`retained=f'({receptor}) or group_name=="MG"'` with Mg. Build
`occupied=f"({retained}) or ({atp})"` and run the profile comparison.
For these entries use the two fluctuation calculations. The archive
example in the notebook uses receptor positions specific to 1ATP.

### Atomic distance validation scope

The source working tree is based on `ef376ef`. The run used
Linux x86_64, Python 3.14.10 in `MolI_dev@3.14`, and the local
native extension. Editable dependencies were MolSysMT `a76597dd3`,
MolSysViewer `8407a860`, PyUnitWizard `0185077` and Ackredit
`cf7d895`. All 150 top-level exports resolved.

A second process reopened the 1ATP perturbation and spanning-tree
archives with spring preparation, assembly and diagonalization
disabled. The saved perturbation kept 31 ATP atoms and two background
ions, the method settings and the four original signed differences.
The spanning-tree archive retained six Ackredit uses, including the
RESPEC article as scientific background. Reopening registered no
new uses. The executable fixture also covers duplicated citations
in one enclosing capture and failure of the optional provider.

**345 selected tests passed in 40.42 s** on one numerical thread.
The Sphinx run with strict references and forced execution processed 26
notebooks in 174.67 s. The 23 notebooks with executable code ran all 102
nonempty code cells, including the 19 cookbook recipes. The figure,
values, references, navigation and API entries for the mixed-resolution
workflow were checked in the HTML.

```bash
python -m pytest --receptor=llm \
  tests/physical/test_atomic_distance_spring.py \
  tests/physical/test_atomic_contacts.py \
  tests/physical/test_partner_effects.py \
  tests/physical/test_partner_representations.py \
  tests/physical/test_spanning_trees.py \
  tests/integration/test_addon_studio.py::test_detached_communication_covariance_and_genomic_results \
  tests/integration/test_addon_studio.py::test_results_open_native_scientific_archives_and_page_numeric_axes \
  tests/documentation/test_example_catalogue.py \
  tests/test_import.py \
  tests/smoke/test_argument_contracts.py \
  tests/physical/test_contact_weights.py \
  tests/physical/test_spectral_contract.py \
  tests/physical/test_mode_sampling.py::test_ensemble_credit_tracks_reached_stages_and_survives_reopening \
  tests/physical/test_mode_sampling.py::test_sampling_retains_offline_credit_if_ackredit_fails \
  tests/physical/test_prody_followup.py::test_passage_times_restricted_unreachable_and_roundtrip \
  tests/physical/test_prody_followup.py::test_weighted_passage_and_entropy_against_dense_conditioning \
  tests/physical/test_network_analysis.py::test_real_ackredit_reuses_bibliography_in_each_response \
  tests/physical/test_partner_response.py \
  tests/physical/test_mutation_cycle_robustness.py \
  tests/physical/test_contact_changes.py \
  tests/physical/test_directional_response.py::test_contact_force_fit_recovers_equal_and_opposite_force \
  tests/physical/test_prody_followup.py::test_mechanical_bridging_protects_assigned_covalent_links \
  tests/physical/test_interaction_laws.py::test_generalized_thermal_and_vibrational_scales_agree \
  tests/physical/test_interaction_laws.py::test_heterogeneous_fit_recovers_resolved_springs \
  tests/physical/test_torsional_modes.py
```

These results qualify the local source calculations and examples.
The installed package and complete test suite have separate gates.


## Bounded path searches on 29 December 2026

The [public search](../../elastnetmt/spanning_trees.py) and
[mapped comparison](../../elastnetmt/tree_path_comparison.py) extend the
[weighted tree calculation](#weighted-spanning-trees-on-29-december-2026)
for [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)
and the [allostery plan](../integrated_research_plan.md#4-allostery-and-conformational-landscapes).
Use the [workflow](../../docs/contents/user/models/analysis_workflows.md#find-and-compare-routes-between-two-sites)
and the [villin recipe](../../docs/contents/user/cookbook/tree_path_changes.ipynb).
These are numerical checks and sensitivity studies on previously inspected
structures. They cannot establish a functional effect.

### Which routes enter the comparison?

Select the endpoints, eligible model positions and a maximum number of
nodes including both endpoints. This length convention follows
[Senguler Ciftci and Erman](https://doi.org/10.1088/1478-3975/ae9e79).
Use all positive contacts among eligible nodes to [enumerate simple
paths](../../elastnetmt/_private/tree_paths.py). At each step, a reverse
search from the target excludes the visited prefix and checks which
successors still permit a completion within the remaining length.
Return every route inside the bound. Abort before scoring on exceeding
`max_paths`. This budget limits the size of the result. It does not
certify coverage. No threshold on probability, resistance convergence
or signal-to-noise calculation is implied.

The full native GNM scores every path on each side. Match the ordered
atom sequences using an explicit partial bijection or identical indexing.
Require agreement on the endpoints, node-count bound and eligibility of
every mapped pair. A missing spring on a fully mapped route makes its
probability zero on that side. Unmatched atoms leave the paired change
undefined. Count those routes and their measured probability separately.
Only complete bounded searches support this inference. Explicit lists
are still accepted for individual statistics.

The [tests](../../tests/physical/test_spanning_trees.py) compare enumeration
with direct permutations on all 1,024 labeled five-node undirected graphs
at limits two through five. This includes disconnected graphs at the
enumeration layer. The public calculation requires a connected GNM.
The [21-tree example](#enumeration-controls) checks path probabilities
at successive bounds. Other controls cover a permuted partial atom map,
gains and losses, budgets, a search with no qualifying path and two
very weak routes with finite log probabilities. An empty search has
coverage zero and no conditional entropy. An underflowed search still
has finite log coverage and can have a nonzero conditional entropy.

### Villin F47G between residues 41 and 76

Use the [previous preparation, hash and contact laws](#input-and-comparison).
Keep all 36 Cα sites fixed and map them with the MolSysMT edit report.
Compare the terminal residues for each structure with all simple paths
up to the stated node count L. Here and below the first coverage is
the reference and the second the variant. No routes were gained. All
routes mapped between the two structures.

| Law | L | Shared | Lost | Reference coverage | F47G coverage |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cα, 8 Å | 5 | 6 | 0 | 0.121554 | 0.121554 |
| Cα, 8 Å | 6 | 50 | 0 | 0.205506 | 0.205506 |
| Cα, 8 Å | 7 | 394 | 0 | 0.308531 | 0.308531 |
| Binary, 4.5 Å | 5 | 10 | 0 | 0.430964 | 0.438399 |
| Binary, 4.5 Å | 6 | 47 | 1 | 0.495496 | 0.507440 |
| Binary, 4.5 Å | 7 | 289 | 22 | 0.569210 | 0.585969 |
| Count, 4.5 Å | 5 | 10 | 0 | 0.282842 | 0.306604 |
| Count, 4.5 Å | 6 | 47 | 1 | 0.339824 | 0.369849 |
| Count, 4.5 Å | 7 | 289 | 22 | 0.402543 | 0.434581 |

At L = 7 the lost routes in the count model carried 0.002032 of the
reference probability. The shared routes gained 0.034070 in total,
giving a net coverage change of +0.032038. All 22 lost routes passed
through residue 47. The largest loss was on 41 → 42 → 55 → 47 → 51 → 74 → 76.

| Law at L = 7 | F47G minus reference entropy on each native set (nat) | Same difference on shared paths only (nat) |
| --- | ---: | ---: |
| Cα | 0 | 0 |
| Binary | +0.044407 | +0.107496 |
| Count | −0.025480 | +0.002103 |

The sign change in the count model concerns a difference between
positive entropies. Removing the lost routes from the reference changes
the conditioning set. Every calculation omitted more than 40% of its
graph's path probability, so the sign for the full ensemble is unknown.

### Peptide deletion and search domain in 1ATP

Start from the [1ATP peptide comparison](#receptor-routes-in-1atp).
Retain ATP and manganese in both models. Map each of B's 369 original
atom indices to itself in C. Use the first consecutive E triangle with
any peptide contact (50–52) and the last consecutive E triangle without
one (348–350, atom indices 2750, 2757, 2766). These are contrasting
regions, without matching for degree or separation from the peptide.

With `nodes='chain_id=="E" and group_type=="amino acid"'`, the paths
at L = 3, 4 and 5 number 3, 17 and 107 for 50–52 and 3, 11 and 41 for
348–350. All are shared. The table uses L = 5. The entropy column is
C minus B on these paths, in nats.

| E endpoints | Springs | B coverage | C coverage | Entropy change |
| --- | --- | ---: | ---: | ---: |
| 50–52 | Uniform | 0.082987 | 0.080441 | −0.010949 |
| 50–52 | Exponential | 0.063287 | 0.062786 | −0.002747 |
| 348–350 | Uniform | 0.518419 | 0.517672 | −0.001505 |
| 348–350 | Exponential | 0.828339 | 0.828267 | −0.000093 |

For 50–52 under exponential weights the entropy difference was +0.000180
at L = 3, −0.001592 at L = 4 and −0.002747 at L = 5. Both the representation
and the bound matter. There is no evidence of convergence here.

Omitting `nodes` for 50–52 at L = 5 exceeded the default budget of
10,000. Repeating with `max_paths=50000` returned 12,657 shared paths
and 240 additional C paths involving peptide atoms absent in B. Those
240 paths had total probability 0.002202 with unit weights and 0.000044
with exponential weights. They have no paired change. With uniform
weights the full search covered 0.226966 in B and 0.216558 in C. With
exponential weights it covered 0.146119 and 0.144340. The 348–350
search still had only the original 41 paths. For each graph and both
laws, all receptor-only routes retained exactly the log probabilities
found in the unrestricted search. Reopening the uniform 50–52 comparison
restored 12,897 rows including 240 unpaired observations.

To reproduce the 50–52 comparison, start after the first code cell of
the [1ATP notebook](../../docs/contents/user/cookbook/partner_response.ipynb).
Use the following block for unit weights. Change `sites` to `(2750, 2766)`
for the second pair. To repeat with exponential weights, use
`enm.MultiscaleSpring(("1 angstrom",), (1.0,), exponent=1)` in both GNMs.

```python
sites = (295, 306)
graphs = [
    enm.GaussianNetworkModel(
        system, selection=selection, cutoff="8 angstrom", pbc=False, spring=1.0,
    )
    for selection in (f"({nodes}) and not ({peptide})", nodes)
]
mapping = {int(atom): int(atom) for atom in graphs[0].atom_indices}

def query(graph, limit, eligible):
    endpoints = [graph.atom_indices.tolist().index(atom) for atom in sites]
    return enm.find_spanning_tree_paths(
        graph, *endpoints, max_path_nodes=limit, nodes=eligible, max_paths=50000
    )

with enm.attribution():
    for limit, eligible in [(3, receptor), (4, receptor), (5, receptor), (5, None)]:
        left, right = [query(graph, limit, eligible) for graph in graphs]
        result = enm.compare_spanning_tree_paths(left, right, atom_map=mapping)
        print(limit, eligible, result.summary())
```

### Bounded search validation scope

Linux x86_64, `MolI_dev@3.14`, Python 3.14.10, the local tree based on
`ef376ef` with `_rust.abi3.so`, NumPy 2.5.5, MolSysMT `950998d1e` and
MolSysViewer `a35d909f`. The final focused run used Ackredit `ab80cbb`
and PyUnitWizard `dc7a808`. These are editable source checkouts. All
149 public names resolved. The archive dispatcher now maps 50 schema
entries to 40 readers. The optional OpenFF Toolkit installation still
lacks openff-forcefields, openff-nagl and openff-nagl-models. These
checks did not require them.

The [Trp-Cage workflow](../../docs/contents/user/models/analysis_workflows.md#find-and-compare-routes-between-two-sites)
compared structures 0 and 1 at five nodes. It found 40 shared paths,
23 lost and none gained. A fresh process under Å, fs and kcal/mol
restored the same structures and counts with path enumeration, GNM
assembly, diagonalization and QR disabled. Both searches preserved
their five Ackredit uses. The reader registered none. The comparison
keeps each original attribution record separately. Standalone search
archives extend `elastnetmt.spanning_tree_statistics@1` with optional
`search` metadata. Old explicit queries have no such field.
[Studio](../../tests/integration/test_addon_studio.py) checked the
matched table and an empty search without a molecular input.

Strict Sphinx 9.2.0 with the [same settings](#spanning-tree-validation-scope)
passed in 174.57 s. The build processed 25 notebooks and ran 98 nonempty
code cells in 22 notebooks, including all 18 cookbook examples. The
rendered villin figure, numerical values, citations, links and API
entries were inspected.

The extended archive checks initially passed 225 of 226 tests. The
[generalized ANM control](../../tests/physical/test_interaction_laws.py)
also failed in isolation. An implicit attempt to standardize
`100 angstrom**2/rad**2` needed an angular standard that the application
had not set. [Mechanical quantities](../../elastnetmt/_private/arguments.py)
now use PyUnitWizard to validate the input and convert directly to the
solver unit. With Å, ps and kJ/mol configured, degree and radian
inputs yielded equal Hessians. Direct checks of temperature, time,
friction, stiffness and the harmonic ratio preserved the application
policy. The original 226 passed in 33.18 s after this correction.
Running the villin notebook again reproduced the probability table
and an identical PNG. The 1ATP code above reproduced all four uniform
searches, including the 240 unpaired paths in the unrestricted search.

**231 selected tests passed in 37.21 s** with one numerical thread.
Repeat the [spanning tree selection](#spanning-tree-validation-scope)
and append these selectors to the same command.

- `tests/physical/test_contact_changes.py`
- `tests/physical/test_directional_response.py::test_contact_force_fit_recovers_equal_and_opposite_force`
- `tests/physical/test_prody_followup.py::test_mechanical_bridging_protects_assigned_covalent_links`
- `tests/physical/test_interaction_laws.py::test_generalized_thermal_and_vibrational_scales_agree`
- `tests/physical/test_interaction_laws.py::test_heterogeneous_fit_recovers_resolved_springs`
- `tests/physical/test_torsional_modes.py`
- `tests/physical/test_interaction_laws.py::test_physical_frequencies_with_mass_and_stiffness_scaling`
- `tests/physical/test_guided_dynamics.py`
- `tests/physical/test_umbrella.py`

This record covers development source. Full-suite and installed-package
qualification remain separate.

## Weighted spanning trees on 29 December 2026

The [public calculation](../../elastnetmt/spanning_trees.py) supports
the [route comparison](../integrated_research_plan.md#4-allostery-and-conformational-landscapes)
under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
Start with the [workflow](../../docs/contents/user/models/analysis_workflows.md#compare-routes-in-a-weighted-spanning-tree-ensemble)
and the [Trp-Cage notebook](../../docs/contents/user/cookbook/spanning_trees.ipynb).
These checks cover the weighted graph calculation in
[Senguler Ciftci and Erman](https://doi.org/10.1088/1478-3975/ae9e79)
and the probability of specified routes in the
[pathway redundancy problem](https://doi.org/10.1103/wsf9-5b8b).
The molecular examples are local controls. Replaying KRAS, searching
short paths, measuring signal to noise and scanning temperature are
separate tasks.

### Tree and route probabilities

Use a connected molecular GNM with positive dimensionless weights on
active edges. A tree has weight equal to the product of its edge weights.
Let `Z` be the sum of those products. With one null mode, the
[matrix-tree theorem](https://doi.org/10.1002/andp.18471481202) gives
`ln Z = Σ ln λ − ln N` over all positive eigenvalues. A prior low-mode
query cannot replace this spectrum. With covariance factors
`F = U diag(1/√λ)`, the row for contact i–j is
`b = √w (F[i] − F[j])`. The squared norm is the inclusion probability p.
The sum of p over undirected contacts is N − 1. The full tree entropy
in nats is `ln Z − Σ p ln w`.

Stack the rows of a simple path into B. By the
[transfer-current theorem](https://doi.org/10.1214/aop/1176989121)
the joint probability is `det(B Bᵀ)`. A QR decomposition of Bᵀ gives
the log probability from twice the sum of logs of absolute diagonal
entries of R. The implementation processes edge marginals in blocks of
256 and factors each requested path separately. It avoids the square
matrix over all contacts, but still needs the dense GNM spectrum.

Distinct simple paths with common ordered endpoints are mutually
exclusive. Their total probability is the coverage. Normalize within
the supplied set only when calculating conditional probabilities and
conditional Shannon entropy. Save absolute log probabilities even when
their exponentials round to zero. The [numerical tests](../../tests/physical/test_spanning_trees.py)
include two equally likely routes with log probabilities below −750.
They preserve their finite log coverage and conditional entropy ln 2.
An omitted query returns no coverage or conditional entropy. Invalid,
duplicate or unavailable paths are rejected before diagonalization.

### Enumeration controls

Use the five-node graph in Figure 1 of the
[weighted study](https://doi.org/10.1088/1478-3975/ae9e79) with zero-based
edges `01, 12, 23, 34, 04, 14, 24`. Enumerate all 35 four-edge subsets
and check reachability. Exactly 21 connect all nodes. Sum the products
for paths `04, 014, 0124, 01234` in this order. The second set of weights
is a local control. Both route sets cover all trees.

| Weights in edge order | Z | Weight carried by each route | Tree entropy (nat) | Route entropy (nat) |
| --- | ---: | --- | ---: | ---: |
| All one | 21 | 13, 5, 2, 1 | 3.044522 | 1.007483 |
| 1, 0.25, 7, 5, 3, 2, 4 | 1,029 | 836.25, 172, 12, 8.75 | 2.440501 | 0.560023 |

A triangle of unit springs gives probability 2/3 per contact and 1/3
for the two-step route. Treating the two contacts as independent would
give 4/9. Other checks cover a unique tree, a 24-node complete graph,
uniform rescaling by 10⁻⁸⁰ and 10⁸⁰ and the deletion identity
`Z(without edge e) / Z = 1 − p(e)`.

### Trp-Cage with two spring laws

Use structure 0 of MolSysMT's `1l2y.pdb`, one Cα per residue, 7.8 Å
cutoff and no periodicity. The 20 nodes give 69 contacts and 50
independent cycles. Use nodes 0 and 2, directly or via 1, corresponding
to original atom indices 1 and 36, directly or via 17. Compare unit
weights with `exp(−d/ℓ)` at ℓ = 1 Å on exactly the same contacts.

| Weights | Direct | Via 1 | Coverage | Conditional entropy (nat) | Tree entropy (nat) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform | 0.339421 | 0.073579 | 0.413000 | 0.468587 | 32.188232 |
| Exponential | 0.174609 | 0.393685 | 0.568294 | 0.616884 | 23.767047 |

The ordering reverses between the two selected routes. The remaining
58.70% and 43.17% of the respective distributions use other routes.
Absolute support and conditional entropy answer different questions.

### Receptor routes in 1ATP

Follow the [1ATP preparation](../../docs/contents/user/cookbook/partner_response.ipynb)
of [Zheng et al.](https://doi.org/10.1107/S0907444993000423) with the
[same input hash](#four-measurements-and-their-signs). Use structure 0,
amino-acid Cα sites, all ATP atoms and both manganese ions, an 8 Å
cutoff and no periodicity. Applying the same decay length to all these
node types is an exploratory choice. C includes peptide I. B deletes
only its 20 Cα nodes and keeps the coordinates and weights of all
remaining contacts. B has 369 nodes and 2,314 contacts. C has 389 nodes
and 2,434 contacts.

Before scoring, choose the first three consecutive Cα sites on E that
form a triangle with at least one contact to peptide I. This gives
residues 50, 51 and 52, original atom indices 295, 299 and 306. Map the
three atoms independently in B and C. Query 50 → 52 and 50 → 51 → 52.

| Weights | Graph | Direct | Via 51 | Coverage | Conditional entropy (nat) |
| --- | --- | ---: | ---: | ---: | ---: |
| Uniform | B | 0.07128368 | 0.00339840 | 0.07468209 | 0.185061 |
| Uniform | C | 0.06926016 | 0.00326245 | 0.07252262 | 0.183476 |
| Exponential | B | 0.00876475 | 0.04941533 | 0.05818008 | 0.423833 |
| Exponential | C | 0.00870762 | 0.04904623 | 0.05775385 | 0.424044 |

The [regression test](../../tests/physical/test_spanning_trees.py)
compares the retained weight matrices and independently contracts each
path into a single vertex. Removing that vertex leaves the principal
minor of the original Laplacian on the sites outside the path. Multiply
its determinant by the path spring product and divide by a cofactor of
the original Laplacian. These probabilities agree with the spectral
calculation to relative tolerance 10⁻⁹.

Adding the peptide reduced both absolute probabilities under both laws.
The conditional entropy difference C − B was −0.001585 nat with uniform
weights and +0.000212 nat with exponential weights. Both entropies were
positive in each comparison. These routes cover less than 7.5% in every
case. A local contact redistribution does not establish an allosteric
signal, a binding free energy or a kinetic rate. Preselect remote controls
and an independent observable before comparing variants.

### Spanning tree validation scope

The working tree based on `ef376ef` used `MolI_dev@3.14`, the local
`_rust.abi3.so`, NumPy 2.5.5, SciPy 1.18.1, MolSysMT `950998d1e`,
MolSysViewer `a35d909f` and the Ackredit source at `cd49584`. The
Ackredit checkout advanced through `5dc8fc9` during these checks with
unchanged Python code. All 146 top-level exports resolved.

The [portable result](../../elastnetmt/spanning_trees.py) retains the
source structure index, atom identities, weighted graph, paths and
[method credit](../../elastnetmt/_ackredit.py). The Trp-Cage example
with exponential weights recorded six items through Ackredit. A second
process read the file under Å, fs and kcal/mol with GNM assembly, the
numerical solve and QR disabled. It preserved all six uses, both paths
and coverage 0.5682939275000816 with zero new uses. Offline credit also
survived a missing or failing optional provider. The [Studio test](../../tests/integration/test_addon_studio.py)
opened the archive without the input system and checked the path and
contact rows.

**146 selected tests passed in 22.37 s** on one numerical thread.
Run the selection from the root with the [development settings](../testing_strategy.md).

```bash
python -m pytest --receptor=llm \
  tests/physical/test_spanning_trees.py \
  tests/integration/test_addon_studio.py::test_detached_communication_covariance_and_genomic_results \
  tests/integration/test_addon_studio.py::test_results_open_native_scientific_archives_and_page_numeric_axes \
  tests/documentation/test_example_catalogue.py \
  tests/test_import.py \
  tests/smoke/test_argument_contracts.py \
  tests/physical/test_contact_weights.py \
  tests/physical/test_spectral_contract.py \
  tests/physical/test_mode_sampling.py::test_ensemble_credit_tracks_reached_stages_and_survives_reopening \
  tests/physical/test_mode_sampling.py::test_sampling_retains_offline_credit_if_ackredit_fails \
  tests/physical/test_prody_followup.py::test_passage_times_restricted_unreachable_and_roundtrip \
  tests/physical/test_prody_followup.py::test_weighted_passage_and_entropy_against_dense_conditioning \
  tests/physical/test_network_analysis.py::test_real_ackredit_reuses_bibliography_in_each_response \
  tests/physical/test_partner_response.py \
  tests/physical/test_mutation_cycle_robustness.py
```

Sphinx 9.2.0 with `-n -W --keep-going -b html -D nb_execution_mode=force`
processed 24 notebooks in 169.18 s. Repeating the build after adding
log coverage passed in 166.38 s. The 21 notebooks with executable code
ran all 94 nonempty cells, including all 17 cookbook recipes. The
rendered Trp-Cage page preserved the probability figure, numerical
examples, citations and navigation to the analysis guide.
The process used documentation extensions from the local Conda package
cache. The checks cover local source and documentation. Full source,
package and installed validation remain separate.

### Replay of the December manifests

Five of the 16 manifests from 27 and 28 December include the earlier
`elastnetmt/_ackredit.py`, `elastnetmt/springs.py` and
`elastnetmt/_private/network_analysis.py`. These files have since
acquired tree attribution and the new spring laws.
The [attribution patch](2026-12-27-ackredit.patch) and
[spring patch](2026-12-27-springs.patch) recover the exact sources
from `ef376ef` for those checks. The historical network analysis file
comes directly from that commit. Read the remaining inputs from the
working tree. Run from the root with GNU Patch to check the original
hashes without replacing any source files.

```python
from hashlib import sha256
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

root = Path("devguide/validation")
patches = {
    "elastnetmt/_ackredit.py": root / "2026-12-27-ackredit.patch",
    "elastnetmt/springs.py": root / "2026-12-27-springs.patch",
}
network_analysis = "elastnetmt/_private/network_analysis.py"
frozen = {
    network_analysis: check_output(["git", "show", f"ef376ef:{network_analysis}"])
}
with TemporaryDirectory() as folder:
    for name, patch in patches.items():
        source = Path(folder) / Path(name).name
        source.write_bytes(check_output(["git", "show", f"ef376ef:{name}"]))
        frozen[name] = check_output(
            ["patch", "--quiet", "--batch", "-o", "-", source],
            input=patch.read_bytes(),
        )
manifests = sorted(root.glob("2026-12-2[78]-*.sha256"))
for manifest in manifests:
    for row in manifest.read_text().splitlines():
        expected, filename = row.split(maxsplit=1)
        data = frozen[filename] if filename in frozen else Path(filename).read_bytes()
        if sha256(data).hexdigest() != expected:
            raise ValueError((manifest, filename))
print(len(manifests), "historical manifests verified")
```

## Mutation cycle robustness on 29 December 2026

The [comparison tool](../../elastnetmt/mutation_cycle_robustness.py)
supports the [research plan for double substitutions](../integrated_research_plan.md#double-substitution-cycles)
under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
Use the [workflow](../../docs/contents/user/models/analysis_workflows.md#check-mutation-cycles-across-model-settings)
or the [executable example](../../docs/contents/user/cookbook/mutation_cycle_robustness.ipynb).
The question is whether a signed mechanical effect and its
[decomposition](#two-additive-predictions) persist when changing the
preparation or contact rule. These are deterministic sensitivity checks
on calibration data. The pair counts share sites and networks and
cannot be treated as independent observations.

### Observations and common support

Start from saved or in-memory cycles or decompositions. The first
available configuration defines the reporter atom indices. Map its
reference to each other reference and then to each of the three variants.
Retain every available measurement even if another preparation lacks
that endpoint. The summary stores the original four measurements in B,
the four in C, available P and Q predictions, original atom IDs and
configuration labels. It does not build molecular systems or solve modes.
Only cycles in one model family may be grouped. A measured ANM cycle
retains its fit sites. The decomposition still requires a full-mode GNM.

For each unordered pair and term count the finite observations and
report their minimum, median and maximum in inverse model spring units.
Count positive and negative values outside the absolute zero tolerance
and zeros inside it, including the endpoints. Preserve the original
numerical values. Check for both signs and for coexistence of zeros
and nonzeros separately. Missing observations enter neither category.

- `available` uses the measurements supported by each term.
- `stiffness` restricts them to the intersection where Q exists in both
  B and C. Compare combined stiffness and inversion on this set.
- `complete` further requires P in B and C for the three individual terms.

Compare components **within configurations**. Restricting the support
can change the apparent sign range. In the [notebook](../../docs/contents/user/cookbook/mutation_cycle_robustness.ipynb)
the two count rules give +7/30 and −269/1260, the binary rule gives
zero and a fourth configuration is missing. The negative configuration
has one unmatched partner atom. Its effective prediction survives, but
requiring P would leave just the positive and zero effects.

### PDZ3 sensitivity to preparation and contact rule

The [script](../../devtools/pdz3_cycle_robustness.py) uses the [original
PDB inputs and hashes](#pdz3-peptide-control-on-26-december-2026) and
the [same preparation protocol](#pdz3-contact-count-replay) as the
count replay. The [numerical record](2026-12-29-pdz3-cycle-robustness.json)
identifies the [calibration data](2026-12-26-pdz3-contacts.json) by SHA-256.
Run from the repository root with a fresh optional output path.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python -m devtools.pdz3_cycle_robustness /path/to/pdb --archive pdz3_grid.npz
```

Use 5HED, 5HF1, 5HFC and 5HFF in WT, G330T, H372A and double order.
For each panel cross 4.5 and 5 Å receptor heavy-atom contacts with
two weighting rules. Count uses the number of contributing atom pairs.
Binary assigns unit weight to each present edge. Keep the peptide
springs at unit weight within 7.8 Å. Use nonperiodic GNMs with all
positive modes. Compare the deposited structures on their observed
nodes and on shared nodes, plus four preparations on the 5HF1 backbone.
The failed 5HED double remains excluded. MolSysMT warned twice about
dropping B factors and occupancy during heavy-atom placement. Neither
attribute enters the graph.

Match chain A by author residue number and Cα atom name. The common
axis comprises 117 sites and 6,786 pairs. The designated pair A 330–372
maps to original atom indices 499 and 1094 in the first configuration.
The 96 individual B and C measurements for that pair agreed with the
previous archive to a maximum absolute difference of 2.23 × 10⁻¹⁶.
The table gives Δ²D, the signed cycle of the partner effect. Compare
magnitudes within a weighting convention. Changing the weighting also
changes the stiffness scale.

| Receptor preparation and support | Count 4.5 Å | Count 5 Å | Binary 4.5 Å | Binary 5 Å |
| --- | ---: | ---: | ---: | ---: |
| Deposited, shared nodes | −0.01136640 | −0.00415497 | −0.10526729 | −0.02253863 |
| Deposited, observed nodes | −0.01353328 | −0.00511136 | −0.11514467 | −0.03049546 |
| Prepared on 5HF1 | +0.00203914 | +0.00059427 | +0.00136755 | 0 |

All twelve effects are measured. Both effective predictions exist in
six of six count settings and two of six binary settings. The binary
prediction for the effective operator fails in B on the shared
deposited panel and in B and C on the observed panel at both cutoffs.
A separate symmetric eigensolve confirmed negative eigenvalues below
−0.25 in those six predictions. The native models remain valid.
Both raw and effective predictions are available only on the prepared
backbone, two settings per law. Looking solely at this subset would
exclude all four negative effects for each weighting.

### Reversals and loss of sensitivity

Use the archived absolute tolerance of 10⁻⁸ as the zero threshold for
these controls. The library default for new studies is 10⁻¹². Below,
each entry counts pairs out of 6,786 with opposite signs and, separately,
pairs going between zero and nonzero. Each comparison changes one
model choice. All pairs have both measurements.

| Change | Fixed setting | Opposite signs | Zero and nonzero |
| --- | --- | ---: | ---: |
| Cutoff, 4.5 to 5 Å | Deposited shared, count | 1,190 | 4 |
| Cutoff, 4.5 to 5 Å | Deposited shared, binary | 1,237 | 4 |
| Cutoff, 4.5 to 5 Å | Prepared, count | 497 | 242 |
| Cutoff, 4.5 to 5 Å | Prepared, binary | 0 | 6,707 |
| Count to binary | Deposited shared, 4.5 Å | 1,435 | 9 |
| Count to binary | Prepared, 5 Å | 0 | 6,433 |
| Shared to observed nodes | Deposited, count, 4.5 Å | 373 | 0 |
| Deposited shared to prepared | Count, 4.5 Å | 2,418 | 181 |

In the **prepared 5 Å binary graph**, H372A changed zero spring weights
on WT and zero on G330T. G330T still changed two weights in each
background. All measured cycles vanished. Keeping the same support
and counting atomic contacts instead recovered five H372A changes
in each background. Of the 6,786 pairs, 6,433 then had an effect
outside the tolerance and 353 remained within it. The absence of sign
reversals here reflects loss of sensitivity to an edit. This control
does not establish a biological null, a predictive ranking of contact
rules, or a binding free energy. The two reporters are the substitution
sites. A remote interpretation needs an independent reporter.

### Robustness validation scope

The [source tests](../../tests/physical/test_mutation_cycle_robustness.py)
cover exact responses, nontrivial indexing, incomplete maps, common
support, zero thresholds, ANM observations and archive validation.
The [offline PDZ3 tests](../../devtools/tests/test_pdz3_cycle_robustness.py)
check the original measurements, prediction coverage, edge counts and
the twenty two-configuration contrasts. The same [development versions](#mutation-cycle-validation-scope)
apply. The first two runs took 93.07 and 91.80 s on one numerical thread.
The second run added independent operator and edge checks to the JSON
record. A final run after strengthening the checks on in-memory inputs
took 91.74 s and reproduced that JSON byte for byte. All saved numerical
arrays and metadata agreed across the three runs.

[The earlier method credits](#attribution-and-validation-scope) still
apply. The enclosing Ackredit capture records the contact calculation,
GNM, static reduction, MolSysMT preparation and PDZ3 sources. The
summary keeps separate input credits. Aggregation and archive reads
do not claim another execution of those methods.

A fresh process opened the saved grid with operator assembly, relaxation,
diagonalization and covariance kernels disabled. It preserved the
application's Å, fs and kcal/mol policy and recorded no new Ackredit
uses. Direct comparisons of the signed values reproduced all twenty
reversal and zero versus nonzero counts. Each of the 6,786 pairs had
eight settings with both effective predictions and four with all four
predictions. The largest discrepancy when summing the terms was
2.23 × 10⁻¹⁶ in B and C and 4.45 × 10⁻¹⁶ in the partner effect.

The strict Sphinx build with `-n -W --keep-going -b html` and
`-D nb_execution_mode=force` passed in 163.81 s. All 23 notebooks
ran, including 16 cookbook recipes. The rendered pages were checked
for the numerical values, the coverage figure, method references,
navigation links and public API entries.

**527 selected tests passed in 74.78 s**, including 27 library tests for
the new comparison and 18 PDZ3 checks. Use the [decomposition selection](#attribution-and-validation-scope)
with `tests/physical/test_mutation_cycle_robustness.py` and
`devtools/tests/test_pdz3_cycle_robustness.py` added to the same command.
These results apply to the development tree. The complete suite, package
build and installed validation remain separate.

## Mutation cycle decomposition on 29 December 2026

The [public operation](../../elastnetmt/mutation_cycle_decomposition.py)
implements the [double substitution plan](../integrated_research_plan.md#double-substitution-cycles)
under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
Use the [workflow](../../docs/contents/user/models/analysis_workflows.md#separate-the-sources-of-a-mutation-cycle)
or start with the [five-node example](../../docs/contents/user/cookbook/mutation_cycle_decomposition.ipynb).
The question is where a departure from additivity enters a mechanical
calculation. A change in the response can arise even when all springs
and effective stiffnesses are additive.

### Two additive predictions

Start with the [eight measured graphs](#observable-and-controls).
In each context, B without the partner and C with it mobile, let L be
the native scalar Kirchhoff matrix. Keep all receptor atoms shared by
the four preparations in reference order, independently of the reporter
subset. Relax every other site in its own graph, including unmatched
nodes. Preserve the retained and eliminated atom indices for each
preparation. For retained indices r and eliminated indices e, define

```text
S(L) = Lrr − Lre inv(Lee) Ler
K = S(L)
F(K) = (ei − ej)ᵀ K⁺ (ei − ej)
R = F(K)
A(X) = X(single_a) + X(single_b) − X(reference)
P = F(S(A(L)))
Q = F(A(K))
```

Here ei and ej are unit vectors on the retained receptor. Use K = L
if no sites are eliminated. The [numerical implementation](../../elastnetmt/_private/cycle_stiffness.py)
uses the Rust Schur and eigensolver kernels with all positive modes.
Require the reduced responses to agree with the native measurements on
every shared reporter pair (absolute tolerance 10⁻¹⁰, relative 10⁻⁷).
Abort on failure. A common scalar null mode is essential to this
comparison. Truncated spectra and ANM are outside its current scope.

| Signed term | In each of B and C | Prediction needed |
| --- | --- | --- |
| Raw springs | R(double) − P | P |
| Relaxation | P − Q | P and Q |
| Inversion | Q − A(R) | Q |
| Combined stiffness | R(double) − Q | Q |

The first three rows telescope to Δ²R. The last row replaces the first
two when only Q can be calculated. For each term subtract B from C to
obtain its contribution to Δ²D. These are differences in inverse model
spring units. The operator residual K(double) − A(K) is a matrix in
stiffness units. This decomposition follows a chosen order of operations
in ElastNetMT. Other choices of retained sites or preparation can change
the terms.

Require full one-to-one maps in the relevant context before adding raw
matrices. Reject negative predicted spring weights without clipping.
Keep distinct diagnoses for missing maps, negative weights, extra zero
modes and invalid spectra. A detached component can be lost on reduction,
so check the predicted raw network before eliminating mobile sites.
For Q require a constant null vector and positive spectrum on its
orthogonal complement. Signed effective couplings can pass this check.
A failed prediction removes only the terms that depend on it.

For example, connect sites 0 and 1 to a third retained site with unit
springs. A fourth node follows site 2 via a single spring. Direct
weights of 1, 3/8 and 3/8 predict −1/4 for edge 0–1 in the double.
The raw physical prediction is rejected. The effective prediction
remains stable because the parallel path contributes 1/2. It predicts
a pair fluctuation of 4. This distinguishes a negative raw spring from
an unstable effective operator.

### Analytical and molecular controls

For two receptor sites joined by k and a mobile partner connected by
x and y, R(B) = 1/k and R(C) = 1/(k + xy/(x+y)). The [analytical tests](../../tests/physical/test_mutation_cycle_decomposition.py)
recover Δ²D of 7/30 for a change only in the double's direct spring,
−2/39 when only relaxation contributes and −269/1260 for additive
direct weights 1, 2, 3 and 4. The recipe splits the partner path into
three equivalent paths. Its mixed control gives +0.1309524 − 0.0476190
+ 0.0649351 = +0.1482684. Tests also compare independent Schur solutions,
permuted atom labels, restricted reporters, incomplete maps, failed
predictions, archive integrity and optional credits.

After the [1ATP recipe](../../docs/contents/user/cookbook/partner_mutation_cycle.ipynb)
run the following in the same kernel.

```python
with enm.attribution():
    parts = enm.decompose_mutation_cycle(restored)
for panel in (parts.without_partner, parts.with_partner):
    print(panel.spring_status, panel.operator_status)
    print(abs(panel.operator_cycle).max())
print(parts.effect_cycle[0, -1], parts.inversion_contribution[0, -1])
print(abs(parts.effect_cycle - parts.inversion_contribution).max())
```

All predictions passed. The [fixed-geometry comparison](#fixed-geometry-1atp-cycle)
retained 336 receptor sites and eliminated three background nodes in B,
adding 20 peptide nodes to the eliminated set in C. Both operator cycles
were exactly zero. Inversion accounted for the full +0.00000404712849
on chain E 15–350. The largest absolute discrepancy over 56,280 pairs
was 1.43 × 10⁻¹⁵. A fresh process restored the 1ATP decomposition with
operator construction, relaxation, eigensolves and covariance kernels
disabled, without recording new Ackredit uses.

### PDZ3 contact count replay

Use the [original PDB checksums](#pdz3-peptide-control-on-26-december-2026)
for 5HED, 5HF1, 5HFC and 5HFF (WT, G330T, H372A and double, all with
T-2F). The [replay](../../devtools/pdz3_cycle_stiffness.py) reads these
four local files and checks the atom maps and preparation reports in
the [contact comparison](2026-12-26-pdz3-contacts.json). The [new JSON](2026-12-29-pdz3-cycle-stiffness.json)
identifies that record by SHA-256. Reuse the [PDZ3 design](2026-12-26-p1.md#pdz3-design)
with no periodic boundary, all positive GNM modes, receptor Cα nodes,
raw counts of intergroup heavy-atom contacts and unit springs within
7.8 Å for pairs involving the peptide's heavy atoms. Vary only the
receptor contact cutoff within each panel.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python -m devtools.pdz3_cycle_stiffness /path/to/pdb
```

For the deposited structures use all observed nodes or restrict the
graphs to shared nodes before calculating any response. For the
prepared panel build all four identities on 5HF1 using the previous
[fixed-backbone procedure](2026-12-26-p1.md#additional-fixed-backbone-control).
The failed 5HED double stays excluded. MolSysMT reported two warnings
about dropping B factors and occupancy while adding missing heavy atoms.
Neither field enters this calculation. All comparisons retain the same
117 receptor sites for the effective operator. The reported pair is
A 330–372, the two substitution sites.

| Panel | Cutoff (Å) | Δ²D | Combined stiffness | Inversion | Raw prediction in B and C |
| --- | ---: | ---: | ---: | ---: | --- |
| Deposited, observed nodes | 4.5 | −0.013533276 | −0.005560586 | −0.007972690 | Incomplete map |
| Deposited, observed nodes | 5.0 | −0.005111360 | −0.002612686 | −0.002498674 | Incomplete map |
| Deposited, shared nodes | 4.5 | −0.011366403 | −0.004647460 | −0.006718942 | Negative spring |
| Deposited, shared nodes | 5.0 | −0.004154969 | −0.002113361 | −0.002041608 | Negative spring |
| Prepared on 5HF1 | 4.5 | +0.002039144 | 0.000000000 | +0.002039144 | Available |
| Prepared on 5HF1 | 5.0 | +0.000594270 | −0.000199077 | +0.000793347 | Available |

On the shared deposited nodes the predicted raw weights have 13 negative
entries in B and 35 in C at 4.5 Å, then 9 and 31 at 5 Å, counting each
edge once. The minima are −9 and −17. These weights occur only in the
additive prediction. All 12 effective predictions pass. On 5HF1 the
relaxation contribution to Δ²D stays below 10⁻¹⁵ in magnitude at both
cutoffs. At 4.5 Å the largest absolute operator cycle entry is below
1.5 × 10⁻¹⁴. At 5 Å it is 1 in each context and the raw spring term
opposes the inversion term.

The largest discrepancy across 48 original B and C measurements was
5.90 × 10⁻¹⁷. An independent grounded solve with equal and opposite
loads at the two reporters agreed with all measured reduced responses
and available predictions within 7.64 × 10⁻¹⁷. Both checks used the
original absolute tolerance of 10⁻⁸. The [offline tests](../../devtools/tests/test_pdz3_cycle_stiffness.py)
check all six contrasts and the prediction statuses. The sign changes
with preparation. These previously inspected structures cannot isolate
a sequence effect or establish binding affinity, remote coupling or
predictive accuracy.

### Attribution and validation scope

The result and Ackredit capture credit [Bahar, Atilgan and Erman](https://doi.org/10.1016/S1359-0278(97)00024-2)
for GNM and [Woodcock et al.](https://doi.org/10.1063/1.3013558)
for static subsystem reduction. The source comparison retains its
own credits. The PDZ3 capture also records [the contact adaptation](https://doi.org/10.1088/1478-3975/ac50ba),
[the calibration criterion](https://doi.org/10.1002/prot.70188),
[the deposited structures](https://doi.org/10.1016/j.cell.2016.05.047)
and MolSysMT's preparation and data references. The signed split itself
is a modeling choice in this project.

Use the [same development versions and test selection](#mutation-cycle-validation-scope)
as for the original cycle, adding `tests/physical/test_mutation_cycle_decomposition.py`
and `devtools/tests/test_pdz3_cycle_stiffness.py`. After sharing the
atom correspondence code between the scripts, single-thread replays
reproduced both JSON files byte for byte. The exponential comparison
took 5.82 s and the six contact count comparisons took 46.43 s.
Use the numerical tolerance for comparisons across environments.

**482 selected tests passed in 68.33 s**, including 21 library checks
for the decomposition and eight offline checks of the PDZ3 record.
The strict local Sphinx build with forced execution passed in 146.86 s.
It executed all 22 notebooks, including 15 cookbook recipes. The HTML
checks covered the four analytical controls, the failed prediction,
method references, plot, navigation links and public API entries.
This validation covers the development source and documentation. The
complete suite and package build remain separate.

## Partner mutation cycles on 29 December 2026

The [library operation](../../elastnetmt/partner_mutation_cycle.py) and
[usage guide](../../docs/contents/user/models/analysis_workflows.md#measure-a-double-substitution-cycle)
cover the [double substitution comparison](../integrated_research_plan.md#double-substitution-cycles)
in the research programme under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
The two examples below provide numerical controls and calibration on
previously inspected systems. There is no independent functional endpoint.

### Observable and controls

For each preparation let B denote the complex with only the partner
nodes and incident springs deleted. C is the intact complex. Measure
the mean-square relative displacement R of one receptor pair in each
network, in inverse model spring units. Write D = R(C) − R(B).
For any observable X calculate

```text
Δ²X = X(double) − X(single_a) − X(single_b) + X(reference)
Δ²D = Δ²R(C) − Δ²R(B)
```

The [analytical tests](../../tests/physical/test_partner_mutation_cycle.py)
use a GNM path with a first spring k, a unit second spring and a mobile
partner adding a parallel path of two unit springs across the first.
For terminal reporters R(B) = 1 + 1/k and R(C) = 1 + 1/(k + 1/2).
In reference, first single, second single and double order take
k = 1, 2, 3 and 4. The stiffnesses add exactly. The B, C and D cycles
are 5/12, 64/315 and −269/1260. Changing separate series springs instead
gives zero cycles. Exchanging the single labels preserves the contrast.

The GNM and ANM controls also permute labels, keep mobile background
nodes and omit a different site from each map. In ANM, fitting rigid
motion on all receptor sites matched by just one comparison changes
the observable. The four preparations share three noncollinear fit
sites in this test. The result matches a separate contact calculation
with those sites specified explicitly. A reporter subset leaves the
fit unchanged. Available terms survive missing comparisons. Other tests
cover sparse and dense mode windows, contact gains, rejected graph
mixtures, damaged archives and optional attribution.

### Fixed-geometry 1ATP cycle

Run the [1ATP notebook](../../docs/contents/user/cookbook/partner_mutation_cycle.ipynb)
from the first cell. Keep the [single substitution input and conventions](#four-measurements-and-their-signs).
Choose the first two phenylalanines of chain E, residues 18 and 26.
Build each preparation from the same structure with MolSysMT. The
three reports gave 7, 7 and 14 deleted atoms, no generated atoms and
no unassessed items. Retained coordinates agreed within 10⁻¹⁰ nm.
The 359 mapped nodes include 336 receptor sites, 20 peptide sites,
one ATP representative and two manganese ions. The 4.5 Å heavy-atom
count law follows the [Erman adaptation](https://doi.org/10.1088/1478-3975/ac50ba).
All positive GNM modes were used.

| Preparation | R(B) for E 15–350 | R(C) | D | Lost | Weakened | Weight removed in C |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Reference | 0.0632902837 | 0.0627078108 | −0.0005824729 | 0 | 0 | 0 |
| F18G | 0.0690628140 | 0.0684941001 | −0.0005687139 | 2 | 4 | 23 |
| F26G | 0.0638177925 | 0.0632343823 | −0.0005834102 | 4 | 6 | 57 |
| F18G/F26G | 0.0698142673 | 0.0692486632 | −0.0005656041 | 6 | 10 | 80 |
| Signed cycle | +0.0002239444 | +0.0002279916 | **+0.0000040471** | | | |

All 1,766 mapped contact cycles vanished exactly, including the
1,647 contacts outside the partner. The 56,280 unordered receptor
pairs had complete support. Δ²D ranged from −0.000010305 to +0.000014433.
A fresh process restored the archive with mode solving disabled and
no new Ackredit use. The [balanced load check](#independent-check-with-balanced-loads)
on each of the eight graphs gave a maximum absolute discrepancy of
9.16 × 10⁻¹⁶ for the terminal pair. For the reference use
`cycle.single_a` and its reference graph. For the other three use
the corresponding comparison and its variant graph.

Raw spring additivity does not establish additivity of the response
after inversion. For systems with a mobile environment, also examine
effective stiffness after elimination on matched receptor nodes. A
mechanical contrast alone cannot determine a binding free energy.

### PDZ3 calibration against the archived measurements

The [replay script](../../devtools/pdz3_mutation_cycle.py) reads local
PDB files only. Use the [original file convention and checksums](#pdz3-peptide-control-on-26-december-2026)
for 5HED, 5HF1, 5HFC and 5HFF. These correspond in order to wild type,
G330T, H372A and the double with T-2F. The [new record](2026-12-29-pdz3-mutation-cycle.json)
binds the [original record](2026-12-26-pdz3-partners.json) by SHA-256
and stores each B, C and D. The original script used a relaxed reduction.
The public comparison measures directly in the eight native graphs.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python -m devtools.pdz3_mutation_cycle /path/to/pdb
```

Repeat the nonperiodic exponential GNM with a 7.8 Å cutoff, decay length
1 Å and all positive modes. Compare receptor Cα sites 330 and 372 in
chain A. Use heavy atoms of peptide B. Build one panel with all observed
nodes and a second restricted to sites shared by all four structures.

| Graph membership | Reference reporters | Complete pairs | Δ²R(B) | Δ²R(C) | Δ²D | Largest absolute R error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Observed | 118 | 6,786 | +34.914933 | −2.296663 | −37.211595 | 2.13 × 10⁻¹⁴ |
| Shared | 117 | 6,786 | +34.914933 | −0.126412 | −35.041345 | 7.11 × 10⁻¹⁴ |

All 16 R values agreed within the original 10⁻⁸ tolerance. Both panels
have 1,761 complete raw spring cycles. In the observed panel another
263 reference pairs lack an endpoint match in at least one variant.
There are no variant contacts lacking reference endpoints. The count
of common reporters alone cannot describe the difference in the
mechanical problem. The B cycle dominates Δ²D in both panels.
Both reporters are substitution sites. The [limits of the PDZ3 comparison](../erman_mutation_binding_review.md#mutation-contrast-and-allomt)
still apply, including geometry differences and the missing independent
remote reporter.

The panel capture credits [Senguler Ciftci and Erman](https://doi.org/10.1002/prot.70188)
for the adapted criterion and [Raman et al.](https://doi.org/10.1016/j.cell.2016.05.047)
for the experimental structures. The operation records GNM, multiscale
springs and MolSysMT. The separate 1ATP cycle credits GNM, the contact
count approach and MolSysMT. Its enclosing capture also contains the
amino-acid catalogue for preparation. The [offline tests](../../devtools/tests/test_pdz3_mutation_cycle.py)
compare every individual measurement, labels, coverage and attribution.

### Mutation cycle validation scope

Source was the local development tree based on ElastNetMT `ef376ef07f`
with MolSysMT `950998d1e4` (reported `0.23.0+1045.gbe9aadc06`), Ackredit
`a95a95beec` (reported `0.12.2+6.g7b4814d`) and NumPy 2.5.5. The
PDZ3 replay used 5.88 s on a single numerical thread. A fresh process
reproduced the JSON byte for byte in 5.90 s. Use the stated numerical
tolerance for comparisons across environments. A strict local
Sphinx build with `-E -n -W --keep-going -b html` and
`-D nb_execution_mode=force` passed in 144.30 s. It executed all 21
notebooks, including 14 cookbook recipes. The eight measured terms,
three cycles, raw weight control, plot, links and API members were
checked in the rendered HTML.

**453 tests passed in 67.44 s** including the 26 new library tests and
four offline PDZ3 checks. Use the [pair fluctuation selection](#projection-and-archive-checks)
below, adding these three files to the same command.

- `tests/physical/test_partner_mutation_cycle.py`
- `devtools/tests/test_pdz3_mutation_cycle.py`
- `devtools/tests/test_pdz3_resolution.py`

This covers the selected source tests and local documentation.
Full-suite, package and delivery checks remain separate.

## Partner pair fluctuations on 28 December 2026

The [four-condition comparison](../../docs/contents/user/models/analysis_workflows.md#compare-partner-effects-on-pair-fluctuations)
addresses the [substitution and partner question](../integrated_research_plan.md#partner-effects-on-relative-motion).
The [executable recipe](../../docs/contents/user/cookbook/partner_fluctuations.ipynb)
asks how an illustrative F18G substitution changes the mechanical effect
of peptide I on the terminal pair of chain E in [1ATP](https://doi.org/10.2210/pdb1ATP/pdb)
from [Zheng et al.](https://doi.org/10.1107/S0907444993000423). This
is a fixed-geometry control using an inspected example.

### Four measurements and their signs

MolSysMT's `data/pdb/1atp.pdb` has SHA-256
`5ee1528569a18ad723092ec8b1cd7776af23fd3c5028f0e4074546d4a91e36a2`.
Use structure 0, amino-acid heavy atoms, ATP and the two manganese ions.
Prepare E Phe18 → Gly with `msm.build.mutate` using the group index and
preserving occupancy and B factors. The preparation report had seven
removed atoms, zero generated atoms and no unassessed items. All retained
coordinates agreed to 10⁻¹⁰ nm under the reported atom map. Neither
preparation underwent optimization.

Build a nonperiodic [GNM](https://doi.org/10.1016/S1359-0278(97)00024-2)
for each preparation. Use one representative per group and count pairs
of heavy atoms within 4.5 Å between groups, adapting [Erman's approach](https://doi.org/10.1088/1478-3975/ac50ba).
The Cα sites represent 336 receptor and 20 peptide residues. PA represents
the whole ATP group. Each manganese ion contributes one node. This differs
from the [PRS example](#partner-response-on-28-december-2026) with 33
background nodes. Use all positive modes. B deletes the peptide alone
from the prepared C graph. Keep ATP and manganese mobile in all graphs.

Let D = R(C) − R(B), where R is mean-square relative displacement in
inverse model spring units. For E residues 15 and 350 we obtained

| Preparation | B edges | C edges | R(B) | R(C) | D |
| --- | ---: | ---: | ---: | ---: | ---: |
| Reference | 1,647 | 1,766 | 0.063290283680 | 0.062707810787 | −0.000582472893 |
| F18G | 1,645 | 1,764 | 0.069062814020 | 0.068494100121 | −0.000568713899 |

The variant minus reference change in D was **+0.000013758994**.
The peptide reduced relative motion in both preparations. F18G made
that reduction smaller for this pair. Both B and C lost the same two
springs and weakened the same four, removing 23 weight units each.
The inverse network response depends on the rest of the graph.

All 56,280 distinct receptor pairs had complete support. Differences
in D ranged from −0.000115474 to +0.000077358, and the two subtraction
orders agreed to 10⁻¹² across the matrices. With unit springs at 8 Å
on the same representatives, the signed contrast for the terminal pair
was zero. These results depend on the contact model and supply no
independent evidence about affinity, activity or a pathway.

### Independent check with balanced loads

Run the notebook from the first cell and apply the following check to
the stored edges and weights. For this connected GNM a pair of opposite
unit loads has zero sum. Pin one potential to zero and solve the reduced
Kirchhoff system directly. The work equals the pair fluctuation with
all positive modes. The four absolute discrepancies were below 10⁻¹⁵
on this run.

```python
import numpy as np

for context in (result.without_partner, result.with_partner):
    for role in ("reference", "variant"):
        edges = getattr(context, role + "_edges")
        weights = getattr(context, role + "_weights")
        atoms, positions = np.unique(edges, return_inverse=True)
        i, j = positions.reshape(-1, 2).T
        k = np.zeros((len(atoms), len(atoms)))
        np.add.at(k, (i, i), weights)
        np.add.at(k, (j, j), weights)
        k[i, j] = k[j, i] = -weights
        f = np.zeros(len(atoms))
        pair = getattr(context, role + "_atoms")[[0, -1]]
        f[np.searchsorted(atoms, pair)] = [1.0, -1.0]
        work = f[:-1] @ np.linalg.solve(k[:-1, :-1], f[:-1])
        observed = getattr(context, role + "_relative_fluctuations")[0, -1]
        np.testing.assert_allclose(work, observed, atol=1e-12, rtol=0)
```

### Projection and archive checks

The [analytical tests](../../tests/physical/test_partner_fluctuations.py)
include a unit bridge in parallel with a receptor spring. Doubling
that spring gives partner effects of −1/3 and −1/10 and a difference
of +7/30. Independent pseudoinverses exercise both GNM and ANM with
reordered atoms, mobile background and partial correspondence.

An ANM control connects a mobile node to a tetrahedron by three
independent springs. The new node can satisfy all three constraints
at first order for any receptor displacement. Using the whole graph
to remove rigid motions produced an apparent change above 0.01.
Removing the least-squares rigid motion on the mapped receptor in
each graph recovered zero effect within 10⁻¹¹. Subsetting reporters
keeps this projection fixed. The limited-mode calculation has separate
dense and sparse checks. A truncation can change the result even
with the same alignment.

A fresh process reopened the 1ATP archive with mode solving disabled.
It recovered all pairs, both differences, the method references and
MolSysMT version without adding a use to Ackredit. Tests reject a
modified deletion even if it is a valid standalone graph with its
own recomputed digest. The enclosing Ackredit capture of the notebook
also included the MolSysMT amino-acid catalogue for preparation.
The comparison itself records GNM, the contact-count method and
MolSysMT. No PRS calculation enters this observable.

The local development tree was based on ElastNetMT `ef376ef07f` with
MolSysMT `950998d1e4` (reported `0.23.0+1045.gbe9aadc06`), Ackredit
`a95a95beec` (reported `0.12.2+6.g7b4814d`) and NumPy 2.5.5.

**407 tests passed in 65.14 s** with one numerical thread. A fresh
Sphinx build with `-E -n -W --keep-going -b html` and
`-D nb_execution_mode=force` passed in 133.35 s. It executed all 20
notebooks, including 13 cookbook recipes. The rendered HTML contained
the four terminal values, both effects, the signed difference, the
unit-spring control, the plot, the references and the public API links.
These checks cover the source selection and local documentation.
Full-suite and package validation remain separate.

Run the following selection from the repository root.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MPLBACKEND=Agg
python -m pytest --receptor=llm \
  tests/physical/test_partner_fluctuations.py \
  tests/physical/test_contact_changes.py \
  tests/physical/test_partner_representations.py \
  tests/physical/test_partner_effects.py \
  tests/physical/test_family_dynamics.py \
  tests/smoke/test_argument_contracts.py \
  tests/physical/test_partner_response.py \
  tests/physical/test_prs_robustness.py \
  tests/physical/test_network_analysis.py::test_subsystem_response_preserves_order_coordinates_and_prepared_spring_weights \
  tests/physical/test_network_analysis.py::test_mobile_partner_separates_gnm_centering_from_internal_response \
  tests/physical/test_network_analysis.py::test_real_ackredit_reuses_bibliography_in_each_response \
  tests/physical/test_network_analysis.py::test_complete_truncated_relaxed_and_mass_weighted_chain \
  tests/physical/test_network_analysis.py::test_sparse_anm_relaxes_a_singular_181l_environment_against_pseudoinverse \
  tests/physical/test_contact_weights.py \
  tests/physical/test_atomic_contacts.py \
  tests/physical/test_footprint_spring.py \
  tests/physical/test_network_invariants.py \
  tests/physical/test_degenerate_networks.py \
  tests/physical/test_sampled_access.py \
  tests/physical/test_sparse_modes.py \
  tests/test_unit_policy.py \
  tests/test_import.py \
  tests/documentation \
  tests/physical/test_torsional_modes.py \
  tests/physical/test_empirical_dynamics.py \
  tests/physical/test_directional_response.py
```

## Local contact changes on 28 December 2026

The [contact comparison](../../docs/contents/user/models/analysis_workflows.md#compare-contact-changes-and-local-perturbations)
and [implementation](../../elastnetmt/contact_changes.py) cover the
[planned contact controls](../integrated_research_plan.md#local-changes-and-substitutions).
The [executable 1VII recipe](../../docs/contents/user/cookbook/contact_changes.ipynb)
asks which part of a pair fluctuation change can be reproduced by
removing contacts or by decreasing the weights of surviving springs
on the original backbone. This is a fixed-geometry software control.
Use separate data to assess experimental mutation effects.

### Input and comparison

Use the [1VII structure](https://doi.org/10.2210/pdb1VII/pdb) of the
villin headpiece from [McKnight et al.](https://doi.org/10.1038/nsb0397-180).
The local MolSysMT resource `data/pdb/1vii.pdb` has SHA-256
`ebecd3d6c0dd9c8b34bcbea9b57c73e4f73986cc674150f0aaa0687db66e77ef`.
Extract the amino-acid heavy atoms of chain A in structure 0. Use
`msm.build.mutate` to prepare F47G with the atom map and preservation
of occupancy and B factors. The report gave seven removed atoms,
zero generated atoms and no unassessed items. The 36 Cα atoms at
residues 41–76 retained their positions to 10⁻¹⁰ nm. Remap their
original atom IDs from the preparation report.

Build two nonperiodic GNMs for each row with all positive modes. The
binary and count models use `AtomicContactSpring` with a 4.5 Å cutoff
on the heavy atoms and an unrestricted Cα candidate set. Keep each
weight scale separate. The count law adapts [Erman (2022)](https://doi.org/10.1088/1478-3975/ac50ba).
The pair metric is mean-square relative displacement in inverse
model spring units.

| Spring law | Reference edges | Lost | Weakened | Unchanged | Total weight removed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cα, unit at 8 Å | 143 | 0 | 0 | 143 | 0 |
| Atomic, binary | 138 | 4 | 0 | 134 | 4 |
| Atomic, counts | 138 | 4 | 7 | 127 | 92 |

No edges were gained, strengthened or unmapped. All changed springs
touch residue 47. Its lost neighbours are 53, 54, 55 and 58. Surviving
edges to 42, 43, 44, 46, 48, 51 and 52 lose weight. The Cα model
preserved its entire relative fluctuation matrix to 10⁻¹².

### Fixed-geometry replay

Use the count model and the terminal pair 41–76, outside the edited
contacts. The reference R is 0.11473207 and the prepared variant R
is 0.11851627. Each edit starts from the same reference model.

| Applied edits | Weight removed | Change in R(41,76) |
| --- | ---: | ---: |
| Losses only | 48 | +0.00112480 |
| Weaker surviving springs only | 44 | +0.00186576 |
| Both | 92 | +0.00378420 |

The full replay exactly reproduced the measured matrix from the prepared
variant in this run (test tolerance 10⁻¹¹). The combined change exceeds
the sum of the two individual changes by 0.00079363.
For the count model the spring edits add exactly while the covariance
depends on the inverse over positive modes. The difference between
the joint and summed responses is a property of the model. This
calculation provides no independent stability or affinity measurement.

### Local perturbation checks

Run the notebook from the first cell. It exercises the native MolSysMT
mutation report, two independently prepared models per law, fixed
perturbations, a plot and the portable archive. Source was the local
development tree based on ElastNetMT `ef376ef07f`, MolSysMT
`950998d1e4` (reported `0.23.0+1045.gbe9aadc06`), Ackredit
`a95a95beec` (reported `0.12.2+6.g7b4814d`) and NumPy 2.5.5.
An enclosing Ackredit capture registered the MolSysMT amino-acid
catalogue and software, GNM and the contact-count reference. A fresh
reader opened both the prepared and fixed comparisons with mode solving
disabled. It recovered 138 original edges, 11 changes, both matrices
and three comparison references with no new uses.

The [focused tests](../../tests/physical/test_contact_changes.py)
include a four-node path closed with a spring beyond the original
cutoff, independent SVD pseudoinverses of GNM and ANM operators, a
zero net change with nonzero response, ordered reporters with missing
atoms, a geometry-only change, sparse and dense mode windows, rejected
edits and damaged archives. Reader checks include the correspondence
of the reporter axes with both original graphs. Missing or unavailable
optional attribution leaves the numerical result intact.

**357 tests passed in 52.71 s** including the 44 contact-change cases.
Use the [effective stiffness test selection](#effective-stiffness-on-28-december-2026)
below with `tests/physical/test_contact_changes.py` in the same invocation.
A node present only in the variant changed a measured pair variance
without any change among mapped edges. The structure-selection test
added a spring at structure index 1 on nonconsecutive original atom IDs.

The first strict documentation build flagged two unresolved type
references. After spelling out the accepted node inputs, a fresh run
with `-E -n -W --keep-going` and `-D nb_execution_mode=force` passed in
126.19 s. It executed all 19 notebooks, including 12 cookbook recipes.
The 1VII outputs, figure, links and public API entries were checked in
the rendered HTML. This evidence covers selected source tests and
local documentation. Full-suite and package checks remain separate.

## Effective stiffness on 28 December 2026

The [public comparison](../../docs/contents/user/models/analysis_workflows.md#match-effective-stiffness-after-relaxation)
now implements the [matching rule](2026-12-27-ligand-resolution.md#matching-rules)
on one prepared GNM or central-spring ANM. This check used the same
local revision and provider versions as the [nominal comparison](#partner-representations-on-28-december-2026).
The [1ATP notebook](../../docs/contents/user/cookbook/partner_representations.ipynb)
keeps the same 336 receptor Cα nodes and 33 ATP and manganese nodes.
Static reduction follows [Woodcock et al.](https://doi.org/10.1063/1.3013558).
Ackredit records this source for the reduction. The half-trace matching
rule and the search bound are choices of the ElastNetMT benchmark.

Reduce to the entire receptor in every graph. In the detailed complex
the 157 peptide nodes and the 33 background nodes relax together. After
deletion only those 33 nodes relax. Set T to half the trace of the change
from this deletion operator. This gives T = 191.696121929876 in model
spring units. Use the mobile graphs to measure the row-normalized PRS
changes at the same 336 receivers with 335 sources each.

| Representation | Direct weight | Footprint addition | Mean absolute difference from detailed PRS change |
| --- | ---: | ---: | ---: |
| Detailed | 413 | 0 | 0 |
| Cα, prepared | 38 | 0 | 0.003248 |
| Cα, equal direct weight | 413 | 0 | 0.002386 |
| Cα, equal T | 536.134394 | 0 | 0.002404 |
| Footprint, direct weight transferred | 0 | 413 | 0.003827 |
| Footprint, equal T | 0 | 191.696122 | 0.004042 |

The multiplier on 38 direct contacts is 14.108799855 for equal T and
10.868421053 for equal direct weight. The footprint uses the same 120
receptor edges. Both fits to T passed the independent full reduction with
absolute error below 3 × 10⁻¹¹. In this preparation, matching direct
weight gave slightly smaller discrepancies on the chosen response.
There is no experimental endpoint or held-out prediction here. Both
targets use the detailed partner. Changing the receptor selection or
the other mobile components changes the question being asked.

### Comparison with the original two-component calculation

Use the same 1ATP input and remove ATP and manganese before preparing
the models. Retain receptor Cα nodes and peptide heavy atoms with unit
springs and no periodic images. The detailed and Cα complexes have 493
and 356 nodes. On the receptor-only model compute the baseline operator.
Subtract it from the reduced detailed operator before taking the half-trace.
Supply that target and the unscaled Cα complex operator to the original
[`interface_scale`](../../devtools/ligand_resolution.py) with 336 receptor
nodes first. Compare its factor with the new public result.

| Model | Cutoff | Components per node | Detailed T | Common factor |
| --- | ---: | ---: | ---: | ---: |
| GNM | 8 Å | 1 | 189.129239981530 | 14.078984734922 |
| ANM | 12 Å | 3 | 1015.963970757638 | 10.113012606766 |

Both factors agreed to all printed digits. All four measured increments
agreed with their targets to better than 10⁻¹⁰. The two checks together
used 150.12 s and 428932 KiB peak RSS on one numerical thread. These
checks reuse the original search only for validation. The public
[implementation](../../elastnetmt/_private/partner_stiffness.py) handles
interleaved atoms and mobile background nodes independently.

To repeat this check, start from the first code cell of the 1ATP
notebook and run the following from the repository root. Use the thread
limits in the [test command](#partner-representations-on-28-december-2026)
below.

```python
from devtools.ligand_resolution import interface_scale

r = f'({receptor}) and atom_name=="CA"'
p = f'({peptide}) and atom_type!="H"'
for factory, dim, cutoff in [(enm.GaussianNetworkModel, 1, "8 angstrom"),
                             (enm.AnisotropicNetworkModel, 3, "12 angstrom")]:
    opts = dict(cutoff=cutoff, pbc=False)
    with enm.attribution():
        base = factory(system, selection=r, **opts)
        full = factory(system, selection=f"({r}) or ({p})", **opts)
        ca = factory(system, selection=f'({r}) or (({peptide}) and atom_name=="CA")', **opts)
        n = base.n_nodes
        for graph in (full, ca):
            np.testing.assert_array_equal(graph.atom_indices[:n], base.atom_indices)
        h = full.reduce(np.arange(n)).get_force_constant_matrix()
        t = np.trace(h - base.get_force_constant_matrix()) / 2
        factor = interface_scale(ca.get_force_constant_matrix(), n, t, components=dim)
        result = enm.compare_partner_representations(
            full, receptor, peptide, reduced_partner='atom_name=="CA"',
            footprint="interface", match_effective_stiffness=True,
        )
    rows = {row["representation"]: row for row in result.rows()}
    np.testing.assert_allclose(rows["reduced"]["interface_scale"], factor, atol=1e-8, rtol=0)
    for name in result.responses:
        np.testing.assert_allclose(result.effective_stiffness[name], t, atol=1e-8, rtol=0)
```

### Verification

The [regressions](../../tests/physical/test_partner_representations.py)
use series springs with known answers, independently assembled weighted
operators with SVD elimination, interleaved atom axes, mobile background
nodes and an intentionally incorrect multiplier. A target above the
scale limit of 64, a single attachment with zero increment and an
indirect-only contact are rejected. The fit is unchanged by PRS axes,
normalization or mode count. Archives retain the fitted weights,
measured stiffness and original citations. The tests also check the
unmodified prepared and nominal options.

**313 tests passed in 51.45 s** with the command in the [nominal
comparison](#partner-representations-on-28-december-2026) below and
these two additional selectors in the same pytest invocation.

```text
tests/physical/test_network_analysis.py::test_complete_truncated_relaxed_and_mass_weighted_chain
tests/physical/test_network_analysis.py::test_sparse_anm_relaxes_a_singular_181l_environment_against_pseudoinverse
```

The strict local HTML build with forced execution passed in 116.52 s.
All 18 notebooks ran, including 11 cookbook recipes. The rendered
1ATP outputs, plot, links and API signature were checked. A separate
process reloaded the 1ATP archive with mode solving, reduction and
the linear solve disabled. It recovered the measurements and five
references with zero new Ackredit uses. This evidence covers selected
source tests and local documentation. The full suite, package and
delivery checks remain separate.

## Partner representations on 28 December 2026

The [public workflow](../../docs/contents/user/models/analysis_workflows.md#compare-partner-representations)
ran on the local tree based on ElastNetMT `ef376ef07f` with NumPy 2.5.5,
MolSysMT `950998d1e4` and Ackredit `a95a95beec`. The editable providers
reported `0.23.0+1045.gbe9aadc06` and `0.12.2+6.g7b4814d` respectively.
The footprint credit identifies the reference implementation in AlloMT
`e0b9c75:examples/_partner_mechanics.py`. Its SHA-256 matched the
stored identifier. AlloMT is not a runtime dependency.

The [1ATP recipe](../../docs/contents/user/cookbook/partner_representations.ipynb)
compares a peptide represented by 157 heavy atoms or 20 Cα nodes, and
reinforcement within the detailed receptor site. Use the bundled complex,
a nonperiodic GNM at 8 Å, all positive modes and row-normalized PRS.
The shared deletion retains 336 receptor Cα nodes and 33 ATP and manganese
nodes. All 335 non-self sources contributed to each receiver. Differences
below are mean absolute deviations in the dimensionless per-receiver
change from the detailed model. They measure agreement on this pose.

| Representation | Mobile partner nodes | Direct receptor sites | Interface edges | Total interface weight | Mean absolute difference |
| --- | ---: | ---: | ---: | ---: | ---: |
| Detailed peptide | 157 | 49 | 413 | 413 | 0 |
| Cα, prepared | 20 | 18 | 38 | 38 | 0.003248 |
| Cα, matched | 20 | 18 | 38 | 413 | 0.002386 |
| Local reinforcement | 0 | 0 | 0 | 0 | 0.003827 |

The match multiplies just the 38 surviving receptor–partner springs
by 413/38. The footprint distributes 413 additional weight units among
120 existing receptor edges. Matching the nominal sum does not ensure
equal coverage or equal stiffness after the partner relaxes. The comparison
has no independent experimental endpoint.

The [regressions](../../tests/physical/test_partner_representations.py)
use independently assembled weighted GNM and ANM operators and their
pseudoinverses, noncontiguous atom maps, a single control solve, mixed
dense and sparse solvers, absent optional credit, real Ackredit captures
and damaged archives. In the small archive fixture, deleting the partner
at 7 Å disconnected a background atom. This remains a rejection test.
The successful round trip uses 8 Å. A separate process reopened the
1ATP result with the solver disabled. All four references survived
and Ackredit registered no new uses.

The selection below passed **295 tests in 41.36 s** including 37 cases
for the representation API. The [strict local documentation build](../../docs/README.md)
with `-E -n -W --keep-going` and `-D nb_execution_mode=force` passed in
99.58 s. All 18 notebooks ran, including 11 cookbook recipes. The
rendered figure, outputs, links and API entries were verified locally.
This selection covers source development. Full-suite, package and public
delivery checks remain separate.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MPLBACKEND=Agg
python -m pytest --receptor=llm \
  tests/physical/test_partner_representations.py \
  tests/physical/test_partner_effects.py tests/physical/test_family_dynamics.py \
  tests/smoke/test_argument_contracts.py tests/physical/test_partner_response.py \
  tests/physical/test_prs_robustness.py \
  tests/physical/test_network_analysis.py::test_subsystem_response_preserves_order_coordinates_and_prepared_spring_weights \
  tests/physical/test_network_analysis.py::test_mobile_partner_separates_gnm_centering_from_internal_response \
  tests/physical/test_network_analysis.py::test_real_ackredit_reuses_bibliography_in_each_response \
  tests/physical/test_contact_weights.py tests/physical/test_atomic_contacts.py \
  tests/physical/test_footprint_spring.py tests/physical/test_network_invariants.py \
  tests/physical/test_degenerate_networks.py tests/physical/test_sampled_access.py \
  tests/physical/test_sparse_modes.py tests/test_unit_policy.py tests/test_import.py \
  tests/documentation
```

## Partner effects on 28 December 2026

The [four-condition workflow](../../docs/contents/user/models/analysis_workflows.md#compare-partner-effects-across-receptor-variants)
used the same development checkout and editable providers as the
[single-partner comparison](#partner-response-on-28-december-2026).
The [tests](../../tests/physical/test_partner_effects.py) include an independent
solution from four weighted graph Laplacians, rectangular and permuted
axes, a relabelled residue on a fixed graph, a deletion, partial
observations and checks on incompatible protocols and damaged files.
An identity control with a different missing row on each side produces
different marginal means and an exactly zero paired change.

The [1TCD notebook](../../docs/contents/user/cookbook/partner_effects.ipynb)
uses a 10 Å nonperiodic Cα GNM, all positive modes and row-normalized
PRS. Each copy is the receptor once. The reference B has 249 observed
sites, A has 248. Matching by unique deposited residue numbers and
checking residue names leaves B Ser3 unmatched. A separate unique
MolSysMT sequence alignment with Biopython 1.88 reproduced all 248 pairs.
For that check, pass the original group indices for A as the query
and B as the reference to `msm.topology.get_sequence_alignment` with
`alignment_index=None` and `return_report=True`. Join non-gap columns
back to their Cα atom indices. The notebook itself needs no alignment
engine.

Each of the 248 matched receivers had 247 contributing sources. Subtracting
separately averaged responses changed the estimate by up to 4.45386 × 10⁻⁵
in dimensionless response units. Exchanging the two roles reversed the
sign at every matched receiver within 10⁻¹². This is a coverage control
on two copies in the same structure. It does not measure a mutation or
an affinity change.

A separate process opened the comparison NPZ with the mode solver
disabled. The 249 × 249 contrast matched byte for byte. The archive
retained the PRS criterion for this operation and the GNM, PRS and
MolSysMT credits of each input. A fresh Ackredit capture recorded no
new uses. Tests also cover an absent or failing provider.

The selection below passed **258 tests in 41.92 s**, including 34 cases
for the new operation. The [strict documentation build](../../docs/README.md)
executed 17 notebooks including ten cookbook recipes. The generated
HTML contained the example outputs and links to both partner APIs.
These are local source checks. Full-suite and package validation
remain separate.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MPLBACKEND=Agg
python -m pytest --receptor=llm \
  tests/physical/test_partner_effects.py tests/physical/test_family_dynamics.py \
  tests/smoke/test_argument_contracts.py tests/physical/test_partner_response.py \
  tests/physical/test_prs_robustness.py \
  tests/physical/test_network_analysis.py::test_subsystem_response_preserves_order_coordinates_and_prepared_spring_weights \
  tests/physical/test_network_analysis.py::test_mobile_partner_separates_gnm_centering_from_internal_response \
  tests/physical/test_network_analysis.py::test_real_ackredit_reuses_bibliography_in_each_response \
  tests/physical/test_contact_weights.py tests/physical/test_atomic_contacts.py \
  tests/physical/test_footprint_spring.py tests/physical/test_network_invariants.py \
  tests/physical/test_degenerate_networks.py tests/physical/test_sampled_access.py \
  tests/physical/test_sparse_modes.py tests/test_unit_policy.py tests/test_import.py \
  tests/documentation
```

## Partner response on 28 December 2026

The [public workflow](../../docs/contents/user/models/analysis_workflows.md#remove-one-partner-at-fixed-geometry)
measures the signed change in receptor PRS on adding one mobile partner
at fixed coordinates. The local development tree was based on ElastNetMT
`ef376ef07f` with MolSysMT `942c8483cf`, Ackredit `a95a95beec` and NumPy
2.5.5. The editable providers reported versions `0.23.0+1045.gbe9aadc06`
and `0.12.2+6.g7b4814d`, respectively. The recorded MolSysMT software
credit uses its reported version.

The [focused controls](../../tests/physical/test_partner_response.py)
passed 31 cases. They include an analytical three-node GNM, independent
weighted Laplacians, input permutations, retained mobile components,
dense and sparse GNM and ANM windows, a missing row in either response,
invalid archives and Ackredit capture. With Ackredit detection disabled,
the ANM archive retained the atomic contact spring parameters and method
references. A single terminal attachment can change an absolute PRS
value while leaving the internal relative fluctuation unchanged.

- The [1ATP recipe](../../docs/contents/user/cookbook/partner_response.ipynb)
  used a GNM with 336 receptor Cα nodes, 20 peptide Cα nodes and 33
  retained ATP and manganese nodes. For each of the 336 receivers, 335
  sources contributed to the mean change. At 8 and 10 Å, 326 receivers
  had the same nonzero sign using row normalization and all positive
  modes. These two settings measure cutoff sensitivity under the chosen
  representation. An independent free structure and a binding or activity
  measurement would answer different questions.
- For the bundled 1TCD Cα GNM, use a 10 Å cutoff, `pbc=False`, receptor
  chain A, partner chain B and ten positive modes. With no other nodes
  retained, the 248 × 248 matrices agreed with the full and isolated
  results of `model.compare_subsystem_response('chain_id=="A"', n_modes=10)`
  to maximum absolute errors of 5.18 × 10⁻¹³ and 3.25 × 10⁻¹² or less.
  A second process reopened the NPZ with `solve_modes` disabled. The
  signed matrix matched byte for byte, with 247 sources per receiver.
  The GNM, PRS and MolSysMT credits were preserved. A fresh Ackredit
  capture recorded zero uses on read.

The following selection passed **203 tests in 38.69 s**, including the
31 focused cases. The [documentation build](../../docs/README.md) with
`-E -n -W --keep-going` and `-D nb_execution_mode=force` passed in 84.40 s
after correcting six API cross-references. All 16 notebooks ran, including
nine cookbook recipes. The rendered partner recipe, its links and the
public API entries were checked locally. Full-suite, package and public
delivery checks have separate records.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MPLBACKEND=Agg
python -m pytest --receptor=llm \
  tests/physical/test_partner_response.py tests/physical/test_prs_robustness.py \
  tests/physical/test_network_analysis.py::test_subsystem_response_preserves_order_coordinates_and_prepared_spring_weights \
  tests/physical/test_network_analysis.py::test_mobile_partner_separates_gnm_centering_from_internal_response \
  tests/physical/test_network_analysis.py::test_real_ackredit_reuses_bibliography_in_each_response \
  tests/physical/test_contact_weights.py tests/physical/test_atomic_contacts.py \
  tests/physical/test_footprint_spring.py tests/physical/test_network_invariants.py \
  tests/physical/test_degenerate_networks.py tests/physical/test_sampled_access.py \
  tests/physical/test_sparse_modes.py tests/test_unit_policy.py tests/test_import.py tests/documentation
```

## MBP controls on 26 December 2026

The [3PGF study](2026-12-26-mbp.md) links [the result](2026-12-26-mbp.json)
to the [P2 question](../integrated_research_plan.md#first-joint-demonstration).
The working tree used ElastNetMT `ef376ef`, MolSysMT `942c8483cf`,
Ackredit `a95a95beec` and TopoMT `3da1388381`. The JSON records provider
versions and separate Ackredit captures for mechanics and geometry.
Use a release-optimized native extension. The development build timed out
after 120 s in the first full-complex reduction. The optimized test build
used the locked Rust sources, one build job and link-time optimization off.

Run the [generator](../../devtools/mbp_partner.py) from the repository
root with an original [3PGF.cif](https://files.rcsb.org/download/3PGF.cif).
The generator checks its SHA-256. Use new output directories. Run the
[measurement](../../devtools/mbp_observations.py) in another process.
It checks the manifest hashes and maps, reopens the four NPZ files,
and optionally writes and reopens eight relaxed H5MSM structures. The
offline check uses the saved JSON and reruns neither DFND nor relaxation.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python -m devtools.mbp_partner /path/to/3PGF.cif mbp-ensembles
python -m devtools.mbp_observations --measure /path/to/3PGF.cif mbp-ensembles --save-relaxed mbp-relaxed > mbp.json
python -m devtools.mbp_observations --check devguide/validation/2026-12-26-mbp.json
python -m pytest --receptor=llm tests/physical/test_mode_sampling.py devtools/tests/test_mbp_partner.py
```

The second run took 43 s for mechanics and sampling, then 170 s for the
geometry checks including the two uncut reference views. It reproduced
the first run's mechanics, contact changes, surface areas, overlap counts
and local site summaries. The saved JSON contains the measurements. Use
the commands above to regenerate the coordinate files.

The focused selection passed 130 tests in 42.59 s with the optimized
extension. The first broader run with the debug extension exceeded the
110 s limit before completing. No full-suite or release claim follows
from this selection.

```bash
python -m pytest --receptor=llm tests/physical/test_mode_sampling.py \
  tests/physical/test_representative_convergence.py \
  tests/physical/test_prody_followup.py::test_density_prefers_matching_structure_and_records_proposal_filter \
  tests/physical/test_sampled_access.py tests/documentation/test_public_examples.py \
  devtools/tests/test_p1_calibration.py devtools/tests/test_mbp_partner.py \
  tests/physical/test_atomic_contacts.py
```

## MBP footprint controls on 26 December 2026

The [design and results](2026-12-26-footprint.md) and the
[machine-readable record](2026-12-26-footprint.json) extend the
[four-condition study](#mbp-controls-on-26-december-2026). Use the same
source CIF, numerical thread limits and optimized native build. The local
development tree was based on `ef376ef` with MolSysMT `942c8483cf`
and Ackredit `a95a95beec`. The [generator](../../devtools/mbp_footprint.py)
checks the previous source hash and atomic contacts. Its Ackredit capture
credits the AlloMT reference comparison by file SHA-256. The generator
has no runtime dependency on AlloMT or TopoMT.

```bash
python -m devtools.mbp_footprint --measure /path/to/3PGF.cif > footprint.json
python -m devtools.mbp_footprint --check devguide/validation/2026-12-26-footprint.json
python -m pytest --receptor=llm tests/physical/test_footprint_spring.py devtools/tests/test_mbp_footprint.py devtools/tests/test_mbp_partner.py
```

The second calculation took 146 s and reproduced the first run's fields
exactly, including the matched locations, effects and mode decomposition.
It added a check on projected stiffness. The offline check uses the
previous MBP JSON and the new record. It repeats the ranking of eligible
regions and checks both weight conventions, the slope bounds, monotonicity
and the 12 Å proposal spans. Regenerate from the CIF to repeat the search
over all candidate sets and the matrix calculations.

The expanded regression selection passed 299 tests in 78.23 s on the
optimized extension. Repeat the 130-test selection above with these
additional modules in the same invocation.

```text
devtools/tests/test_mbp_footprint.py
tests/physical/test_footprint_spring.py
tests/physical/test_network_analysis.py
tests/physical/test_network_invariants.py
tests/physical/test_degenerate_networks.py
```

The [user example](../../docs/contents/user/models/analysis_workflows.md#compare-reinforcement-at-different-sites)
also passed separately with the bundled 1TCD structure.

## MBP geometry controls on 26 December 2026

The [three-structure comparison](2026-12-26-mbp-geometry.md) uses the
[previous study](#mbp-footprint-controls-on-26-december-2026) for the
location controls, reference loads and prior results. The
[generator](../../devtools/mbp_geometry.py) reads the original
[1OMP.pdb](https://files.rcsb.org/download/1OMP.pdb),
[1ANF.pdb](https://files.rcsb.org/download/1ANF.pdb) and
[3PGF.cif](https://files.rcsb.org/download/3PGF.cif) in that order.
The first two have the hashes recorded in the
[AlloMT calibration](https://git.uibcdf.org/MolI/allomt/issues/44).
Use the 3PGF mmCIF from the initial MBP study. The
[record](2026-12-26-mbp-geometry.json) includes source hashes, zero-based
atom maps, residue numbers, both sets of anchors, the complete set of
transferred controls, signed contrasts and Ackredit evidence.

Use one numerical thread per library as in the first MBP study. The
three-input run uses the vectorized ANM for the full assemblies. Only
the small mobile sugar block requires a relaxed reduction. The offline
check reads the three MBP records and verifies their linkage, node and
site choices, variance bounds, original 3PGF responses and contrasts.
Recreate the networks from the molecular inputs to verify the spectra.

```bash
python -m devtools.mbp_geometry --measure /path/to/1OMP.pdb /path/to/1ANF.pdb /path/to/3PGF.cif > geometry.json
python -m devtools.mbp_geometry --check devguide/validation/2026-12-26-mbp-geometry.json
python -m devtools.mbp_contacts --measure /path/to/1OMP.pdb /path/to/1ANF.pdb /path/to/3PGF.cif > contacts.json
python -m devtools.mbp_contacts --check devguide/validation/2026-12-26-mbp-contacts.json
python -m pytest --receptor=llm devtools/tests/test_mbp_geometry.py devtools/tests/test_mbp_footprint.py devtools/tests/test_mbp_partner.py tests/physical/test_footprint_spring.py tests/physical/test_atomic_contacts.py
```

The working tree was based on `ef376ef` with MolSysMT `942c8483cf` and
Ackredit `a95a95beec`. The first run finished its calculations but failed
to serialize NumPy scalar positions. After conversion to Python integers,
the full comparison took 171.39 s with a peak child RSS of 691,696 KiB.
The [additional contact diagnostic](../../devtools/mbp_contacts.py)
read the saved geometry comparison and reconstructed 40 receptor networks
in 46.91 s. The [contact record](2026-12-26-mbp-contacts.json) stores the
hash of the geometry comparison. Use the checked-in inputs for each
offline replay. The focused selection passed 76 tests in 5.89 s.

An independent numerical check assembled each explicit ANM matrix H,
stacked the three translations and three rotations as columns of Q and
solved the constrained system with blocks [H, Q] and [Qᵀ, 0]. The two
right-hand sides applied the recorded centre loads, with zero force on
partners and zero rigid constraints. The largest absolute discrepancy
in the 64 projections against the spectral results was 1.44 × 10⁻¹⁵.
This covers both axes and all explicit structures including the carbon
model. The footprint and contact intersection comparisons have separate
graph and weight checks.

## MBP spring laws on 26 December 2026

The [sensitivity study](2026-12-26-mbp-laws.md) uses the same original
molecular inputs as the [geometry controls](#mbp-geometry-controls-on-26-december-2026).
Use one numerical thread per library and the optimized native extension
as in the [first comparison](#mbp-controls-on-26-december-2026). The
[eleven-law calculation](../../devtools/mbp_laws.py) reads the pinned
geometry record. The [range experiment](../../devtools/mbp_range.py)
reads the [spring record](2026-12-26-mbp-laws.json) and only needs
1OMP and 1ANF as molecular inputs. The [range record](2026-12-26-mbp-range.json)
links to the spring record by SHA-256. Use separate files for new runs.

```bash
python -m devtools.mbp_laws --measure /path/to/1OMP.pdb /path/to/1ANF.pdb /path/to/3PGF.cif > laws.json
python -m devtools.mbp_laws --check devguide/validation/2026-12-26-mbp-laws.json
python -m devtools.mbp_range --measure /path/to/1OMP.pdb /path/to/1ANF.pdb > range.json
python -m devtools.mbp_range --check devguide/validation/2026-12-26-mbp-range.json
python -m pytest --receptor=llm devtools/tests/test_mbp_laws.py devtools/tests/test_mbp_geometry.py tests/physical/test_contact_weights.py tests/physical/test_atomic_contacts.py tests/physical/test_footprint_spring.py
```

Both offline checks read the linked JSON records without molecular
inputs. The first checks the uniform baselines, spectral exclusions,
contact and weight accounting, signed changes and intact-complex
control. The second checks the original kernels, the grid and the
response bounds. Its output gives the spread in percentage points
for each load and distant fraction. Each pair of numbers gives the
geometry spread followed by the maltose spread. Only a new measurement
rebuilds contacts and solves the matrices.

The working tree used ElastNetMT `ef376ef`, MolSysMT `942c8483cf` and
Ackredit `a95a95beec`. An initial comparison with the previous results
mixed scaled and unscaled responses. Repeating with dedicated unscaled
partner controls reproduced the previous baselines and the two new
panels. That run took 191.17 s with a peak child RSS of 602,048 KiB.
Two range runs produced identical JSON in 39.16 and 42.31 s.
The [focused tests](../../devtools/tests/test_mbp_laws.py) include an
independent small-network projection and rejection of inconsistent
records. The command above passed 75 tests in 6.75 s with the development
extension. The wider regression selection passed 353 tests in 87.56 s
with the optimized extension.

## Distant spring weights on 27 December 2026

The [protocol and results](2026-12-27-distant-springs.md) continue the
[range comparison](#mbp-spring-laws-on-26-december-2026). Run the
[generator](../../devtools/distant_springs.py) from the repository root
with the original 1OMP and 1ANF PDB files and the RCSB mmCIF files for
[4AKE](https://files.rcsb.org/download/4AKE.cif) and
[1AKE](https://files.rcsb.org/download/1AKE.cif).
The [input checks](../../devtools/adenylate_kinase.py) require the
recorded hashes, archive and author chain mapping and AP5 alternate
sites. The [record](2026-12-27-distant-springs.json) links the previous
calibration by SHA-256. It includes source indices, length records,
compliance projections, ligand controls and Ackredit references.

The 4AKE file matches the [earlier fixture](../scientific_development_plan.md#validation-and-delivery)
byte for byte. The ProDy 1AKE fixture lacks the ligand and has five
duplicate Arg167 side-chain names. On its matched 214 chain-A Cα atoms
the least RMSD to the original mmCIF is 0.000494 Å and the largest
absolute pair-distance difference is 0.001418 Å. Use the two original
mmCIF files to keep the ligand and receptor in one coordinate system.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python -m devtools.distant_springs --measure /path/to/1OMP.pdb /path/to/1ANF.pdb /path/to/4AKE.cif /path/to/1AKE.cif > distant.json
python -m devtools.distant_springs --check devguide/validation/2026-12-27-distant-springs.json
python -m pytest --receptor=llm devtools/tests/test_distant_springs.py devtools/tests/test_mbp_laws.py devtools/tests/test_mbp_geometry.py
```

The offline check verifies the source linkage, load and atom maps,
spectral exclusions, mobile ligand controls, original MBP responses
and distant bridge fractions. The two gaps per control correspond to
geometry and ligand effects, respectively, in percentage points.
Use `--measure` to rebuild the pair weights and repeat the projections.

With the working tree based on `ef376ef`, MolSysMT `942c8483cf` and
Ackredit `a95a95beec`, generation took 165.61 s with a peak child RSS
of 397,672 KiB. The CLI repeated the calculation with the variation
diagnostic in 170.72 s at 391,300 KiB. All previously recorded fields
matched exactly. Both runs used the development extension. The focused
selection above passed 56 tests in 4.22 s. The wider selection passed
203 tests in 17.01 s, including spring laws, network invariants,
degenerate networks and session unit policy.

## Interdomain weight transfers on 27 December 2026

The [signed comparison](2026-12-27-bridge-weight.md) starts from the joint
controls in the [distance study](#distant-spring-weights-on-27-december-2026).
Run the [program](../../devtools/bridge_weight.py) with the same original
four inputs and thread limits. The [transfer record](2026-12-27-bridge-weight.json)
links to the source record by SHA-256. Its indices into the interval
lengths refer to that record's sealed quantity. Each design includes
the target, initial bridge fraction and bounds in distant weight units.
The original receptor half-trace, atom maps and load definitions remain
in the linked record.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python -m devtools.bridge_weight --limits
python -m devtools.bridge_weight --measure /path/to/1OMP.pdb /path/to/1ANF.pdb /path/to/4AKE.cif /path/to/1AKE.cif > transfers.json
python -m devtools.bridge_weight --check devguide/validation/2026-12-27-bridge-weight.json
python -m pytest --receptor=llm devtools/tests/test_bridge_weight.py devtools/tests/test_distant_springs.py devtools/tests/test_mbp_laws.py
```

Use `--limits` to inspect transfer capacities before building the
networks. Use `--check` to verify both signs, coverage, moved weight,
zero references, convexity and agreement with the intact complexes.
Both commands run offline from the saved records. The summary gives
half differences for the main bridge transfer. A, B and C give
percentages and the last two fields give percentage points. Only
`--measure` rechecks the original group totals for every moved pair
and computes the new spectra. The runs use one numerical thread,
with the development extension and the same source revisions as the
distance study.

The first run took 152.08 s with a peak child RSS of 392,088 KiB.
Adding the relative transfer and repeating the entire calculation
with the CLI took 207.25 s with a peak of 397,524 KiB. All previously
measured values and credits were identical. The command above passed
56 tests in 4.76 s. A wider selection including network invariants,
degenerate systems, unit policy, partner models and the distance
controls passed 221 tests in 20.02 s. The selections overlap.

## Free-protein amide order on 27 December 2026

[NH-R3 results](2026-12-27-amide-free.md) follow the
[fixed protocol](2026-12-27-amide-free-protocol.md) and use the
[NH-R1 calibration](2026-12-27-amide-order-predictions.json). The
[pre-observation manifest](2026-12-27-amide-free-freeze.sha256) binds
the first prediction to the rules and inputs. Keep the
[completed record](2026-12-27-amide-free.sha256) separate. The
[prediction file](2026-12-27-amide-free-predictions.json) contains the
maps, scales, angular amplitudes, degrees and orders for each structure.
The [evaluation](2026-12-27-amide-free-results.json) contains the original
order rows, masks, per-structure scores, protein means, omissions,
secondary controls and a separate evaluation capture. The
[CSV](2026-12-27-amide-free.csv) gives per-site means over structures
and ranges at both cutoffs. The main score averages errors and correlations
after scoring each structure.

### Offline NH-R3 replay

Run from the checkout root. The [scorer](../../devtools/amide_free_score.py)
checks the freeze before accessing observations and then recomputes the
scores. The [audit](../../devtools/amide_free_audit.py) cross-checks
per-structure errors and ranks and replays the additional checks for
[zero values and ties](2026-12-27-amide-free-audit.json). The
[figure](2026-12-27-amide-free.svg) also uses the saved
[spectral check](2026-12-27-amide-free-spectra.json).

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MALLOC_ARENA_MAX=2
base=devguide/validation/2026-12-27-amide-free
sha256sum -c --quiet "$base-freeze.sha256"
sha256sum -c --quiet "$base.sha256"
python -m devtools.amide_free_score
python -m devtools.amide_free_score --table > sites.csv
python -m devtools.amide_free_score --bibliography > sources.bib
python -m devtools.amide_free_audit > endpoints.json
python -m devtools.amide_free_figure plot.svg
cmp sites.csv "$base.csv"
cmp sources.bib "$base.bib"
cmp endpoints.json "$base-audit.json"
cmp plot.svg "$base.svg"
python -m pytest --receptor=llm devtools/tests/test_amide_free.py devtools/tests/test_amide_structures.py devtools/tests/test_amide_order.py devtools/tests/test_amide_repeatability.py devtools/tests/test_reference_geometry.py tests/physical/test_molecular_reuse.py tests/physical/test_atomic_contacts.py tests/test_unit_policy.py
```

### Rebuild from coordinates and deposits

The [input record](../../devtools/amide_free_inputs.json) contains the
six PDB and BMRB accessions, exact sequences, segment boundaries, source
digests, experimental conditions, and publication metadata. Use uppercase
PDB accessions as file stems in a coordinate-only directory, for example
[2JUO.cif](https://files.rcsb.org/download/2JUO.cif). Put the original
NMR-STAR files in a separate directory as
[bmr15451.str](https://bmrb.io/ftp/pub/bmrb/entry_directories/bmr15451/bmr15451_3.str)
and analogous names. Use `Entity.csv`, `Order_parameter_list.csv`,
`Sample_condition_variable.csv`, `Related_entries.csv` and `Order_param.csv`
from the [BMRB NMR-STAR 3.1 export](https://bmrb.io/ftp/pub/bmrb/relational_tables/nmr-star3.1/)
of 16 December 2026. Set `coordinates`, `star` and `tables` to these directories.
Use the same environment and thread settings as above.

```bash
python -m devtools.amide_free "$coordinates" > predicted.json
cmp predicted.json "$base-predictions.json"
python -m devtools.amide_free_score --predictions predicted.json --score "$star" "$tables" > scored.json
cmp scored.json "$base-results.json"
python -m devtools.amide_free_audit --coordinates "$coordinates" > spectral.json
cmp spectral.json "$base-spectra.json"
```

The [predictor](../../devtools/amide_free.py) used the
[MolSysMT preparation](../../devtools/amide_structures.py) for every
structure. Its version is identified by the source digest in the
prediction file. The working tree was based on ElastNetMT `ef376ef`,
MolSysMT `942c8483c` and Ackredit `a95a95b`, with NumPy 2.5.5 and
SciPy 1.18.1. Version strings and floating-point differences can affect
byte comparisons across environments. Keep divergent runs separate
from the original freeze.

Both predictions matched byte for byte in 37.79 and 37.56 s. Both
evaluations matched in 6.26 and 6.11 s. The extended spectral checks
matched in 39.28 and 39.64 s with peak child RSS of 317,600 KiB.
The 69 focused tests
passed in 12.39 s. The [bibliography](2026-12-27-amide-free.bib) combines
21 prediction and 12 evaluation uses into 27 distinct items through
Ackredit. Two [figure exports](../../devtools/amide_free_figure.py)
matched exactly. The [previous compatibility check](#molecular-reuse-on-27-december-2026)
reproduced the original JSON in 57.60 s with the updated preparation.

## Orientation references on 27 December 2026

[NH-R4 results](2026-12-27-amide-orientation.md) and the
[protocol](2026-12-27-amide-orientation-protocol.md) cover the known
NH-R3 panel. The [mode calculation](../../devtools/amide_orientation.py)
first runs signed rigid-body checks, a finite fit comparison and ten
synthetic network controls. The [driver](../../devtools/amide_orientation_study.py)
then reads the frozen predictions and the original coordinates. The
[offline scorer](../../devtools/amide_orientation_score.py) adds the
previously verified experimental masks and the NMR observations.

In the [measurements](2026-12-27-amide-orientation-measurements.json),
`panel` is keyed by PDB accession. Each zero-based structure index gives
two models. The node indices in `fits` address the full receptor Cα axis
starting at zero. The `degree` array includes all nodes. The `variance`
and `first` arrays follow the eligible one-based positions in the
[NH-R3 mapping](2026-12-27-amide-free-predictions.json). The first block
groups stiffnesses within absolute 10⁻¹⁰ plus relative 10⁻⁸ of the lowest
internal value. Full contributions by mode sum over all eligible sites
on the two detailed FCCH structures and both probes on synthetic cases.
The [results](2026-12-27-amide-orientation-results.json) use only measured
sites. Each cutoff has a `detail` section keyed by protein, structure
index and fit with the first block share, anchor count, mean variance,
fixed-scale MAE and bias for all 660 comparisons.

### Offline NH-R4 replay

Run the following from the checkout root in the same scientific environment.
The [bibliography](2026-12-27-amide-orientation.bib) combines 27 measurement
and 12 evaluation uses into 33 distinct Ackredit items. The
[figure](2026-12-27-amide-orientation.svg) uses the synthetic measurements
and freshly computed fixed-scale scores.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MALLOC_ARENA_MAX=2
output=$(mktemp -d)
export MPLCONFIGDIR="$output/mpl"
base=devguide/validation/2026-12-27-amide-orientation
sha256sum -c --quiet devguide/validation/2026-12-27-amide-free{,-freeze}.sha256
sha256sum -c --quiet "$base.sha256"
python -m devtools.amide_orientation_score > "$output/scores.json"
python -m devtools.amide_orientation_score --bibtex > "$output/sources.bib"
python -m devtools.amide_orientation_figure "$output/plot.svg"
cmp "$output/scores.json" "$base-results.json"
cmp "$output/sources.bib" "$base.bib"
cmp "$output/plot.svg" "$base.svg"
python -m pytest --receptor=llm devtools/tests/test_amide_orientation.py devtools/tests/test_amide_free.py devtools/tests/test_amide_structures.py devtools/tests/test_amide_order.py devtools/tests/test_amide_repeatability.py devtools/tests/test_reference_geometry.py tests/physical/test_molecular_reuse.py tests/physical/test_atomic_contacts.py tests/test_unit_policy.py
```

### Repeat the orientation calculations

Use the [six original mmCIF files](../../devtools/amide_free_inputs.json)
and [1UBQ.cif](https://files.rcsb.org/download/1UBQ.cif) in one directory
with uppercase PDB codes. Set `coordinates` to that directory. Keep the
environment and shell variables above. Source digests are checked before
conversion. The [preparation helper](../../devtools/amide_structures.py)
matched `preparation_sha256` in the frozen NH-R3 predictions. Each
numerical run used one thread, a 3 GiB address-space
limit and a 165 s wall limit.

```bash
(ulimit -v 3145728 && ulimit -t 155 && timeout 165s python -m devtools.amide_orientation_study "$coordinates") > "$output/measurements.json"
cmp "$output/measurements.json" "$base-measurements.json"
```

The working tree was based on ElastNetMT `ef376ef07f`, MolSysMT
`942c8483cf` and Ackredit `a95a95beec`, with NumPy 2.5.5 and SciPy
1.18.1. Two full measurement runs matched byte for byte in 40.71
and 40.21 s, with peak child RSS of 326,364 KiB. The offline replay
matched the scores, bibliography and SVG byte for byte. The focused
selection passed 80 tests in 16.48 s. Version changes, numerical
libraries and fonts can affect byte comparisons across machines.

## Deposited amide directions on 27 December 2026

[NH-R5](2026-12-27-amide-direction.md) follows a
[fixed geometric comparison](2026-12-27-amide-direction-protocol.md) on
the same six deposits as NH-R3. The [Cookbook notebook](../../docs/contents/user/cookbook/local_direction.ipynb)
demonstrates two limiting cases without external files. The
[plot script](../../examples/amide_directions.py) only needs Matplotlib
and the [summary CSV](2026-12-27-amide-direction.csv).

### Offline NH-R5 replay

The [archive](2026-12-27-amide-direction.json) contains the synthetic
controls, positions and ordered pairs of original atom indices (N, H).
Positions are one-based, while atom and structure indices start at zero.
Each PyUnitWizard angle record is bound to a protein and a method.
Rows follow target structure indices and columns follow positions.
The [scorer](../../devtools/amide_direction_score.py) reads the records
in degrees. The CSV uses the same unit for errors, percentiles and gains.
Its interior column uses the interior fit. Its internal rows use the
internal subset of scored amides. Ackredit supplied the [17 references](2026-12-27-amide-direction.bib).
Run the following from the root of the checkout.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MALLOC_ARENA_MAX=2
output=$(mktemp -d)
export MPLCONFIGDIR="$output/mpl"
base=devguide/validation/2026-12-27-amide-direction
sha256sum -c --quiet "$base.sha256"
python -m devtools.amide_direction_score
python -m devtools.amide_direction_score --table > "$output/table.csv"
python -m devtools.amide_direction_score --bibtex > "$output/sources.bib"
python examples/amide_directions.py "$output/plot.svg"
cmp "$output/table.csv" "$base.csv"
cmp "$output/sources.bib" "$base.bib"
cmp "$output/plot.svg" "$base.svg"
python -m pytest --receptor=llm devtools/tests/test_amide_direction.py devtools/tests/test_amide_orientation.py devtools/tests/test_amide_free.py devtools/tests/test_amide_structures.py devtools/tests/test_amide_order.py devtools/tests/test_amide_repeatability.py devtools/tests/test_reference_geometry.py tests/physical/test_molecular_reuse.py tests/physical/test_atomic_contacts.py tests/test_unit_policy.py tests/documentation tests/physical/test_sampled_access.py tests/physical/test_footprint_spring.py
```

### Regenerate NH-R5 from coordinates

Set `coordinates` to a directory containing the six original mmCIF files
with uppercase PDB codes specified by the [input list](../../devtools/amide_free_inputs.json).
The [driver](../../devtools/amide_direction.py) checks their hashes and
the frozen NH-R3 site mapping. No new NMR files are needed. Use the same
thread limits and output directory as above.

```bash
(ulimit -v 3145728 && ulimit -t 155 && timeout 165s python -m devtools.amide_direction "$coordinates") > "$output/directions.json"
cmp "$output/directions.json" "$base.json"
```

Two computations gave byte-identical archives in 35.45 and 35.44 s
with peak child RSS of 320,348 KiB. These runs used the working tree
based on ElastNetMT `ef376ef07f`, MolSysMT `942c8483cf`, Ackredit
`a95a95beec` and NumPy 2.5.5. Byte comparisons can vary with the
environment. Keep the [original manifest](2026-12-27-amide-direction.sha256)
with the result.
The focused selection passed 127 tests in 20.96 s. It included the
catalogue, all five amide studies, access, reinforcement and unit checks.

### Cookbook execution on 27 December 2026

The [examples catalogue](../examples.md) links the
[Cookbook](../../docs/contents/user/cookbook/index.md), the longer
scripts and the studies. The [strict Sphinx build](../../docs/README.md)
with forced execution completed in 62.40 s on 39 sources. It executed
the ten notebooks containing cells to run, including all four Cookbook
recipes. The first build exposed six unresolved type references in
the access summary docstring. Marking those types as literal text
resolved them. Sphinx 9.2.0 ran from the development environment
with the local MolSysSuite documentation environment appended to its
Python search path for MyST-NB 1.4.0 and the missing extensions.
This verifies local source documentation only.

## Linearized amide rotations on 27 December 2026

The [NH-R6 protocol](2026-12-27-amide-linear-protocol.md) and
[results](2026-12-27-amide-linear.md) compare the NH-R5 finite rotation
with a normalized estimate from its derivative. The [Cookbook](../../docs/contents/user/cookbook/linear_rotation.ipynb)
demonstrates the distinction between a prescribed rotation and a
Cartesian interpolation. The [examples catalogue](../examples.md)
connects the demonstration to the preceding studies.

### Offline NH-R6 replay

The [archive](2026-12-27-amide-linear.json) binds the NH-R5 input record,
site maps and protocol to PyUnitWizard angle records. Each protein's
`gap` axes are fit × fraction × target × site. The `target` array gives
the linearized estimate's error at fraction 1 on fit × target × site.
Use the [NH-R5 archive](2026-12-27-amide-direction.json) for the exact
positions, atom pairs, target structure indices and fixed and finite
errors. The [scorer](../../devtools/amide_linear_score.py) checks these
axes and the angular triangle inequality. The [table](2026-12-27-amide-linear.csv)
contains degrees for all six proteins, two fits and three site sets.
Its `gap` and `change` fields refer to full displacement.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MALLOC_ARENA_MAX=2
output=$(mktemp -d)
export MPLCONFIGDIR="$output/mpl"
base=devguide/validation/2026-12-27-amide-linear
sha256sum -c --quiet devguide/validation/2026-12-27-amide-direction.sha256 "$base.sha256"
python -m devtools.amide_linear_score
python -m devtools.amide_linear_score --table > "$output/table.csv"
python -m devtools.amide_linear_score --bibtex > "$output/refs.bib"
python examples/amide_linearization.py "$output/plot.svg"
cmp "$output/table.csv" "$base.csv"
cmp "$output/refs.bib" "$base.bib"
cmp "$output/plot.svg" "$base.svg"
python -m pytest --receptor=llm devtools/tests/test_amide_linear.py devtools/tests/test_amide_direction.py devtools/tests/test_amide_orientation.py devtools/tests/test_amide_free.py devtools/tests/test_amide_structures.py devtools/tests/test_amide_order.py devtools/tests/test_amide_repeatability.py devtools/tests/test_reference_geometry.py tests/physical/test_molecular_reuse.py tests/physical/test_atomic_contacts.py tests/test_unit_policy.py tests/documentation tests/physical/test_sampled_access.py tests/physical/test_footprint_spring.py
```

### Rebuild NH-R6 from the six deposits

Use the same uppercase PDB file names and `coordinates` directory as
[NH-R5](#regenerate-nh-r5-from-coordinates). The [driver](../../devtools/amide_linear_study.py)
checks the coordinate hashes and reuses the NH-R5 axes. It calls the
[synthetic checks](../../devtools/amide_linear.py) before the deposit
comparisons. Each calculation used a single thread and the limits below.

```bash
(ulimit -v 3145728 && ulimit -t 155 && timeout 165s python -m devtools.amide_linear_study "$coordinates") > "$output/linear.json"
cmp "$output/linear.json" "$base.json"
```

Two runs matched byte for byte in 75.01 and 76.63 s with peak child
RSS of 321,716 KiB. Offline replay reproduced the CSV, [16 Ackredit
references](2026-12-27-amide-linear.bib) and [figure](2026-12-27-amide-linear.svg).
The working tree was based on ElastNetMT `ef376ef07f`, MolSysMT
`942c8483cf`, Ackredit `a95a95beec` and NumPy 2.5.5. Environment changes
can affect byte comparisons. Keep the [manifest](2026-12-27-amide-linear.sha256)
with the record. The focused selection passed 135 tests in 21.53 s.
The [strict Sphinx build](../../docs/README.md) with forced execution
and the [same local documentation environment](#cookbook-execution-on-27-december-2026)
completed in 59.73 s, including all five Cookbook notebooks.

## Amide rotations on sampled modes on 27 December 2026

The [NH-R7 protocol](2026-12-27-amide-modal-protocol.md) defines the
two amplitude conventions. The [results](2026-12-27-amide-modal.md)
report both the mean and the most discrepant probe. The
[Cookbook](../../docs/contents/user/cookbook/modal_amplitudes.ipynb)
uses the 1TCD structure included with MolSysMT.

### Offline NH-R7 replay

The [gzip archive](2026-12-27-amide-modal.json.gz) contains JSON with
one shared Ackredit snapshot, the grid, input digests, ordered positions
and one entry per structure. For each entry, `blocks` labels consecutive
eigenvalue blocks. The final element of `eigenvalues` is the first
excluded value, retained for boundary verification. The PyUnitWizard
`rms` and `peak` records have axes mode × design × amplitude × sign.
The `gap` record adds the site axis last. Positive means the largest
absolute Cartesian component of the eigenvector is positive. Read
`positions` on the NH-R5 sequence axis. Structure and mode indices
start at zero. [Scoring](../../devtools/amide_modal_score.py) needs
the prior evidence, without CIFs or new sampling.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MALLOC_ARENA_MAX=2
output=$(mktemp -d)
export MPLCONFIGDIR="$output/mpl"
base=devguide/validation/2026-12-27-amide-modal
sha256sum -c --quiet devguide/validation/*.sha256
python -m devtools.amide_modal_score
python -m devtools.amide_modal_score --table > "$output/table.csv"
python -m devtools.amide_modal_score --bibtex > "$output/refs.bib"
python examples/amide_modal_gaps.py "$output/plot.svg"
cmp "$output/table.csv" "$base.csv"
cmp "$output/refs.bib" "$base.bib"
cmp "$output/plot.svg" "$base.svg"
python -m pytest --receptor=llm devtools/tests/test_amide_modal.py devtools/tests/test_amide_linear.py devtools/tests/test_amide_direction.py devtools/tests/test_amide_orientation.py devtools/tests/test_amide_free.py devtools/tests/test_amide_structures.py devtools/tests/test_amide_order.py devtools/tests/test_amide_repeatability.py devtools/tests/test_reference_geometry.py tests/physical/test_molecular_reuse.py tests/physical/test_atomic_contacts.py tests/test_unit_policy.py tests/documentation tests/physical/test_sampled_access.py tests/physical/test_footprint_spring.py tests/physical/test_mode_sampling.py
```

### Rebuild NH-R7 from the six deposits

Use the [NH-R5 coordinate directory](#regenerate-nh-r5-from-coordinates)
and thread settings above. Each [batch](../../devtools/amide_modal_study.py)
checks the NH-R6 synthetic controls and reference panel before measuring a
single deposit. Run serially. Combining requires the same input hashes,
versions, units, grid and Ackredit capture in all six batches. The final
[site inspection](../../devtools/amide_modal_site.py) repeats a selected
comparison with `traverse_modes` and public MolSysMT angle measurements.

```bash
for code in 2JUO 2LZJ 2RQS 9QUX 2L6B 5MWW
do
    (ulimit -v 3145728 && ulimit -t 155 && timeout 165s python -m devtools.amide_modal_study "$coordinates/$code.cif") > "$output/$code.json" || break
done
python -m devtools.amide_modal_score --combine "$output" > "$output/modal.json.gz"
cmp "$output/modal.json.gz" "$base.json.gz"
python -m devtools.amide_modal_site "$coordinates/2JUO.cif" > "$output/site.csv"
cmp "$output/site.csv" "$base-site.csv"
```

The working tree was based on ElastNetMT `ef376ef07f`, MolSysMT
`942c8483cf`, Ackredit `a95a95beec` and NumPy 2.5.5. Exact bytes
depend on this environment, including compression and the numerical
backend. The [manifest](2026-12-27-amide-modal.sha256) covers the source
scripts, tests and archived evidence.

The six serial batches took 42.15, 93.91, 86.54, 102.05, 89.07 and
68.57 s respectively, with a maximum child RSS of 314,496 KiB.
All 110 spectra resolved. No selected window contained a tie. The
focused selection passed 205 tests in 141.66 s. The strict
[documentation build](../../docs/README.md) used the [local documentation
environment](#cookbook-execution-on-27-december-2026) with forced execution.
It completed in 66.72 s, including all six Cookbook recipes among 13
notebooks. The generated page displayed all four code outputs.

Recombining the six saved batches reproduced the compressed archive
byte for byte. Offline replay reproduced the 3,300-row CSV, the
17-entry Ackredit bibliography and the SVG. Repeating the 2JUO
traversal from coordinates reproduced the separate site CSV. The
remaining five coordinate batches were generated once.

## Prioritizing finite checks on 27 December 2026

The [NH-R8 protocol](2026-12-27-amide-screen-protocol.md) defines
the comparison and [results](2026-12-27-amide-screen.md) give the
decision. Try the [1TCD notebook](../../docs/contents/user/cookbook/inspect_triangles.ipynb)
without downloading any study inputs.

### Offline NH-R8 replay

The [scorer](../../devtools/amide_screen_score.py) checks the
[freeze manifest](2026-12-27-amide-screen-freeze.sha256) before
reading the NH-R7 labels. The [gzip JSON](2026-12-27-amide-screen-predictions.json.gz)
contains one flag per rule and case on structure × design × mode ×
amplitude × sign × site axes, with the position map and PyUnitWizard
records for RMS, peak, grid, controls and event threshold. In NH-R7
the mode axis precedes the design axis. Replay checks the axes,
eigenvalues, versions and measured lengths before scoring.

For each starting structure and design, 2 means inspect, 0 means skip
and 1 marks the group sharing the remaining budget. The
[summary](2026-12-27-amide-screen.json) gives equally weighted protein
means and leave-one-out results. The [table](2026-12-27-amide-screen.csv)
reports expected counts and fractions. Empty rates have no denominator.
A position appears under `possible_missed_positions` if any event
there has less than unit probability of inspection. To avoid double
counting, restrict to `structure_index=all`, `region=all` and
`sign=both` when aggregating over a protein.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MALLOC_ARENA_MAX=2
output=$(mktemp -d)
export MPLCONFIGDIR="$output/mpl"
base=devguide/validation/2026-12-27-amide-screen
sha256sum -c --quiet devguide/validation/*.sha256
python -m devtools.amide_screen_score > "$output/summary.json"
python -m devtools.amide_screen_score --table > "$output/table.csv"
python -m devtools.amide_screen_score --bibtex > "$output/refs.bib"
python examples/amide_inspection.py "$output/plot.svg"
cmp "$output/summary.json" "$base.json"
cmp "$output/table.csv" "$base.csv"
cmp "$output/refs.bib" "$base.bib"
cmp "$output/plot.svg" "$base.svg"
python -m pytest --receptor=llm devtools/tests/test_amide_screen.py \
    devtools/tests/test_amide_modal.py \
    devtools/tests/test_amide_linear.py \
    devtools/tests/test_amide_direction.py \
    devtools/tests/test_amide_orientation.py \
    devtools/tests/test_amide_free.py \
    devtools/tests/test_amide_structures.py \
    devtools/tests/test_amide_order.py \
    devtools/tests/test_amide_repeatability.py \
    devtools/tests/test_reference_geometry.py \
    tests/physical/test_molecular_reuse.py \
    tests/physical/test_atomic_contacts.py \
    tests/test_unit_policy.py \
    tests/documentation \
    tests/physical/test_sampled_access.py \
    tests/physical/test_footprint_spring.py \
    tests/physical/test_mode_sampling.py::test_selected_modes_reproduce_independent_signed_displacements \
    tests/physical/test_mode_sampling.py::test_traversal_and_seeded_bounds_have_declared_amplitudes \
    tests/physical/test_mode_sampling.py::test_regular_grid_matches_explicit_coefficients_after_reopening
```

### Rebuild NH-R8 from the six deposits

Use the [NH-R5 coordinates](#regenerate-nh-r5-from-coordinates)
and the thread settings above. The [generator](../../devtools/amide_screen_study.py)
executes the [synthetic checks and rankings](../../devtools/amide_screen.py)
without opening NH-R7 gaps. It reuses the archived sampling implementation
on the NH-R3 node map. The [independent route](../../devtools/amide_screen_check.py)
computes node motion from eigenvectors, measures relative vector changes
as distances on their displacement fields and rebuilds side lengths
with paired MolSysMT distances. It verifies the exact sets above and
at the boundary by sorting all scores for each network and design.

```bash
(ulimit -v 3145728 && ulimit -t 155 && timeout 165s python -m devtools.amide_screen_study "$coordinates") > "$output/predictions.json.gz"
cmp "$output/predictions.json.gz" "$base-predictions.json.gz"
(ulimit -v 3145728 && ulimit -t 155 && timeout 165s python -m devtools.amide_screen_check "$coordinates")
```

The working tree used ElastNetMT `ef376ef07f`, MolSysMT `942c8483cf`,
Ackredit `a95a95beec` and NumPy 2.5.5. Two runs reproduced the
predictions byte for byte in 54.17 and 51.10 s with peak child RSS
345,544 KiB. The independent calculation took 31.50 s and verified
633,000 decisions per rule for length, vector and central motion.
Offline replay reproduced the JSON, 1,008 CSV rows, 16 Ackredit
references and SVG. Exact bytes apply to the recorded environment.
Keep the [manifest](2026-12-27-amide-screen.sha256) with the evidence.

The targeted selection passed 153 tests in 27.76 s. The
[strict documentation build](../../docs/README.md) used the
[local documentation environment](#cookbook-execution-on-27-december-2026)
and completed in 73.62 s with all 14 notebooks executed, including
the seven Cookbook recipes. The new page displayed the results for
497 modelled nodes and 246 eligible sites in chain A.

## Mixtures of ANM modes on 28 December 2026

The [NH-R9 study](2026-12-28-amide-mixtures.md) compares two allocations
at one inspection budget. The [1TCD recipe](../../docs/contents/user/cookbook/mode_mixtures.ipynb)
needs only the structure bundled with MolSysMT. The [protocol](2026-12-28-amide-mixtures-protocol.md)
records which comparison and margin were chosen before sampling.

### Offline NH-R9 replay

The [scorer](../../devtools/amide_mixture_score.py) verifies the
[freeze](2026-12-28-amide-mixtures-freeze.sha256) and reads the
[priorities](2026-12-28-amide-mixtures-predictions.json.gz),
[angles](2026-12-28-amide-mixtures-gaps.json.gz) and
[times](2026-12-28-amide-mixtures-times.json). Each priority string
uses proposal × site order within one structure, rule and allocation.
Flags 0, 1 and 2 mean skip, share the remaining quota and inspect.
The first 30 rows are single modes. The next 60 are pairs, then 40
triples. Each direction spans five amplitudes with negative sign first.
Angles cover just the 100 mixtures. Single-mode angles come from the
fixed RMS axis of [NH-R7](2026-12-27-amide-modal.json.gz).
PyUnitWizard records carry coefficients, RMS, peaks, angles and times.

For protein totals in the [table](2026-12-28-amide-mixtures.csv) use
`structure_index=all`, `group=mixture`, `sign=both`, `amplitude=all`
and one rule and allocation. The FCCH rows for indices 8 and 15 are
subsets. Missing rates have zero denominator. The [summary](2026-12-28-amide-mixtures.json)
gives each complete protein equal weight. The [timing table](2026-12-28-amide-mixtures-clock.csv)
has one row per starting structure and workflow, with a zero-based run
order. Its counts reflect the seeded draw. Replay reconstructs the draw
from the frozen flags and checks the actual number of fit calls, checks
and events against the full measurements.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MALLOC_ARENA_MAX=2
output=$(mktemp -d)
export MPLCONFIGDIR="$output/mpl"
base=devguide/validation/2026-12-28-amide-mixtures
sha256sum -c --quiet devguide/validation/*.sha256
python -m devtools.amide_mixture_score > "$output/summary.json"
python -m devtools.amide_mixture_score --table > "$output/table.csv"
python -m devtools.amide_mixture_score --clock > "$output/clock.csv"
python -m devtools.amide_mixture_score --bibtex > "$output/refs.bib"
python examples/amide_mixtures.py "$output/plot.svg"
cmp "$output/summary.json" "$base.json"
cmp "$output/table.csv" "$base.csv"
cmp "$output/clock.csv" "$base-clock.csv"
cmp "$output/refs.bib" "$base.bib"
cmp "$output/plot.svg" "$base.svg"
python -m pytest --receptor=llm devtools/tests/test_amide_mixtures.py \
    devtools/tests/test_amide_screen.py \
    devtools/tests/test_amide_modal.py \
    devtools/tests/test_amide_linear.py \
    devtools/tests/test_amide_direction.py \
    devtools/tests/test_amide_orientation.py \
    devtools/tests/test_amide_free.py \
    devtools/tests/test_amide_structures.py \
    devtools/tests/test_amide_order.py \
    devtools/tests/test_amide_repeatability.py \
    devtools/tests/test_reference_geometry.py \
    tests/physical/test_molecular_reuse.py \
    tests/physical/test_atomic_contacts.py \
    tests/test_unit_policy.py \
    tests/documentation \
    tests/physical/test_sampled_access.py \
    tests/physical/test_footprint_spring.py \
    tests/physical/test_mode_sampling.py::test_selected_modes_reproduce_independent_signed_displacements \
    tests/physical/test_mode_sampling.py::test_traversal_and_seeded_bounds_have_declared_amplitudes \
    tests/physical/test_mode_sampling.py::test_regular_grid_matches_explicit_coefficients_after_reopening \
    tests/physical/test_mode_sampling.py::test_generational_sampling_accepts_explicit_signed_mode_mixtures
```

### Rebuild NH-R9 from the six deposits

Use the [six NH-R5 coordinate files](#regenerate-nh-r5-from-coordinates)
and the settings above. The [generator](../../devtools/amide_mixtures.py)
compares the sampled vectors to signed eigenvector combinations and
reproduces the NH-R8 controls. Check the frozen predictions before
[measuring](../../devtools/amide_mixture_time.py) the new gaps. Each
job runs on ten structures, with an exclusive upper bound. Keep the
jobs serial and stop on a failure. The merge verifies the axes and
Ackredit records and writes its outputs into the working directory
specified by `--combine`. Leave the originals in the repository intact.

```bash
(
    set -e
    ulimit -v 3145728
    ulimit -t 155
    timeout 165s python -m devtools.amide_mixtures "$coordinates" > "$output/predictions.json.gz"
    cmp "$output/predictions.json.gz" "$base-predictions.json.gz"
    for code in 2JUO 2LZJ 2RQS 9QUX 2L6B 5MWW; do
        timeout 165s python -m devtools.amide_mixture_time "$coordinates/$code.cif" "$output" 0 10
        if [ "$code" != 2JUO ]; then
            timeout 165s python -m devtools.amide_mixture_time "$coordinates/$code.cif" "$output" 10 20
        fi
    done
    timeout 165s python -m devtools.amide_mixture_score --combine "$output"
    for suffix in -gaps.json.gz .json .csv .bib; do
        cmp "$output/$(basename "$base")$suffix" "$base$suffix"
    done
)
```

Times change on a new run. Compare the count columns separately in
`-clock.csv`. Byte comparisons of the deterministic results depend
on the numerical backend, Python and compression versions. The local
working tree used ElastNetMT `ef376ef07f`, MolSysMT `942c8483cf`,
Ackredit `a95a95beec` and NumPy 2.5.5. The [manifest](2026-12-28-amide-mixtures.sha256)
covers the freeze, evidence, scoring, tests and plot.

Two runs from coordinates reproduced the frozen priorities byte
for byte in 47.15 and 41.75 s with peak child RSS 374,996 KiB.
The eleven serial fit jobs in the order above took 59.68, 76.60, 75.30,
75.43, 72.77, 82.64, 84.28, 70.59, 73.28, 57.04 and 56.09 s. Peak
child RSS was 334,064 KiB. These durations include setup and evidence
checks outside the timed policies. All 110 structures were measured
once. Each selected fit agreed with the exhaustive calculation to
within 10⁻⁶ degrees. The offline replay reproduced the summary,
1,088 rows of expected results, 440 timing rows, 17 Ackredit entries
and the figure byte for byte from the saved measurements.

The focused selection passed 162 tests in 32.34 s. The [strict
documentation build](../../docs/README.md) used the [local documentation
environment](#cookbook-execution-on-27-december-2026) with forced
execution. It completed in 79.17 s and executed 15 notebooks, including
all eight Cookbook recipes. The new HTML page showed all four outputs,
497 modelled nodes, eight proposals with 246 eligible sites each and
98.4 expected checks under either allocation.

## Molecular reuse on 27 December 2026

Read the [inventory and migration decisions](../molecular_reuse_audit.md)
alongside the [compatibility record](2026-12-27-molecular-reuse.json).
The working tree was based on ElastNetMT `ef376ef`, with MolSysMT
`942c8483c`, Ackredit `a95a95b`, NumPy 2.5.5 and SciPy 1.18.1.
The JSON includes the versions reported by the imported modules and the
SHA-256 digests of the two NH-R1 records and the NH-R2 measurement.

The [current preparation](../../devtools/amide_structures.py) uses the
first structure of each of the [eleven NH-R2 files](#rebuilding-nh-r2-from-the-structures).
Use the same directory and file names as for NH-R2. The
[comparison](../../devtools/amide_structure_check.py) checks the input
digests, compares 16 receptor maps and seven fits, and rebuilds 46 NH-R2
networks across the two cutoffs. It also repeats NH-R1 predictions with
the archived calibration. This checks numerical compatibility on known
data. It adds no independent experimental evidence.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1 MALLOC_ARENA_MAX=2
sha256sum -c --quiet devguide/validation/*.sha256
python -m devtools.amide_structure_check "$structures" > matching.json
cmp matching.json devguide/validation/2026-12-27-molecular-reuse.json
```

Two runs produced identical JSON in 58.37 and 57.81 s. Peak child RSS
was 293,984 KiB. All maps, degrees, edge counts and mode partitions
matched. Maximum absolute differences were zero for receptor and ligand
RMSD in Å, angular contributions, traces and predicted S². The check uses
an absolute tolerance of 10⁻⁸ and zero relative tolerance. The Ackredit
capture contains 31 items and 33 uses. The [offline test](../../devtools/tests/test_amide_structures.py)
checks the archived digests, credits and detached BibTeX export. Different
provider versions can change metadata even when all numerical checks pass.

### Focused regression

Run the following selections in separate processes with the same thread
settings. The first combined attempt aborted during OpenMM context
creation after 64 tests under a 3 GiB virtual memory limit. The cause
was undetermined. The separate runs used the same limit and two malloc
arenas. These are focused source checks.

```bash
python -m pytest --receptor=llm \
  tests/physical/test_molecular_reuse.py tests/physical/test_family_dynamics.py \
  tests/physical/test_torsional_modes.py tests/integration/test_essa2_preparation.py \
  tests/physical/test_atomic_contacts.py tests/physical/test_dynamic_domains.py \
  devtools/tests/test_amide_order.py devtools/tests/test_amide_repeatability.py \
  devtools/tests/test_amide_structures.py devtools/tests/test_reference_geometry.py \
  devtools/tests/test_distant_springs.py devtools/tests/test_bridge_weight.py
python -m pytest --receptor=llm tests/physical/test_representative_convergence.py tests/test_unit_policy.py
python -m pytest --receptor=llm tests/physical/test_mode_sampling.py
```

The three commands passed 106, 14 and 63 tests in 27.05, 9.81 and
120.65 s respectively. All **183** tests passed without skips. The
[sampling and mapping tests](../../tests/physical/test_molecular_reuse.py)
cover the unfitted RMSD, seed order, first match, early stop, reordered
atoms, gaps and non-default units. A separate positional RMSD comparison
on 2, 35 and 107 nodes and up to 50 structures differed from the former
Euclidean reduction by at most 2.7 × 10⁻¹⁵ nm. The [reference input tests](../../devtools/tests/test_reference_geometry.py)
use synthetic coordinates to isolate Cα centroids and ordered distances.
An additional check on the first 28 Cα atoms of MolSysMT's 1K4C structure
compared the lattice center, the three distances between positions 3,
21 and 11 and the distance between the first 13 and last 15 atom
centroids. The largest absolute difference from the original coordinate
arithmetic was below 2.85 × 10⁻¹⁴ Å across nm, Å and pm standard units.
Only the molecular inputs were tested. The external ProDy and NRGTEN
comparisons were not repeated.

## Amide repeatability on 27 December 2026

Read the [NH-R2 design and results](2026-12-27-amide-repeatability.md)
alongside the [frozen pilot](#paired-amide-order-on-27-december-2026).
The [record](2026-12-27-amide-repeatability.json) holds the mapped
positions, atom indices, RMSDs, spectral contributions and Ackredit
capture. The [summary](2026-12-27-amide-repeatability-summary.json)
reports both cutoffs and all five mode intervals. Within each family
the four cells give the errors of the two models for the same
structure pair. A negative C − B count depends only on the bound
structure. Count it once for that structure.

The [CSV](2026-12-27-amide-repeatability.csv) gives the measured
orders and full-spectrum A, B and C estimates with both structure
choices at each of 276 paired sites per cutoff. The last two columns
bound the four C − A predictions for each site. In HBP the experimental
sequence position exceeds the crystal position by two even after
trimming. A, B, C and their differences are dimensionless.

### Offline NH-R2 replay

Use the editable scientific environment from the repository root.
The [scoring code](../../devtools/amide_repeatability_score.py)
reads both NH-R1 records without making a molecular model. It verifies
the repeated axes and original amplitudes, reconstructs the scale
for each interval on ubiquitin and recovers the NH-R1 errors. The
[figure script](../../devtools/amide_repeatability_figure.py) reads
the same validated record. The [BibTeX export](2026-12-27-amide-repeatability.bib)
uses the stored Ackredit attribution.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
first=devguide/validation/2026-12-27-amide-order
base=devguide/validation/2026-12-27-amide-repeatability
sha256sum --check "$first-freeze.sha256"
sha256sum --check "$first.sha256"
sha256sum --check "$base.sha256"
python -m devtools.amide_repeatability_score "$base.json" > repeat-summary.json
python -m devtools.amide_repeatability_score "$base.json" --table repeat.csv
python -m devtools.amide_repeatability_score "$base.json" --bibliography > repeat.bib
python -m devtools.amide_repeatability_figure "$base.json" repeat.svg
python -m pytest --receptor=llm devtools/tests/test_amide_order.py devtools/tests/test_amide_repeatability.py
```

### Rebuilding NH-R2 from the structures

Add [2PPN](https://files.rcsb.org/download/2PPN.cif),
[1FKB](https://files.rcsb.org/download/1FKB.cif),
[193L](https://files.rcsb.org/download/193L.cif) and
[1LZB](https://files.rcsb.org/download/1LZB.cif) to the seven
[NH-R1 mmCIF files](2026-12-27-amide-order-protocol.md#inputs) in
`$structures`. Keep uppercase accessions and a lowercase `.cif`
extension. The [measurement script](../../devtools/amide_repeatability.py)
pins each SHA-256 and checks the sequence, protein backbone, ligand
identity and pairing. It uses the two frozen NH-R1 records for the
original design and observations. The [manifest](2026-12-27-amide-repeatability.sha256)
covers the inputs from that study, code, additional
[references](../../devtools/amide_repeatability_references.json)
and exports.

```bash
python -m devtools.amide_repeatability "$structures" > repeat.json
python -m devtools.amide_repeatability_score repeat.json > rebuilt-summary.json
```

Linux x86_64 used Python 3.14.10, NumPy 2.5.5, SciPy 1.18.1,
Matplotlib 3.11.2 and the working tree based on ElastNetMT `ef376ef`
with editable MolSysMT `942c8483c` and Ackredit `a95a95b`.
With one numerical thread, a 3 GiB
address-space limit, 155 s CPU limit and 165 s wall limit, the first
measurement took 37.16 s and 270,772 KiB peak RSS. A second took
34.91 s and 272,976 KiB. Both records matched byte for byte. Rebuilding
the summary, table, [figure](2026-12-27-amide-repeatability.svg) and
bibliography also reproduced each file exactly. Keep differing runs
separate for numerical comparison across environments.

The [303-test selection](#paired-amide-order-on-27-december-2026)
with `devtools/tests/test_amide_repeatability.py` added passed
314 tests in 35.39 s. The eleven new tests check tied eigenvalues,
known subspaces, signed contrasts, ranks, the baseline comparisons,
per-site error reconstruction, changed inputs, missing states,
displacement units, reference roles and detached Ackredit reading.

## Paired amide order on 27 December 2026

Read the [fixed protocol](2026-12-27-amide-order-protocol.md) and
[experimental results](2026-12-27-amide-order.md). The
[prediction file](2026-12-27-amide-order-predictions.json) carries the
calibration rows, sample identities, maps, model amplitudes, degrees,
predicted S² and attribution. The [evaluation file](2026-12-27-amide-order-results.json)
contains the selected experimental rows, paired positions, exclusions,
errors, two-site-class comparison and a separate attribution capture.
The [CSV](2026-12-27-amide-order.csv) lists paired positions twice,
once per cutoff. Each model column is bound minus free S² except
`increment`, which is C − B at the bound geometry. The two fit-error
columns preserve the deposited values. All these quantities are
dimensionless. The sequence positions in HBP include an offset of two
from the crystal numbering.

### Offline NH-R1 replay

Use the editable scientific environment from the repository root.
No mmCIF or external data table is needed for these commands.
The [first manifest](2026-12-27-amide-order-freeze.sha256) covers the
protocol, scoring rule, principal model code and predictions. The
[second manifest](2026-12-27-amide-order.sha256) covers the completed
audit, tests and additional exports.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
base=devguide/validation/2026-12-27-amide-order
pred=$base-predictions.json
result=$base-results.json
sha256sum --check "$base-freeze.sha256"
sha256sum --check "$base.sha256"
python -m devtools.amide_order_score "$pred" --check "$result"
python -m devtools.amide_order_score "$pred" --bibliography "$result" > amide.bib
python -m devtools.amide_order_audit "$pred" "$result" amide.csv
python -m devtools.amide_order_figure "$pred" "$result" amide.svg
python -m pytest --receptor=llm devtools/tests/test_amide_order.py
```

The [score checker](../../devtools/amide_order_score.py) recomputes
the orders and metrics. The [audit](../../devtools/amide_order_audit.py)
joins the positions again and independently calculates every full-set
MAE from the raw observations and order estimates. The [figure](2026-12-27-amide-order.svg)
uses [Matplotlib](../../devtools/amide_order_figure.py) 3.11.2.
The [BibTeX export](2026-12-27-amide-order.bib) uses Ackredit's offline
composition of the two captures.

### Rebuilding NH-R1 from the source records

Place the seven [PDB files](https://files.rcsb.org/download/1UBQ.cif)
listed in the [input table](2026-12-27-amide-order-protocol.md#inputs)
under `$structures` as uppercase accessions with a lowercase `.cif`
extension. The [input definitions](../../devtools/amide_order_data.py)
pin each digest. In `$tables` use `Order_parameter_list.csv`,
`Entity.csv`, `Sample_condition_variable.csv` and `Order_param.csv`
from the [BMRB relational export](https://bmrb.io/ftp/pub/bmrb/relational_tables/nmr-star3.1/)
dated 16 December 2026. Put the seven original NMR-STAR deposits under
`$star` following the naming of [bmr6470_3.str](https://bmrb.io/ftp/pub/bmrb/entry_directories/bmr6470/bmr6470_3.str).
The [source record](2026-12-27-amide-order-sources.json) gives their
digests and row counts. The deposit checker accepts the flat numeric
order loops in these files only. Use the variables above and set
`$structures`, `$tables` and `$star` to the corresponding directories.

```bash
python -m devtools.amide_order_data "$tables" split
python -m devtools.amide_order "$structures" split/design.json > predictions.json
expected=$(awk 'NR == 1 {print $1}' "$base-freeze.sha256")
python -m devtools.amide_order_score predictions.json --expected-sha256 "$expected" --score split/targets.json > results.json
python -m devtools.amide_order_audit predictions.json results.json amide.csv --sources "$star" > sources.json
```

The [predictor](../../devtools/amide_order.py) receives only the seven
structures and the design file. The design pins the digest of the
target rows. Scoring requires the recorded prediction digest before
opening those rows. Changed sources, metadata or numerical environments
may prevent byte equality. Keep a differing run separate and inspect
the differences before interpreting it. Preserve the original manifests.

Linux x86_64 used the same editable revisions as the [antibody
comparison](#3pgf-antibody-resolution-on-27-december-2026). The frozen
prediction run used one numerical thread, a 3 GiB address-space limit
and a 165 s wall limit. It took 25.79 s and 258,444 KiB peak RSS.
Scoring took 1.95 s and 151,388 KiB. A fresh run from the CSV and
mmCIF files took 26.04 s and 259,036 KiB for prediction. The input
partitions, predictions, observations and scores, source checks,
paired CSV and bibliography were byte-identical.

The [289-test selection](#3pgf-antibody-resolution-on-27-december-2026)
with `devtools/tests/test_amide_order.py` added passed 303 tests in
33.67 s. The 14 additional checks cover a known rotation, translation,
the covariance contraction, calibration and monotonicity, order and
identity of observations, incorrect units, family weighting, coverage,
out-of-range estimates, separate credit and detached replay.

## 3PGF antibody resolution on 27 December 2026

The [design, results and credits](2026-12-27-3pgf-antibody.md) extend
the [initial MBP study](2026-12-26-mbp.md) using the same
[3PGF.cif](https://files.rcsb.org/download/3PGF.cif). Use the original
input with SHA-256 `6ceaf66481bccd5d820f14ea74146532b4f3329843df43cdf84e525b0e3ffa80`.
The [measurement script](../../devtools/antibody_resolution.py)
also reads the original MBP, footprint, geometry and 1TCD records.
Only measurement needs the mmCIF. The offline check verifies the
archived mappings, loads, controls and attribution. It recomputes
the effects, discrepancies, cycle and local omission ranges.

Run in the editable scientific environment from the repository root.
Use the local Ackredit provider for measurement and export.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
record=devguide/validation/2026-12-27-3pgf-antibody.json
python -m devtools.antibody_resolution --measure /path/to/3PGF.cif > antibody.json
python -m devtools.antibody_resolution --check "$record"
python -m devtools.antibody_resolution --check "$record" --law anm14 --field interface
python -m devtools.antibody_resolution --bibliography "$record" > antibody.bib
python -m devtools.antibody_resolution_figure "$record" antibody.svg
sha256sum --check devguide/validation/2026-12-27-3pgf-antibody.sha256
python -m pytest --receptor=llm devtools/tests/test_antibody_resolution.py
```

The default is `anm12` and `domains`. The other fields are `wall`,
`remote` and `interface`. In the [JSON](2026-12-27-3pgf-antibody.json)
each contact triple is an MBP residue ID, a zero-based fragment Cα
source atom index and a heavy-atom contact count. For `count.raw`,
`weight` is the mean of the 54 counts. Other rows give a uniform
weight per cross edge or increment per internal edge. Each pair array
follows `mapping.pairs` in receptor residue IDs. The three intact
responses use direct constrained force balance. A separate dense
Schur solve gives the receptor operator and its positive spectrum.
During fitting, fragment nodes without cross contacts are eliminated
once. The final T is checked on the full network. The sugar-only
operator also agrees with the public relaxed reduction.

The [BibTeX file](2026-12-27-3pgf-antibody.bib) contains nine items
with eleven uses in the JSON. The [figure script](../../devtools/antibody_resolution_figure.py)
renders the [comparison](2026-12-27-3pgf-antibody.svg) with Matplotlib
3.11.2. The [manifest](2026-12-27-3pgf-antibody.sha256) records hashes
of the principal source files, inputs and exports. The working tree
used ElastNetMT `ef376ef` with editable MolSysMT `942c8483c` and Ackredit
`a95a95b`, Python 3.14.10 and NumPy 2.5.5.

The initial calculation took 121.29 s and 512,304 KiB peak RSS. Adding
six transfers took 147.34 s and 510,468 KiB for the expanded calculation.
All earlier measurements and maps were identical in the expanded record.
The fresh CLI replay took 144.00 s and 508,100 KiB. It reproduced
the JSON byte for byte. Fresh BibTeX and SVG exports were also
identical. Use the recorded tolerances across machines.

The [270-test interface selection](#1tcd-interface-resolution-on-27-december-2026)
extended with `devtools/tests/test_antibody_resolution.py` passed
289 tests in 34.98 s. The 19 additional checks cover partial elimination,
the signed cycle, missing arms, location controls, contact maps,
transfer, quantities and detached attribution.

## 1TCD interface resolution on 27 December 2026

The [design, results and credits](2026-12-27-1tcd-interface.md)
extend the [earlier GNM control](#1tcd-partner-control-on-26-december-2026).
The [measurement script](../../devtools/interface_resolution.py)
uses the same MolSysMT structure, checks its SHA-256 and records
chain-local residue IDs and zero-based source atom indices. Each
contact triple in the [archive](2026-12-27-1tcd-interface.json)
gives the A residue, B residue and heavy-atom pair count. All support
lists contain unordered intrachain residue pairs. The primary 595
variances follow lexicographic pair order on the sorted intersection
of the two contact residue sets.

Run from the repository root with the local scientific providers.
Only measurement needs the PDB. The offline checker reads this record
and the original GNM record. It verifies weights, copy controls,
subunit mappings, unit records, projection bounds and method roles.
It also recomputes primary statistics and exclusion ranges from the
individual variances. Other laws retain per-model summaries.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
record=devguide/validation/2026-12-27-1tcd-interface.json
python -m devtools.interface_resolution --measure > interface.json
python -m devtools.interface_resolution --check "$record"
python -m devtools.interface_resolution --check "$record" --law gnm10
python -m devtools.interface_resolution --bibliography "$record" > interface.bib
python -m devtools.interface_resolution_figure "$record" interface.svg
sha256sum --check devguide/validation/2026-12-27-1tcd-interface.sha256
```

The default law is `anm12`. The other choices are `anm14`, `gnm75`
and `gnm10`. A transferred row is indexed by the receiving chain.
For A it uses the factor fitted to B. The two chains are reversed
for the B result. The [BibTeX export](2026-12-27-1tcd-interface.bib)
contains eight items from Ackredit with 14 uses in the JSON.
The [figure script](../../devtools/interface_resolution_figure.py)
uses Matplotlib 3.11.2 for the [SVG](2026-12-27-1tcd-interface.svg).
The [manifest](2026-12-27-1tcd-interface.sha256) identifies the
working copies of the principal scripts, operators and generated files.

ElastNetMT was based on `ef376ef` with editable MolSysMT `942c8483c`
and Ackredit `a95a95b`. The first run took 101.81 s. Adding transfer
checks and individual primary variances took 105.80 s with a peak RSS
of 688,972 KiB and preserved the original measurements and credits.
The command-line replay took 105.60 s with a peak RSS of 683,188 KiB.
It reproduced the JSON byte for byte. Fresh exports also reproduced
the SVG and BibTeX exactly. Use the protocol tolerances across systems.

The [249-test PDZ3 selection](#pdz3-peptide-resolution-on-27-december-2026)
extended with `devtools/tests/test_interface_resolution.py` passed
270 tests in 34.10 s. These focused checks include rigid motion,
the scalar series control, contact maps, label exchange, raw pair
statistics, transferred weights, nondefault units and Ackredit replay.

## PDZ3 peptide resolution on 27 December 2026

The [PDZ3-R1 design, results and credits](2026-12-27-pdz3-resolution.md)
extend the [P1 contact comparison](2026-12-26-p1.md#pdz3-design).
Supply the four deposited PDB files from the [PDZ3 instructions](#pdz3-peptide-control-on-26-december-2026)
in one directory. Use `5HED.pdb`, `5HF1.pdb`, `5HFC.pdb` and `5HFF.pdb`.
The [measurement](../../devtools/pdz3_resolution.py) checks every SHA-256
and atom map against the two December 26 records before using it. The
[archive](2026-12-27-pdz3-resolution.json) points to both records by hash.
Its `prepared` keys identify the four variant labels on 5HF1. The peptide
atom indices in those entries belong to the prepared system. In the
deposited panels they belong to the source structure.

From the repository root, run the measurement in an environment with
Ackredit and the molecular providers. The separate offline check needs
the three JSON files and no PDB files. It verifies sources, units,
pair responses, tolerance bounds, matching, attribution roles, common
axes and the stiffness cycles implied by the site edge lists. Rebuilding
contacts and recomputing the responses require `--measure`.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
record=devguide/validation/2026-12-27-pdz3-resolution.json
python -m devtools.pdz3_resolution --measure /path/to/pdb > pdz3.json
python -m devtools.pdz3_resolution --check "$record"
python -m devtools.pdz3_resolution --check "$record" --panel prepared --law heavy_count
python -m devtools.pdz3_resolution --check "$record" --panel observed --law uniform75
python -m devtools.pdz3_resolution --bibliography "$record" > pdz3.bib
python -m devtools.pdz3_resolution_figure "$record" pdz3.svg
python -m pytest --receptor=llm devtools/tests/test_pdz3_resolution.py devtools/tests/test_ligand_resolution.py devtools/tests/test_p1_calibration.py tests/physical/test_atomic_contacts.py tests/physical/test_footprint_spring.py
```

Default output covers shared atoms with the 7.8 Å Cα receptor. The
summary reports signed D values in the printed variant order. Each
option's suffix identifies unit weights, a matched nominal cross sum
or a matched relaxed half-trace. The two commands selecting a different
panel also illustrate the other two receptor laws. The shared Cα and
prepared contact-count summaries include separate exploratory controls.

The [BibTeX file](2026-12-27-pdz3-resolution.bib) contains the twelve
items exported by the local Ackredit provider. Its 21 contextual uses
remain in the JSON. Export is offline and creates no new method usage.
The [figure generator](../../devtools/pdz3_resolution_figure.py) uses
Matplotlib 3.11.2 to make the [editable vector figure](2026-12-27-pdz3-resolution.svg).
Regenerate both outputs from the checked archive when a calibration changes.

The working tree was based on ElastNetMT `ef376ef`, editable MolSysMT
`942c8483c` and Ackredit `a95a95b`. The JSON includes provider versions.
The first measurement took 174.00 s. The follow-up repeated the original
values and credits exactly and added the site and edge controls in
171.19 s with peak RSS 332,132 KiB. MolSysMT reported the expected loss
of B factors and occupancy for the two preparations requiring generated
atoms. Neither quantity enters the response. Retain those warnings and
the earlier unsuccessful 5HED preparation when reporting coverage.

A fresh command-line measurement took 170.18 s with peak RSS 331,432 KiB.
It reproduced the full JSON byte for byte. Fresh exports of the figure
and bibliography were also identical. The [SHA-256 manifest](2026-12-27-pdz3-resolution.sha256)
identifies the working copies of the principal scripts and operators,
the two P1 inputs and the three generated files. Run the following
command from the repository root to check this snapshot. Across
environments use the numerical tolerances in the design.

```bash
sha256sum --check devguide/validation/2026-12-27-pdz3-resolution.sha256
```

The focused test command above passed 81 tests in 21.71 s. Extending
the [206-test ligand selection](#ligand-resolution-on-27-december-2026)
with `devtools/tests/test_pdz3_resolution.py`,
`devtools/tests/test_p1_calibration.py` and
`tests/physical/test_atomic_contacts.py` passed 249 tests in 31.76 s.
The larger selection includes the 81 focused tests.

## Ligand resolution on 27 December 2026

The [pilot and equal-count follow-up](2026-12-27-ligand-resolution.md)
use the [four original inputs](#distant-spring-weights-on-27-december-2026).
The [generator](../../devtools/ligand_resolution.py) keeps both Ap5A
positions and all three receptor laws. The [record](2026-12-27-ligand-resolution.json)
links to the distance record by SHA-256 for input hashes, structure index,
residue and atom mappings, anchor sets, cutoffs and detailed-model targets.
It adds the ligand atom selections, footprint, contact counts, spring
weights and all projections. Ackredit retains the executed ANM, radial
laws, relaxed reduction, source structures and adapted AlloMT controls.
The 3PGF reference contributes the inherited MBP wall definition.

From the repository root, run the measurement to rebuild the panel.
The check reads the saved results offline, verifies every row and
displays the requested comparison. It can run without the PDB or CIF
files. Only the measurement rebuilds contacts and solves the matrices.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENMM_CPU_THREADS=1
python -m devtools.ligand_resolution --measure /path/to/1OMP.pdb /path/to/1ANF.pdb /path/to/4AKE.cif /path/to/1AKE.cif > resolution.json
record=devguide/validation/2026-12-27-ligand-resolution.json
python -m devtools.ligand_resolution --check "$record" --match relaxed
python -m devtools.ligand_resolution --check "$record" --law unit12 --reporter wall --match nominal
python -m pytest --receptor=llm devtools/tests/test_ligand_resolution.py devtools/tests/test_bridge_weight.py devtools/tests/test_distant_springs.py devtools/tests/test_mbp_laws.py devtools/tests/test_mbp_footprint.py devtools/tests/test_mbp_geometry.py tests/physical/test_footprint_spring.py
```

The default is the inverse-square joint control and the domain load.
Omit `--match` to compare unit, nominal and relaxed settings together.
The summary reports signed effects in percent and absolute gaps to
the heavy-atom model in percentage points. RS uses the primary ligand
position. RB is alternate B in 1AKE. The atom name suffixes in the
nitrogen controls identify the two ends of Ap5A within either position.

The working tree was based on ElastNetMT `ef376ef` with editable MolSysMT
`942c8483c` and Ackredit `a95a95b`. The first measurement took 80.72 s.
The follow-up reproduced every original response, adding three selections
on both Ap5A positions in 132.03 s with a peak RSS of 439,712 KiB. The
focused selection passed 125 tests in 6.73 s. In this environment
`python -m pip check` still reported missing `openff-forcefields`,
`openff-nagl` and `openff-nagl-models` for OpenFF Toolkit 0.19.1.
These ANM calculations do not use OpenFF.

Adding the entire network analysis module plus the invariant, degenerate
network and unit policy tests reached the local 155 CPU-second limit
with the debug Rust extension (exit 137). That selection is unverified.
Repeating the focused command with the following additional arguments
passed 206 tests in 13.00 s, including the original 125. Use the
optimized extension when repeating the full network analysis module.

```text
tests/physical/test_network_invariants.py
tests/physical/test_degenerate_networks.py
tests/test_unit_policy.py
tests/physical/test_network_analysis.py::test_mobile_partner_separates_gnm_centering_from_internal_response
tests/physical/test_network_analysis.py::test_subsystem_response_preserves_order_coordinates_and_prepared_spring_weights
tests/physical/test_network_analysis.py::test_complete_truncated_relaxed_and_mass_weighted_chain
tests/physical/test_network_analysis.py::test_directional_response_and_anm_descriptors
tests/physical/test_network_analysis.py::test_real_ackredit_reuses_bibliography_in_each_response
```

## First P1 controls on 26 December 2026

Read the [design and interpretation](2026-12-26-p1.md). The
[PDZ3 comparison](2026-12-26-pdz3-contacts.json) and the
[branching chamber](2026-12-26-branching-pocket.json) are local
calibrations. Both include original maps and detached Ackredit items.
The development tree was based on `ef376ef` with MolSysMT `942c8483cf`,
Ackredit `a95a95beec` and the working TopoMT checkout at `2bf8e0e817`.
The version strings of editable packages can differ from those revisions.

Run from the repository root with one numerical thread. Supply the four
original T-2F PDBs listed in the [PDZ3 instructions](#pdz3-peptide-control-on-26-december-2026)
as `5HED.pdb`, `5HF1.pdb`, `5HFC.pdb` and `5HFF.pdb`. The
[PDZ3 script](../../devtools/pdz3_contact_comparison.py) checks their
hashes before use. Both experiments need Ackredit to create the research
record. The [chamber script](../../devtools/branching_pocket.py) uses
TopoMT only for a new detection run. Its `--check` option reads saved
observations without invoking either provider.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
python -m devtools.pdz3_contact_comparison /path/to/pdb
python -m devtools.branching_pocket
python -m devtools.branching_pocket --check devguide/validation/2026-12-26-branching-pocket.json
python -m pytest --receptor=llm tests/physical/test_atomic_contacts.py tests/physical/test_sampled_access.py devtools/tests/test_p1_calibration.py
```

The broader focused selection passed 69 cases in 31.41 s, including
the three modules above, live TopoMT, interaction laws, the public
model examples and selected response, map, attribution and sampling
regressions. Both new user-guide examples executed separately. The
PDZ3 replay reproduced all 120 receptor and complex comparisons. This
evidence covers the source checkout only.

## Source tag 0.3.1 on 12 December 2026

The last full run used `ce976cc8b429642b6894b38ad05aea801657d8a8`.
After the ESSA2 assertion was corrected in `0c303e8`, all 474 cases passed
from source. The source environment included local changes to SMonitor
and MolSysViewer. In a separate installation, 463 passed and 11 skipped.
With the examples and optional dependencies available, all 474 passed
against the same wheel. Its 84 runtime files matched before and after
the installed checks. [Installation procedure](../../devtools/conda-envs/README.md#private-forgejo-provider-check)

| Local build at `ce976cc` | SHA-256 |
| --- | --- |
| `elastnetmt-0.3.0.tar.gz` | `2274a81c0dd2b67ade81db80257fe090ae63bf18f1c3e3647d0bc1451e526652` |
| `elastnetmt-0.3.0-cp311-abi3-linux_x86_64.whl` | `318933f3c0bdf1f51b5a4f531042121fffb228e02cccfc3e442b1628709181eb` |

The [annotated tag](https://git.uibcdf.org/MolI/elastnetmt/src/tag/0.3.1)
has object ID `dc290a65bbe37d5e2ead58afc2e26b5485bd66d3` and commit
`cd0d9835b3fc5c63bda22c1f21fb4eea04637cf7`. Only the version identifiers
changed from `ce976cc`. The clean tagged tree passed 67 selected checks
using the verified local extension. The tag identifies source only.
No 0.3.1 wheel or Conda package was published.

## Reference calculations on 14 December 2026

The [scientific results](2026-12-14-scientific.json) record the exact
revisions, input hashes, numerical measurements and commands for `e9be148`.
The development MolSysMT source passed 45 selected tests. The earlier pin
passed 38 and skipped five crystal and two optimizer-history cases.
Both used the same MolSysMT extension. Use `molsysmt_source` to identify
the source snapshots where the generated version reads `0+unknown`.

The HP35 positive endpoint converged at observation 1,418, with gradient
RMS 4.33 kJ/mol/nm against a threshold of 10. The 360-observation control
exhausted its budget. For 181L the two-generation replay matched the selected
representatives, final coordinates and energies under shared initialization.
The four minimizations stopped above tolerance.

For a replay use OpenMM 8.6.1, one CPU thread and a ProDy checkout at
`cfbbacc60722074c9e91f802f04dba0caee2f1f9` on `PYTHONPATH`.
The [sampling plan](../anm_sampling_plan.md#short-dynamics-of-cluster-representatives)
describes the mechanical setup. Each `output_sha256` identifies the original
command output. The JSON retains the selected measurements, while the raw
output files stayed local.

## View integration on 25 December 2026

The [viewer results](2026-12-25-view.json) record the test identifiers,
native hashes and revisions for `437b2f2`. The `origin_main` field records
the remote tip at the time of the run. All three selections used MolSysMT
`4c120436` and existing local native extensions.

| Selection | MolSysViewer | Passed | Coverage |
| --- | --- | ---: | --- |
| `reception` | `f91a6164` | 29 | Add-on, cache, Studio, rendering and notifications |
| `forgejo` | `cc5dbd34` | 33 | Same cases plus the other four provider cases with the seven pinned sources |
| `confirmed` | `f91a6164` | 2 | Demo and excluded-region export repeated on the committed tree |

The two viewer commits shared a package tree and build metadata. The
Studio worker test timed out when the sandbox denied writes to the
local asyncio socket. It passed with that socket available.
[Provider pair and installation limits](../pending_proposals/adopt_required_python_314.md#view-integration-2026-12-25)

## Development check on 26 December 2026

The [seven focused checks](../testing_strategy.md#check-the-molecular-providers)
passed at `437b2f2` with the editable development sources MolSysViewer
`58d7d5cf72bad8e95f6933f8ba7b7d3bb6a3dcff` and MolSysMT
`8597cc76cd5079e2dac24475e328f6020f980a96`. This run reused local native
extensions and the Pytest Receptor 1.2.1 source.

In the shared `MolI_dev@3.14` environment, `python -m pip check` exited
with status 1. OpenFF Toolkit 0.19.1 lacked `openff-forcefields`,
`openff-interchange`, `openff-nagl` and `openff-nagl-models`.
The [isolated Forgejo environment](../../devtools/conda-envs/README.md#private-forgejo-provider-check)
omits that optional bundle. Use a disposable installation for dependency
qualification and check the installed origins there.

## ClustENMD on 26 December 2026

The [six replay records](2026-12-26-clustenmd.json) come from the local
development tree based on `ef376ef`. The file identifies the reviewed
code by SHA-256, the editable provider commits and the two loaded native
extensions. Use the [sampling commands](../anm_sampling_plan.md#hp35-convergence-and-seed-sensitivity)
with the recorded ProDy checkout and one CPU thread. The `output_sha256`
fields identify the original stdout JSON. The retained measurements cover
each representative. The raw archives and command logs stay outside Git.

| System | Nonbonded method | Iteration cap | Seeds | Converged | At cap |
| --- | --- | ---: | --- | ---: | ---: |
| 181L | Nonperiodic 1 nm cutoff | 4 | 11 | 0/4 | 4 |
| HP35 | Nonperiodic 1 nm cutoff | 2200 | 11 | 0/4 | 0 |
| HP35 | NoCutoff | 4 | 11 | 0/4 | 4 |
| HP35 | NoCutoff | 2200 | 11, 29, 47 | 12/12 | 0 |

The independent replay reproduced all 24 endpoint coordinates, energies
and minimization reports after reopening. The `cutoff` and `short` commands
exited with status 1 as expected under `--require-convergence`. The 181L
command requires the original four budget stops. The heating comparison
covers structure 1 of the seed 11 all-pairs run only.

The geometric run stores 162 Cα atoms on 181L, while the dynamics run
stores all 2612 atoms. The initial structure check now selects the archived
atom indices before comparing coordinates. The geometric, minimization,
integration and lineage commands passed on 181L after this adjustment.
All six saved ensembles passed the final atom-map check. Opening them in
Studio reproduced the 24 representative rows and six molecular views.

The `forgejo-3.14` declaration check passed for seven sources with the
accepted SDK at `c866f0a`. The measurements used the development checkouts.
At this check, `python -m pip check` found three missing dependencies of
OpenFF Toolkit 0.19.1 in the shared environment, namely `openff-forcefields`,
`openff-nagl` and `openff-nagl-models`.

The focused source selection passed 72 tests in 94.85 s with pytest-receptor
1.2.2. It includes the full refinement module, geometric sampling, Studio,
engine selection, the five provider checks and the two add-on controls.
There were five region overlap warnings and one bioassembly identifier
collision warning. The JSON lists the selectors under `focused_source_check`.
The full suite and installed wheel require a separate validation record in
[ElastNetMT #15](https://git.uibcdf.org/MolI/elastnetmt/issues/15).

## HP35 cutoff study on 26 December 2026

The [measurements](2026-12-26-hp35-cutoffs.json) record the working tree
based on `ef376ef`, including the updated reference scripts. The editable
providers and loaded extensions matched the preceding ClustENMD record.
The [protocol and results](../anm_sampling_plan.md#hp35-cutoff-diagnostics)
cover six force treatments on the same two proposals, before integration.
The original cutoff and all-pairs systems reproduced the corresponding
first-generation minimization reports above.

The two executions produced byte-identical native traces with 7936
callbacks each. All 2349 retained MolSysMT observations matched their
native counterparts exactly in both runs. For the 11 natural returns,
coordinates and energy after projection also matched exactly. The remaining
attempt reached 2200 callbacks. Its last raw observation was checked, but
the native trace stopped before projection. The JSON includes the trace
digest, per-phase measurements rounded to ten significant digits and
the CPU and Reference energy differences. Full traces stay outside Git.

The following selection passed 25 tests in 7.63 s with pytest-receptor
1.2.2 and one thread per numerical library. The offline tests need OpenMM.
The four reference commands also passed with the pinned ProDy checkout
on `PYTHONPATH`. The ANMD history matched all seven retained observations.
Both 181L commands reproduced the parent indices `[-1, 0, 0, 2, 1]`.

```bash
python -m pytest --receptor=llm -q \
  devtools/tests/test_clustenm_cutoff.py \
  tests/physical/test_refined_mode_path.py::test_optimizer_history_round_trip_preserves_unconstrained_results \
  tests/physical/test_refined_mode_path.py::test_constrained_convergence_uses_the_objective_gradient \
  tests/physical/test_refined_mode_path.py::test_representative_archive_rejects_inconsistent_optimizer_stop \
  tests/physical/test_refined_mode_path.py::test_representative_archive_preserves_unmeasured_convergence
python devtools/anmd_reference.py --case villin --mode 0 --max-iterations 12 --verify-history 2
python devtools/anmd_reference.py --case villin --mode 0 --max-iterations 4 --trace-optimizer
python devtools/clustenm_reference.py --lineage
python devtools/clustenm_reference.py
```

## Representative convergence on 26 December 2026

The [policy record](2026-12-26-representative-convergence.json) identifies
the working files based on `ef376ef`. The [earlier control](2026-12-26-clustenmd.json)
identifies the same editable providers and two native extensions.
The [policy](../anm_sampling_plan.md#require-convergence-before-integration)
was checked in two runs of each case with one CPU thread.

| HP35 input, seed 11 | Observations at rejection | Integrations | Result |
| --- | ---: | ---: | --- |
| 1 nm, full proposal set | 83 | 0 | First early return |
| 1 nm, proposal 5 in isolation | 160 | 0 | Second early return |
| All pairs, four-iteration limit | 4 | 0 | Budget exhausted |
| All pairs, 2200-iteration limit | — | 4 | Both representatives in each generation converged |

For reproduction, save these controls with the [pinned ProDy checkout](#reference-calculations-on-14-december-2026)
on `PYTHONPATH` and fresh archive paths.

```bash
python devtools/clustenm_reference.py --lineage --case villin --max-iterations 2200 --archive cutoff.npz
python devtools/clustenm_reference.py --lineage --case villin --no-cutoff --max-iterations 4 --archive short.npz
python devtools/clustenm_reference.py --lineage --case villin --no-cutoff --max-iterations 2200 --compare-heating --archive heating.npz
```

Use the saved coefficient rows, modes 0 and 2, 0.25 Å amplitude, 0.31 Å
cluster radius, average linkage, ProDy representatives, two generations
and two parents. The second rejection uses only coefficient row 5 because
the first rejection stops the complete run. Indices refer to the original
zero-based proposal axis.

Build the OpenMM system on the MolSysMT HP35 topology with the two
recorded force-field resources, HBonds and a nonperiodic 1 nm cutoff.
For the all-pairs controls set both NonbondedForce and GBSAOBCForce to
NoCutoff. Check the fingerprint against each archive before and after
sampling. Pass the system to `sample_conformations` with
`require_convergence=True`, four steps of 2 fs and the indicated iteration
limit. Count calls at `elastnetmt.dynamics.integration_endpoint`.

Each rejected report matched the corresponding archived report exactly.
The accepted NPZ reopened with identical coordinates, parent indices
`[-1, 0, 0, 2, 2]`, generations, seeds, reports and endpoint energies.
The seven Studio reopenings included all six earlier controls and this
strict result. All 14 generation rows, 28 representatives and seven
five-structure molecular views matched. Shared add-on discovery also
reported a missing optional `beartype` and an unrelated OpenCASTp import
of the removed `MolSysView` name. The ElastNetMT add-on loaded successfully.

The recorded selection passed 89 tests in 102.18 s with pytest-receptor
1.2.2. It includes the [policy tests](../../tests/physical/test_representative_convergence.py),
the 65-generation pagination check and the previous focused source selection.
There were five region overlap warnings and one bioassembly identifier
collision warning. This validation covers the development checkout only.

## 1TCD partner control on 26 December 2026

The [GNM record](2026-12-26-gnm-partner.json) gives the input digest,
selection, cutoffs, tolerance, versions, four comparisons and Ackredit
capture. The local Linux and Python 3.14 working tree was based on
`ef376ef`, with MolSysMT `942c8483c` and Ackredit `a95a95b`. Installed
version strings can differ from the source revisions in editable checkouts.
Run the [control](../../devtools/gnm_partner_reference.py) from the root.

```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 python -m devtools.gnm_partner_reference
```

Each row compares the same receptor atoms at bound coordinates. The
largest absolute difference between the centred covariance and the relaxed
reduction in reversed node order was below 4 × 10⁻¹⁵ after mapping back.
Use the recorded 10⁻⁹ tolerance across environments. The
[study plan](../binding_partner_effects_plan.md#1tcd-protein-partner-control)
explains the limits of the comparison.

## PDZ3 peptide control on 26 December 2026

The [PDZ3 record](2026-12-26-pdz3-partners.json) gives the nine input
hashes, observed peptide groups, settings, versions, per-structure
checks and Ackredit entries. This run used the same local source revisions
as the 1TCD control above. The [developer script](../../devtools/pdz3_partner_check.py)
reads local files only. Supply the original PDB files for 1BFE, 5HET,
5HEB, 5HED, 5HEY, 5HF1, 5HFB, 5HFC and 5HFF in one directory. Use the
[RCSB download format](https://files.rcsb.org/download/5HED.pdb) with
uppercase IDs and the lowercase `.pdb` extension. Verify the hashes before
comparing records.

```bash
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 python -m devtools.pdz3_partner_check /path/to/pdb
```

Use `structure_index=0`, blank or A alternate locations and author residue
numbers. The alternate-location rule omits two chain A Cα sites with
only location B, residue 297 in 5HEY and residue 298 in 5HFF. Water and
glycerol are excluded. The developer
check implements the formula independently using MolSysMT and ElastNetMT.
It reads no external notebooks at runtime.

The largest absolute error in a receptor pair fluctuation between the
full and relaxed calculations was below 2 × 10⁻¹¹. The quartet agreed
with the full-network principal minors within 1.1 × 10⁻¹³. Both checks
include the four additional T-2F comparisons on shared nodes. Use 10⁻⁸
as the cross-environment absolute tolerance. The independent Laplacian
check uses 10⁻¹². See the [review](../erman_mutation_binding_review.md)
for the discrepancy with Figure 4 and the limits of interpretation.
During the second plan revision, a fresh process reading all nine local
PDB files reproduced the archived JSON byte for byte, including the
Ackredit entries. Use the numerical tolerances above for other systems.

## Research controls on 26 December 2026

For [revision 2](../integrated_research_plan.md#p0-common-controls) the
following checks passed with Python 3.14.10 and NumPy 2.5.5. Run from the
repository root with one numerical thread. This checks the independent
spring example, uniform stiffness scaling, the incomplete observation
count and the contrast from the saved PDZ3 values. Molecular preparation,
DFND detection and the MBP study remain separate work.

```python
from fractions import Fraction
from pathlib import Path
import json

import numpy as np


def compliance(n):
    # Unit receptor edge and n mobile nodes with two springs each.
    w = np.zeros((2 + n, 2 + n))
    w[0, 1] = w[1, 0] = 1
    w[:2, 2:] = w[2:, :2] = 2
    h = np.diag(w.sum(axis=1)) - w
    force = np.array([1, -1] + [0] * n)
    u = np.linalg.pinv(h) @ force
    v = np.linalg.pinv(2 * h) @ force
    np.testing.assert_allclose(v, u / 2, atol=1e-12, rtol=0)
    np.testing.assert_allclose(
        v / np.linalg.norm(v), u / np.linalg.norm(u), atol=1e-12, rtol=0
    )
    return force @ u


x = np.array([compliance(n) for n in range(4)])
np.testing.assert_allclose(x, [1, 1 / 2, 1 / 3, 1 / 4], atol=1e-12, rtol=0)
np.testing.assert_allclose(np.diff(1 / x, n=2), 0, atol=1e-12, rtol=0)
assert abs(np.diff(x, n=2)[0] - 1 / 3) < 1e-12
assert abs(np.diff(x, n=3)[0] + 1 / 4) < 1e-12

calls = ["open", None, "open", "closed"]
hits = calls.count("open")
unknown = calls.count(None)
total = len(calls)
assert Fraction(hits, total - unknown) == Fraction(2, 3)
assert Fraction(hits, total) == Fraction(1, 2)
assert Fraction(hits + unknown, total) == Fraction(3, 4)

path = Path("devguide/validation/2026-12-26-pdz3-partners.json")
panel = json.loads(path.read_text())
for key, expected in [("results", -37.21160), ("t2f_common_nodes", -35.04135)]:
    rows = [panel[key][p] for p in ("5HED", "5HF1", "5HFC", "5HFF")]
    d = [r["R_330_372"] - r["R_330_372_without_peptide"] for r in rows]
    assert round(d[3] - d[1] - d[2] + d[0], 5) == expected
```
