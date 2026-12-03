# Implementation plan for the remaining ProDy and APOP workflows

## Baseline and scope

This plan starts at ElastNetMT `1d4ae61` on 2026-12-02. The reference checkouts
are ProDy `cfbbacc6` and APOP `2e57ce3`. The preceding scientific plan records
the implemented models, directional PRS, dynamic domains, empirical comparisons,
sampling and the controls that protect them. This plan adds nine independently
verifiable deliveries. Acceptance uses the local Linux `MolI_dev@3.14` source
environment. The distribution milestone and the biological interpretation of
1TCD remain in their existing plans. [ElastNetMT baseline](https://git.uibcdf.org/MolI/elastnetmt/commit/1d4ae61b7c25e85eada55d9d8d66106243115c0b) · [Scientific checkpoint](scientific_development_plan.md#local-implementation-checkpoint) · [Sampling plan](anm_sampling_plan.md) · [ProDy source](https://github.com/prody/ProDy/tree/cfbbacc60722074c9e91f802f04dba0caee2f1f9) · [APOP source](https://github.com/Ambuj-UF/APOP/tree/2e57ce3911bc4826bed7ffd28e6780b6c98cbfe7)

## Delivery order

| Order | What a user can do at acceptance | Starting point or dependency |
| --- | --- | --- |
| 1 | Rank fixed TopoMT pockets with ESSA or ESSA2 and reproduce a named APOP configuration | Existing residue scans, pocket memberships and fpocket descriptors |
| 2 | Obtain directional first-passage times and symmetric commute times between GNM nodes | Existing weighted contact graph |
| 3 | Apply the same PRS to a simulation covariance and an ENM on mapped atoms | Existing covariance-factor kernels and public MolSysMT PCA |
| 4 | Rank residues by their contribution to mechanical connectivity | Existing domain affinities and the assigned MolSysMT covalent graph |
| 5 | Calculate directed, net and lag-integrated entropy transfer in a GNM | Positive GNM spectrum and a declared relaxation law |
| 6 | Compare variability within and between labeled protein subfamilies | Existing family alignment and pairwise similarity matrices |
| 7 | Build a reproducible oriented membrane lattice for exGNM or exANM | MembraneMT preparation, MolSysMT assembly and existing environment reduction |
| 8 | Score and select previously sampled or newly generated structures against a cryo-EM map | Existing mapped sampling, a grid with spatial metadata and a density-scoring backend |
| 9 | Calculate scalar GNM observables from Hi-C contacts on a genomic bin axis | Coordinate-independent graph operations exercised in delivery 2 |

Start with deliveries 1 and 2. Include their examples in the development
checkout as each passes. Then prioritize 3 and 4. Work on 5 and 6 can use
their existing inputs independently. Scope the provider interfaces for 7
and 8 early so core work can continue on prepared fixtures. Count each row
once its public call, independent numerical control and saved-result replay
pass. At the baseline
the count for these new deliveries is **0 of 9**. Record the implementing
commit, executed selectors, reference input and remaining limitations here
at each checkpoint. The count measures accepted capabilities.

## Local implementation checkpoint

The nine deliveries have public source APIs and portable results in the Linux
Python 3.14 development checkout. The accepted count is **9 of 9 (100%)**.

| Delivery | Local result | Remaining acceptance work |
| --- | --- | --- |
| 1. ESSA, ESSA2 and APOP | Both ESSA orders on seven saved 3LKF pockets matched the pinned ProDy ranking functions on the same residue scores and LHD. Studio reopened the seven pocket rows. The 181L tryptophan scan exercised the ESSA2 result path. All three named APOP settings ran on 3LKF. At 10 Å the program's mean shifts matched to `2.12e-12` percentage points and the composite scores agreed. | Accepted. |
| 2. Passage and commute times | The full 162-node 181L GNM matched both ProDy conventions after transposing the first-passage matrix. Maximum absolute difference in first passage was `4.44e-12` steps. Analytic, weighted, unreachable and archive controls passed. | Accepted. |
| 3. Empirical PRS | Direct block arithmetic verifies the external covariance route, layouts, rank and physical force response. MolSysMT produced a rank-37 aligned covariance for 1L2Y. Studio reopened the detached response with its units. | Accepted. |
| 4. Mechanical bridging | On 181L the truncated inverse traces matched ProDy to `5.33e-13` with eight positive modes and matched affinity and links. For the μ-opioid table, restricting the graph to the 195 annotated residues and reporting the absolute perturbed trace over 19 positive modes reproduced the published values within `5.35e-5`. | Accepted. |
| 5. Entropy transfer | The 181L directed transfer matched ProDy to `4.05e-16` nats across three pairs and three positive lags. A Gaussian conditioning control covers direction, zero lag, the long-lag limit and the net integral. | Accepted. |
| 6. Subfamilies | The projections from 181L and 1L17 share 162 Cα sites. Their Hess overlap was `0.9410356688`, and the group angular matrix matched ProDy to `2.14e-14` radians. The unequal-group, singleton and archive checks passed. | Accepted. |
| 7. Explicit membrane | MembraneMT generated the 15 SC, 40 FCC and 14 SH sites on the 1K4C control. The ElastNetMT archive retained the recipe and provider bibliography. Rebuilding after a rigid transform preserved the node map and reproduced both reduced operators. The maximum matrix difference from ProDy was `2.49e-14` normalized spring units. | Accepted in the local source environment. |
| 8. Cryo-EM selection | Both the synthetic and deposited-map controls recovered the matching structure. On a common 1 Å rendering of the EMD-2984 crop, ProDy/TEMPy and ElastNetMT both retained only the matched 5A1A coordinates at a 0.30 cutoff. | Accepted. |
| 9. Hi-C GNM | On 50 VC-normalized GM12878 bins, the Cooler reader recovered the same regional operator and the 49 positive eigenvalues matched ProDy to `8.42e-12` in input contact units. The archive preserved the original intervals. | Accepted. |

The 1K4C control used the first 28 Cα atoms of the bundled MolSysMT structure,
centered at their centroid. The ProDy lattice used slab bounds ±6 Å, radii
4 and 15 Å, lattice radius parameter 3 Å and exclusion radius 4 Å, without
convex-hull exclusion. Both reductions used 14 Å contacts.

Run `python devtools/membrane_reference.py` with the development MembraneMT
and pinned ProDy checkouts importable. The control applies rotation vector
`[0.38, -0.52, 0.79]` in radians and translation `[1.3, -2.5, 1.7]` in nm
to the protein with MolSysMT. MembraneMT generates the oriented sites in
that coordinate system. `PreparedMembrane.from_lattice` preserves the
recipe and detached attribution. Reading the archive and rebuilding its
lattice reproduced the coordinate digest, retained atom indices and both
operators exactly. Against transformed ProDy controls the maximum differences
were `2.49e-14` for the operators and `8.47e-15` for the lowest five positive
mode projectors. The protein has an assigned chemical state and the archived
lattice carries geometric sites. [Reference replay](../devtools/membrane_reference.py)

For the μ-opioid comparison, read the 277 shared Cα sites in
`comm_res_4DKL_CA.pdb` and `comm_res_5C1M_CA.pdb` in their supplied order.
Form the affinity from the population distance deviations at a 12 Å
mean-distance cutoff. The weights match the stored SPECTRUS matrix within
`5.00e-7` before restricting either axis. Applying Eq. 4 to the full graph
gave an intact trace of `334.0426678` with the stored weights and matched
independent dense scores within `1.42e-12`. Those changes from the intact
trace have Spearman correlation `0.80774` with the published table.

To reproduce that table, restrict both axes of the affinity to the 195
annotated residues, protect the 188 sequence-neighbor pairs with consecutive
original residue IDs, and sum the inverses of the lowest 19 positive
eigenvalues after each perturbation. The intact trace on that subgraph is
`60.1028028`. `perturbed_trace` reproduces the published table with a maximum
absolute difference of `5.35e-5`. At four decimals 190 of 195 entries match,
and the Spearman correlation is `0.9999980`. The reconstructed result
retains the residue mapping and supplement fingerprint on archive replay.
`scores` remains the difference from the intact trace. Reproduce both
controls with `python devtools/bridging_reference.py PATH_TO_SUPPLEMENT.zip`.
The pinned ZIP SHA-256 is
`4166489f2d75592db7be501307f4f27c082d93c2d443d7365b27323bb215ea47`.
[Reference replay](../devtools/bridging_reference.py) · [Ponzoni et al., supplementary data](https://doi.org/10.1371/journal.pcbi.1005381.s003)

On the 162 Cα sites of 181L with a 15 Å ANM and all computed ANM modes,
the Spearman correlations between full and eight-mode bridging were `0.9911`
at 10 Å and `0.9961` at 12 Å. Changing the affinity cutoff from 10 to 12 Å
gave `0.9310` for the full trace and `0.9329` for the eight-mode trace.
All perturbations stayed connected. With the ANM spectrum already computed,
the four runs took 0.50–0.52 s each. On 277 μ-opioid nodes and 195
perturbations, three alternating one-thread runs gave median times of
3.31 s for the original per-site sparse edits and eigensystem route and
1.48 s for the batched Rust eigenvalue-only route.

The cryo-EM crop is XYZ voxel slices `[170:206, 168:204, 92:128]` from the
deposited map. Voxel spacing is 0.637 Å and the header origin is zero. The
crop keeps 490 protein heavy atoms. The decoy translation in XYZ is
`[7, −6, 5]` Å and the Gaussian FWHM is 2.2 Å. The SHA-256 digests are
`0194f44cb28f2a8daa5d477d25852de9cc81ed093487de181ee4b30b0d77ef90`
for the downloaded map and
`f47024feb90df86618e1cbf9867504cc13df8b5d87d01b70a3abf54251d52514`
for the deposited CIF. The cropped XYZ density digest uses calculation
values cast to little-endian float64 and is
`35fc29cbee25e9aab028740f1f182c20bf6312e5d647d2095e0eaf623faf94b3`.
[EMD-2984](https://www.ebi.ac.uk/emdb/EMD-2984) · [PDB 5A1A](https://www.rcsb.org/structure/5A1A)

For the ProDy/TEMPy comparison, linearly resample that crop to 23 voxels
per axis at 1 Å spacing and express its origin as zero by translating the
model coordinates by the same offset. Use the full crop in each Pearson
correlation, equal atom weights and the same 2.2 Å Gaussian FWHM. The pinned
ProDy filter with BioTEMPy 2.1.1 gave correlations of `0.58918` and `0.00664`.
ElastNetMT gave `0.58422` and `0.01619` on that common grid. Each retained
proposal 0 alone at a threshold of 0.30. The renderers use different voxel
deposition and boundary treatments. [ProDy map filter](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/clustenm.py#L856) · [TEMPy2](https://doi.org/10.1107/S2059798320014928)

The Hi-C control used Straw byte-range reads on
`GSE63525_GM12878_insitu_DpnII_combined_30.hic`, using `observed VC`, both
axes `22:25000000:30000000`, and `BP 100000`. The 1,326 exported rows had
SHA-256 `b5096050a1c75d32b0bb107db4d362d28328199c1bf510ab258942e9523256b0`.
Restrict both axes to the half-open interval to retain 1,275 upper-triangle
records including the diagonal. The prepared Cooler control kept those VC
values unchanged and did not apply a second normalization. [GEO GSE63525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525) · [Straw source](https://github.com/aidenlab/straw)

The source suite excluding heavy tests returned 433 passes and three
failures in the generalized ANM sampling metadata assertion, constrained OpenMM
refinement and Studio's asynchronous source-change test. The two assertion
failures reproduced with the baseline Python source and the rebuilt native
extension. In both baseline and expansion, the Studio timeout also
reproduced in a direct console exercise where the owner-loop callback
was drained only at the timeout. These failures were open at that checkpoint. The 25 focused
checks for the new APIs, related analyses and detached Studio reopening
passed with the rebuilt release-profile Rust extension. Ackredit observed
reused references in the same session and reloading a result preserved its
original attribution. The Cooler reader used a temporary Cooler 0.10.4
installation.

The final focused Linux Python 3.14 run passed 80 ElastNetMT checks, with
the Cooler integration skipped in that environment and the known Studio
timeout deselected. The timeout recurred in an isolated retry. MembraneMT
passed nine checks and the pinned ProDy and Ponzoni replays passed.

### Development source tag 0.3.0

`0.3.0` captures the nine accepted deliveries on the internal Forgejo source
route. The optional automatic lattice workflow uses MembraneMT at
`605a7d57c21c101d6b75cb7a422958968699b1ef`. That revision provides
`prepare_membrane_lattice` and `rebuild_membrane_lattice`. Archive replay
with stored sites uses the regular ElastNetMT dependencies. The version
identifiers apply to the Python distribution and development source snapshot.
Native-package qualification remains tracked under the
[distribution plan](pending_proposals/noarch_distribution_adoption.md).
[MembraneMT source revision](https://git.uibcdf.org/MolI/membranemt/commit/605a7d57c21c101d6b75cb7a422958968699b1ef)

The implementation at `f003d1b` was installed in an isolated editable
environment on Linux x86_64 with Python 3.14.10 and Rust 1.100.0. The
installed metadata and imported package both reported `0.3.0`. The Rust
extension loaded from that checkout and had SHA-256
`c492f71c90b87d7d461fab6939ca70af7d82bf2e7e13e7eeb32ed0f933a2cb76`.
The 62 developer-tool tests passed with the reviewed MolSysSuite SDK
`c866f0aa85f5fa0aec91973421eb23080daefdcc`. Sphinx built the documentation
with warnings treated as errors and notebook execution disabled.

### Stabilization and AlloMT receiving check, 2026-12-03

The earlier Gaussian-variant assertion concerned sampling a generalized ANM.
The harmonic term record includes `weight_unit: None` for a normalized
weight. The sampling guard now verifies that field after the archive round
trip. All 21 tests in `test_refined_mode_path.py` passed with the local
MolSysMT source at `cc7242edd4748f6d83f74e2cabb46cee3dcdf35d`, including the
direct comparison with MolSysMT minimization on 181L and the constrained
restart and budget cases. The earlier refinement failure did not recur on
this stack.

The Studio source-change test passed with the original five-second limit
outside the restricted tool sandbox. A minimal `asyncio` worker-thread
probe reproduced the delay inside the sandbox, where the selector wakeup
socket returned `EPERM`. The callback arrived on the next timer wakeup.
[Sampling guard](../tests/physical/test_mode_sampling.py) · [Refinement checks](../tests/physical/test_refined_mode_path.py) · [Studio guard](../tests/integration/test_addon_studio.py)

The 3LKF receiving check loaded seven fixed pockets through TopoMT
`0c0ccf341215dd16d9c1e214f2f68ef31c0f5bc0` and used a 292-node, 10 Å
Cα GNM. AlloMT `024116cecd5d58f6f0fff49e773fe166b5efc91d` consumed the
reopened ESSA scan for the mean shifts of the 76 pocket residue groups.
Its `assess_sites` API received both reopened pocket rankings as `SiteScore`
records, preserving each pocket's atom selection, its modeled Cα nodes,
rank availability, and residue coverage. The ESSA maximum order was
`POC-3`, `POC-2`, `POC-5`, `POC-1`. The median order interchanged `POC-2`
and `POC-5`. The bounded ESSA2 check rotated five native tryptophans and
returned `POC-1`, `POC-4` for both orders. Only one of ten and two of nine
groups were scored in those pockets, respectively. The check establishes
the receiving contract on this prepared cohort. [3LKF replay](../devtools/pocket_handoff_reference.py)

To reproduce the receiving check in the local development environment:

```bash
PYTHONPATH=../allomt/src python devtools/pocket_handoff_reference.py \
  ../topomt/topomt/data/fpocket4/sample/3LKF.pdb \
  ../topomt/topomt/data/fpocket4/sample/3LKF_out
```

This run used the `0.3.0` Git source. The existing editable metadata in the
shared Python environment still reported `0.2.0`. The isolated editable
installation above verified the `0.3.0` distribution version separately.

## 1. Pocket ranking with ESSA, ESSA2 and APOP

The proposed `rank_essa_pockets(scan, pockets)` takes a `ModeShiftScan`
from ESSA or a `RotamerScan` from ESSA2. Read each method's own per-residue
score. Resolve pockets to original MolSysMT `group_index` values and give
each distinct group equal weight. Keep the existing mean aggregation callable. Return
the maximum, median, contributing and missing groups, coverage, original
local hydrophobic density (LHD), its cohort z score, and both rank orders.
TopoMT owns pocket detection and fpocket descriptors. AlloMT can consume
the mechanical rankings and evaluate biological hypotheses separately.
[ElastNetMT scans](../elastnetmt/scans.py) · [ESSA paper](https://doi.org/10.1016/j.csbj.2020.06.020) · [fpocket paper](https://doi.org/10.1186/1471-2105-10-168)

Implement a named ProDy profile. Standardize LHD across the declared eligible
pockets using population variance. If at least `floor(n_pockets / 4)` have
nonnegative LHD z scores, retain scores at or above zero. Otherwise use the
85th percentile. Order each retained list by its ESSA maximum or median
rounded to one decimal, then LHD z rounded to two. Preserve full precision
in the result and input order for exact ties. Report exclusions explicitly.
Missing descriptors or unmapped pockets get a reason and keep their available
statistics. Mark a constant LHD cohort as having undefined standardized
screening, with the raw ESSA and LHD values inspectable. Record which pockets
entered each standardization. [ProDy ESSA ranking](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/essa.py#L536) · [ProDy ESSA2 ranking](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/essa2.py#L764)

Expose the existing APOP settings by name in Python and Studio. The **reference
program** uses an isolated Cα GNM, a 10 Å cutoff by default, unit background
springs, weight 10 for every within-pocket pair, five reference modes, nine
candidates and independent maximum-absolute-overlap matching. The **published
window** uses five and fifteen. Record the matching rule chosen with that
window. The **ElastNetMT default** uses five and fifteen with one-to-one
matching. Validate a supplied model against the selected recipe. Preserve
explicit parameter calls and replay older Studio recipes using their recorded
values. Persist the effective graph, matching settings and pocket cohort.
With both programs set to 8 Å and independent 5/9 matching on seven fixed
3LKF pockets, the largest observed difference in mean eigenvalue shift was
`8.73e-12` percentage points. Retain that control and add a run at the
program default of 10 Å. With original fpocket LHD supplied, reproduce the
composite APOP score from the standardized mechanical and hydrophobic terms.
[APOP paper](https://doi.org/10.1093/bioinformatics/btad275) · [Program scoring](https://github.com/Ambuj-UF/APOP/blob/2e57ce3911bc4826bed7ffd28e6780b6c98cbfe7/src/allostery.py#L212) · [3LKF evidence](modernization_plan.md#reuse-work-across-sparse-pocket-perturbations)

**Acceptance.** Construct pockets whose mean, median and maximum give
different orders. Exercise both LHD cutoffs, ties, shared residues, partial
coverage and undefined LHD. Compare both ESSA lists with ProDy using identical
finite scores, pocket memberships and descriptor values. Include an actual
ESSA2 result on 181L and a 3LKF run with saved TopoMT pockets. Reopen the
rankings in Studio and reproduce each named APOP recipe through Python.

## 2. First-passage and commute times

The proposed `passage_times(model, sources=..., receivers=...)` takes a GNM
with a nonnegative, weighted, undirected graph. Define `H[i,j]` as the expected
number of steps from source i to first reach j. Return the commute time
`H[i,j] + H[j,i]` and the component labels. Self-passage is zero. Distinct disconnected nodes
have infinite passage time and an explicit unreachable flag. A positive
uniform rescaling of all edge weights must preserve the result.
[Chennubhotla and Bahar](https://doi.org/10.1371/journal.pcbi.0030172) · [ProDy reference](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/analysis.py#L823)

For a destination j, ground its node and solve the component Kirchhoff
system with the weighted degrees as right-hand side. Reuse factorizations
or complete spectral information when profitable, and support selected
pairs without first allocating an all-pairs output. Full first-passage
times require the full graph even when a user has previously requested
only a few vibration modes.

**Acceptance.** On the three-node path, end to center takes 1 step, center
to that end takes 3, and the commute takes 4. Check a weighted asymmetric
passage example, an isolate, permuted axes and restricted queries. Compare
against an independent absorbing-chain recurrence, the effective-resistance
identity for commute times and both ProDy methods on a connected 181L GNM.
Transpose the ProDy result into ElastNetMT's source-row convention for this
comparison. Report step counts in Studio.

## 3. PRS from an external covariance

Accept a covariance matrix or a PCA eigensystem with an ordered reference
atom map, component layout, units and alignment convention. Start with
unweighted Cartesian displacements in length units. Accept rank-deficient
positive semidefinite inputs and expose the retained rank, tolerance and
mode window. Reject ambiguous axes, materially negative eigenvalues or
asymmetry beyond numerical tolerance. Require a complete eigenspace at a
requested PCA window boundary and identify the affected modes if a degenerate
cluster is split. A scalar covariance needs an explicitly declared scalar
node observable. [Existing empirical comparison](../elastnetmt/empirical.py) · [ProDy covariance input](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/pca.py#L32)

Provide a convenience route from a MolSysMT ensemble. Reuse its alignment
and PCA and the existing conversion from component-major PCA vectors to
node-major Cartesian vectors. For empirical eigenvalues v, the covariance
factor is formed with sqrt(v). Feed it to the Rust PRS block contraction
already used for ENM. Expose the same source and receiver axes, normalization,
self-response and undefined-value conventions. The isotropic raw Cartesian
score contracts the squared covariance block and divides by three. With C
in nm² this score carries nm⁴, and row-normalized PRS is dimensionless.
For a physical displacement under a molar force,
use the equilibrium linear response C f/(RT), with an explicit temperature,
force and compatible units. [Atilgan and Atilgan](https://doi.org/10.1371/journal.pcbi.1000544) · [Existing PRS kernel](../rust/src/analysis.rs)

**Acceptance.** For known diagonal, coupled and low-rank covariances,
compare with direct Cartesian block multiplication. An ANM thermal covariance
re-imported on the same axis must reproduce the normalized PRS and the
calibrated response to a specified force. Verify coordinate permutation,
rotation, Å² versus nm², a zero-variance node and a split degenerate mode
cluster. On the 1L2Y ensemble compare direct centered-coordinate covariance
with the MolSysMT PCA route, then reopen the empirical and ENM results in
Studio for a mapped comparison.

## 4. Mechanical bridging scores

Reuse the sparse affinity graph from `dynamic_domains`. Expose its origin
and parameters. Support the existing longitudinal ANM distance variance
and an observed-ensemble option using MolSysMT inter-residue distances.
The published ensemble construction takes Cα neighbors within 12 Å in
mean distance. Its Gaussian weights use the standard deviation of each
distance and the mean of those deviations over eligible pairs. Record the
affinity scale, cutoff, diagonal convention and connected component.
[SPECTRUS](https://doi.org/10.1016/j.str.2015.05.022) · [ElastNetMT partition](../elastnetmt/domains.py)

For each selected residue remove its nonbonded couplings. Preserve pairs
joined by an assigned covalent bond, including peptide links and assigned
disulfides. Record the retained pairs. ProDy protects immediate neighbors by
array position, so compare on a continuous chain with matched protected links.
Recompute degrees and the symmetric normalized Laplacian. Equation 4 of Ponzoni
et al. defines the score as the perturbed sum of inverse positive
eigenvalues minus the intact sum. Store both sums, their difference and
the zero-mode counts. Offer an explicitly labeled truncated window.
ProDy's reference routine sums a low spectral window and optionally filters
outliers and shifts the profile by its minimum. Compare that convention
on a common affinity matrix and expose any such transformation separately.
Report perturbations that disconnect a component and give the connected
cases their own ranking. [Ponzoni et al., equations 1–4](https://doi.org/10.1371/journal.pcbi.1005381) · [ProDy MBS](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/domain_decomposition/spectrus.py#L57)

**Acceptance.** Compare every perturbed score with direct dense eigenvalues
on a small two-domain graph. Exercise a site with only protected links,
chain breaks, bonded crosslinks and reordered atoms. Match the affinity
matrix and spectral window in the ProDy control. On 181L report full versus
truncated rankings, rank changes with the cutoff and wall time for selected
sites. Compare one mapped receptor profile with the annotated data deposited
by the authors, recording included sites and any differences in the input
ensemble. [Ponzoni et al., annotated profiles](https://doi.org/10.1371/journal.pcbi.1005381.s003)

## 5. GNM entropy transfer with a declared lag

Use the overdamped harmonic GNM correlations at zero lag and at lag τ.
For a normalized model the positive mode with eigenvalue λ contributes
in proportion to exp(−λτ)/λ in reduced time. A physical time axis needs
a calibrated relaxation rate. For source i and receiver j calculate half
the natural logarithm of the ratio of two conditional variances of the
future j displacement. Condition first on present j, then on present j
and i. Return directed transfer in nats, its antisymmetric difference,
and optionally the integral of that difference over the recorded lag grid.
Label the time convention and integration units. Batch requested pairs and
lags, reusing the same spectrum. [Hacisuleyman and Erman](https://doi.org/10.1002/prot.25272) · [ProDy implementation](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/entropy.py#L17)

**Acceptance.** Check conditional variances independently using a joint
Gaussian covariance on a small weighted GNM. Test nonnegative directed
transfer within numerical tolerance, antisymmetric net transfer, independent
fluctuations, equivalent nodes and decay at long lag. Specify the zero-lag
limit or an undefined status for singular conditioning. Compare finite
directed values with `calcEntropyTransfer`. Verify the integral by explicit
quadrature of forward minus reverse. The pinned aggregate routine integrates
the directional matrix directly. A saved result must reproduce the curve,
window and units for any selected pair.

## 6. Comparisons between subfamilies

Extend `family_signatures` with an operation that groups an existing result
by member labels. Use its aligned common core, pairwise covariance overlaps
and RMSIP values. Report the member labels, mode window, mean, dispersion
and number of contributing pairs within and between every pair of groups.
Use unordered distinct within-group pairs by default. A singleton has zero
such pairs and an undefined mean. Expose an explicit self-pair option for
comparison with ProDy, which includes its diagonal. Report overlap and
distance with their definitions. [SignDy](https://doi.org/10.1093/molbev/msz102) · [ElastNetMT family signatures](../elastnetmt/signatures.py) · [ProDy subfamily comparison](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/signature.py#L2085)

Provide a named Hess spectral-overlap metric for the ProDy comparison.
ElastNetMT's existing covariance overlap uses singular values of the cross
product of covariance factors. ProDy's Hess overlap weights squared modal
overlaps by square roots of the variances. These metrics can differ for
noncommuting covariances. Calculate the requested pairs from the aligned
modes when the stored family result lacks that metric. For ProDy's angular
distance apply arccos to each pair before averaging. [Hess](https://doi.org/10.1103/PhysRevE.65.031910) · [ProDy spectral overlap](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/compare.py#L262)

**Acceptance.** Check hand-calculated group means and pair counts on unequal
groups with a singleton. Verify invariance to member order, rigid rotation
and mode sign. Use two rotated anisotropic covariances to exercise both
metric definitions. Compare with ProDy using the same members, windows, self-pair
and small-group policy. Exercise the existing 181L/1L17 alignment and an
alignment with a deletion. Studio should open the group matrix and identify
the member pairs behind each cell.

## 7. Automatic membrane lattices for exGNM and exANM

Specify oriented slab bounds, center, in-plane reference direction, inner
and outer radii, lattice spacing, lattice type and exclusion policy. MembraneMT
owns membrane-specific preparation.
Coordinate access and construction of the molecular environment belong to
MolSysMT. ElastNetMT consumes prepared nodes through `explicit_environment`
and owns springs, coupling to the protein and reduction. The public
`membranemt.prepare_membrane_lattice` provides the lattice, its basis and its
exclusion metadata. `membranemt.rebuild_membrane_lattice` reconstructs the
ordered sites using the archived recipe and matching source coordinates.
[MembraneMT scope](https://git.uibcdf.org/MolI/membranemt/src/commit/31b4788e3f1a83043abf5159552bfe6e0b202e2a/README.md) · [Membrane ENMs](https://doi.org/10.1016/j.bpj.2012.02.028) · [ProDy lattice builder](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/exanm.py#L41)

The receiving interface takes the source system, structure index, selection,
oriented slab, lattice geometry and exclusion distance. Return the sites
in the source's Cartesian coordinates, a right-handed basis with in-plane
directions followed by the normal, a unit-bearing center, and the effective
lattice parameters and exclusion rule. Use `PreparedMembrane.from_lattice`
and check it by reopening its archive. Coordinate-only
inputs use public MolSysMT operations to create independent lattice sites at
coupling when the source carries assigned chemistry.

**Acceptance.** Compare simple cubic, face-centered cubic and simple
hexagonal node sets with ProDy in a common orientation, origin and exclusion
convention. Test rotation, translation, protein overlap and a hollow region.
On the bounded 1K4C control, feed matched nodes into exGNM and exANM and
compare the reduced Kirchhoff/Hessian and positive eigenspaces. Rebuild the
same lattice and node map from the saved recipe through the provider.

## 8. Selecting sampled structures against a cryo-EM map

First score a fixed ensemble from `sample_modes` or `sample_conformations`.
Accept a density grid with axis order, voxel spacing, origin, mask and
resolution. Use public MolSysMT operations for the molecular selection and
coordinates. Use a supported map reader and density backend for model
blurring and map comparison. Record their versions and the exact correlation
and masking convention. ElastNetMT owns the association of each score with
its proposal, mode coefficients, source structure and parent. Then expose
selection during generational sampling, with a recorded threshold, reference
score, seed and bounded replacement budget. Keep scores and rejection reasons
for every attempted structure. [ProDy ClustENM filtering](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/clustenm.py#L856) · [MDeNM-EMfit](https://doi.org/10.1021/acs.jcim.9b01148) · [TEMPy2](https://journals.iucr.org/d/issues/2021/01/00/qr5003/index.html)

**Acceptance.** Generate a synthetic map from one of two known structures
and recover the matching one. Test jointly translated map/structure,
permuted grid axes, a displaced structure, an empty mask and constant density.
Compare scores and retained proposal IDs on the same inputs with the pinned
ProDy/TEMPy route. Use a bounded crop from the deposited β-galactosidase
map and model, documenting the crop, transform, processing and checksums.
Where independent half-maps are available, select on one and report the
held-out score on the other. [EMD-2984](https://www.ebi.ac.uk/emdb/EMD-2984) · [PDB 5A1A](https://www.rcsb.org/structure/5A1A)

## 9. GNM from a Hi-C contact map

Accept a symmetric nonnegative dense or sparse contact matrix and an ordered
bin table with assembly, chromosome and half-open genomic coordinates. Read
a bounded region through an existing Hi-C format provider. Record the bin
size, coordinate origin, balancing method, map source and missing-bin mask. Distinguish measured
zero contacts from unavailable bins. Remove self contacts for the graph and
form the Kirchhoff matrix as degree diagonal minus adjacency. Reuse the
scalar graph and spectral kernels and report the components and zero modes.
Return profiles, correlations and passage times on the original **bin axis**.
Studio Results can display a labeled matrix without a molecular structure.
[Chromosomal GNM paper](https://doi.org/10.1093/nar/gkx172) · [ProDy Hi-C implementation](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/chromatin/hic.py#L183)

**Acceptance.** For a hand-built contact map, compare the Kirchhoff matrix,
positive eigenvalues, fluctuations and passage times against dense arithmetic.
Cover a gap, a nonzero contact diagonal, a disconnected component and a bin
permutation. Compare against ProDy on the same masked and normalized data.
Use 100 kb bins from the GM12878 Rao dataset, for example the 50-bin hg19
chr22 interval `[25000000, 30000000)` in zero-based coordinates. Pin the
accession, file, region and checksum with the fixture. Reopen the result and
recover each bin's original interval.
[Rao et al. dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525)

## Completion evidence for each delivery

- Put the numerical core for new ENM operations in Rust. Reuse the existing
  sparse, covariance and PRS kernels where their contracts match. Python
  handles labeled axes, MolSysMT calls and presentation. Use ArgDigest for
  public inputs, PyUnitWizard for physical quantities, DepDigest for optional
  readers and engines, and SMonitor for actionable diagnostics. If a needed
  public molecular operation is missing, report the smallest reproducer and
  required semantics to MolSysMT and link the consumer work. Apply the same
  handoff to MembraneMT or TopoMT for their respective operations.
- Supply a Python example, a versioned result or recipe that reopens in a
  fresh process through the appropriate existing reader, and a Studio result
  view appropriate to its axes. Retain units, masks, effective options,
  provenance and input mappings. Molecular results identify the source
  structure, assigned chemical state where relevant, and original atom or
  group indices. A masked genomic result carries its bin table. Update the
  model catalogue and analysis guide as each public workflow lands. Use Ackredit for the paper and
  implementation actually used, including optional provider methods. Reopening
  must preserve the original attribution. [Catalogue](../docs/contents/user/models/catalogue.md) · [Analysis guide](../docs/contents/user/models/analysis_workflows.md) · [Ackredit contract](../ACKREDIT_GUIDE.md)
- Establish the scientific check before optimizing. For each numerical
  feature keep a small independent calculation and a matched reference
  case. Check a relevant failure or undefined quantity. Compare degenerate
  eigenspaces by their projectors. Record tolerances, versions, input
  checksums and mismatches. For expensive paths compare selected and full
  requests at the same precision with one numerical thread, reporting
  preparation time, solve time and peak memory. A source checkpoint records
  the actual passing selectors, warnings and any deferred provider operation.
