# ElastNetMT modernization plan

Build a Rust numerical core for elastic network models (ENMs) and expose it
through a consistent Python API. The first integrated result will let TopoMT
and AlloMT compare mechanical responses and pocket scores across the 1TCD
dimer and its isolated chains. The same core will support the wider model
family and larger systems. [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10) ·
[AlloMT workflow](https://git.uibcdf.org/MolI/allomt/issues/2)

## Scope and completion environment

The target is a validated checkout in the current Linux development environment
with Python 3.14, using the locally built Rust extension and the local
MolSysSuite providers. Continue using that checkout for scientific work after
completing this plan. Measure progress against the local acceptance criteria
below.

Native package qualification on every platform and Python version, including
Linux with Python 3.14, and package publication belong to a future distribution
milestone. Component support and distribution evidence are tracked in the
[distribution plan](pending_proposals/noarch_distribution_adoption.md) and the
[Python qualification plan](pending_proposals/adopt_required_python_314.md).

## Current implementation priority

See the [development checkpoint](CHECKPOINT.md) for the latest tested
revisions and the [roadmap](roadmap.md) for the next convergence study.

The active deliverable is the reusable ElastNetMT infrastructure. Continue
the model family, numerical core, conformational tools and MolSysSuite
interfaces in the local Linux/Python 3.14 checkout. Verify the core with small
analytic networks, synthetic molecular inputs and independent calculations.
Use 181L and 1TCD as bounded software examples when they exercise an affected
contract. The 1TCD demonstration follows the reusable implementations.
[Public analysis guide](../docs/contents/user/models/analysis_workflows.md).

The 181L cavity and screening study remains deferred. Its results are
available as prior evidence in the [sampling and atomistic reconstruction
plan](anm_sampling_plan.md). The [integrated research plan](integrated_research_plan.md)
sets out separate controls for mutations, binding partners, interfaces and
pocket tracking. Those controls can proceed independently of that screen.

The source controls cover periodic image shifts, analytic force response and
covariance, Schur relaxation with and without environment inertia, mapped
pocket and residue scans, rigid blocks, internal-coordinate invariance and
seeded conformational sampling. An eight-node isolated control reproduces the
GNM and ANM matrices, covariance and normalized PRS from ProDy 2.6.1 within
`2.2e-15` absolute error. The TopoMT handoff uses seven saved fpocket results
on 3LKF with both the mechanical and original hydrophobic terms. The viewer
test reopens a saved PRS result and renders the mapped receivers. The 3LKF
example calculates PRS on the five reference modes retained by the pocket
scan. A fresh MolSysViewer process opens both archives, highlights the 18 Cα
sources of POC-2 and colors 292 receivers. Both results retain the original
Ackredit payload. With the same 5/9 mode windows and independent matching, dense
and sparse scores differed by at most `4.53e-13` and normalized PRS by `1.56e-9`.
On one CPU, preparing TopoMT and the model took 2.60 s, scanning seven pockets
took 0.63 s, and five repeated PRS queries had a median of 5.73 ms. The scan
made eight sparse solves. All five response queries reused its reference solve.

The public ENM APIs include a sparse low-mode solver, portable PRS results,
aligned family signatures and atomistic conformer refinement through
MolSysMT. `TensorialNetworkModel` exposes stretch, contact-angle bending and
backbone twist with explicit squared-length ratios and Rust assembly.
`SecondaryStructureSpring` weights GNM and ANM contacts using MolSysMT's
peptide links, full DSSP assignments and Rust contact classification.
Adaptive ANM, conformer sampling and explicit environments preserve the source
peptide paths and assignments across atom extraction. Each reconstructed
network evaluates the geometry of its own structure.
These routes can be exercised independently of the consumer pilot.
ESSA2 can prepare bounded tryptophan proposals through MolSysMT, with
PDBFixer for substitutions and a configurable intergroup distance screen.
The 1TCD example covers both chains in the full, relaxed and isolated models,
including cross-chain responses and mapped fluctuation profiles. Larger GNM
and ANM controls measure time, peak memory and spectral accuracy in the
same local environment.

### Local completion record

The [181L–benzene example](../examples/ensemble_interface_181l.py) delivers the
[fixed-pose ensemble handoff](#fixed-pose-ensemble-handoff) with native
molecular and interface files, a portable report and MolSysViewer exports.
The [ionic interface control](#ionic-interface-ensemble) qualifies the native
ionic handoff with an explicitly prepared peptide and acetate.
The [prepared ESSA2 comparison](#prepared-essa2-reference-comparison)
qualifies the scoring kernel against ProDy on matched geometries. The
[automatic tryptophan scan](#automatic-tryptophan-scan) adds bounded molecular
preparation for selected residues.

1. The 1TCD example and notebook cover within-chain and cross-chain PRS, plus
   full, relaxed and isolated fluctuation profiles for both chains.
   [1TCD verification](#mapped-cross-chain-response-and-fluctuations)
2. The local sparse measurements cover sixteen cases, including 6,000-node
   GNMs and 1,200-node ANMs, plus a complete four-pocket scan.
   [Sparse benchmark](benchmarks/sparse_local_completion.md)
3. The locally built Rust extension and Python package were exercised in
   Linux with Python 3.14. The 357 Python tests, Rust tests, strict Clippy,
   Ruff, strict Sphinx build and the 1TCD notebook with MolSysViewer passed.
   The development environment passed `pip check`.

#### Development checkpoint, 2026-11-25

This source checkpoint captures the completed local plan on the private
Forgejo `main` branch. The validation used Python 3.14.10, the local Rust
extension, and local checkouts of MolSysMT, TopoMT, MolSysViewer and Ackredit.
The [machine-readable benchmark record](benchmarks/sparse_local_completion.json)
retains the timing samples, memory measurements, numerical errors and build
identity. The strict Sphinx build and the executed 1TCD notebook were checked
separately. The notebook reads the generated PRS and fluctuation files and
produces the MolSysViewer scene.

To continue scientific work, use the existing development environment and
rebuild the extension after changing Rust sources. To reproduce the 1TCD
results from the repository root, run
`python -m examples.subsystem_prs_1tcd OUTPUT_DIRECTORY` and open the
[companion notebook](../examples/subsystem_prs_1tcd.ipynb) on that output.

Forgejo reported no Actions tasks after receiving the
[source checkpoint](https://git.uibcdf.org/MolI/elastnetmt/commit/2533e2689bb97a563347c6bdb4f636af542ec2c6).
Hosted checks, installed-matrix evidence and public delivery remain work for
the [component qualification milestone](https://github.com/uibcdf/elastnetmt/issues/19).
The repository's [CI workflow](../.github/workflows/CI.yaml) defines the
source and installed checks to verify on the exact candidate.

### Sampling and 181L source checkpoint

The sampling checkpoint includes Cartesian and scalar mode sampling,
replayable ensembles, restrained minimization, guided dynamics and umbrella
windows. The 181L examples exercise the handoffs to BindingMT,
PharmacophoreMT and TopoMT. The sampling plan retains the experimental
calibration and the projected mode candidates for the deferred study.
[Sampling and atomistic reconstruction plan](anm_sampling_plan.md).

Development verification uses Linux with Python 3.14.10. The editable
installation compiles the Rust extension from source, and an independent
import check confirms that Python loads the extension from the editable
checkout. The native resource inventory covers the new modules and retains
the historical noarch inventory separately. Hosted matrices and public
delivery remain tracked by the component qualification milestone.
[ElastNetMT qualification](https://github.com/uibcdf/elastnetmt/issues/19).

### Local closure evidence, 2026-11-28

The working tree on `51d23498e8683ead7984b1c27a70268a656b0473` completed
the local modernization checks on Ixtlilton. The source manifest SHA-256
under the user unit was
`bf84439b2917cd2191c1142449fd205ac9028be080aadf1aac996844f832a8f6`.
Its per-file digests matched the preflight and 181L replay manifest. Locale
ordering accounted for the differing whole-manifest hashes.

The run used Linux x86_64, Python 3.14.10, pip 26.2.2, Rust 1.100.0,
Clippy 0.1.100 and OpenMM 8.6.1. The editable prefix inherited the
`MolI_dev@3.14` providers. These included MolSysMT `b8208fe8d`, LinDelInt
`459f198` with local edits, and Ackredit `a95a95b`. Fresh Python package
metadata resolved to the task-owned editable prefix. Imports from a clean
directory resolved both the Python source and the newly built Rust extension
to the candidate checkout. The rebuilt native SHA-256 was
`64fd8de8420baf39822e9ff9e114b4ab3c72f0ffa12d88697c5b6cca038d84d7`.

| Check | Outcome |
| --- | --- |
| `python -m pip install --no-deps --editable .` followed by import checks and `python -m pip check` | Passed in the task-owned prefix. |
| `python -B -m pytest --receptor=llm tests devtools/tests` | All 347 tests in `tests/` passed. The combined invocation returned exit 1 because the developer tests needed the pinned shared SDK. |
| `python -B -m pytest --receptor=llm devtools/tests` | All 62 passed after supplying the immutable MolSysSuite SDK at `c866f0aa85f5fa0aec91973421eb23080daefdcc`. The declared dependency routes and generated environments also passed. |
| `cargo fmt --manifest-path rust/Cargo.toml --check` | Passed. |
| `cargo clippy --locked --manifest-path rust/Cargo.toml --no-default-features -- -D warnings` | Passed. |
| `cargo test --locked --manifest-path rust/Cargo.toml --no-default-features` | All three Rust tests passed. |
| `python -m sphinx -n -W -b html -D nb_execution_mode=off docs OUTPUT_DIRECTORY` | Passed. |
| Ruff, `git diff --check`, and the developer-guide index and reporting tests | Passed. |

The first editable command placed an option between `--editable` and its
path. Pip rejected it before the build. The corrected command in the table
completed with build isolation. The controlled turn began at 23:32:03 CST
and was released at 23:43:59 CST after all three owned units exited. The
main build and test unit ran for 9 min 45 s, with a 1.9 GiB peak and zero unit
swap. The developer-tool unit ran for 19 s with a 228 MiB peak. Both ran
serially on one CPU with one numerical thread and the verified systemd site
limits. [Ixtlilton turn record](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/1)

#### 181L end-to-end replay

Four independent processes produced and reopened a bidirectional path, a
refined path and a guided path, in that order. The input was the minimized
reference of the independent 181L control, with the complete 2,612-atom
protein and 162 Cα nodes. The alternating path followed a signed mixture of
modes 0 and 2 with weights 1 and -0.5, an 8 Å cutoff, 0.08 Å nodal amplitude,
0.03 Å step cap and 0.01 Å join tolerance. It saved five structures with a
join gap of `2.61e-14 Å`.

LinDelInt initialized the reopened path for AMBER14/OpenMM CPU refinement
with a 5,000 kJ/mol/nm² spring, a 25 kJ/mol/nm force tolerance and a cap of
20 iterations. All five structures reached the stated tolerance. The
force RMS ranged from 8.63 to 14.12 kJ/mol/nm. The third process reopened
the refined archive and ran 24 Langevin steps of 1 fs, saving 11 structures.
The maximum Cartesian target error was 0.111 Å. Checks recomputed the
restraint energies from the mapped coordinates, including zero bias at
release. The last process reopened all three archives under an angstrom
policy and verified the exact target knots, atom mappings and detached
attribution with OpenMM, LinDelInt and Ackredit unavailable.

The same replay passed again with the new editable extension. The three
archives, the Python JUnit records, native build and validation logs, and
the source manifest are under `.cache/elastnetmt-close.58hmmogY` on
Ixtlilton. The replay script and preflight logs are under
`/tmp/elastnetmt-local-close.dYnhbyCC`.

#### Development tag 0.2.0

`0.2.0` identifies the development source checkpoint on the internal
ElastNetMT Forgejo repository. The implementation is in `ce6804c` and the
preserved 181L cavity controls are in `3198456`. The tagged commit also
contains the workflow documentation, the local validation record and the
version defaults used by a source checkout.

The Ixtlilton evidence above covers the identical implementation, tests,
examples and executable documentation inputs, with the version identifiers
recorded separately at the tag. The
[distribution plan](pending_proposals/noarch_distribution_adoption.md) and
[installed qualification plan](pending_proposals/adopt_required_python_314.md)
track the remaining delivery milestones.

### Combined development checkpoint, 2026-11-29

The source checkpoint integrates the AlloMT handoff at `1416d4e`, the
mapped sampling and refinement work at `c4384bb`, and the Studio workbench
at `e65983c`. It records development progress on top of `0.2.0`. See the
[sampling plan](anm_sampling_plan.md) for the prepared-map and atomistic
contracts and the [Studio plan](elastnetmt_addon_plan.md) for the add-on.

The combined source candidate passed local Linux/Python 3.14 checks.

| Check | Scope |
| --- | --- |
| Physical regressions | 31 selected tests on mapped sampling, force response, refinement, subsystem comparison and pocket scoring |
| MolSysViewer integration | All 24 tests in the Studio and add-on integration files |
| Runtime inventory | Coverage of both Python packages, including the new Studio modules, and compilation of the owned Python files |
| Developer-guide consistency | Generated indexes and all three reporting protocol tests |
| Source documentation and quality | Strict Sphinx HTML build with notebook execution disabled, repository-wide Ruff lint and format, and Git whitespace checks |

The checks loaded the local native extension with SHA-256
`64fd8de8420baf39822e9ff9e114b4ab3c72f0ffa12d88697c5b6cca038d84d7`.
The separately recorded 1TCD run qualifies the AlloMT handoff. The Studio
visual review and installed-package qualification retain their own evidence
and schedules.

## Scientific baseline

The recorded baseline used Rust for matrix assembly and NumPy for
diagonalization. In the recorded 497-node 1TCD ANM benchmark, the
Rust constructor reduced median initialization plus first mode query from
5.655 to 5.571 seconds relative to NumPy. Preparation accounted for about
4.9 seconds and dense diagonalization about 0.7 seconds. Use those phases,
along with repeated queries and perturbation scans, to judge the new core.
[Rust engine](../elastnetmt/_private/engines.py) ·
[1TCD benchmark](benchmarks/rust_public_anm_2026_10_10.md)

An initial audit at ElastNetMT `5126981` and MolSysMT `be9aadc06` reproduced
an inconsistency in periodic ANM. MolSysMT selects contacts by minimum-image
distance. ANM uses direct coordinate differences to orient those springs.
Translating one atom of a four-node periodic network by one box vector
preserved all six contacts and changed the Hessian and eigenvalues.
MolSysMT returned the same minimum-image vectors for both representations.
The first regression should reproduce this case through the public model.
[Contact preparation](../elastnetmt/_private/contacts.py#L57) ·
[ANM solver](../elastnetmt/model/anisotropic_network_model.py#L109)

The bundled 1TCD structure contains a crystal box. At the pilot cutoffs, its
box adds four contacts to the 8 Å GNM and 147 to the 12 Å ANM. On the same
497 Cα coordinates treated as an isolated dimer, comparison with ProDy
`cfbbacc6` gave identical Kirchhoff matrices and a maximum Hessian entry
difference of about `1.4e-14`. The first 20 non-rigid eigenvalues agreed within
`6e-15` in model units. MolSysMT's CSR neighbor output reproduced both dense
contact maps exactly. Rerun the pilot controls after the correction with a
declared boundary condition. [1TCD biological assembly](https://www.rcsb.org/structure/1TCD) ·
[Pilot measurements](https://git.uibcdf.org/MolI/allomt/src/branch/main/devguide/pending_proposals/first_scientific_workflow.md#pilot-observations-2026-11-23)

The first Faer implementation has an explicit `engine="rust"` route. On four
synthetic ANM Hessians with 96, 384, 768 and 1200 degrees of freedom and one
allowed CPU, the median dense spectral times for Faer with SIMD were 0.0014,
0.0332, 0.1870 and 0.6379 seconds. NumPy LAPACK took 0.0012, 0.0251, 0.1523
and 0.4725 seconds. The matching low-mode residuals were below `1e-15`
relative to the spectral radius. Keep LAPACK as the automatic dense solver
while assembling the operator and evaluating responses and reductions in
Rust. These measurements isolate diagonalization and do not qualify a sparse
solver or establish end-to-end throughput.

On a synthetic 1,200-node GNM with 14,835 springs, the Rust sparse solve
took 0.240 seconds for ten low modes. The points were uniform in a 30 Å cube
using `numpy.random.default_rng(817)`, with unit springs and a 5.5 Å cutoff.
ProDy 2.6.1 took 0.064 seconds through its sparse ARPACK helper and 0.281
seconds through its dense SciPy subset solver. These are medians of three
timings in one process with one allowed CPU, after preparing each input. The
Rust tolerance was `1e-10`. The low eigenvalues agreed within `2e-9` relative
and `1e-11` absolute tolerances. The gap after the tenth mode was 0.137 in
model units.
ARPACK applies the original CSR operator directly. The shift-invert route
assembled the operator, solved against a Cholesky factor of 104,076 entries
and checked the null count and terminal gap by sparse inertia. The lower
triangle of the original operator contains 16,035 entries. These timings
include the different costs of those solver paths.

A separate chain with 1,200 nodes, unit springs, 0.2 nm spacing and a 0.25 nm
cutoff preserves the 2,399 entries of the lower triangle in the factor. The
Rust sparse solve took 0.019 seconds for ten modes. ProDy's sparse ARPACK
helper took 1.111 seconds, with the same timing protocol. Both spectra agreed
with the analytic eigenvalues within `1e-8` relative tolerance. The largest
absolute difference between the two solvers was `8.16e-17`.

On the same network, a 12-by-48 PRS block from the precomputed ten modes took
0.015 seconds. ProDy computed full PRS and selected the same block in 0.035
seconds. A separate 480-node GNM with ten fixed pockets took 0.627 seconds
for the ElastNetMT sparse scan, and 2.811 seconds through the inspected APOP
numerical routines. The same generator sampled these nodes in a 22 Å cube,
then drew ten nodes without replacement per pocket. Both programs used the
same springs, pocket memberships, 5/9 mode windows and independent matching.
The mean percent shifts agreed to `1.22e-12` absolute. Pocket detection and
file input were outside this measurement.

### Sparse solver decision

Use shift-invert block Krylov by default for low-mode requests. Let Faer choose
the factor representation from the symbolic structure. The chain keeps a
simplicial factor with 2,399 stored values. On the 14,835-spring GNM, the
supernodal factor stores 147,702 values and speeds up both the inverse and
the inertia checks. The implementation also uses contiguous columns in the
orthogonalization and evaluates only the Ritz vectors needed for convergence
or restart.

| Network | Degrees of freedom | Initial Rust, ms | Updated Rust, ms | ARPACK with equivalent checks, ms | Dense subset, ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Chain GNM | 1,200 | 18 | 11 | 1,005 | 164 |
| 5.5 Å cutoff GNM | 1,200 | 158 | 93 | 67 | 168 |
| 8 Å cutoff GNM | 1,200 | 538 | 202 | 105 | 187 |
| Synthetic ANM | 1,800 | 1,001 | 346 | 327 | 527 |
| 181L Cα GNM | 162 | 5.8 | 4.8 | 8.9 | 2.0 |
| 181L Cα ANM | 486 | 83 | 53 | 43 | 18 |
| 3LKF Cα ANM | 876 | 182 | 97 | 85 | 79 |

The comparison uses medians of three runs for ten modes on one Xeon E5-2630
v4 core, with NumPy 2.5.5, SciPy 1.18.1, and Rust relative tolerance `1e-10`.
The 8 Å GNM uses the same points as the 5.5 Å GNM. The synthetic ANM uses
the first 600 points of that cloud and an 8 Å cutoff. The molecular cases
use isolated 181L from MolSysMT and the 3LKF sample from TopoMT, with one Cα
per selected amino acid and cutoffs of 7 Å for GNM and 12 Å for ANM. The
times omit structure loading and molecular preparation. Rust includes sparse
matrix assembly from the prepared springs. The external solvers start from
prepared sparse or dense matrices.

The ARPACK prototype raises the known rigid modes above the requested range
and verifies the numerical null count, residuals and upper boundary with
the same Rust checks. Direct ARPACK with the fixed initial vector returned
five of six rigid modes on 181L and four of six on 3LKF. Removing the expected
six entries from those direct runs moved the requested window by one and two
modes respectively. Each accepted result was compared with the full LAPACK
spectrum, including subspace and covariance comparisons. The updated Rust
route agreed on the selected covariance blocks within `7e-11` relative error.
[Implicitly restarted Arnoldi](https://epubs.siam.org/doi/10.1137/S0895479895281484) ·
[SciPy `eigsh`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html)

The updated native solver also ran the fixed-pocket comparison above in
0.358 seconds versus 1.815 seconds for the APOP reference numerical stage.
The largest absolute error in mean percent shift was `6.15e-13`. On the
selected PRS block, ElastNetMT took 0.010 seconds versus 0.035 seconds for
ProDy with precomputed low modes. These measurements test reuse in complete
numerical workflows, independently of file input and pocket detection.

Retain dense LAPACK for the complete spectrum. Keep `get_low_modes(k)` sparse
so its memory contract is explicit. A dense subset warrants evaluation where
the Hessian fits comfortably in memory. A native unshifted Lanczos candidate
warrants evaluation for repeated high-fill sparse workloads. Compare either
candidate with the same null-space and mode-boundary guarantees. This sample
does not establish crossover thresholds or peak memory on larger assemblies.

#### Low modes at 2,400 nodes

Extend the independent chain and cloud controls to 2,400 GNM nodes with
unit springs. The chain uses 0.20 nm spacing and a 0.25 nm cutoff. For the
cloud, `numpy.random.default_rng(817)` samples a cube with side
`3 * 2 ** (1/3)` nm and uses a 0.55 nm cutoff. This keeps the point density
of the 1,200-node cloud. An independent SciPy KD-tree matched the MolSysMT
contact pairs in both networks.

| Network | Springs | Stored Rust factor values | ElastNetMT, ms | ProDy, ms |
| --- | ---: | ---: | ---: | ---: |
| Chain | 2,399 | 4,799 | 27.2 | 6,111 |
| Cloud | 31,469 | 430,707 | 266.5 | 106.9 |

Times are three-run medians on one bound CPU core for the lowest ten
positive modes. Start both timings after network preparation. ElastNetMT
assembles its sparse operator from the edges and verifies nullity, residuals
and the upper boundary. ProDy 2.6.1 (`cfbbacc6`) runs its direct sparse
ARPACK helper on the prepared CSR operator. Both ran with NumPy 2.5.5 and
SciPy 1.18.1. The maximum absolute eigenvalue differences were `1.02e-16`
on the chain and `2.25e-14` on the cloud, and the chain also matched its
analytic positive spectrum. Independent residuals divided by the operator
bound were below `1.30e-13`. The shared benchmark process peaked at
373 MiB, including both libraries and their inputs.

The cloud factor stored about 12.7 times the lower-triangle operator size.
The chain retained exactly the original 4,799 entries. These controls quantify
factor fill-in and solve time at a fixed node count.

#### Sparse block multiplication and restart size

The phase profile at 2,400 nodes identified three main costs for the cloud.
Triangular solves took 90 ms, the inertia checks took 72 ms, and applying
the original operator during Rayleigh–Ritz took 38 ms. Orthogonalization
was the dominant phase for the chain. At the original restart size,
processing contiguous rows of the Krylov basis reduced the cloud's operator
application from 38 to 24 ms while returning the same residuals.

The updated solver uses that block multiplication, reuses the sparse
pattern and a single numeric values buffer for shifted factorizations, and
adds four restart columns per requested mode up to 32 additional columns.
The basis stays within the operator dimension. For ten requested modes,
the cloud at 2,400 nodes used 201 triangular substitutions versus 340.
A trial with 48 additional columns was slightly faster in that cloud and
slower in the chain. The selected cap improved both.

| Network | Lowest ten modes before, ms | After, ms | Factor entries |
| --- | ---: | ---: | ---: |
| Chain GNM, 2,400 nodes | 27.9 | 22.5 | 4,799 |
| Cloud GNM, 2,400 nodes | 277.7 | 222.8 | 430,707 |
| Cloud GNM, 1,200 nodes | 99.3 | 69.3 | 147,702 |
| 8 Å cloud GNM, 1,200 nodes | 213.1 | 147.9 | 349,188 |
| Synthetic ANM, 600 nodes | 388.4 | 283.8 | 576,837 |

The medians compare five interleaved runs of the previous and updated
native extensions on one core. Both start from identical prepared edges
and use relative tolerance `1e-10`. The two 1,200-node GNMs use the
30 Å cube above, and the ANM uses its first 600 points with an 8 Å cutoff.
The chain was checked analytically, the cloud GNMs against SciPy's sparse
spectrum and the ANM against a dense reference. The updated eigenvalues
agreed with these references at `rtol=1e-8` and `atol=1e-11` in normalized
ENM units. For ten modes, the largest independent residual divided by the
operator bound was `2.76e-12`. The largest sine of a principal angle
between reference and updated mode spaces was `5.05e-11`.
The same five networks passed with three and twenty requested modes.

Seven additional interleaved runs for ten modes reduced the 1,200-node
chain from 19.5 to 13.1 ms. On 181L Cα networks, GNM improved from 4.75 to
2.41 ms with a 7 Å cutoff and ANM from 55.0 to 38.6 ms with a 12 Å cutoff.
Those runs agreed with the analytic chain and the dense 181L references
at the same tolerances.

The 480-node scan with ten fixed pockets and 5/9 mode windows improved
from 333 to 247 ms in five interleaved runs. The largest change in the
mean percent shift between native extensions was `9.21e-13` percentage
points, and the combined scores agreed at `rtol=1e-9` and `atol=1e-10`.

#### Geometric ordering for sparse factors with high fill

A symbolic sweep compared one-sided, greedy and minimum crossing-edge
covers over median spatial splits. The selected geometric nested
dissection tries each Cartesian axis and uses the smallest greedy cover.
It recurses on the two separated parts, puts the separator last and
uses the AMD rank within leaves of up to 128 nodes and within separators.
Each ANM node keeps its three Cartesian components together. This affects
the factorization ordering and the original operator supplies the residual
checks. [AMD](https://doi.org/10.1137/S0895479894278952) ·
[Nested dissection](https://doi.org/10.1137/0710032)

The automatic path considers nonperiodic source networks with at least
512 nodes and at least four times as many springs as nodes. It tries the
geometric symbolic factor when AMD predicts at least 100,000 stored entries
and at least five times the size of the lower triangle of the input.
The geometric factor must cut stored entries by more than 5%. AMD can also
receive the unused iteration budget if the geometric solve fails
certification. The result records the effective `factor_ordering` and cites
the methods through Ackredit. Sparse pocket perturbations use AMD on their
modified graphs and report the reference and candidate orderings separately.

| Network | AMD, ms | Automatic, ms | AMD factor entries | Automatic factor entries |
| --- | ---: | ---: | ---: | ---: |
| Chain GNM, 2,400 nodes | 17.9 | 18.1 | 4,799 | 4,799 |
| 5.5 Å GNM, 1,200 nodes | 65.3 | 64.7 | 147,702 | 132,632 |
| 8 Å GNM, 1,200 nodes | 138.8 | 125.7 | 349,188 | 276,445 |
| 5.5 Å GNM, 2,400 nodes | 221.6 | 169.6 | 430,707 | 375,822 |
| 5.5 Å GNM, 3,600 nodes | 331.3 | 291.9 | 952,982 | 699,207 |
| Synthetic ANM, 600 nodes | 262.4 | 244.3 | 576,837 | 523,305 |
| 181L Cα ANM, 162 nodes | 37.5 | 37.2 | 58,230 | 58,230 |

The ten-mode timings are five interleaved runs on one CPU core and include
both symbolic analyses whenever the second one is attempted. The 3,600-node
cloud extends the same density using cube side `3 * 3 ** (1/3)` nm and RNG
seed 817. Three separate fresh processes per binary measured a median
peak RSS of 67.6 MiB with AMD and 62.7 MiB with the automatic ordering for
that cloud. This RSS includes Python, NumPy, the native extension and the
prepared input. The analytic chain, sparse GNM references and dense ANM
references all agreed at `rtol=1e-8` and `atol=1e-11`. The largest residual
of the automatic solver divided by the operator bound was `1.69e-12` for
these ten-mode runs. The seven listed controls also passed with three and
twenty requested modes.

#### Unshifted Lanczos for low-mode windows

`get_low_modes(k, solver="lanczos")` uses the sparse operator directly with
thick restarts and projects out the analytic rigid motions. The numerical
nullity must match the dimension of that rigid space, and the rigid and
retained vectors pass residual checks against the original operator. The
terminal mode must still lie below a certified separator. The method avoids
the shifted Cholesky factor and its triangular solves. Both solvers use the
same sparse LDLᵀ inertia routine for the nullity and terminal gap, with two
counts at each check on successful first attempts. Ackredit records the
formulation used for the returned modes. [Wu and Simon](https://doi.org/10.1137/S0895479898334605)

| Network | Shift-invert, ms | Lanczos, ms |
| --- | ---: | ---: |
| Chain GNM, 2,400 nodes | 19.2 | Iteration limit |
| 5.5 Å cloud GNM, 2,400 nodes | 180.4 | 173.2 |
| 5.5 Å cloud GNM, 3,600 nodes | 278.7 | 276.6 |
| 8 Å cloud GNM, 1,200 nodes, seed 817 | 136.4 | 94.6 |
| 8 Å cloud GNM, 1,200 nodes, seed 303 | 156.8 | 96.7 |
| 8 Å cloud GNM, 2,400 nodes | 372.8 | 254.9 |
| 8 Å cloud GNM, 3,600 nodes | 697.6 | 474.5 |
| Synthetic ANM, 600 nodes | 258.3 | 243.2 |
| 181L Cα ANM, 162 nodes | 37.1 | 27.0 |

Each time is the median of five interleaved runs for ten positive modes on
one CPU core at relative tolerance `1e-10`. Runs start from the same prepared springs and
include native assembly, symbolic ordering, the eigensolve and certification.
The 8 Å clouds use unit springs and a cube of side `3 * (n / 1200) ** (1/3)` nm,
with RNG seed 817 unless specified. The 181L Cα model uses a 12 Å cutoff and
public MolSysMT preparation. For the 3,600-node compact GNM, three fresh
processes per method had median peak RSS of 89.3 MiB for shift-invert and
67.0 MiB for Lanczos, including Python, NumPy and the prepared input.

The converged results agreed with an analytic chain spectrum, sparse SciPy
cloud references or dense SciPy ANM references at `rtol=1e-8` and `atol=1e-11`.
The largest ten-mode Lanczos residual divided by the operator bound was
`1.06e-12`, and the largest sine of a principal angle was `3.24e-11`.
The clouds and both ANM controls also passed with three and twenty modes.
Lanczos reached its 100-round limit on the chain for all three windows. Use
shift-invert by default. Lanczos is an explicit option for cases where
inverse solves and factor storage dominate, and it reports its work and any
failure to certify the requested spectrum.

#### Reuse work across sparse pocket perturbations

A phase profile attributed 566 ms of a 630 ms 3LKF scan to Python and
the provider boundary. A call trace found six reads of the same PDB
during the source comparison. The scan now uses one public MolSysMT
conversion per PDB source and structure, with the declared topology and
coordinates. MolSysMT still compares atom IDs, names, group and chain
indices and coordinates. In the 480-node control, the Krylov iteration
used 298 of the 535 ms for the 5/9 window.

Rust assembles the sparse graph for the perturbations once. It merges
each pocket clique into the compressed columns and sums the candidate's
actual spring weights to construct its diagonal. It reuses the most
recent symbolic analysis when the column pointers and row indices match.
Each perturbation performs new numeric factorizations and certifies its
own spectrum. All pockets in the two performance cohorts added distinct
patterns. A weighted regression covers both matching patterns with
different weights and different patterns with identical edge counts.

In a seeded Krylov trial, prepending the five reference modes increased
candidate inverse applications from 2,552 to 3,567 on the 480-node 5/9
control. It also increased them from 867 to 1,293 on 3LKF. Use the
deterministic initialization already used by shift-invert. The sparse
scan also accepts `solver="lanczos"`, which selects unshifted Lanczos for
the reference and every candidate. The result records the actual solver
and candidate work counts. Ackredit records the executed spectral method.

| Fixed-pocket scan | Reference/candidate modes | Previous, ms | Shift-invert, ms | Lanczos, ms |
| --- | --- | ---: | ---: | ---: |
| 3LKF, seven TopoMT pockets | 5/9 | 533 | 271 | 278 |
| 3LKF, seven TopoMT pockets | 5/15 | 535 | 282 | 288 |
| 480-node GNM, ten pockets | 5/9 | 455 | 427 | 252 |
| 480-node GNM, ten pockets | 5/15 | 646 | 622 | 305 |

Each value is the median of five interleaved timings on one CPU core.
The timed public scan includes the source check and mode matching, with
the model and fixed pocket memberships supplied before timing. Both GNMs
use unit springs and an 8 Å cutoff. The synthetic coordinates are
uniform in a 22 Å cube with RNG seed 817. Each synthetic pocket contains
ten distinct nodes drawn with the same generator. Both windows use
independent matching and relative spectral tolerance `1e-10`. The sparse
variants agree with the dense route on match indices and rankings. The
largest modal shift difference was `3.69e-11` percentage points. The
matched overlaps, scores and retained-window PRS for every pocket passed
the dense comparisons. Three fresh processes per method measured median
peak RSS of 166.0 MiB before, 164.9 MiB with the updated shift-invert and
163.0 MiB with Lanczos for the 480-node 5/15 scan. Those peaks include
Python, NumPy and the prepared model.

The numerical routines in APOP `2e57ce3` received the same coordinates
and fixed memberships for independent 5/9 matching. The maximum
difference in mean percent shift was `4.15e-13` percentage points on the
synthetic control and `8.73e-12` on 3LKF. The APOP numerical stage took
1.737 s on the synthetic control across three runs, and 0.416 s on 3LKF
in one run. These APOP timings start from prepared coordinates and
memberships. A fresh MolSysViewer process reopened the 3LKF Lanczos
ranking and PRS exported in separate archives with Ackredit provenance.
It displayed the 18 source nodes of POC-2 and the 292 receivers.

## Architecture and public contracts

- **Molecular preparation.** Use public MolSysMT operations for selections,
  coordinates, topology, correspondence, alignment and structure assembly.
  Retain the source structure index, assembly, boundary condition and
  ordered node map, including chain, residue and insertion code. Prepare the
  molecular input once and reuse it across models and analyses while it remains
  valid. Give pocket, target and environment selections the same node map.
- **Rust numerical core.** Use MolSysMT CSR neighbors where the route supports
  the requested geometry. Use the associated distances or directed
  minimum-image vectors consistently in the contact and spring definitions.
  Assemble weighted operators, solve dense or partial symmetric spectra,
  apply the spectral inverse and evaluate reductions and perturbations in
  Rust. Keep full matrices and covariances available on request. For a
  selected force or covariance block, apply the spectral factors directly.
  Reuse reference work across pocket scans and check changed weights before
  reusing any cached factorization.
- **Python API.** Extend the existing GNM and ANM classes and retain current
  callers' signatures and cutoff defaults. Specify the requested mode count,
  component ordering and units. Report the effective model and solver, and
  distinguish normalized covariance, calibrated factors B and dimensional
  results. Introduce a reviewed compatibility decision for changes to
  boundary defaults or existing numerical meanings.
- **Results.** Keep selections and axis orientation beside the arrays they
  describe. Each scientific result carries the effective model, spring and
  solver settings, structure index and mapping, mode and null-space policy, units or
  score definition, diagnostics, versions and attribution. For simulations
  or samples with randomness, retain the seed and actual sampling settings.
  Saved results must support inspection by a fresh reader.

Select the dense and partial solvers after comparing the current complete
spectrum with candidate Rust routes. Record residuals, converged modes, time,
peak memory and the local build used for the measurements. Start with
float64. Reuse the existing PyO3 ABI3 build path and measure the costs of array
conversion and copying at the Python boundary. A model without a distance
cutoff keeps its full interaction law unless the caller requests a documented
approximation.
[Native build and benchmark contracts](../rust/README.md) ·
[Molecular geometry API](https://git.uibcdf.org/MolI/molsysmt/src/commit/be9aadc06bdb6e5ad2da3dcf35736a24d6ac0b44/molsysmt/structure/get_vectors.py)

## Delivery sequence

### 1 Audit and correct GNM and ANM

Make isolated and periodic boundaries explicit. Preserve a common geometric
definition for periodic contacts and spring directions. Establish the
supported null space for each boundary and set of restraints. Audit mode
selection, missing and repeated nodes, disconnected and underconstrained
networks, legacy factor B calibration, structure changes and trajectory
amplitude. Use the original formulations, small analytic fixtures and a
comparison against the same inputs in ProDy.
[GNM paper](https://ccbb.pitt.edu/archive/PDFs/DynPro97.pdf) ·
[ANM paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC1301252/)

Complete this stage when the periodic image-shift regression passes, the
isolated model reproduces the controlled ProDy baseline, and the existing
model and trajectory tests cover the selected compatibility behavior.

### 2 Deliver the spectral and response core

Expose weighted network, mode, fluctuation, covariance and reduction
operations on the same ordered nodes. For reduction, eliminate the
environment by solving its force-constant block and forming the Schur
complement. Define admissible singular cases and the diagnostics for all
others. Keep reduction, simple extraction and building an isolated network
available as distinct operations. Compare the reduced operator with an
independent minimization of the full network's harmonic energy.

Implement isotropic perturbation response scanning (PRS) and ANM response
vectors for explicit source nodes and force directions. Support comparison
with a mapped displacement. Expose effectiveness, sensitivity, dynamic
flexibility index (DFI) and dynamic coupling index (DCI). Declare the
source-to-receiver orientation, response magnitude, diagonal treatment,
denominators and normalization universe. Check DFI and DCI on an asymmetric
response matrix so an axis reversal cannot pass unnoticed. Validate explicit
forces with small systems where the pseudoinverse response is known.
[PRS](https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1000544) ·
[DFI](https://pubmed.ncbi.nlm.nih.gov/23745135/) ·
[DCI](https://pubmed.ncbi.nlm.nih.gov/26255589/)

Complete this stage when A+B, the two reduced chains and both isolated
chains yield mapped fluctuations and response profiles in one reproducible
notebook. Include within-chain and cross-chain queries on the full dimer.

#### Tiled perturbation response

For factors `F_i` at source node `i` and `F_j` at receiver node `j`, PRS
evaluates `||F_i F_jᵀ||²_F / c`, with one displacement component for GNM
and three for ANM. Rust contracts each tile into the node-by-node result.
The Cartesian tile holds at most 96 sources and 96 receivers, independent of
the total node count. Source self-responses use the same factor formula.
This also supports rectangular selections that omit some or all source
nodes from the receiver axis.

Each measurement uses precomputed ANM factors and one Xeon E5-2630 v4
core. Times are medians of five runs for the larger matrices and 500 for
the selected block. Peak RSS measures the entire fresh Python process.

| Sources × receivers | Modes | Previous, ms | Tiled Rust, ms | Previous peak RSS, MiB | Tiled peak RSS, MiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| 12 × 48 | 10 | 0.072 | 0.030 | 108 | 108 |
| 1,800 × 1,800 | 10 | 1538.33 | 95.70 | 579 | 135 |
| 350 × 417 | 500 | 79.59 | 61.89 | 147 | 129 |

The native controls use strided and reverse-ordered factors, cover the
partial tiles on both axes, and compare every response with an independent
Cartesian covariance. The one-node reduced GNM verifies zero raw response
and undefined normalized profiles when the spectrum contains only its
null mode.

On 181L, an isolated 8 Å ANM with ten certified positive modes produced a
4-by-7 response on permuted atom axes. Against ProDy 2.6.1, the maximum
absolute differences were `1.84e-11` for the raw response, `1.12e-12`
for its normalization, and `3.91e-13` for the selected-axis profiles.
Reopening the NPZ recovered both matrices, the atom maps and the original
Ackredit records. MolSysViewer accepted the receiver mapping. HTML export
with scalar colors raised a JSON error for NumPy atom indices. The failure
also reproduced with a two-atom region colored directly in MolSysViewer.
Normalizing scoped color indices to Python integers in MolSysViewer fixed
the export. The reopened 181L archive generates an HTML scene whose seven
receiver indices and seven palette colors match the response exactly.

### 3 Deliver residue and pocket perturbation

- **ESSA.** Add the heavy atoms of each scanned residue, reduce back to Cα
  nodes and compare matched low-mode eigenvalue shifts. Return raw shifts,
  standardized residue scores and a declared aggregate over caller-supplied
  pockets. [ESSA paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7330491/)
- **APOP-style scoring.** Apply the spring changes to a fixed pocket
  membership. Specify existing and added springs, retained mode windows,
  matching, and the sets used to standardize mechanical and hydrophobic
  terms. Return both contributions alongside the combined rank. The paper
  matches five reference modes against fifteen candidate modes. The inspected
  APOP clone `2e57ce3` uses nine candidates and can select the same candidate
  more than once. Review the published method and the source behavior as
  separate reference cases before adopting the scoring definition.
  [APOP paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10185404/) ·
  [APOP source](https://github.com/Ambuj-UF/APOP/blob/2e57ce3911bc4826bed7ffd28e6780b6c98cbfe7/src/allostery.py#L212)
- **ESSA2.** Accept prepared side-chain perturbations from supported molecular
  providers and calculate the change in mean-square fluctuations over the
  declared rotamers. Preserve full residue identities during preparation and
  scoring. Test residues with the same number in two chains individually.
  [ProDy ESSA2 reference](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/essa2.py)

Qualify this stage on a fixed set of TopoMT pockets and expose the numerical
contributions and residue mapping. Use 3LKF for the initial workflow and
reserve 1TCD for the integrated consumer demonstration. Cover the one-pocket
and constant-profile cases, partial mappings, missing hydrophobic descriptors
and ambiguity among nearly degenerate modes.

#### Prepared ESSA2 reference comparison

`scan_rotamers` accepts a reduced network paired with a MolSysMT atom map
from the full reference system to that candidate's molecular system. It
checks that the map covers exactly the retained nodes and aligns
fluctuations before averaging. A dense independent Schur-complement control
uses residues numbered 1 in chains A and B, candidates with different atom
domains and reversed retained-node orders. The result gives the raw mean
change, population z score, number of rotamers and positive mode window.
Constant cohorts have neutral z scores while retaining the raw change.

The local source comparison used the 162 Cα atoms in 181L, a 10 Å cutoff
and ten positive GNM modes. MolSysMT set the χ1/χ2 angles of each existing
tryptophan (W126, W138 and W158) to (−60°, 90°) and (60°, −90°). The retained
Cα coordinates stayed fixed. Each augmented network contained those Cα
atoms and the remaining heavy atoms of the selected residue. ProDy
`cfbbacc6` used its direct Kirchhoff construction, public reduction and
mode matching, and `ESSA2.zscores` on the resulting fluctuation profiles.
The maximum absolute differences were `6.81e-16` in mean perturbed
fluctuations and `3.80e-13` in z scores. Ackredit captured the method
references for the evaluated networks and the inspected ESSA2 implementation.
This comparison uses predeclared torsions on existing tryptophans.

#### Automatic tryptophan scan

`scan_essa2` delegates heavy-atom reconstruction to MolSysMT with PDBFixer
and torsion edits and distance measurements to MolSysMT. It checks chain
and group identity, heavy-atom completeness, backbone anchors and achieved
torsions. It builds each augmented operator with the original Cα and target
backbone coordinates. Rust builds and relaxes the network on the retained
axis before solving the reduced network. The same calculation scores both
prepared and automatically generated variants.

The geometric screen uses the available heavy atoms in other groups on the
original structure, including any nearby ligand. The result records the
threshold, each candidate's minimum distance and decision, the original
structure index and the software used. It requires one accepted candidate
per scored group. The six default torsion pairs come from ProDy's ESSA2
source. Ackredit distinguishes this reference from the preparation software
actually executed.

A local 181L control exercised ASN53, VAL71 and TRP126 with a 10 Å GNM
cutoff, ten positive modes and a 2 Å minimum intergroup distance. The scan
accepted 3, 1 and 1 of six proposals, respectively. The actual substitutions
used PDBFixer 1.12.0 through MolSysMT `be9aadc06`. The automated existing-TRP
route matches a separately prepared network on the same geometry.

#### Sparse spectra of relaxed residue perturbations

On 181L, a three-run phase profile for eight ESSA residues measured 125 ms
for the public scan. Contact preparation took 68 ms, dense assembly and
relaxation took 3.5 ms, and candidate diagonalization took 36 ms. The
ESSA2 profile for ASN53, VAL71 and TRP126 took 2.66 s with five accepted
rotamers. Dense assembly, relaxation and diagonalization of those five
candidates together took 27 ms. MolSysMT continues to own molecular
preparation for both spectral routes.

`scan_residues(..., sparse=True)` and `scan_essa2(..., sparse=True)` accept
finite-cutoff GNM partial spectra. Rust places retained indices in the
requested order, factors the environment block and certifies its positive
definiteness above the numerical null threshold. A solve with
`K + shift * diag(I_retained, 0)` and a right-hand side padded by zero
applies the inverse of the shifted Schur complement on the retained axis.
The projected eigensolve and residual checks apply the unshifted Schur
complement by solving for the environment response. The negative inertia
of `K - separator * diag(I_retained, 0)` counts the reduced eigenvalues
below the separator because the environment contributes no negative
eigenvalues. The solver checks two null thresholds, the original reduced
residuals and the terminal separation. Ackredit records the method.
[Haynsworth inertia formula](https://doi.org/10.1016/0024-3795(68)90050-5)

| Prepared candidate | Positive modes | Dense, ms | Sparse, ms |
| --- | ---: | ---: | ---: |
| 181L ESSA, eight residues | 15 | 5.44 | 9.03 |
| 181L ESSA2, five rotamers | 10 | 4.88 | 5.63 |
| Synthetic GNM, 480 retained nodes | 15 | 59.04 | 32.90 |
| Synthetic GNM, 1,200 retained nodes | 15 | 652.19 | 87.31 |
| Synthetic GNM, 2,400 retained nodes | 15 | 5,533.68 | 193.48 |

The medians are per candidate from one CPU core at relative sparse
tolerance `1e-10`, starting from identical edges and weights. The synthetic
GNMs use seed 817, cube side `3 * (n / 1200) ** (1/3)` nm, an interaction
cutoff of 5.5 Å and dimensionless weights `0.6 + distance_in_nm`. Each
has 12 environment nodes within a 2.4 Å cube centered on the retained node
nearest the cube center. The retained axis is permuted. Three fresh
processes per method reached median peak RSS of 372.5 MiB and 87.8 MiB
respectively for the 2,400-node control, including the interpreter, NumPy,
SciPy and prepared inputs. Across all candidates the largest residual over
the augmented operator bound was `7.61e-12`, and the largest sine of a
principal angle was `1.07e-10`.

The public scans agreed with their dense routes on the ESSA match indices,
ranking and ESSA2 proposal decisions. In three separate paired measurements
on 181L, the public ESSA scan took 170 ms dense and 201 ms sparse. The
public ESSA2 scan took 3.98 s dense and 4.41 s sparse, including molecular
preparation. Against ProDy `cfbbacc6`, the 181L
ten-mode ESSA comparison across eight residues differed by at most
`5.58e-12` percentage points in the individual shifts. The ESSA2 control
used two rotamers on each of the three observed tryptophans. It agreed
within `1.48e-13` in mean perturbed fluctuations and `2.65e-13` in z scores.
Use the dense route by default. The sparse route is available for larger
networks and partial windows with an anchored environment. The analytical
control checks retained order, weighted springs, a degenerate terminal
cluster and an unanchored environment.

#### Sparse relaxation for anisotropic networks

`model.get_relaxed_modes(nodes, n_modes)` exposes the sparse Schur solver
on an ordered subset of a finite-cutoff GNM or central-spring ANM.
`scan_residues(..., sparse=True)` also uses it for ANM. The same augmented
factorization certifies the relaxed spectrum on the retained Cartesian
axis. ANM uses the spring direction vectors prepared through MolSysMT.
It requires at least six isolated rigid modes or three periodic translations
and records the actual numerical nullity. The saved source node indices,
coordinate digest and partial spectrum describe the retained axis.

On 181L, all eight Cα ANM augmentations had positive definite environment
blocks at both 12 Å and 15 Å. At 15 Å, a separate control retained 128 of
162 Cα atoms in permuted order. Its first fifteen modes, fluctuations and
selected covariance block agreed with dense reduction. The eight-residue
ESSA scan reproduced the match indices and ranking of the dense 10/15-mode
case. A 10/10-mode run agreed with ProDy `cfbbacc6` on the individual shifts
within `2.40e-12` percentage points.
In three paired public measurements, the 128-node reduction and response
query took 44.9 ms dense and 103.5 ms sparse. The eight-residue ESSA scan
took 0.94 s dense and 1.22 s sparse. The dense ESSA route remains the
default.

| Prepared ANM candidate | Retained Cartesian dofs | Dense, ms | Sparse, ms |
| --- | ---: | ---: | ---: |
| 181L ESSA, eight residues | 486 | 63.43 | 93.79 |
| Synthetic ANM, 640 retained nodes | 1,920 | 2,730.38 | 369.12 |
| Synthetic ANM, 960 retained nodes | 2,880 | 9,944.68 | 731.03 |

Each row compares fifteen positive modes from identical prepared springs
on one CPU. Sparse tolerance was `1e-10`. The 181L medians combine eight
individual candidates. The synthetic medians combine three interleaved
runs per method. The synthetic coordinates use seed 817 in a cube of side
`3 * (n / 600) ** (1/3)` nm, an 8 Å cutoff and weights
`0.6 + distance_in_nm`. The twelve environment nodes lie in a 2 Å cube
around the retained node closest to the center. The retained order is
permuted. The largest scaled residual was `1.15e-12` and the largest sine
of a principal angle was `3.09e-11`. These timings cover numerical assembly,
reduction and eigensolution after molecular geometry preparation. In three
fresh processes per method on the 960-node case, median peak RSS was
505.6 MiB dense and 111.7 MiB sparse, including the interpreter, NumPy,
SciPy and prepared inputs.

The numerical tests cover weighted isolated and periodic ANM, ordered
retained atoms and mapped response blocks. A disconnected two-component
control retains twelve rigid modes. The initial sparse solver rejected
rank-deficient environments. Static dense reduction computes the complete
spectrum and supports environmental inertia through VSA.

#### Sparse relaxation with decoupled environment zero modes

If sparse inertia cannot certify a positive definite environment, Rust
diagonalizes just that block. It checks nonnegative eigenvalues and verifies
that the discarded numerical null directions have negligible coupling to
each retained coordinate, using the dense static reduction's threshold.
In the positive eigenspace it rescales each coordinate by the inverse square
root of its eigenvalue. The augmented operator then has an identity
environment block. Its Schur complement is `K_rr - K_re K_ee^+ K_er`.
The retained operator remains implicit and its partial spectrum is certified
with the same shift-invert and gap tests and an extra negative-side inertia
check. The environment eigensolve uses dense storage on that block. Result
diagnostics report the environment solver and the count of excluded modes
independently of the retained nullity. Ackredit credits the formulation
when the positive eigenspace route is used.
[Generalized Schur complement](https://doi.org/10.1137/0126013)

The 181L control retains the 162 Cα atoms and relaxes NZ of residue 35 and
CB of residue 25 at an 8 Å cutoff. The six-dimensional environment has
rank five. The retained subsystem has six rigid modes and the ten positive
modes match an independent NumPy pseudoinverse calculation. A separate
ESSA control removes the contacts of NZ to other side-chain atoms. ESSA
then uses one positive definite and one singular candidate in the same
scan and retains both routes' method provenance. Additional analytic tests
cover a free GNM node and reject an ANM environment whose apparent numerical
null mode has a resolvable coupling to the retained nodes.

| Prepared candidate | Positive modes | Dense, ms | Sparse, ms |
| --- | ---: | ---: | ---: |
| 181L with two environment atoms | 10 | 61.22 | 23.78 |
| Synthetic ANM with 640 retained nodes | 15 | 2,559.14 | 400.05 |

The native medians use one CPU, identical springs and sparse tolerance
`1e-10`. The 181L comparison uses five interleaved samples per route and
the synthetic case uses three. The synthetic case extends the 640-node
control above with a free environmental node attached by one directional
spring. Its two unrestrained directions are eliminated. Peak memory in
three fresh processes per method was 261.0 MiB dense and 93.5 MiB sparse,
including Python and the prepared numerical inputs. Across the singular
controls, the largest residual divided by the operator bound was
`1.32e-14` and the largest sine of a principal angle was `9.75e-13`.
An anchored 181L
control took 99.47 ms with the prior sparse solver and 96.75 ms with the new
build in seven paired samples. Its Cholesky route returned zero environment
nullity.

### 4 Add mechanical descriptors and conformational comparison

Expose cross-correlations, relative displacement and projected distance
fluctuations, mechanical stiffness, hinge candidates and mode collectivity.
Give each descriptor a definition and units. Use cognate atom correspondence
and shared axes to compare modes, subspaces and covariances. Return results
for each structure and summary profiles for mapped conformations in the
spirit of SignDy. Validate stability under eigenvector sign changes, rotations within
degenerate subspaces and permutations of the input before mapping.
[Mechanical stiffness](https://pmc.ncbi.nlm.nih.gov/articles/PMC2292382/) ·
[SignDy](https://pmc.ncbi.nlm.nih.gov/articles/PMC6736388/)

#### Certified family signatures

MolSysMT aligned 181L and 1L17 on 162 shared Cα positions. The isolated ANMs
used all 162 and 164 Cα nodes, respectively, with an 8 Å cutoff. For the first
ten positive modes, dense LAPACK, sparse shift-invert and unshifted Lanczos
gave RMSIP 0.968905849 and covariance overlap 0.915568188. The largest
difference from dense in the mean correlation matrix was `4.94e-11`. The
sparse result retains each member's nullity certificate parameters, Ritz
residuals, and resolved solver and ordering. Ackredit records the methods
used in the run.

With the same aligned coordinates and retained modes, ProDy 2.6.1 gave a
maximum fluctuation difference of `1.21e-10` and a mean correlation
difference of `6.62e-12` against the sparse shift-invert result. An independent
QR projection of ProDy's modes onto the shared sites agreed with RMSIP to
`6.65e-13`. Direct checks on analytic GNM and ANM controls reconstruct the
traces from an independent full pseudoinverse.

For a spectral factor matrix of shape `(c × N, k)`, representing `c`
displacement components and `k` modes, Rust packs the component and mode
axes into a matrix of shape `(N, c × k)`. Its Gram matrix contains the
traces of the `N × N` covariance blocks. The contraction also powers
cross-correlations and relative fluctuations on individual models.

The timings below isolate the trace contraction on precomputed ten-mode
ANM factors on one Xeon E5-2630 v4 core. Each ElastNetMT time is the median
of five runs. Peak RSS is for a fresh Python process. The ProDy time is
the median of seven interleaved comparisons with `calcCrossCorr(norm=False)`
using identical factors and a single thread.

| Cα-scale nodes | Previous ElastNetMT, ms | Rust direct, ms | ProDy 2.6.1, ms | Previous peak RSS, MiB | Direct peak RSS, MiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1,200 | 643.09 | 11.58 | 5.23 | 317 | 120 |
| 1,800 | 1556.93 | 26.49 | 11.65 | 578 | 134 |

The complete 181L–1L17 workflow, including MolSysMT parsing and alignment
and summary matrices, took 905 ms with dense LAPACK, 775 ms with
shift-invert and 825 ms with Lanczos. These are medians of three
interleaved runs.

#### Matched pocket response in 181L and 1L17

`family_perturbation_response` uses the same sequence correspondence for
the response axes and retains each member's original atom mapping. Isotropic
PRS makes the comparison independent of rigid orientation. Each isolated
network is built from the entire selected chain.

The 181L–1L17 example defines the source pocket from the five residues with
a protein heavy atom within 4 Å of the observed benzene in 181L. Their
181L group IDs are 84, 87, 99, 111 and 118. Ten certified modes from each
8 Å ANM yield a 5-by-162 response. The normalized receiver sensitivity
profiles have Pearson correlation 0.99589 and RMS difference 0.14747.
The largest increase in 1L17 maps to 181L group 51 (+0.55846), and the
largest decrease maps to group 141 (−0.40806).

Independent ProDy 2.6.1 solves agreed with the response matrices within
`4.11e-11` for 181L and `3.49e-10` for 1L17. A fresh reader verified
both source maps and Ackredit records from the NPZ files, reproduced the
report statistics, and checked all 162 atom indices and colors in the
standalone difference view. Chromium rendered the view from its local HTML.

#### Robustness across cutoffs and mode windows

The same 181L and 1L17 sources and receivers were evaluated independently
at 8, 10 and 12 Å with 5, 10 and 20 certified modes. The changes below
are 1L17 minus 181L. Rank is by absolute change in receiver sensitivity
within the same configuration.

| 181L receiver | Sensitivity | Change range | Positive / negative | Rank range |
| --- | --- | --- | ---: | ---: |
| 51 | Raw | −0.30664 to +0.00004 | 1 / 8 | 46–110 |
| 51 | Normalized | −0.02784 to +0.73185 | 8 / 1 | 1–153 |
| 141 | Raw | −1.45086 to +0.00003 | 1 / 8 | 2–102 |
| 141 | Normalized | −0.58910 to +0.12052 | 5 / 4 | 4–86 |

The environmental control applies the same grid to chains A and D of 1BRS
from the MolSysMT BinaryCIF. It uses 14 chain A sources within 8 Å Cα–Cα
distance of chain D and all 108 chain A Cα receivers. The full ANM contains
195 nodes. Compared with the full response, chain A after static Schur
relaxation has smaller RMS sensitivity differences than isolated chain A
in nine cases for raw sensitivity and seven for normalized sensitivity.
The median normalized RMS difference is 0.66131 for the relaxed chain and
0.89573 for the isolated chain.

All 45 archived responses and their spectral certificates were checked
against dense eigenpairs and explicit Schur complements. The largest
absolute normalized PRS differences were
`7.48e-10` for 181L–1L17 and `7.62e-9` for 1BRS. A fresh reader verified
the atom axes, certificates, Ackredit records, sign counts and ranks.

#### Fixed 1TCD pockets across mechanical contexts

`model.compare_subsystem_response(...)` runs the 1BRS control through the
public API. It applies the same retained source and receiver mappings to the
full spectrum window, the static Schur complement and the isolated graph.
The isolated graph inherits the geometry and weights of the original internal
springs.

The Cα ANM of the bundled MolSysMT 1TCD structure uses chains A and B
(248 and 249 nodes) with `pbc=False` and uniform unit springs. TopoMT's native
`fpocket4` detects 23 pockets once on the protein in A+B. Fourteen pockets
have sources on each chain and five span both chains. Each pocket contributes
the Cα nodes of its contacting groups on that chain.

All 18 chain, cutoff and window combinations were certified at 8, 10 and 12 Å
with 5, 10 and 20 positive modes. Each count below is the number of
pocket/configuration comparisons in which the static relaxation had smaller
RMS receiver sensitivity change from the dimer than the isolated chain.

| Chain | Raw sensitivity | Self-normalized sensitivity |
| --- | ---: | ---: |
| A | 99/126 | 118/126 |
| B | 106/126 | 126/126 |

A fresh reader verified all 54 PRS archives against independent dense Hessian
assembly and diagonalization, including explicit Schur complements. The
largest absolute errors in normalized PRS were `5.74e-9` (full),
`9.08e-8` (relaxed) and `8.95e-6` (isolated). The same reader verified the
56 pocket-summary rows, original atom maps and Ackredit bibliography.
[Reproducible run](../examples/subsystem_prs_1tcd.py) ·
[Notebook and MolSysViewer example](../examples/subsystem_prs_1tcd.ipynb)

#### Provider handoff for TopoMT and AlloMT

The 1TCD example detects pockets once on the A+B dimer. It retains their
contacts and group membership on the original MolSysMT axis and projects
that same set onto the isolated chains. Use these public entry points to
reproduce the requested operations.

| Requirement | ElastNetMT entry points |
| --- | --- |
| GNM, ANM and subsystem relaxation | `GaussianNetworkModel`, `AnisotropicNetworkModel`, `reduce`, `get_relaxed_modes`, `compare_subsystem_response` |
| Mechanical response | `perturbation_response`, `PerturbationResponse.dfi` and `.dci`, `respond_to_force`, `project_displacement` |
| ESSA and ESSA2 | `scan_residues`, `ModeShiftScan.aggregate_essa`, `scan_essa2` and `scan_rotamers` |
| Fixed-pocket ranking | `scan_pockets` with attached TopoMT pockets or explicit node memberships and hydrophobicity |
| Mechanical descriptors and equivalent-structure comparisons | `get_cross_correlations`, `get_distance_fluctuations`, `get_pair_stiffness`, `hinge_candidates`, `compare_modes`, `family_signatures` |
| Sequence-dependent generalized ANM terms | `GeneralizedAnisotropicNetworkModel` with `HarmonicTerm(..., backbone=True)` for paths of MolSysMT-assigned peptide links |
| Geometric exploration with molecular correspondence | `adaptive_anm`, `sample_conformations`, `traverse_modes` and `sample_modes` with native mapped archives |

The example uses an 8 Å GNM for both pocket methods. ESSA certifies sparse
windows and averages the available per-residue scores in each pocket.
The result keeps the mean raw shift, mean residue z score and missing
groups. APOP uses five reference modes, nine candidate modes, independent
matching and the original fpocket hydrophobicity measured on the dimer.
Each context standardizes shifts and hydrophobicity over its mapped
pockets. Raw shifts and memberships support comparisons across contexts.
Rank and z scores are relative to their recorded comparison cohorts.

| Context | ESSA groups | APOP pockets | Pockets without mapped nodes | First APOP rank |
| --- | ---: | ---: | ---: | --- |
| A+B | 209 | 23 | 0 | POC-1 |
| A | 107 | 14 | 9 | POC-3 |
| B | 102 | 14 | 9 | POC-1 |

```bash
python -m examples.subsystem_prs_1tcd OUTPUT_DIRECTORY --cutoffs 12 --mode-counts 5
```

The bounded local Linux/Python 3.14 run reopened all eight PRS and six
scoring archives in a separate process. The expanded 8, 10 and 12 Å
run with 5, 10 and 20 positive modes certified all 18 chain and
configuration combinations. It reopened 72 PRS archives and the same
six scoring archives. The reader independently checked the APOP score
composition, ESSA means, fixed hydrophobicity and original atom indices.
The expanded `report.json` has SHA-256
`0dd69a027d59a6f2260ccdb95babad2858785a0071714d985789288e33220b35`.
A synthetic case repeats residue IDs across chains, includes
partially and entirely unscored pockets, and rejects duplicate group
indices. A peptide control admits angular, torsional and curvature terms
along the assigned path and rejects within-chain gaps and interchain terms.
The 1TCD run used the existing optimized native binary from the
modernization checkpoint. The sparse ESSA and PRS kernels used for
this example are shared with the current source.

The outputs describe mechanical response and prioritize candidate pockets.
AlloMT owns the comparison with independent site references and the
functional interpretation. ElastNetMT's radial reconstruction is documented
with the sampling controls. The [representative dynamics workflow](anm_sampling_plan.md#short-dynamics-of-cluster-representatives)
now uses MolSysMT's bounded integration when available.
[Radial reconstruction](anm_sampling_plan.md#optional-radial-reconstruction) ·
[ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10) ·
[LinDelInt #5](https://git.uibcdf.org/MolI/lindelint/issues/5) ·
[MolSysMT #685](https://git.uibcdf.org/MolI/molsysmt/issues/685)

#### Receiver robustness across paired PRS configurations

`summarize_prs_robustness` reads saved or in-memory responses and uses the
declared atom correspondence to compare matching sources and receivers.
Rust ranks finite absolute changes within each configuration and aggregates
per-receiver ranges, medians, sign counts, rank bounds and top-k frequencies.
Undefined changes and missing configurations have separate counts.
The MolSysViewer adapter checks the reference geometry and uses a shared
scale across scenes when requested.

Independent calculations reproduced the 756 receiver-summary rows in the
181L–1L17 and 1BRS sweeps and checked 3,976 rows for 1TCD POC-1 and POC-8.
For POC-1, no receiver stayed in the top ten for all nine configurations
when comparing relaxed versus full in either chain or metric. In the
self-normalized POC-8 comparison, chain A receivers 139, 141 and 142 stayed
in the top ten and their sensitivity decreased in all nine comparisons.
The notebook reopens the original PRS files and colors the signed receiver
median or top-k frequency on the reference structure.
[Analysis guide](../docs/contents/user/models/analysis_workflows.md) ·
[1TCD notebook](../examples/subsystem_prs_1tcd.ipynb)

#### Mapped cross-chain response and fluctuations

The nine 1TCD spectral configurations now report both directions of
cross-chain PRS on the full dimer, with fixed pocket sources in one chain
and all Cα receivers in the other. Raw cross-chain values agree in both
directions on the shared pairs. The notebook plots self-normalized views on
a shared color scale and renders the opposite-chain response in MolSysViewer.

Each configuration also stores one row per retained Cα with three
mean-square fluctuation values derived from the same spectra as PRS.
Independent dense Hessians and explicit Schur complements verify 72
PRS files and 4,473 mapped fluctuation rows. For the 18 cross-chain blocks,
the largest absolute normalized difference is `8.63e-9`. The largest
relative difference in fluctuations is `1.49e-9`.
[Reproducible run](../examples/subsystem_prs_1tcd.py) ·
[1TCD notebook](../examples/subsystem_prs_1tcd.ipynb)

### 5 Complete the model family and conformational tools

Build the catalog on the same numerical interfaces. Each variant has a named
scientific formulation, resolution and parameters, documented application
range, reference case and measured performance.

| Model group | Planned coverage |
| --- | --- |
| Isotropic and anisotropic | Standard GNM and ANM, weighted springs, Cα and atomic resolutions, and physically parameterized models where the inputs justify units. [Tirion's atomic model](https://doi.org/10.1103/PhysRevLett.77.1905) |
| Distance, sequence and structure laws | Parameter-free GNM and ANM, inverse-power and peptide-path springs, and secondary-structure-dependent weights. [Parameter-free ENMs](https://pmc.ncbi.nlm.nih.gov/articles/PMC2718344/) |
| Blocks and environments | Rotation and translation of blocks (RTB), subsystem reduction with and without environmental inertia, and implicit or explicit membrane models, including the ProDy exGNM, exANM and imANM routes. [RTB](https://pubmed.ncbi.nlm.nih.gov/10944387/) · [VSA](https://pmc.ncbi.nlm.nih.gov/articles/PMC2676147/) · [Membrane models](https://pubmed.ncbi.nlm.nih.gov/22455916/) |
| Generalized ANM | Pair distance, angle, torsion and curvature terms from a declared energy. `TensorialNetworkModel` builds contact-angle terms and backbone twist quartets for the published energy. [Tensorial model](https://doi.org/10.1002/prot.24153) |

#### ProDy variant controls

The two codes used the same node order, cutoffs and spring weights. The
explicit-environment control paired 17 retained nodes with 90 surrounding
nodes and tested one- and two-layer elimination. The cutoff admitted links
between adjacent layers. For block projection, 181L supplied 162 Cα nodes
in 18 consecutive blocks. Both solvers received the same coordinates after
rounding to the float32 precision of ProDy's C projection builder. The
maximum rounding was `1.90e-6` Å. Effective matrices were compared in the
same orthonormal block basis. The five lowest positive modes were compared
as Cartesian subspaces.

| ProDy 2.6.1 reference | Common zero modes | Maximum operator error | Maximum eigenvalue error |
| --- | ---: | ---: | ---: |
| `exGNM` | 1 | `9.33e-15` | `7.82e-14` |
| `exANM` | 6 | `3.56e-14` | `2.31e-13` |
| RTB on 181L | 6 | `1.60e-14` | `3.17e-13` |
| `imANM` with blocks on 181L | 4 | `7.11e-14` | `2.11e-12` |

The largest five-mode subspace distance was `1.68e-12`. The prior 17-node
Cartesian `imANM` control with a partial slab agreed within `1.42e-14` for the
Hessian and `4.26e-14` for the eigenvalues, with four common zero modes. The
explicit-environment control covers relaxation on prepared nodes. MolSysMT
owns the preparation of molecular environments.

#### Sequence and secondary-structure controls

On 181L, the same 162 Cα nodes yielded 747 contacts with an 8 Å cutoff and
periodicity disabled. MolSysMT supplied the peptide links and assigned full
DSSP codes to the intact structure through MDTraj 1.11.2. The Ackredit
capture included the DSSP paper, the MDTraj paper and the executed MDTraj
version. ProDy 2.6.1 and the default `SequenceSpring` reinforced the same
161 close peptide neighbors in this structure. ProDy's
`GammaStructureBased` also reinforced 225 helical and 16 interstrand
contacts. The ANM matrices had six null modes. The overlap (RMSIP) of the
first ten positive modes was 0.9362 between the two laws and 0.9949 between
`SequenceSpring` and uniform springs.
[ProDy spring rule](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/gamma.py#L182)

The public `SecondaryStructureSpring` assigned the same 747 edge weights in
this case. It reproduced the ProDy Kirchhoff exactly and its Hessian within
`2.40e-14` absolute error in normalized units. The Rust sparse solve matched
the ten lowest positive eigenvalues within `1.47e-14` relative error in GNM
and `6.25e-13` in ANM. Both ten-mode subspaces agreed to numerical precision.
On one CPU, the median of five ANM constructions was 56 ms with automatic
DSSP and 37 ms with the same labels supplied. Both cases include MolSysMT
topology and contact preparation. The measurements exclude matrix assembly
and eigensolution.

A four-residue control with an insertion label and a peptide break
isolates the effect of the 4 Å rule. With full DSSP label H supplied at all
four nodes, ProDy gives a 4.2 Å peptide-linked pair weight 6 and gives both
a 3.8 Å pair spanning a break and a close interchain pair weight 10.
`SequenceSpring` gives these pairs weights 10, 1 and 1. ProDy also gives
an apparent helical contact across the break weight 6.

`SecondaryStructureSpring` uses assigned peptide links to identify neighbors
and to delimit helices and strands on the complete topology. The tests cover
a broken chain, insertion labels, skipped Cα nodes, interchain contacts and
inclusive distance thresholds. Saved responses retain the effective factors,
assignment source and mapped group axis. Ackredit records ProDy as the reference
for the geometric criteria, Lezon and Bahar as scientific background, and the
actual DSSP criterion and MDTraj version when MolSysMT computes the labels.
The signed mGNM from Lezon and Bahar additionally requires
hydrogen-bond assignments and a stability check of the resulting operator.
[Lezon and Bahar](https://doi.org/10.1371/journal.pcbi.1000816)

#### Topology-aware reassembly and explicit environments

The conformational tests rebuild weighted ANMs on a reduced atom axis from
source structure 1 and compare each operator with the full-topology calculation at
the same coordinates. The retained helical pair spans an unselected insertion
group. Its weight changes from 6 to 1 when it passes 3.3 Å during the path. The
same pair retains weight 10 with a two-link `SequenceSpring`. The explicit
environment controls use a weighted least-squares residual to reproduce the
relaxed force-constant matrices and the VSA mass matrices in GNM and ANM.
Every edge incident on an environment node receives the spring's base weight.

On 181L, a control omitting one Cα used 161 nodes and generated seven structures
on the original 1,441-atom axis. Two representatives from the first generation
both produced descendants. The adaptive path to one sampled structure reduced the
aligned Cα RMSD from 0.080 Å to 0.00037 Å in two steps. Adding one explicit
environment node and relaxing it retained six ANM zero modes. MolSysMT
evaluated DSSP once for the three operations, and all three results retained
the original MDTraj version through Ackredit.

#### Fixed-pose ensemble handoff

A local source control used 181L's observed benzene and a 162-node Cα ANM
with an 8 Å cutoff and `SecondaryStructureSpring`. A seeded run generated two
representatives at a node displacement amplitude of 0.15 Å. MolSysMT placed
the sampled coordinates on the original 1,289 protein atoms and retained the
six benzene coordinates exactly. BindingMT accepted the original structure index
and a MolSysMT-validated identity atom map for all three local structures.

MolSysMT applied the declared benzene template to the isolated ligand with
explicit atom correspondence and preserved its coordinates. PharmacophoreMT
identified six hydrophobic sites and one aromatic ring. Its chemical-feature
matcher recovered all seven sites in each fixed pose. The receptor's
`included volume` features can instead be compared on their exact atom axis.
For the nine reference pocket atoms, the largest displacement was 0.115 Å.

BindingMT reported the same 18 protein–ligand atom pairs at 4 Å in each
structure. The largest change in a retained contact distance was 0.048 Å. All
three native interface records reopened with identical contact evidence.
Track distances as well as membership when summarizing contact persistence.
The enclosing Ackredit capture retained the preparation, ENM, sampling and
feature-matching references. The control ran on MolSysMT `be9aadc06`,
PharmacophoreMT `dbabe6d` and BindingMT `b2bf853`.

The runnable example writes an H5MSM 1.0 ensemble, the prepared benzene and
its native PharmacophoreMT model, the three BindingMT interface records, and a
report with the original atom maps, lineage and Ackredit capture. The viewer
opens the ensemble and native contact records and uses the ring geometry from
the report. It draws measured contact changes and displays pocket displacement
vectors at six times their measured length on the full 181L atom axis.
With the seed unchanged and a 0.6 Å amplitude, the first conformer retained
17 pairs, gained two and lost one. A fresh Python reader with RDKit, MDTraj,
LinDelInt and Ackredit hidden reopened the exact coordinates and exported
all three contact groups alongside the ring and displacement layers.
The HTML export for structure 1 opened from disk in headless Chrome and reported a
rendered scene with the MolSysViewer `2a58c31d` runtime.

#### Ionic interface ensemble

The [synthetic ionic example](../examples/ensemble_ionic_interface.py) uses
MolSysMT's peptide template to declare neutral termini and charged lysine in
AKAAAA. MolSysMT imports the acetate graph via RDKit, assembles the complex
and places sampled receptor coordinates on the 39-atom source axis. A
35-node heavy-atom ANM produces two structures along opposite signs of
the second positive mode with 0.65 Å node amplitude. Acetate stays fixed.
The three minimum nitrogen–oxygen distances are 3.90, 3.74 and 4.13 Å.
The 4 Å criterion yields one observed ionic contact,
one retained contact and one evaluated structure with zero contacts.

BindingMT scopes the native ionic evidence to the receptor and ligand.
PharmacophoreMT produces one observed negative-charge site in each structure
with a contact and an evaluated zero-site hypothesis in the other proposal. The saved
interfaces link each hypothesis to its original observation, and a local receiver
replays the evidence from H5MSM 1.0 on the same atoms and structures. The native
artifacts retain method provenance, and the report records sampling
attribution and producer versions. Local source evidence uses MolSysMT
`be9aadc06`, BindingMT `b2bf853` and PharmacophoreMT `dbabe6d`.
Fresh readers recovered the native artifacts without Ackredit or LinDelInt.
The H5MSM and interface records also reopened without RDKit. This
PharmacophoreMT source imports RDKit when loading its I/O package.

Use one native detector result per structure in this control. The public
`between_selections` view for one structure of an ensemble analysis exposed
the root coverage via `evaluated_structure_indices` in this source revision.
BindingMT requires coverage for precisely the requested structure. A detector
call per structure preserves the full atom/structure domains while giving each
named analysis explicit coverage for one structure. Check the provider contract
before switching to one detector call across all structures.

#### Tensorial energy controls

An independent directional finite-difference control reproduces the Hessian
contribution of the bend and twist terms in Eq. 1 on a five-node network.
It includes a right-angle pair whose outer nodes lie beyond the cutoff.
Rust now also handles the collinear limit of harmonic bending. At 0° and 180°
the energy has a rank-two transverse Hessian, with rigid translations and
rotations in its kernel. The test checks both signs of the aligned bonds on a
rotated fixture. The generalized ANM still receives explicitly declared terms.
[Tensorial model](https://doi.org/10.1002/prot.24153)

On 181L, MolSysMT supplied 162 Cα atoms and 161 assigned peptide links. A
prototype with explicit terms used `B/γ = K/γ = 1 Å²` and produced 159 twist
quartets. It used 4,477 bend terms at a 7 Å cutoff and 6,612 at 8 Å. The ANM
and the prototype both had six null modes at each cutoff.

The public `TensorialNetworkModel` reproduced the explicit-term Hessians
element for element on 181L. Its contact-angle enumeration runs in Rust.
With the molecular networks prepared, the median of five Hessian assemblies
on one CPU took 6.47 ms at 7 Å and 7.78 ms at 8 Å. The explicit-term route
took 149 and 194 ms with the same angular weights and terms. These timings
cover assembly and exclude geometry preparation and eigensolution.

The source regressions check exact reduction to ANM at zero ratios, including
the shared diagnostic on an underconstrained network. They also check assigned
peptide paths through insertion labels, a break within one chain, an excluded
Cα in the selection and a bond between different chains. The same topology
control verifies the `SequenceSpring` peptide-path weights.

An experiment compiled the ProDy 2.6.1 C source with an alias correcting the
method-table name in its Python initializer. The numerical source was used
as shipped. The coordinates were `(0, 0, 0)`, `(3.1, 0.2, 0.4)`,
`(1.15, 3.4, 0.2)` and `(0.5, 0.9, 3.7)` in Å, with a 6 Å cutoff and unit
stretch springs. `B=0` and `B=4` gave identical `bbENM` Hessians. Their
largest difference from the ANM matrix was
`0.127` in normalized units, and the lowest eigenvalue was `-0.213`. The
Python wrapper forwards the cutoff and central spring constant to the C
kernel. Use the energy formula and its numerical derivatives as the acceptance
reference for the tensorial model. [ProDy wrapper](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/bbenm.py) ·
[ProDy C source](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/bbenmtools.c)

Adaptive ANM between mapped structures and ClustENM-style sampling rebuild
the contact network at each analyzed structure. The optional `sparse=True`
route uses the certified Rust shift-invert solver on those local networks.
The output records the number of completed solves, the solver and the
factor ordering used. LinDelInt extends displacements and MolSysMT handles
molecular coordinates, assembly and refinement. LandscapeMT owns general
ensemble inference, free-energy landscapes and kinetics.
[Adaptive ANM](https://pubmed.ncbi.nlm.nih.gov/19381265/) ·
[ClustENM](https://pmc.ncbi.nlm.nih.gov/articles/PMC5088496/)

#### Repeated ANM solves

Each timing is the median of three interleaved runs on one Xeon E5-2630 v4
core with five positive modes. The 181L models used 162 Cα atoms and an
8 Å cutoff. The larger control used 540 uniform points in a 30 Å cube
(NumPy seed 651) and a 9 Å cutoff. Adaptive paths aimed toward a 0.36 Å RMS
displacement along the first mode, with a 0.10 Å step, a 0.008 Å tolerance
and six steps at most. Sampling used two generations, four draws per parent,
three retained parents per generation, 0.20 Å amplitude, 0.02 Å cluster
radius and seed 31.

| Network and workflow | Solves | Dense total, ms | Rust partial total, ms | Network construction, ms in Rust route | Rust solve total, ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| 181L adaptive path | 4 | 363 | 208 | 81 | 52 |
| 181L sampling | 4 | 357 | 182 | 77 | 54 |
| 540 nodes, adaptive path | 6 | 7581 | 2289 | 790 | 1443 |
| 540 nodes, sampling | 4 | 5118 | 1444 | 512 | 903 |

On 181L the five principal cosines agreed with one to rounding precision.
Both paths reached 0.00612 Å RMSD after four steps and agreed to within
`1.2e-14 nm` per coordinate. The larger paths agreed to `3.2e-12 nm`
and both reached the six-step limit at 0.183 Å RMSD. Both solvers
retained six sampled conformations across two generations on each network
and met the requested RMS displacement to rounding precision. Seeded draws
reproduce within a solver. The dense default also accepts windows that cut
through a degenerate cluster.

The 181L fixed-pose example used the sparse solver with a secondary-structure
spring, a 0.6 Å amplitude and seed 79. A fresh reader verified the original
atom axis and unchanged ligand positions, and recalculated all BindingMT
contact distances with MolSysMT. The first sampled structure retained 17,
gained three and lost one contact at 4 Å. The native PharmacophoreMT ring
retained its atom mapping, the MolSysViewer export opened the saved
structure, and the report captured the solver and sampling references
through Ackredit.

#### Reusing the local ANM workspace

A profile of the same two controls found repeated MolSysMT conversion and
argument digestion for atom pairs in the contact-vector calculation. Each
path or sampling run now creates one local ANM. It uses MolSysMT to update
coordinates, find contacts and calculate their vectors on each structure.
The already validated atom-pair arrays go directly to MolSysMT's public
`get_vectors` call. Updating contacts invalidates all previous spectra
and recomputes the spring weights on the new structure.

Three interleaved runs on one core compared sparse shift-invert before and
after this change. The time for geometry and rebuilding includes MolSysMT
coordinate updates and excludes the solve. These are medians in milliseconds.

| Network and workflow | Geometry and rebuilding before | After | Total before | After |
| --- | ---: | ---: | ---: | ---: |
| 181L adaptive path | 76 | 51 | 188 | 164 |
| 181L sampling | 77 | 50 | 179 | 148 |
| 540 nodes, adaptive path | 780 | 452 | 2316 | 2043 |
| 540 nodes, sampling | 535 | 293 | 1539 | 1286 |

There were four contact builds in each sampling run and four and six in
the adaptive paths. Both versions produced bitwise identical coordinates
for every output structure in the comparison.

## Attribution and suite integration

Record the primary scientific references for every method and variant before
implementation. Use the real Ackredit checkout during development and record
the provider version used in the local workflow. Capture the method
actually executed in the application's session. Distinguish the original
formulation, reference implementation and software used for the result.
Preserve detached bibliography and producer versions through export and
reload. Retain the method metadata if Ackredit is unavailable and diagnose
provider failures through SMonitor. Test reused references across results,
workflow capture, provider absence or failure and fresh readers.
[Ackredit integration guide](../ACKREDIT_GUIDE.md)

Use ArgDigest once at public argument boundaries and PyUnitWizard for explicit
units at numerical, serialization and viewer boundaries. Use DepDigest for
selected optional providers and SMonitor for structured status and errors.
Verify that a non-default unit policy yields the same physical result.
[ArgDigest](../ARGDIGEST_GUIDE.md) · [PyUnitWizard](../PYUNITWIZARD_GUIDE.md) ·
[DepDigest](../DEPDIGEST_GUIDE.md) · [SMonitor](../SMONITOR_GUIDE.md)

The first notebook and MolSysViewer workflow should let a user select a
pocket or interface, view its response and compare the dimer with the
reduced and isolated chains. Link table rows, residue colors, PRS heatmaps
and displacement arrows by the same node identities. The notebook and
viewer should read the same saved result and show its effective parameters
and citations. Use the public `view.molsys` input.
[Viewer add-on](elastnetmt_addon_follow_up.md)

TopoMT supplies pocket membership, geometry and hydrophobicity descriptors.
Use fixed memberships when comparing mechanical scores, and use TopoMT to
measure geometry along the generated conformations. PharmacophoreMT can
compare the presence, position and orientation of pharmacophore features
across mapped structures. BindingMT can evaluate the poses and interfaces
of selected conformations within its qualified routes. AlloMT owns the
functional interpretation and experimental comparison. Deliver these
integrations through supported APIs and route any missing reusable operation
to its owning component. [Suite ownership](../MOLSYSSUITE_GUIDE.md#component-responsibility-map) ·
[1TCD study criteria](https://git.uibcdf.org/MolI/allomt/src/branch/main/devguide/research/1tcd_study_plan.md#comparison-criteria)

## Local acceptance criteria

1. Use analytic networks and independent reference calculations to verify
   contacts, symmetry, energy, null modes, spectral residuals and invariants.
   Include chain breaks, repeated residue numbers, singular reductions,
   undefined normalizations and failed calculations that preserve prior
   valid results.
2. Verify portable model and sampling results with explicit atom and
   structure correspondence, length units, chemical state and detached
   attribution. Reopen representative outputs in an independent process and
   exercise their downstream analysis. Use the recorded 1TCD assembly,
   pockets and reduced and isolated controls when validating the integrated
   demonstration.
3. Measure time to first result, repeated results, full scans and peak memory
   on fixed inputs with bounded thread counts. Record timings by phase and
   keep scientific tolerances fixed when deciding whether a new solver
   replaces the default. Include a larger sparse case to test the partial
   solver beyond the 1TCD size.
4. Build and exercise the native extension from the working checkout in the
   existing Linux/Python 3.14 development environment. Verify the import
   origins of ElastNetMT and its native extension. Run the Python and Rust
   tests and the strict Sphinx build. Verify the representative scientific
   notebook with its MolSysViewer output when changing that demonstration.
   Record the source and provider versions alongside the local results.

Use [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10) to
coordinate the provider delivery. Link the periodic regression, Rust solver
work, scientific methods and consumer verification to their owning issues as
each work item is defined. Report the public entry points and executed 1TCD
example after each applicable delivery. TopoMT reviews the pocket and
geometry handoff, and AlloMT uses the evidence to decide when to resume its
study.
