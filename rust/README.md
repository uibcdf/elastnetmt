# Owned ENM numerical kernels

This crate builds private `elastnetmt._rust` through PyO3, rust-numpy and
setuptools-rust. Public GNM/ANM accept `engine="rust"`; `auto` selects the same
Rust constructor and uses NumPy LAPACK for dense spectra. Choose
`engine="rust"` to use the serial Faer eigensolver. `vectorized`, `parallel` and
`gpu` retain their NumPy, Numba and CuPy meanings. The installed extension is
required and imported lazily on construction; missing/broken loads propagate
without substitution. MolSysMT owns molecular geometry. LinDelInt supplies
interpolation for mode trajectories.

## Kernel contract

`build_kirchhoff(contacts)` accepts bool `(N, N)` NumPy contacts, symmetric with
a false diagonal, and returns a new float64 graph Laplacian.
`build_hessian(coords, contacts)` additionally accepts finite float64 `(N, 3)`
positions in numeric nanometers and returns a new `(3N, 3N)` Hessian in node-major
XYZ order. Contact distances squared must be finite and positive. C/Fortran/
strided layouts are supported. Wrong dtypes raise TypeError; invalid shapes or
geometry raise ValueError. Boolean contacts use NumPy logical truth for any
nonzero storage byte, normalized through a uint8 view before constructing Rust
booleans; input bytes remain unchanged (see rust-numpy #509).
Disconnected/empty matrix inputs are valid; the model
owns minimum-node, nullspace and typed scientific error policy.

Inputs are snapshotted before detached computation and outputs own storage.
Rust releases the GIL, runs at one thread (`NUM_THREADS = 1`) and creates no
pool. Dense analysis uses quadratic matrix storage and a complete cubic
eigensolve. Rust uses portable SIMD kernels with one numerical thread. Mode truncation applies to the spectral analysis that follows. The constructor
does not modify application thread environments or unit policy.

`model.get_low_modes(k)` assembles a sparse central-spring operator from
MolSysMT neighbor edges. A shifted Cholesky factor drives a restarted block
Krylov iteration. The solver checks residuals in the original operator and
uses sparse LDLᵀ inertia to verify numerical nullity and the returned mode
boundary. The shifted factorizations reuse the compressed pattern and one
values buffer. The operator applies each stored coefficient to a contiguous
block of Krylov vectors. The restart space adds up to 32 columns, capped at
the operator dimension, to reduce repeated triangular solves.
For eligible nonperiodic graphs, the solver compares AMD with geometric
nested dissection. The dissection covers edges crossing each spatial split
and keeps the Cartesian components of each node together. The solver selects
the geometric ordering when the predicted factor is smaller by more than 5%.
AMD is available within the same iteration budget if the candidate solve
cannot certify its spectrum. `factor_ordering` reports the ordering that
produced the returned modes.
Faer selects a simplicial or supernodal factorization from the symbolic
structure. The supernodal route works in dense blocks and can store
additional entries. `factor_entries` is the number of stored values in one
factor, including its block storage. Peak memory also depends on the Krylov
basis and factorization workspaces. [Shift-invert Lanczos](https://epubs.siam.org/doi/10.1137/S0895479888151111) ·
[AMD](https://doi.org/10.1137/S0895479894278952) ·
[Nested dissection](https://doi.org/10.1137/0710032)

Set `solver="lanczos"` on `get_low_modes` to apply the sparse operator
directly with a retained Ritz basis across restarts. This option projects out
the complete analytic rigid space and uses the same LDLᵀ inertia checks.
It allocates the LDLᵀ factor for certification. The result names the solver
and reports restart rounds, operator applications and zero inverse
applications. Shift-invert remains the default for general networks.
[Thick-restart Lanczos](https://doi.org/10.1137/S0895479898334605)

For sparse APOP scans, Rust prepares the GNM edge graph once for the
perturbations, then merges each pocket clique into the compressed columns.
It reconstructs the weighted degree from the active springs. The scan
retains one candidate symbolic factor and reuses it when both compressed
index arrays match. Each perturbation receives new numeric factors and its
own spectrum certification. `scan_pockets(..., sparse=True, solver="lanczos")`
selects unshifted Lanczos for both the reference and the candidates.

For `get_relaxed_modes` and sparse ESSA, Rust partitions the central-spring
GNM or ANM on the ordered retained nodes. A positive definite environment
uses a sparse Cholesky factor. Sparse ESSA2 uses the same GNM pathway.
Shift-invert solves the augmented system with a shift on the retained
diagonal and projects the solution onto the retained nodes.
The Rayleigh and residual calculations apply the Schur complement by
solving against the environment factor. LDLᵀ inertia on the shifted
augmented system certifies the reduced spectrum. Rust stores the augmented
operator in compressed sparse columns and applies the Schur complement
implicitly.
The reduced ANM solver checks a minimum of six isolated rigid modes or three
periodic translations and reports the numerical count on the retained axis.
The spectral scale refers to the original augmented operator, and the stored
factor entries describe the operator used for certification.
[Haynsworth inertia formula](https://doi.org/10.1016/0024-3795(68)90050-5)

If the environment has a numerical null space, Rust checks that the null
directions decouple from the retained nodes. It diagonalizes the environment
block and rescales its positive eigenspace to give an identity block. The
same shift-invert solve then operates on the projected augmented matrix.
Diagnostics report the environment solver and nullity, and an additional
inertia count certifies positive semidefiniteness of the relaxed spectrum.
The environment eigensolve uses dense storage on that block.
[Generalized Schur complement](https://doi.org/10.1137/0126013)

The dense reduction evaluates the source quadratic energy on the retained
displacement and its lifted environment. It includes the environment solve
residual in that evaluation, so first-order errors in the harmonic response
cancel in the reduced stiffness. The same map lifts proposals and defines
the environment contribution to the effective mass.

## Build and qualification

Source builds require Rust/Cargo. Build isolation supplies Python dependencies
from `pyproject.toml`. Cargo.lock pins PyO3/rust-numpy 0.29.0 and Faer 0.24.4; `abi3-py311` and
setuptools' `py-limited-api = cp311` select the stable ABI floor. Compilation
alone does not qualify other platforms/interpreters. Source archives include
the Rust crate/lock and both Python distribution roots.

Use task-owned Cargo/output directories during development:

```bash
export CARGO_HOME="$PWD/.cache/rust-enm/cargo"
export CARGO_TARGET_DIR="$PWD/.cache/rust-enm/target"
export PYO3_PYTHON="$(command -v python)"
cargo fmt --manifest-path rust/Cargo.toml --check
cargo clippy --locked --manifest-path rust/Cargo.toml --no-default-features -- -D warnings
cargo test --locked --manifest-path rust/Cargo.toml --no-default-features
python -m build --sdist --outdir .cache/rust-enm/sdist
python -m pip wheel .cache/rust-enm/sdist/*.tar.gz --no-deps --wheel-dir .cache/rust-enm/wheels
```

Provision a compatible complete suite environment before installing the wheel.
The required scientific selector is `tests/physical/test_native_matrix_kernels.py`
(no optional skips). Existing model physics/calibration/unit/error/state and
trajectory guards execute through NumPy and Rust. CI builds one wheel per
Linux/macOS arm64 platform and installs those same bytes on Python 3.11–3.14.
The complete suite runs in a temporary directory with tests/governance inputs
and neither Python package source root. `devtools/native_wheel.py` verifies
all declared runtime/native hashes before/after science, version and import
origin. Hosted qualification/public admission remain #19; native Conda delivery
remains #18 and [MolSysSuite #113](https://github.com/uibcdf/molsyssuite/issues/113).
No public release is selected; historical noarch callers are suspended.

## Reproducible construction measurements

`devtools/enm_benchmark.py` owns fresh-process orchestration with explicit
MKL/OMP/OpenBLAS/Numba limits. `load_native(path, module_name="_rust")` loads
exact bytes. `load_prototype(path)` retains the old init name for historical
samples; the development crate has been retired. `run_case(case, extension=None)`
uses the same interpreter and managed worker files/caches. Failures propagate.

```bash
python devtools/enm_benchmark.py --sizes 64 256 497 --cutoffs 0.7 1.4 --engines numpy numba rust --extension .cache/rust-enm/target/release/lib_rust.so --threads 1 --trials 3 --repeats 3 --solve --output .cache/rust-enm/comparison.json
```

The displayed library path is Linux; use the actual built file on the tested
platform. NumPy/Numba/threadpoolctl and compatible suite providers must be
installed. Comparison requires one thread for all engines. Synthetic uniform
3D points have fixed density and explicit nm units; public MolSysMT computes
contacts. Rust validates/snapshots inputs; NumPy/Numba assume validated buffers.

Fields separate imports, contacts, backend loading, first construction (Numba
JIT included), warmed construction and optional NumPy eigh after parity. RSS is
the process-lifetime high-water mark before parity/solve, including imports,
inputs/output, backend loading and temporaries; it is not kernel-only memory.
First use means a new interpreter, not an OS cold disk. Raw samples, threadpool
identity, source revision and binary hashes are retained. Historical measurements
are in `devguide/benchmarks/rust_enm_2026_10_10.md`; original byte/source identities
are unchanged. Matrix speedups do not establish equal whole-model speedups.
Ordinary CI has no timing threshold. Ackredit remains an optional application
attribution boundary; this backend adds no eager provider registration.

Explicit Numba remains during installed qualification under #26; maintainers
review coexistence by 2026-11-10. Remove task-owned caches/build resources when
qualification and measurements no longer need them.

The same tool can time initialization and the first/cached `get_modes()` queries
on a real molecular file through the installed public models:

```bash
python devtools/enm_benchmark.py --public-structure /path/to/1tcd.pdb --cutoffs 1.2 --engines numpy numba rust --threads 1 --trials 3 --repeats 3 --output .cache/rust-enm/public-model.json
```

Provision/install the runtime being compared before invoking this mode; workers
do not inject the checkout into the import path. The output records the actual
runtime file and native digest. NumPy eigh is timed transparently, and repeated
cached queries must not diagonalize again. Initialization includes the public
MolSysMT contact defaults (these provider workers are not a threadpoolctl claim).
Registered BLAS/OpenMP and owned Rust/Numba threads are bounded as above. These
measurements perform no matrix parity allocation before the solve and report
actual initialization-plus-first-query time separately from imports/process
startup. Each fresh process represents a first query, not a cold OS disk cache.

To locate preparation costs without solving spectra, compare first file use,
repeated file parsing and the first model's already converted public
`molecular_system`. All paths retain conversion, selection and validation;
the tool checks identical node order/contacts and unchanged input coordinates.

```bash
python devtools/enm_benchmark.py --public-structure /path/to/1tcd.pdb --preparation-only --models ANM --engines rust --cutoffs 1.2 --trials 3 --repeats 3 --output .cache/rust-enm/preparation.json
```

Use a separate invocation with `--profile-preparation` for the forty leading
cProfile rows of first initialization. These diagnostic times include profiler
overhead and must not be mixed into unprofiled benchmark comparisons. Rows cover
the calling thread, overlap recursively and must not be summed. Repeated-file
and prepared-input times are warm measurements in the same interpreter; they
do not remove first-use costs from a new process. Public preparation mode never
loads a native kernel merely to construct contacts. Provision the intended
runtime and record provider versions/source identity when retaining evidence.
