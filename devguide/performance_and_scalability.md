# Performance and scalability

Size decisions need actual coordinates, contact density, available memory,
thread/backend configuration and the requested observable. No universal
workstation node ceiling is qualified. Use the
[reproducible benchmark](benchmarks/rust_enm_2026_10_10.md) and
[tool contracts](../devtools/rust_enm/README.md).

## Dense storage and solve cost

A float64 Kirchhoff matrix occupies `8 * N²` bytes. The ANM Hessian is
`3N × 3N`, so its output alone occupies `72 * N²` bytes. Contacts,
construction temporaries, eigenvectors, solver workspace and process imports
increase total memory. For example, a 5000-node ANM output alone is 1.8 GB
(decimal), which is not evidence that a full solve fits or completes.

The default assembly uses Rust contact kernels. The dense automatic engine
uses LAPACK for diagonalization. Faer supplies a dense alternative and the
certified sparse solvers. Contacts and active edge weights are available
before choosing a solver.

## Reuse and resource policy

Model spectral queries reuse cached results. Contact rebuilding invalidates
spectra and fitted observables through the owned model reset operations.
Consumers should choose meaningful coarse-grained nodes and requested
observables before allocating large matrices. Native implementations must
honor explicit resource policy rather than consuming every core by default.

The initial serial construction study covered 64, 256 and 497 synthetic nodes.
The later sparse campaign measured 6,000-node GNMs and 1,200-node ANMs.
Peak RSS is a process-lifetime high-water mark.
[Sparse benchmark](benchmarks/sparse_local_completion.md)

## Larger systems

`model.select_mode_solver(n_modes, dense_memory_mib=256)` and Studio use the
prepared contact count, degrees of freedom and requested spectral fraction.
The dense estimate reserves four square float64 arrays. This describes solver
workspace and excludes the rest of the process. Short windows on sparse
large graphs favor shift-invert. Compact protein ANMs that fit the budget
favor dense diagonalization, including the 534-node KcsA–Fab control. The
thresholds are a local heuristic. Use an explicit solver for a controlled
benchmark. Sparse calculations retain residual and terminal-gap diagnostics.
[KcsA–Fab timings](scientific_development_plan.md#local-reference-inputs-and-observations)
