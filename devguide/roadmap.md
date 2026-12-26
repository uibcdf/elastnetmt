# ElastNetMT Roadmap

Start with the [development checkpoint](CHECKPOINT.md) for the source
revision, environment, commands and [validation records](validation/README.md).

## Priorities toward 0.4.0

The development line after the `0.3.1` source tag includes MolSysMT
dynamics and optimizer history, crystal copy provenance and the
MolSysViewer `View` migration. Work currently targets Linux and Python 3.14.

1. **Check ClustENMD convergence.** Preserve the [short 181L replay](anm_sampling_plan.md#two-generations-with-dynamics-on-the-selected-representatives).
   Add a converged control on a smaller structure, then assess how the
   selected representatives and their energies vary across seeds.
2. **Protect the provider interfaces.** Keep crystal mappings and minimizer
   reports intact across saved results. Check the demo and figure export
   when changing the [viewer pair](pending_proposals/adopt_required_python_314.md#view-integration-2026-12-25).
3. **Repeat complete Linux validation** on a new candidate with the
   [current Forgejo inputs](../devtools/requirements/forgejo_py314.txt).
   Track source and installed results separately under
   [ElastNetMT #15](https://git.uibcdf.org/MolI/elastnetmt/issues/15).
   Other platforms, interpreter versions and package publication remain
   future distribution work.

## Implementation history

The [modernization plan](modernization_plan.md) defines the local acceptance
criteria for the Rust core, ENM methods and the 1TCD workflow. Its
[November baseline](modernization_plan.md#combined-development-checkpoint-2026-11-29)
records the earlier AlloMT handoff.

The [scientific development plan](scientific_development_plan.md) records
local implementations of directional response, dynamic domains, empirical
comparison, interaction laws and internal-coordinate sampling. Its
[December 2026 checkpoint](scientific_development_plan.md#local-implementation-checkpoint)
records the local controls and open provider work.

The [ProDy and APOP implementation checkpoint](prody_apop_followup_plan.md#local-implementation-checkpoint)
records all nine accepted deliveries, including automatic membrane lattices
and the mechanical bridging reference replay.

## Modernization review of 2026-10-10

The following milestones describe the October review. Consult the
[open reports](pending_proposals/README.md) for outstanding qualification.

1. **Establish a measured baseline.** Inspect current suite policy, exact CI
   jobs and scientific assertions. The baseline is structurally conformant,
   but four Python 3.11/3.12 cells fail in LinDelInt's automatic fallback.
   TcTIM reference inputs must come from installed local data in tests.
2. **Repair core numerical and value contracts.** Stabilize GNM calibration,
   plot and cutoff state (#21); preserve application unit policy; activate
   ArgDigest value contracts and lazy DepDigest engine boundaries (#14).
   Protect symmetry, zero modes, rotation/translation invariance and physical
   trajectory amplitude. PR #22 at f3e6456 passed the eight-cell source matrix,
   viewer contract, suite policy and distribution governance, and was merged
   into main as 83293db on 2026-10-10. Report #21 is resolved and archived.
3. **Qualify the consuming routes.** Use one published Pytest Receptor pin in
   full scientific CI and independent governance, exercise Numba parity with
   Numba installed, and inspect all eight source cells plus viewer contract.
   Track the vectorized interpolation default as a consumer workaround for
   lindelint#8, rather than claiming the provider automatic route is repaired.
4. **Complete scientific edge-case contracts.** Specify disconnected or
   underconstrained networks, duplicate/empty selections, absent or constant
   experimental B factors, and unavailable physical stiffness. Add mechanism
   tests and convergence/performance measurements before expanding solvers.
   The correction for #23 implements node/spectrum/profile contracts, explicit
   failures, candidate filtering and state preservation. It is integrated;
   report #23 is resolved and archived. Complete hosted qualification is
   recorded in PR #22. Performance and larger solver work remain separate
   follow-up work.
5. **Refresh the complete documentation and add-on review.** The core GNM/ANM
   examples, API navigation, public NumPy docstrings and offline executable
   tutorials now pass a strict forced-execution Sphinx build and 130 local
   tests (#8/#25). Report #25 is resolved and archived. Remaining work includes
   deployed documentation (#13) and viewer/export contract review.
6. **Qualify installed delivery.** Resolve compatible public sibling routes,
   commit a real release plan, qualify the exact candidate bytes outside the
   checkout across Python 3.11–3.14 on Linux/macOS arm64, and verify public
   installation before advertising support (#18/#19). Source CI alone does
   not complete this milestone.

## Rust performance evaluation (#26)

The first serial PyO3 construction prototype passed 108 fresh-process
comparisons on Linux/Python 3.14. On the measured 497-node ANM, NumPy
`eigh` dominated the warm solve. The [integrated Rust crate](../rust/README.md)
provides matrix construction and optional dense and sparse solvers.
The default dense path uses Rust construction and NumPy LAPACK.

The ABI3 Conda recipe passed declaration review against the example plan.
The [local wheel replay](validation/README.md#source-tag-031-on-12-december-2026)
covers the recorded Linux build. Hosted qualification and native Conda
delivery remain open. Noarch publication is suspended under #18 and
MolSysSuite #113.
See [the measured proposal](pending_proposals/rust_enm_kernels.md)
and [the reproducible samples](benchmarks/rust_enm_2026_10_10.md).

## Phase 1: Structural Foundations & Suite Alignment
*Status: IMPLEMENTED IN PART; qualification and contract review remain open.*

- [x] **Inheritance Refactoring:** `ElasticNetworkModel` base class unifies `GNM` and `ANM`.
- [x] **Contact Map Centralization:** Moved to `_private/contacts.py` with unit-aware normalization.
- [x] **Suite Integration:** 
    - ArgDigest value registry and optional-engine DepDigest boundaries.
    - Integrated `lindelint` for full-atom trajectory generation.
- [x] **SMonitor Diagnostics:** Deep instrumentation for network integrity and spectral health.
- [x] **Tiered Testing:** Basic `smoke`, `physical` and `integration` tests implemented.
- [ ] **Complete Qualification:** All required source and installed routes reviewed.

## Phase 2: Performance & Physics Refinement
*Status: IN PROGRESS*

- [x] **Hessian Vectorization:** Implemented Level 1 (NumPy) and Level 2 (Numba).
- [x] **GPU Acceleration:** Level 3 (CuPy) implemented for spectral decomposition.
- [ ] **Lazy Evaluation Engine:** Refine dormant state triggers (Mostly done in Phase 1).
- [x] **B-Factor Engine:** Separate raw predictions and fitted scale; protect repeated fitting and final cutoff state (#21).

## Phase 3: Drug Discovery & Pocket Dynamics
*Focus: Integration with TopoMT and PharmacophoreMT.*

- [ ] **Ligand Perturbation:** Implement `model.add_ligand()` to add non-protein nodes to the Hessian matrix.
- [ ] **Pocket Breathing:** Develop tools to track pocket volume (TopoMT) along mode trajectories.
- [ ] **Dynamic Pharmacophores:** Define tolerance ellipsoids for pharmacophoric points based on local flexibility.
- [ ] **AI-Binder Ensembles:** Create standard exporters for conformational ensembles compatible with BindCraft and RFdiffusion.

## Phase 4: Scaling & Advanced Biology
*Focus: Supramolecular Scale and AI-Readiness.*

- [x] Implement sparse low-mode solves with [shift-invert and Lanczos](../rust/README.md#kernel-contract).
- [ ] Measure memory, runtime and certified mode counts on larger systems.
- [ ] Extend the [two-state controls](scientific_development_plan.md#local-implementation-checkpoint) to additional transitions.
- [ ] **Elastic Descriptors:** Build the featurization engine to extract "mechanical fingerprints" for ML models.
- [ ] **Quaternary Assembly:** Develop mechanical complementarity metrics for predicting protein-protein association.

## Cross-Cutting Track: MolSysViewer Add-on
*Status: IN PROGRESS*

- [x] **Add-on Skeleton:** `molsysviewer_elastnetmt` exists in-tree and is discoverable by MolSysViewer.
- [x] **Viewer Runtime:** Cached runtime for ENM state, overlays, and parameters is implemented.
- [x] **Overlay Adapters:** Contact links, normal mode vectors, and anisotropy ellipsoids are rendered through MolSysViewer shape primitives.
- [x] **Recipe Metadata:** Runtime snapshots and export helpers capture the parameters used by the original overlay workflows.
- [x] **Studio Foundations:** Local 181L verification covers the display title, bound results, HTML delivery and separation from scientific archives.
- [x] **Interactive Analysis:** Model spectra and perturbation response are available in the Studio interface with mapped selections.
- [x] **Ensembles and Comparison:** Signed mode mixtures, independent result views, mapped comparisons and portable handoff are implemented.
- [x] Use the paired `molsysviewer.View` form in the demo and figure export.
- [ ] **Advanced Qualification:** Evaluate prepared atomistic cases and end-to-end downstream consumers on the current local stack.

See [ElastNetMT Add-on Plan](elastnetmt_addon_plan.md) for the execution order and scope boundaries.

## Future Horizons
- **Mechanopharmacology:** Force-responsive drug design.
- **Environment-Aware ENM:** Temperature and pH-dependent elasticity.
- **QM/ENM Hybrids:** Quantum-level precision for ligand pockets.
- **Haptic Dynamics:** Real-time interactive manipulation in MolSysViewer.
