# ElastNetMT scientific development plan

## Objective and baseline

Extend the numerical library so that a user can fit forces to an observed
motion, identify mechanically coherent domains, and test which elastic
representation predicts independent observables. The deliverables are
public Python APIs, reusable numerical kernels, portable results and
reproducible scientific controls.

The starting point is ElastNetMT `c920dea`. Use the recorded GNM, ANM, VSA,
RTB, membrane, generalized and tensorial controls. The software references
are ProDy 2.6.1 at `cfbbacc6` and APOP at `2e57ce3`. The APOP numerical control
uses fixed pockets and independent 5/9 matching. The paper's 5/15 window
and the ElastNetMT one-to-one matching rule are explicit comparison settings.
[Modernization and reference controls](modernization_plan.md) ·
[APOP paper](https://doi.org/10.1093/bioinformatics/btad275) ·
[Sampling and reconstruction](anm_sampling_plan.md)

Qualify each delivery in the local Linux `MolI_dev@3.14` development
environment. The study of how flexibility changes binding-site analysis
and the distribution milestone retain their separate plans.
[Current scope](modernization_plan.md#scope-and-completion-environment)

The [integrated research plan](integrated_research_plan.md) applies
these numerical methods to mutations, ligands, peptides and protein
interfaces. The [binding partner study](binding_partner_effects_plan.md)
defines the receptor controls and [pocket tracking](cryptic_pocket_tracking_plan.md)
defines the corresponding geometric observations.

## Local implementation checkpoint

On 2026-12-02 all five deliveries had usable implementations in the local
Linux/Python 3.14 development checkout. The focused serial run passed 38
tests covering the five deliveries, archives, prepared environments and
representative mechanics. The 181L developer replay independently verifies
exact agreement at the end of four Langevin steps under the ProDy-prepared
mechanical model and matched initialization.
[Matched mechanical stages](anm_sampling_plan.md#short-dynamics-of-cluster-representatives)

| Delivery | Implemented and checked | Remaining qualification |
|---|---|---|
| Directional responses | Bounded Cartesian force scan, mapped inverse fit, balanced contact-force fit, portable results, rank-zero and rank-one response controls, and sparse/dense agreement at 534 nodes | Larger sparse performance campaigns |
| Dynamic domains | Longitudinal SPECTRUS-style affinity, fixed and eigengap-based counts, disconnected components, quantitative RTB and endpoint-distance comparisons on adenylate kinase, and independent ensemble controls on 1L2Y | Wider calibration of partition choice and RTB budget for local observables |
| Empirical comparison | MolSysMT alignment and PCA, mapped ANM subspaces and GNM profiles, convergence by observable, separate inverse-compliance and Eyal–Bahar stiffness, independent controls on 2K39 and 1L2Y, and trajectory windows from villin and 1U19 | Validation across simulation replicates before model promotion |
| Interaction laws | ED-ENM, typed radii, multiscale kernels, calibrated Cartesian frequencies, analytical and empirical dense heteroENM controls, explicit environments, and end-to-end ENCoM agreement with Vcontacts and NRGTEN on 2VVO and 181L | Qualified heterogeneous and multiscale model promotion and a [TopoMT provider for directed atomic contact areas](https://git.uibcdf.org/MolI/topomt/issues/157) |
| Internal coordinates | Acyclic torsional projection with optional kinetic masses and calibrated frequencies. Finite signed mixtures, restrained torsional and radial refinement, matched ANMD proposals and constrained minimization on 181L, converged ANMD controls on HP35, and matched ClustENMD selection, minimization and integration on 181L. Converged fixed-endpoint two-state comparator on 4AKE → 1AKE | Mass-weighted spatial alignment, qualification with a published MolSysMT providing bounded integration, and broader comparisons of atomistic refinement and default heating protocols. A public two-state method needs geometry and convergence controls on more transitions |

The main projections, force blocks and selected eigensolves use existing Rust
kernels. MolSysMT owns alignment, atom and bond access, finite torsion
rotations, and structure assembly. Torsional spectra can use a relative
kinetic metric, and generated structures use an unweighted Cartesian fit in
MolSysMT. The tangent error uses the same spatial alignment as the structures.
A spatial fit in the kinetic metric remains open provider work.
The 2026-12-14 integration uses MolSysMT's public operations for bounded
dynamics, force-group energies, sampled optimizer histories and mapped
crystal neighbors. The development source `158d776f8` provides all four.
The earlier installation pin `600e76ad4` retains direct OpenMM integration and
group queries. Requesting history or crystal neighbors on that revision
raises an explicit capability error. The [View migration](pending_proposals/adopt_required_python_314.md#view-integration-2026-12-25)
subsequently moved the private source check to `4c1204361`.
In separate Linux/Python 3.14 processes, the current ElastNetMT code with
the older MolSysMT source reopened a refinement with sampled histories and
an 181L perturbation response with six mapped crystal copies produced with
the newer source. Both source revisions used the same local native extension.
[Provider evidence](https://git.uibcdf.org/MolI/elastnetmt/issues/12) ·
[Mass-weighted fit](https://git.uibcdf.org/MolI/molsysmt/issues/22) ·
[Prepared-context dynamics](https://git.uibcdf.org/MolI/molsysmt/issues/685) ·
[Optimizer history](https://git.uibcdf.org/MolI/molsysmt/issues/708)

### Scientific review and receiving evidence

The five work packages were committed together in `01a9199`. Regression
tests added after review exercise the following combinations through the
public API.

| Combination | Acceptance evidence |
| --- | --- |
| Structure-assigned chemistry and finite torsions | A 5XJH fixture toggles the Cys273–Cys289 bridge between two chemical states. Phi at residue 280 is rejected in the closed loop. The open state reaches its target and preserves every covalent length. Reusing its spectrum after a bond change is rejected. [Torsion tests](../tests/physical/test_torsional_modes.py) |
| Reordered relaxed subsystems and longitudinal forces | On 1L2Y with a 10 Å cutoff, the full candidate list agrees with distances on the retained axis. The 16.19 Å pair is excluded and the 5.57 Å pair is available in either direction. [Directional response tests](../tests/physical/test_directional_response.py) |
| Normalized and physically calibrated internal terms | Mixed normalized terms give the same calibration error for thermal covariance, Cartesian frequencies and torsional frequencies. Specifying an angular stiffness ratio in Å²/rad² recovers independently computed covariance and frequencies. [Interaction law tests](../tests/physical/test_interaction_laws.py) |
| Undefined observables | Single-site self-only PRS reports zero valid sensitivity values. Repeating an identical structure two, three or five times gives no resolvable empirical variance. [Empirical tests](../tests/physical/test_empirical_dynamics.py) |
| Spring-law comparison | Each replicate has its own map and contributes one PCA. Paired intervals use independent replicates as the statistical units. Source scores, atom indices, aligned-coordinate hashes, seed and bibliography survive reopening. The synthetic replicate control validates the computation. Independent simulation replicates are still needed to qualify fitted laws. [Comparison guide](../docs/contents/user/models/analysis_workflows.md#compare-spring-laws-across-independent-replicates) |

Python and Studio share solver selection for central-spring networks and
the scientific archive readers. An integer mode request returns the same
positive subspace for covariance, PRS and sampling with either solver. A
Studio recipe stores the selected solver and spectral extent. Older dense
recipes retain their original complete-spectrum behavior. The Results panel
can inspect detached directional responses, force fits, partitions, empirical
comparisons and paired spring-law scores, and present stored torsional structures.
The maintained model catalogue lists access, calibration and validation.
[Model catalogue](../docs/contents/user/models/catalogue.md) ·
[Studio integration tests](../tests/integration/test_addon_studio.py)

Finite torsional sampling uses MolSysMT's public explicit-block setter once
per axis, so nested torsions use the moving block from their own covalent
state. The batched, state-aware molecular operation is tracked by its owner.
[MolSysMT #714](https://git.uibcdf.org/MolI/molsysmt/issues/714)

On 2026-12-02 the local Linux/Python 3.14.10 source gate passed 88
selected tests covering the scientific packages, refinement, archive
interchange, Studio and the runtime resource inventory. A second selection
passed 23 additional sparse-solver and sampling controls, including signed
mixtures, reordering, VSA and RTB. The seven warnings across both runs
reported overlapping viewer regions, renamed bioassembly identifiers and
structure attributes dropped during concatenation. Three reporting-protocol
tests, the developer-guide index check, Ruff and the strict Sphinx HTML build
with notebook execution disabled also passed. These results cover the
development checkout with the existing local numerical extension.

### Local reference inputs and observations

These implementation controls use Linux Python 3.14 with one worker per
numerical library.

- **Adenylate kinase.** Use ProDy fixture commit
  `cfbbacc60722074c9e91f802f04dba0caee2f1f9`, with reference
  `mmcif_4ake_scipion.cif` (SHA-256
  `fcb2ff49a3e255797fee277ce28e0acace67f6e6ddf432841f8451f00cbde9e9`)
  and target `pdb1ake.pdb` (SHA-256
  `50d2a2a750407c9085e6ad88a21127e57c3cfcbf9fb1726f399dac9c6f294c31`).
  Select 214 chain-A protein Cα atoms and match `(chain_id, group_id,
  group_name)`. Use structure 0, an isolated ANM, a 12 Å cutoff and
  Faer. Omit ligand, waters and crystal contacts. Side-chain alternate
  sites are outside the matched axis. The core-only fit uses group IDs
  1–29, 68–117 and 161–214.
- **Adenylate kinase response and domains.** The highest attainable overlap
  was at group 117 for each recorded setting. With 20 modes, all-node fitting
  gave overlap 0.94694 and residual RMS 0.22918 nm, and core-only fitting
  gave 0.84777 and 0.42927 nm. With 50 modes, the corresponding results
  were 0.93967 and 0.24392 nm, and 0.83741 and 0.44240 nm. For fixed
  three-domain partitions at 10 and 12 Å, co-membership agreement was
  0.9783 at 20 modes and 0.9927 at 50 modes. For the 20-mode, 10 Å
  partition, mean observed absolute distance changes were 0.03888 nm
  across 1525 within-domain contacts and 0.04243 nm across 144 interdomain
  contacts. The RTB operator reduced 642 degrees of freedom to 18. The first
  ten RTB modes had an RMSIP of 0.80749 with the first ten ANM modes, and the
  longitudinal variance disagreed by a relative RMSE of 1.98. The variance
  result calls for a separate RTB budget when local pair motion matters.
- **1D3Z.** Use `External/FreeSASA/test_data/1d3z.pdb` from RDKit commit
  `07b2920df590501db247ea8952d3ae50e749382b` (SHA-256
  `76588bab869c42527a2d197c0b9edd8fcf385a4205c26a5608b8101f13e7ec45`).
  Use structure 0 as reference and align observations with the identity
  map on 76 Cα atoms. On structures 1–9, the ten lowest modes of isolated
  uniform and inverse-square ANM capture 0.60329 and 0.54556 of the observed
  population variance, respectively. RMSIP against five empirical components
  is 0.74460 and 0.71957. The corresponding unit-sum profile RMSEs are
  0.02075 and 0.04170 for ANM, and 0.06834 and 0.05810 for GNM. These
  observations come from one deposited NMR ensemble.
- **181L directional response.** Replay three signed force vectors at each of
  nodes 0, 20 and 46 using ElastNetMT and ProDy `calcPerturbResponse` with
  the same 20 ANM modes and 12 Å cutoff. The maximum coordinate difference
  was `3.28e-15` in normalized units. Reopen the directional scan and inverse
  fit in a new process and verify their Ackredit payloads. A separate scan
  of 32 sources and 16 forces per source took 0.056 s with 20 modes and
  0.371 s with all positive modes, on an already solved model with batch size
  16 and signed output. Peak traced Python allocations were 3.0 MB and
  6.9 MB, respectively. Batch sizes 4 and 16 agreed exactly in that run.
- **181L spring and affinity compatibility.** ProDy `GammaED` and
  `EDENMSpring` on the first 12 consecutive Cα atoms agreed to `2.85e-14`
  in the Kirchhoff matrix. For the 20-mode, 10 Å domain graph, ProDy
  `calcSpectrusSims` received the same longitudinal variances and matched
  both the kernel scale and the off-diagonal weights exactly. ElastNetMT's
  clustering excludes self-edges.
- **181L and 4AKE finite torsions.** Select chain-A amino acids and take the
  φ quartets at positions 7, 20 and 33 after excluding prolines. Combine
  the three modes at `[0.25, -0.30, 0.20] nm`. For radial reconstruction,
  use the same tangent direction and realized nodal RMS. On 181L the
  common RMS was 0.03308 nm and the torsional direction cosine was 0.99348.
  On 4AKE the corresponding values were 0.03016 nm and 0.99884. The RMS
  change in bond lengths was under `5e-16 nm` for the torsional samples.
  The radial structures followed the Cartesian tangent with RMS bond-length
  changes of 0.00333 nm and 0.00316 nm, respectively.
- **Prepared 181L refinement.** Select the protein from MolSysMT's
  `t4_lysozyme_L99A.h5msm`, use an 8 Å Cα ANM and take φ quartets at
  indices 7, 10 and 17. Generate a torsional proposal with amplitudes
  `[0.18, -0.15, 0.10] nm`. Generate its radial comparator using the same
  Cartesian tangent and realized nodal RMS of 0.020122 nm. Minimize each
  independently from its own complete structure. Use AMBER14 and OpenMM
  CPU with one thread, 5,000 kJ/mol/nm² positional restraints, 10 iterations
  and a force RMS tolerance of 10 kJ/mol/nm. The torsional and radial nodal
  errors were 0.00770 and 0.01022 nm, with direction cosines of 0.928 and
  0.863 after minimization. Force RMS values of 314 and 220 kJ/mol/nm
  identify both as unfinished minimizations. Repeating from the original
  proposals with a 480-iteration cap converged in both cases. Torsional and
  radial force RMS were 5.64 and 5.52 kJ/mol/nm, and nodal target errors
  were 0.01841 and 0.01840 nm. Direction cosines were 0.654 and 0.650,
  and bond-length RMS changes were 0.009082 nm for both. This protocol
  yielded comparable minima after an initial difference in target error.
- **181L torsional kinetic metric.** Compare the projected eigenspectrum on
  the modeled nodes with SciPy's direct generalized solve for three peptide
  torsions and nonuniform nodal masses. Check mass orthonormality, zero
  linear and angular momentum, and frequency scaling under a fourfold mass
  change. Validate the finite tangent in the alignment used by MolSysMT.
- **Torsional geometry controls.** On 181L, apply opposite small signed
  amplitudes for three modes and check the central difference of Cartesian
  harmonic energy against the projected torsional Hessian. Check covalent
  geometry and reject a proline rotation axis. On 5XJH, accept the φ torsion
  at group 200 and reject the φ torsion at group 280 inside the Cys273–Cys289
  disulfide loop. On 1K4C, reject a quartet spanning the unbonded boundary
  between chains A and B.
  [Torsional regression checks](../tests/physical/test_torsional_modes.py)
- **Prepared-input ENCoM.** On the first 12 consecutive 181L Cα nodes, use
  the same backbone connectivity and B matrix for both implementations, with
  entries 6.0 and 2.5 on pairs `(0, 5)` and `(3, 11)` respectively. Run the
  four Hessian methods of NRGTEN commit
  `b7d33db846e1bfbaa2b790f341ee442eaf84889d` with the supplied data. Convert
  the reference Hessian from ångström to nanometer coordinates by multiplying
  by 100. The relative Frobenius error is `1.68e-15` and the maximum absolute
  entry difference is `3.61e-9` in the shared numeric energy convention.
  The analytic and finite-difference controls also check the local terms
  and the directed surface aggregation. The run uses prepared B coefficients.
  [ENCoM](https://doi.org/10.1371/journal.pcbi.1003569) ·
  [Pinned NRGTEN reference](https://github.com/gregorpatof/nrgten_package/blob/b7d33db846e1bfbaa2b790f341ee442eaf84889d/src/nrgten/encom.py)
- **End-to-end ENCoM.** The reference command delegates actual constrained-
  Voronoi surface calculation to the prebuilt Vcontacts binary from
  `vcon-py 1.0.2`, with bonded contacts included and areas in Å². NRGTEN
  supplies its original Sobolev table and four Hessian terms. A test-only
  bridge connects its legacy surface callback to the binary. MolSysMT
  prepares the heavy-atom selection, supplies the shared PDB serial identities
  and verifies the atom axes. The model compares the same coordinates, all
  directed areas, and the same Cα nodes. Both implementations give six rigid
  zero modes in each test. [Vcontacts package](https://pypi.org/project/vcon-py/1.0.2/)

  | System | Chains | Heavy atoms | Cα nodes | Directed areas | Max. B error | Relative Hessian error |
  |---|---|---:|---:|---:|---:|---:|
  | 2VVO | A, B | 2358 | 312 | 31811 | 2.84e-13 | 8.98e-15 |
  | 181L | A | 1289 | 162 | 16715 | 2.27e-13 | 6.10e-14 |

  On 2VVO, A:Asp45–B:Arg141, A:Asp11–A:Asp45 and A:Asp11–B:Arg141
  have Cα separations of 6.062, 6.305 and 11.410 Å, respectively. Their
  relative spring strengths in the NRGTEN ångström convention are 720.98,
  28.14 and 16.79. This reproduces the ordering shown in the ENCoM paper.
  The original PDB SHA-256 is
  `a9b825a578d304eb4c94edfd9eaf9acdd404be03ad954c5964e5785e7a8fe428`.
  Use the reference checkout `b7d33db846e1bfbaa2b790f341ee442eaf84889d`
  and make Ackredit and the pinned Vcontacts package available to the check.
  The reference command prints the input hash, loaded reference commit and
  numeric errors. Its Ackredit payload includes the executed Vcontacts
  version and the constrained-Voronoi method paper.
  [2VVO deposition](https://www.rcsb.org/structure/2VVO) ·
  [ENCoM Figure 12](https://doi.org/10.1371/journal.pcbi.1003569.g012) ·
  [Constrained Voronoi contact areas](https://doi.org/10.1093/bioinformatics/18.10.1365) ·
  [Reference check](../devtools/encom_reference.py)

  ```bash
  python devtools/encom_reference.py 2vvo.pdb --chains A B --nrgten-source /path/to/nrgten
  ```
- **181L crystal shell.** Use the bundled PDB (SHA-256
  `77018feaaa65bb22dea47c784e8c059b0ccc09cd6dc7442b79cce83f3170985f`).
  Start with its six deposited SMTRY operations, orthonormalize the
  rounded rotations and use their Cartesian translations with lattice
  shifts over `[-1, 1]` in each cell direction. Exclude the unshifted
  identity. With a 12 Å cutoff, retain 138 Cα occurrences from operations
  2 `(1, 0, -1)`, 3 `(1, 1, 0)`, 4 `(0, -1, 0)` and `(1, 0, 0)`, and
  5 `(0, 0, 0)`. Relative Frobenius changes from the isolated operator
  are 0.23821 for relaxation and 0.28500 for fixed neighbors. The minimum
  eigenvalue of either successive operator difference is above `-3e-15`.
  The public `crystal_environment` control reproduces both ANM changes
  through MolSysMT. At shell two the corresponding changes are 0.23955
  and 0.28866. For the same 162 reference nodes, shell one gives 794
  contacts to 138 sites in five copies. Shells two through four give
  816 contacts to 144 sites in six copies. The fixed GNM control checks
  every diagonal increment against direct distances to the mapped sites.
  [Network controls](../tests/physical/test_network_analysis.py) ·
  [MolSysMT #706](https://git.uibcdf.org/MolI/molsysmt/issues/706) ·
  [Crystal-environment ENMs](https://doi.org/10.1016/j.bpj.2008.10.010)
- **Finite crystal sampling.** An eight-node P1 cell with lengths
  11.5, 30 and 30 Å and an 8.7 Å cutoff has four contacting sites on
  the left and six on the right. Two source atoms occur on both sides.
  The independent control assembles the contact extensions on each parent,
  solves the relaxed displacements by least squares, and compares every
  component with two generations of archived fixed and relaxed ANM samples
  to `1e-11 nm`. The initial image set is retained throughout. A repeated
  operation and shift in the saved mapping fails validation.
  [Sampling controls](../tests/physical/test_mode_sampling.py)
- **1K4C lipid contacts.** Retain 103 chain-C Cα atoms and use a 12 Å
  cutoff. The 31 deposited DGA heavy atoms give relative operator changes
  of 0.23645 relaxed and 0.28455 fixed. For a separate constructed shell,
  use structure 0 of MolSysMT's `popc_membrane.psf`/`popc_membrane.dcd`
  pair and translate the phosphorus population by
  `[10.7955693, 10.7051927, -7.3447973] nm`. Select phosphorus nodes at
  2.0–3.8 nm radially from `(15.533, 15.533) nm`, within 12 Å of Cα and
  outside the 2.5 Å exclusion zone around protein atoms. Three upper and
  four lower nodes remain. Their relative changes are 0.02311 relaxed
  and 0.03949 fixed. Both cases pass the successive operator-ordering
  test to `7e-15`. The construction is a coarse contact control using one
  KcsA chain and preserves the donor bilayer's phosphate coordinates
  up to the stated translation.
- **1K4C sparse directional response.** Use all 534 Cα atoms of the bundled
  KcsA–Fab asymmetric unit, an isolated 12 Å ANM, 20 modes, three orthogonal
  forces and 30 evenly spaced source positions. Certified shift-invert and
  the complete LAPACK eigensolve agree within `3.67e-12` per displacement
  component. One serial run measured 16.17 s for the sparse solve and 1.09 s
  for the complete eigensolve, after constructing the model.
  A subsequent replay through `model.solve_modes(20)` selected dense for
  the 7,902-spring graph. The bounded dense window (NumPy LAPACK) took
  1.47 s and an explicit shift-invert solve took 20.57 s on the same
  prepared network with one numerical thread. Both results supplied all
  20 requested modes directly to the response calculation. The maximum
  relative eigenvalue difference was `3.97e-13` and the largest
  directional-response component difference was `3.67e-12`.
- **1L2Y independent dynamics and RTB.** The MolSysMT 1L2Y fixture (SHA-256
  `5d1bbb545a312dfff1ae1e64b6d8addecb2f561ddc4011aeb5bee9d1dfcd4438`)
  contains 20 Cα atoms and 38 NMR structures. Reference structure 0 and use
  structures 1–37 as observations. With ten predicted modes and five empirical
  components, the uniform, inverse-square and Lorentz-mixture ANM recover
  variance fractions of 0.610, 0.658 and 0.504 and RMSIPs of 0.812,
  0.837 and 0.768, respectively. Use the same kernels and length scales as
  the 2K39 protocol. On a 10 Å uniform ANM, compare the first four modes
  with RTB partitions derived from ten ANM modes, using two affinity cutoffs
  and two domain counts. Across all 190 Cα pairs, the reduced models give the
  following comparisons in normalized model units.

  | Affinity cutoff (Å) | Domains | Degrees of freedom | RMSIP | Relative pair-variance RMSE |
  |---:|---:|---:|---:|---:|
  | 8 | 2 | 12 | 0.638 | 0.867 |
  | 8 | 3 | 18 | 0.687 | 0.804 |
  | 10 | 2 | 12 | 0.644 | 0.833 |
  | 10 | 3 | 18 | 0.801 | 0.695 |

  Validate the same four partitions against distance fluctuations measured
  in structures 1–37 with `molsysmt.structure.get_distances` on the model
  atom axis. For each reference affinity contact, take the population
  standard deviation (`ddof=0`) of its distance, then average those values
  in each contact class. Repeat the summary for pairs separated by more
  than three residues in sequence.

  | Affinity cutoff (Å) | Domains | Within (count, mean nm) | Across (count, mean nm) | Within, sequence gap > 3 | Across, sequence gap > 3 |
  |---:|---:|---:|---:|---:|---:|
  | 8 | 2 | 56, 0.01381 | 14, 0.01533 | 15, 0.02507 | 6, 0.01998 |
  | 8 | 3 | 44, 0.01462 | 26, 0.01325 | 11, 0.02360 | 10, 0.02363 |
  | 10 | 2 | 74, 0.01799 | 30, 0.01535 | 32, 0.02702 | 19, 0.01861 |
  | 10 | 3 | 57, 0.01760 | 47, 0.01678 | 19, 0.03033 | 32, 0.02006 |

  Only the 8 Å, two-domain partition gave lower observed fluctuations
  within domains across all eligible contacts. Excluding near-sequence
  pairs reversed that ordering. The 10 Å, three-domain partition gave the
  highest RTB subspace agreement and higher observed distance fluctuations
  within its domains. Select domain budgets against the observable of
  interest. These observations come from one NMR ensemble. The Ackredit
  capture includes the SPECTRUS method paper.

- **4AKE → 1AKE two-state path pilot.** Use the matched endpoints above,
  with the global Cα fit, and retain both endpoints exactly. The two harmonic
  contact graphs use a 12 Å cutoff, unit springs and the distance in each
  endpoint as the equilibrium length. They have 2693 and 2919 edges. Use
  the lower eigenvalue of the two-state potential with coupling equal to 1%
  of the larger cross-endpoint well energy. A central difference at the
  midpoint agreed with the analytic directional derivative to `3.41e-11`.
  Independently minimize seven slices normal to the endpoint chord by
  L-BFGS-B with a cap of 80 iterations per slice, `ftol=1e-12` and
  `gtol=1e-5`. The adaptive ANM settings are 20 modes, alternating steps of
  at most 2 Å, a 0.1 Å join tolerance and a 14-move cap. Evaluate all three
  paths on the same two-state potential, relative to the lower endpoint
  value. The connected peak includes 31 extra evenly spaced evaluations
  on each straight segment between stored structures.

  | Path | Structures | Peak at stored structures | Connected peak | Largest nodal RMS step (nm) |
  |---|---:|---:|---:|---:|
  | Linear | 9 | 4.658 | 4.660 | 0.089 |
  | Two-state slices | 9 | 0.756 | 2.945 | 0.542 |
  | Adaptive ANM | 16 | 6.236 | 6.236 | 0.200 |

  The peak values use normalized model energy. Every slice hit the
  iteration cap, and the adaptive arms retained a 0.119 nm join gap.
  This control motivates testing continuity and force convergence together
  before interpreting a two-state path or exposing a public implementation.
  [Plastic Network Model](https://doi.org/10.1016/j.jmb.2005.07.031) ·
  [CHARMM two-state potential](https://academiccharmm.org/documentation/version/c50b1/pnm)

- **4AKE → 1AKE joint two-state optimization.** Use the same wells,
  endpoints and transverse planes. Minimize the sum of the interior
  two-state energies plus $\frac{k}{2}\sum_i\lVert X_{i+1}-X_i\rVert^2$.
  For $N$ structures use $k=3((N-1)/16)^2$ so grid refinement keeps the
  same relative weight in the continuum objective. Measure both the
  largest projected force component and the peak of the two-state
  potential alone, including 31 intermediate evaluations per segment.
  All three optimizations preserved the exact endpoints and reached the
  projected force tolerance of `2e-5` in normalized units. The analytic
  joint derivative agreed with central differences to `4.8e-8` or better.

  | Structures | Iterations | Max. projected force component | Peak at stored structures | Connected peak | Largest nodal RMS step (nm) |
  |---:|---:|---:|---:|---:|---:|
  | 9 | 63 | 1.84e-5 | 0.998 | 1.576 | 0.110 |
  | 17 | 77 | 1.45e-5 | 1.096 | 1.237 | 0.058 |
  | 33 | 109 | 1.48e-5 | 1.142 | 1.146 | 0.028 |

  Linear interpolation gave a connected peak of 4.660 at each resolution.
  The joint path's connected peak still changed by about 7% from 17 to 33
  structures. At 33 structures the closest nonadjacent Cα pair was 0.398 nm
  apart. The largest excursion in a consecutive Cα distance outside its
  endpoint range was 0.071 nm, compared with 0.069 nm for linear
  interpolation. The projected-force criterion establishes convergence of
  this regularized objective. Use the path as a coarse geometric comparator.
  The connected peak is a normalized model energy, and atomistic geometry
  and free-energy interpretation require additional controls. The developer
  command records input hashes, diagnostics and Ackredit provenance.
  [Fixed-endpoint reference check](../devtools/pnm_reference.py)

  ```bash
  python devtools/pnm_reference.py /path/to/mmcif_4ake_scipion.cif /path/to/pdb1ake.pdb
  ```

### Independent ubiquitin protocol

Use 1D3Z structure 0 as the reference and structures 1–9 for fitting or
scale calibration. Use all 116 structures of the ProDy `pdb2k39_ca.pdb`
fixture from commit `cfbbacc60722074c9e91f802f04dba0caee2f1f9` (SHA-256
`fbeaed961e6564d5ff077cf6d79b43d2edc6c8e9896aa1753a5a78f80f57af48`) as an
independent test ensemble. Match chain-A Cα atoms by
`(group_id, group_name)`, with equally weighted alignment on all 76 nodes.
Choose the smallest integer cutoff starting at 8 Å for which the reference
ANM has six rigid zero modes. The 8 and 9 Å candidates had additional zero
modes and 10 Å passed. Fit the thermal scale for that uniform ANM by scalar
least squares on training contact variances. Fit the heterogeneous springs to the
same contacts and thermal scale with a 0.25 log-weight penalty and a
12-evaluation cap. Compare relative vector RMS error on the same contact
axis and on its complementary pairs. Evaluate uniform 12 Å, all-pair
inverse-square and all-pair Lorentz-mixture ANM/GNM baselines at 10 positive
modes. The mixture uses length scales 0.5 and 1.2 nm, coefficients 1 and
0.25, and exponent 2. Record ANM captured variance and RMSIP at five
observed components and use unit-sum profile RMSE for both models.
[2K39 deposition](https://doi.org/10.2210/pdb2K39/pdb)

| Model on 2K39 | Profile RMSE | RMSIP | Captured variance |
|---|---:|---:|---:|
| Uniform ANM | 0.01760 | 0.83165 | 0.70019 |
| Inverse-square ANM | 0.01018 | 0.81609 | 0.67648 |
| Lorentz-mixture ANM | 0.01428 | 0.79585 | 0.66633 |
| Uniform GNM | 0.01745 | — | — |
| Inverse-square GNM | 0.02398 | — | — |
| Lorentz-mixture GNM | 0.02604 | — | — |

The uniform ANM gave the highest Cartesian overlap and the inverse-square
ANM gave the lowest scalar profile error among the tested Cartesian models.
The Lorentz mixture remains a prototype under this benchmark.

The 10 Å heterogeneous fit used 518 contacts at a fitted thermal scale of
0.00061942 nm². It exhausted the 12 evaluation budget, with training relative
RMSE 1.954 and a sensitivity condition number of about `3.28e5`. On the
independent 2K39 structures, the uniform and heterogeneous models had
relative errors of 0.963 and 0.988 on contact pairs and 0.908 and 0.891
on the 2332 complementary pairs. This fit remains an experimental
calibration. Model promotion needs a converged fit, an error criterion fixed
before qualification and evidence on another system.

### Held-out villin trajectory windows

Combine MolSysMT's `chicken_villin_HP35_solvated.h5msm` topology (SHA-256
`91931970b306da9dcb5b87d4f0a7ecb6b988412e51947427b4846f5ce873a118`)
and `traj_chicken_villin_HP35_solvated.dcd` (SHA-256
`6137f2248eb8bc7b95bd1b8c4d91ca04821b988bf095c0807cabe9c163104607`).
Select the 36 protein Cα atoms. Use structure 0 as reference. Train on
structures 1–9, skip structure 10, and test on structures 11–19 in the same
simulation. Compare the same kernels and spectral windows as on 2K39.

| Model | Early profile RMSE | Early RMSIP | Early captured variance | Held-out profile RMSE | Held-out RMSIP | Held-out captured variance |
|---|---:|---:|---:|---:|---:|---:|
| Uniform ANM | 0.02334 | 0.7043 | 0.4879 | 0.03489 | 0.6920 | 0.5247 |
| Inverse-square ANM | 0.02577 | 0.6847 | 0.4416 | 0.02136 | 0.6562 | 0.5289 |
| Lorentz-mixture ANM | 0.03445 | 0.6562 | 0.4081 | 0.02935 | 0.6276 | 0.5073 |

For the heterogeneous control use an 8 Å uniform reference ANM with six
rigid modes and 143 contacts. Calibrate one thermal scale of 0.00156457 nm²
to the empirical distance variances on the training contacts. Use that scale
for both networks and fit 143 positive spring weights with the same 0.25
log-weight penalty as on ubiquitin. The fit converged in 14 evaluations and
its sensitivity matrix has rank 143 at the declared numerical cutoff.

| Model | Training contact error | Training complementary error | Held-out contact error | Held-out complementary error |
|---|---:|---:|---:|---:|
| Uniform ANM | 0.913 | 9.111 | 0.871 | 13.548 |
| Heterogeneous ANM | 0.826 | 3.351 | 0.704 | 5.063 |

Errors are relative vector RMSE. The heterogeneous fit improved both
held-out pair sets under this protocol. Complementary-pair error remained
above five, and the result comes from a single short simulation. The
same-trajectory windows assess transfer across time. Model promotion still
requires independent simulation replicates and acceptable absolute errors.

### 1U19 trajectory control

Use MolSysMT's `md_1u19.pdb` (SHA-256
`e449c380b9eb7921910922eaa97495a1a300a4e1d4a5cdaecedba7a1843740d0`)
and `md_1u19.xtc` (SHA-256
`8279bc6723a4b2e70d6ef3e83fbbcaeb3f981d80546ef4195b7b1d7ba5815af1`).
Convert the XTC to `molsysmt.Structures` first, then combine it with the PDB
topology and select `atom_name == "CA"`. The public staged route preserved
348 Cα atoms, 51 structures, their distinct step IDs and the 0–1000 ps time
range. Direct conversion of a PDB plus an XTC currently encounters a
provider dispatch failure. [MolSysMT #707](https://git.uibcdf.org/MolI/molsysmt/issues/707)

Use structure 0 as the reference and structures 25–50 (500–1000 ps) as
observations. Run the same isolated ANMs and mode windows as on 2K39.

| Model | Profile RMSE | RMSIP | Captured variance |
|---|---:|---:|---:|
| Uniform ANM | 0.01622 | 0.6184 | 0.2830 |
| Inverse-square ANM | 0.00568 | 0.5850 | 0.2480 |
| Lorentz-mixture ANM | 0.00728 | 0.5646 | 0.2340 |

Both all-pair kernels reduced profile error in this window. The uniform
network gave higher overlap and captured variance. The comparison covers
isolated reference operators against a short archived trajectory in one
system. Tests of environmental effects and independent trajectories retain
their separate controls.

## Delivery order

| Delivery | Public outcome | Starts from |
| --- | --- | --- |
| 1. Directional response | Independent force responses and fits to a mapped target displacement | ANM spectral factors, PRS and `respond_to_force` |
| 2. Dynamic domains | Domain partitions, stability diagnostics and conversion to RTB blocks | Pair fluctuations, ANM spectra and `rigid_blocks` |
| 3. Empirical comparison | Matched ENM and PCA comparisons, modal convergence reports and complementary stiffness measurements | Mode and family comparisons, MolSysMT alignment and PCA |
| 4. Interaction laws | ED-ENM, typed contact radii and qualified multiscale or chemically informed model options | Prepared contacts, spring laws and the empirical comparison protocol |
| 5. Conformational models | Internal-coordinate modes and finite torsional sampling | MolSysMT topology and torsion operations, the spectral core and existing sampling controls |

Release the forward scan first, then reuse its response columns for the
inverse fit. The dynamic-domain prototype can start from the current pair
fluctuation API. Delivery 3 supplies the evaluation protocol for the model
pilots in delivery 4. ED-ENM and typed radii can be implemented once their
contact contracts and independent matrix controls are ready. Delivery 5
uses current Cartesian sampling and depends on the finite torsion
operations needed by its selected topology.

## 1. Directional responses and target fitting

### Forward directional scan

Start with isolated Cartesian ANM and its certified low-mode results.
Accept an ordered source axis, a common receiver axis and explicit Cartesian
force vectors in the same normalized model convention as
`respond_to_force`. A common direction table can be reused across sources.
The force magnitude and sign are part of the input. Evaluate each
source and force trial independently. Return receiver norms with axes
`(source, trial, receiver)` and optionally signed displacements with a
final Cartesian axis. Persist both atom axes, the force table, the mode
window and the normalization convention.

Apply the selected spectral factors in bounded Rust batches. Reuse one
solved spectrum throughout the scan. Size the requested output before
allocation and bound the working memory by the selected receivers and
batch size. Compute the selected covariance blocks from those factors.

### Inverse fit to a target displacement

Use MolSysMT to align mapped target coordinates to the model reference.
Record the fitting atom pairs, reference and target structure indices
and alignment convention. Evaluate every source against the same ordered
receiver pairs. Also accept a displacement with explicit length units in
that receiver order. Convert it to nanometers at the numerical boundary.
Report the inferred coefficients in normalized model force units and
retain the target length scale.

Let $C=LL^\mathsf{T}$ be the inverse of the harmonic operator on the
selected positive modes. For source $i$, use its three response columns
$A_i=C_{R,i}$ on the receiver axis $R$. Compute the minimum-norm solution
$f_*=A_i^{+}d$ with a rank-revealing solve for target $d$. Return its signed
unit direction, fitted force norm, displacement norm per unit force in
that direction, and residual RMS per receiver.
Compute attainable overlap as $\|A_i f_*\|_2/\|d\|_2$. Record effective rank,
the rank tolerance and mode window. A zero target is an invalid fit input.
A nonzero target with zero attainable component gives zero overlap and
an undefined force direction. These quantities describe the linear
response of the selected model.

Use $A_i=L_R L_i^\mathsf{T}$ to reuse the spectral factors. For many sites
on a small modal window, evaluate a thin QR of $L_R$ once and solve the
resulting three-column problems in
that basis. Include the target component orthogonal to the QR basis in
the residual. Compare accuracy and runtime with directly forming
selected response columns before selecting a default. Add force subspace
constraints as a follow-up, using equal-and-opposite forces along a
contact as the first control.

**Acceptance.** The forward scan matches separate `respond_to_force`
calls and a dense pseudoinverse. Compare signed vectors to ProDy using
the same forces and mode window. The inverse fit recovers an exactly
attainable displacement and its minimum-norm force on a full-rank control.
Test an unattainable target component, rank-deficient and zero responses,
zero target rejection, atom permutations, rigid alignment and rotation
of the force and target axes. Reopen both results in a fresh process.
Use 181L to measure bounded-batch memory and compare full and partial
spectra. Use the adenylate kinase pair for the first observed target
and report sensitivity to the fitting selection and mode window.
[Existing force API](../elastnetmt/_private/network_analysis.py#L601) ·
[Directional PRS in ProDy](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/perturb.py#L235) ·
[Atılgan et al.](https://doi.org/10.1016/j.bpj.2010.05.020)

## 2. Dynamic domains and RTB

1. Compute longitudinal interatomic distance variance on selected pairs.
   Use prepared neighbor edges and the existing spectral factors for large
   systems. Give longitudinal variance, trace of relative Cartesian
   covariance and correlation-based dissimilarity distinct observable
   identifiers. Check the affinity against ProDy on identical supplied
   variances. Use the longitudinal definition for the first ElastNetMT
   partition.
2. Turn pair variances into a sparse affinity graph with the SPECTRUS
   Gaussian weighting on eligible contacts. Use the mean root distance
   fluctuation as the initial kernel scale. If all eligible variances are
   zero, give eligible edges unit affinity and record a geometry-only
   partition. Partition connected components independently, retain isolates
   as singleton domains and use explicit per-component counts for
   disconnected graphs. Record contact range, scale, diagonal convention,
   mode window, clustering method and seed. Add automatic domain counts
   after validating fixed counts. Report ordered memberships,
   within-domain variance and interdomain contacts. Measure stability
   with label-invariant co-membership across settings.
3. Convert a partition that covers the model axis into blocks for
   `rigid_blocks` on an isolated ANM. Compare automatic and manual
   partitions at equal effective degrees of freedom when possible.
   Report both basis dimensions for unmatched partitions. Measure
   dimensional reduction, principal angles with the original ANM
   subspace and retained distance fluctuations.

**Acceptance.** Use two internally stiff groups with enough soft
cross-links to leave exactly six rigid zero modes. Check the partition and
the effect of increasing the coupling. Test disconnected affinity graphs,
singleton domains, ties and reordered atoms. Check the small-graph
computation against an independent dense implementation. Use the
adenylate kinase pair to check domains against the observed endpoint
distance changes and report stability across cutoffs and mode windows.
Use the independent ensemble protocol in delivery 3 to assess whether
those partitions also capture variation across structures.
[Distance fluctuations](../elastnetmt/_private/network_analysis.py#L646) ·
[RTB](../elastnetmt/variants.py#L373) ·
[ProDy affinity](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/domain_decomposition/spectrus.py#L9) ·
[SPECTRUS](https://doi.org/10.1016/j.str.2015.05.022)

## 3. Empirical comparison and modal convergence

1. Use MolSysMT for alignment, atom mapping and PCA of the selected
   structures. Convert its coordinate-major vectors to the node-major
   ENM layout through one tested adapter. Preserve both bases, the common
   axis, selection and weighting convention. Start with equally weighted
   atoms and compare ANM and empirical Cartesian subspaces using
   principal angles, RMSIP and projected variance in the same metric.
   Compare GNM on scalar observables such as per-node
   fluctuations and matched scalar pair statistics. Declare the scale
   when comparing a scalar prediction to the trace of a Cartesian
   covariance block. Reuse the subspace calculations behind
   `compare_modes` and the family analysis.
2. Add observable-specific convergence across increasing positive mode
   windows. Include PRS profiles, pair fluctuations and stiffness. Record
   the mode counts, treatment of near-degenerate eigenvalue groups, and
   changes in each observable. Use complete small spectra as the
   reference and define convergence per observable at a declared
   tolerance. Include the retained spectral window in every report of a
   zero compliance or an undefined response.
3. Keep inverse compliance and the Eyal–Bahar modal average as two named
   stiffness measurements. Implement and test the latter if the user needs
   comparison with `calcMechStiff`. Check inverse compliance against direct
   equal-and-opposite forces and the modal average against its defining
   sum. Record the mode window for both. For PRS, compare normalized and
   raw values under their declared conventions. The ProDy `turbo` sum over
   Cartesian directions is three times the ElastNetMT isotropic mean for
   the same covariance and normalized forces.
4. Record an input manifest before calibration. Fix the reference,
   alignment, structure groups, metrics and promotion criteria. Reserve
   structures or simulation replicates for final evaluation before
   selecting parameters. Use blocked comparisons for correlated
   structures within a trajectory. Track fluctuation shape and amplitude
   separately. For crystallographic B factors or anisotropic displacement
   parameters, record the environment, correspondence and covariance
   scale. Use independent systems to assess transfer.

**Acceptance.** Test exact PCA and ENM axis agreement on a synthetic
ensemble and an invariant comparison of two bases for one subspace. Replay
the full and truncated stiffness estimates on an analytic network. Produce
one held-out empirical comparison with a saved input manifest and
separately reported Cartesian and scalar metrics for the appropriate
uniform and inverse-square baselines. Use 4AKE and 1AKE for displacement
recovery. Use the 1D3Z ubiquitin NMR structures for the first real-data
PCA and mapping control and interpret their spread as structural
variability across deposited models. Reserve independent ensembles or
simulation replicates for validation of fitted models.
[Family comparisons](../elastnetmt/signatures.py#L327) ·
[1D3Z](https://www.rcsb.org/structure/1D3Z) ·
[Eyal and Bahar](https://doi.org/10.1529/biophysj.107.120733) ·
[Bio3D ensemble analysis](https://doi.org/10.1186/s12859-014-0399-6) ·
[Crystal-environment ENMs](https://doi.org/10.1016/j.bpj.2008.10.010)

## 4. Interaction laws and physical calibration

- **ED-ENM and typed contact radii.** Add named, configurable laws alongside
  the existing distance, sequence and secondary-structure laws. Base the
  ED-ENM sequence separation on MolSysMT peptide paths. Test chain breaks,
  omitted atoms, interchain contacts and the default and overridden radii
  on a mixed system. For typed radii, use a global candidate search that
  covers the largest sum of radii. Specify the inclusive or exclusive
  boundary and test a pair at exactly that distance. Compare ED-ENM
  with ProDy on a continuous chain and verify the topology-aware cases
  independently.
  [ED-ENM](https://doi.org/10.1021/ct100208e) ·
  [ProDy spring laws](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/gamma.py)
- **Multiscale GNM and ANM.** Prototype distance kernels with separately
  recorded scales and coefficients. Start with symmetric nonnegative edge
  mixtures and check their operator against the weighted sum of the
  single-scale operators. Qualify each named published construction
  against its own formula. Check symmetry, rigid null space and stability.
  Measure gains on held-out pair fluctuations and subspaces alongside
  B factors. Evaluate the effects of the kernels on sparsity and cost.
  [Xia, Opron and Wei](https://doi.org/10.1063/1.4936132)
- **Heterogeneous and chemistry-aware springs.** Pilot heteroENM by fitting
  regularized, nonnegative spring constants to atomistic distance
  fluctuations. Record parameter sensitivity and check identifiability
  before interpreting individual weights. Qualify ENCoM after identifying
  reproducible atom typing and contact surface inputs from suite
  providers. Compare the published energy and its derivatives with
  NRGTEN on matched prepared structures.
  [heteroENM](https://doi.org/10.1529/biophysj.108.139733) ·
  [ENCoM](https://doi.org/10.1371/journal.pcbi.1003569) ·
  [NRGTEN](https://doi.org/10.1093/bioinformatics/btab189)

  The prepared ENCoM path accepts both directed atomic contact areas and an
  already aggregated B matrix via its public interfaces. For a suite-native
  workflow, the surface provider should return directed constrained-Voronoi
  contact areas with source atom indices, area units, and the preparation
  convention. The typing input should record the Sobolev class 1–8 per heavy
  atom on the same MolSysMT axis. The Vcontacts/NRGTEN replay supplies a
  runnable benchmark for a suite provider, including the ordering of the 2VVO
  landmark interactions. Surface topography belongs to TopoMT. Atomic identity
  and correspondence belong to MolSysMT.
  [ENCoM Figure 12](https://doi.org/10.1371/journal.pcbi.1003569.g012) ·
  [TopoMT contact-area provider #157](https://git.uibcdf.org/MolI/topomt/issues/157)
- **Masses and frequencies.** Extend the existing mass-aware VSA precedent
  where a model supplies meaningful masses and stiffness. Solve
  $H u=\omega^{2} M u$, validate the mass metric and expose frequency
  $\nu=\omega/(2\pi)$ on the physically calibrated route. Check the
  consistency of stiffness and mass units before conversion. Use
  analytic scaling controls for both mass and stiffness and retain
  the units with the result.
  [VSA](https://doi.org/10.1063/1.3013557) ·
  [Thermal covariance](../elastnetmt/_private/network_analysis.py#L461)
- **Explicit environments and sparse variants.** Qualify a prepared
  membrane and a crystal contact environment using MolSysMT operations
  and the existing reduction API. Record the chosen environment, retained
  nodes and contact types. Compare isolated, fixed-environment and
  relaxed-environment operators on the same retained nodes in a small
  analytic case. Extend certified sparse spectra to particular variants
  when measured assembly or solve cost warrants it and the dense reference
  agrees within tolerance.
  [Explicit environments](../elastnetmt/variants.py#L520) ·
  [Variant controls](modernization_plan.md#prody-variant-controls)

**Acceptance.** Ship the two small laws with independent matrix comparisons.
Promote an experimental model when its matrix checks pass and its
declared observable improves on held-out data. Record error, uncertainty,
spectral diagnostics and runtime against the simpler baselines on the
same inputs, along with the conditions under which the gain was observed.

## 5. Internal-coordinate modes and finite paths

1. Start from a covalently assigned protein chain with independently
   rotatable backbone torsions. Use MolSysMT for topology, atom
   identities and finite rotations. Define the reference axes, moving
   blocks, angular units and treatment of rigid motion. Form the
   Cartesian Jacobian $J$ at the stationary reference. Project the
   harmonic operator as $J^\mathsf{T} H J$, with metric
   $J^\mathsf{T} M J$ on the mass-aware route. Freeze torsions that require
   constrained loop closure in the initial implementation. Include
   rings, disulfides and chain boundaries in the selection tests.
2. Generate structures using signed torsion changes, including mixtures of
   two or three modes, and verify the realized displacements on the ordered
   modeled atoms. Compare against radial reconstruction and restrained
   refinement at equal realized nodal RMS. Measure bond and angle
   errors, clashes, displacement direction and calculation cost.
   Record unreachable amplitudes and rejected structures in the
   comparison.
3. Complete stage-by-stage controls for the existing ANMD and ClustENMD
   equivalents. Match proposal counts, reconstruction, clustering and
   mechanics budgets. The prepared 181L control matches the ANMD traversal,
   residue extension and bounded constrained minimization, plus the ProDy
   representative rule on shared proposal pools. The optimizer trace on 181L
   explains the observed gradient jump through its constraint-penalty phase
   change. The matched 520-observation controls quantify the projected energy
   and nodal geometry after continuous minimization and restarts. Both
   reached their budgets. The smaller HP35 fixture establishes equality at
   force convergence from a common start. The independently reconstructed
   ProDy endpoint also reached the criterion after a restart of its
   inconclusive first minimization. Use `history_stride` to inspect bounded
   optimizer diagnostics in the public refinement workflow. The independent HP35
   replay also qualifies the opt-in `refine_mode_path(max_restarts=1)`
   continuation within a shared iteration budget. The ClustENMD control
   matches bounded representative minimization and four Langevin steps on
   181L with the system built by ProDy, shared thermal velocity initialization
   and a fixed integration seed. The representative workflow delegates
   bounded integration to MolSysMT when `run_steps` is present.
   Retain the fixed-endpoint Plastic Network Model pilot as a geometric
   comparator against adaptive ANM.
   [ANMD stage comparison](anm_sampling_plan.md#local-implementation-of-restrained-refinement) ·
   [ClustENMD stage comparison](anm_sampling_plan.md#short-dynamics-of-cluster-representatives) ·
   [MolSysMT optimizer history #708](https://git.uibcdf.org/MolI/molsysmt/issues/708)

**Acceptance.** Verify the projected Hessian and tangent displacements by
finite differences. Verify that finite torsion motion preserves the
specified covalent geometry. Use 181L and adenylate kinase for the matched
Cartesian and torsional comparisons. Record the trade-off between
geometric quality and reproduction of the prescribed motion.
[iMod](https://doi.org/10.1093/bioinformatics/btr497) ·
[Plastic Network Model](https://doi.org/10.1016/j.jmb.2005.07.031) ·
[MolSysMT prepared-context dependency](https://git.uibcdf.org/MolI/molsysmt/issues/685)

## Validation and delivery

- **Controls.** Use an analytic ANM with known force responses, a two-domain
  hinge model and a synthetic empirical ensemble for exact tests. Use
  181L for routine numerical and molecular-system regressions, 3LKF for
  fixed-pocket APOP compatibility and 1TCD for bounded interchain
  correspondence cases. Use apo/open 4AKE and Ap5A-bound 1AKE as the initial
  adenylate kinase pair. Freeze the chain and atom correspondence and the
  protein, ligand and crystal treatment with the archived inputs.
  [4AKE](https://www.rcsb.org/structure/4AKE) ·
  [1AKE](https://www.rcsb.org/structure/1AKE)
- **Numerics and performance.** Route repeated projections, operator
  construction and spectral work through the Rust core. Benchmark
  preparation, solving and analysis separately, and measure peak memory.
  Record solver, residuals, mode window and worker limits. Use bounded
  batches for large receiver sets and compare accuracy and cost at the
  same resolution and input axes. Use a scale-aware tolerance of
  `1e-10` for initial well-conditioned analytic float64 controls and
  record rank cutoffs separately. For scientific comparisons, declare the
  observable, acceptance threshold and held-out data before evaluating
  variants.
- **Molecular ownership.** Delegate selection, topology, correspondence,
  alignment, structure assembly and mechanics to supported MolSysMT
  interfaces. File a MolSysMT issue with a minimal consumer case for each
  provider capability found missing during implementation. Reuse the
  existing TopoMT pocket boundary for APOP controls.
- **API and evidence.** Use ArgDigest for public inputs, PyUnitWizard for
  physical units and records, SMonitor for diagnosed failures, and
  DepDigest for selected optional engines. Persist ordered source and
  receiver atom axes, source structure indices, units, assumptions,
  method and provider versions. Capture the scientific references and
  executed software through Ackredit and verify they survive reopening in
  an independent process. Close each delivery with an example and the
  focused tests for its numerical and mapping contracts.
  [Ackredit guide](../ACKREDIT_GUIDE.md) ·
  [Local acceptance criteria](modernization_plan.md#local-acceptance-criteria)
