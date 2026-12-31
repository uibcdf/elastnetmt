# Testing strategy

Use Linux and Python 3.14 for the current development work. Start with
the [checkpoint](CHECKPOINT.md) and choose the smallest checks that
exercise the change. [Recorded results](validation/README.md) identify
the tested revisions and limitations of each run.

## Check the molecular providers

From a [provisioned development checkout](README.md#installation-for-development),
run the provider module and the two focused add-on tests. Use one thread
per numerical library. Check the output for missing optional dependencies.

```bash
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENMM_CPU_THREADS=1
export NUMBA_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1
python -m pytest --receptor=llm -q \
  tests/integration/test_provider_contract.py \
  tests/integration/test_molsysviewer_addon.py::test_molsysviewer_elastnetmt_demo_bundle_builds_complete_mvp_state \
  tests/integration/test_molsysviewer_addon.py::test_figure_preset_disables_excluded_region_without_masking_atoms
```

Expect **seven passes** with OpenMM and the paired viewer installed.
The [provider module](../tests/integration/test_provider_contract.py)
has five cases. It checks continued integration and force-group energies,
two ways an advance can fail without replaying completed steps, the
reopening of two saved structures with their atom maps, and delivery
of molecular changes only while the add-on is enabled. The [two add-on
tests](../tests/integration/test_molsysviewer_addon.py) exercise the
`molsysviewer.View` form, `view.molsys`, demo overlays and isolated export.
If a case skips, record which boundary remains untested.

For a separate wheel installation, follow the
[Forgejo source context](../devtools/conda-envs/README.md#private-forgejo-provider-check).
That procedure verifies provider origins and runs the provider module
outside the source checkout. The add-on test module explicitly adds
the checkout to the import path, so use it for source testing.

## Select a regression

| Change | Start with |
| --- | --- |
| Import, optional dependency or model construction | [Smoke tests](../tests/smoke/) |
| Matrix assembly, spectra, B factors or sampling | [Physical controls](../tests/physical/) including rigid modes, extra null modes and the local 1TCD reference |
| GNM spanning trees and routes | [Exact enumeration, complete bounded searches and matched probabilities](../tests/physical/test_spanning_trees.py), [villin and peptide checks](validation/README.md#bounded-path-searches-on-29-december-2026) and [detached Studio results](../tests/integration/test_addon_studio.py) |
| Removal of one partner, signed PRS changes or paired archives | [Partner controls](../tests/physical/test_partner_response.py), [robustness tests](../tests/physical/test_prs_robustness.py) and [1ATP replay](validation/README.md#partner-response-on-28-december-2026) |
| Variant effects, incomplete maps and four-condition support | [Mapped partner effects](../tests/physical/test_partner_effects.py) and [1TCD comparison](validation/README.md#partner-effects-on-28-december-2026) |
| Mobile partner resolution, interface weights and local reinforcement | [Independent operators and graph archives](../tests/physical/test_partner_representations.py) and [1ATP comparison](validation/README.md#partner-representations-on-28-december-2026) |
| Matched effective stiffness after relaxation | [Series springs, independent Schur complements and rejected fits](../tests/physical/test_partner_representations.py) and [1ATP checks](validation/README.md#effective-stiffness-on-28-december-2026) |
| Local contact changes on mapped or fixed geometries | [Known path, pseudoinverses, missing endpoints and archive validation](../tests/physical/test_contact_changes.py) and [1VII controls](validation/README.md#local-contact-changes-on-28-december-2026) |
| Mixed-resolution atomic distance weights | [Independent Laplacian and Hessian for a ligand next to coarse residues](../tests/physical/test_atomic_distance_spring.py) and [1ATP and 3AKE controls](validation/README.md#mixed-resolution-atomic-distance-springs-on-30-december-2026) |
| Configurational work after binding-site restraints | [Independent Hessians and Gaussian integrals](../tests/physical/test_configurational_work.py), [1ATP sensitivity](validation/README.md#configurational-work-after-site-restraints-on-30-december-2026) and [Studio archive reader](../tests/integration/test_addon_studio.py) |
| Partner effects on receptor pair fluctuations | [Four native graphs, common ANM alignment, partial maps and deletion checks](../tests/physical/test_partner_fluctuations.py) and [independent 1ATP loads](validation/README.md#partner-pair-fluctuations-on-28-december-2026) |
| Double substitution cycle | [Eight graphs, additive springs, incomplete maps and archive checks](../tests/physical/test_partner_mutation_cycle.py), [offline PDZ3 checks](../devtools/tests/test_pdz3_mutation_cycle.py) and [two molecular controls](validation/README.md#partner-mutation-cycles-on-29-december-2026) |
| GNM cycle decomposition | [Independent reductions, signed terms and invalid predictions](../tests/physical/test_mutation_cycle_decomposition.py), [offline prediction checks](../devtools/tests/test_pdz3_cycle_stiffness.py) and [balanced PDZ3 loads](validation/README.md#mutation-cycle-decomposition-on-29-december-2026) |
| Cartesian ANM cycles and edit visibility | [Operator and reporter controls](../tests/physical/test_mutation_sensitivity.py) and [per-edit PDZ3 results](validation/2026-12-31-five-milestones.md#pdz3-edit-visibility) |
| Ligand mobility or anchored fluctuations | [Receptor origins](../tests/physical/test_partner_mobility.py), [Gram determinants](../tests/physical/test_anchored_fluctuations.py), [ligand panel](../devtools/tests/test_ligand_mobility_panel.py) and [PDZ3 mediator scans](../devtools/tests/test_pdz3_quartets.py) |
| Matched access or projection evidence | [Paired observations](../tests/physical/test_sampled_access.py) and [study controls](../devtools/tests/test_study_controls.py) |
| Robustness across mutation cycles | [Pair maps, support, signs and archives](../tests/physical/test_mutation_cycle_robustness.py), [PDZ3 regression](../devtools/tests/test_pdz3_cycle_robustness.py) and [twelve settings](validation/README.md#mutation-cycle-robustness-on-29-december-2026) |
| Native optimizer histories, penalty phases or cutoff probes | [Offline OpenMM tests](../devtools/tests/test_clustenm_cutoff.py) followed by the [matched HP35 study](anm_sampling_plan.md#hp35-cutoff-diagnostics) for changes to the reference calculation |
| Convergence before representative dynamics | [Policy and integration tests](../tests/physical/test_representative_convergence.py) and [Studio results](../tests/integration/test_addon_studio.py) |
| Molecular conversion, archives, Studio or rendering | [Integration tests](../tests/integration/) and the provider selection above |
| Molecular geometry, atom correspondence or mapped amide inputs | [MolSysMT regression and NH replay](validation/README.md#molecular-reuse-on-27-december-2026) and [pending measurements](molecular_reuse_audit.md#open-measurements) |
| Free-state order, site selection, family weights or mode contributions | [Offline NH-R3 replay](validation/README.md#offline-nh-r3-replay) and [independent controls](../devtools/tests/test_amide_free.py) |
| Angular derivatives, fitted nodes, hinges or sensitivity to terminal motion | [NH-R4 replay](validation/README.md#orientation-references-on-27-december-2026) and [synthetic and measured controls](../devtools/tests/test_amide_orientation.py) |
| Local direction estimates or deposited H mapping | [NH-R5 replay](validation/README.md#offline-nh-r5-replay) and [rotation and site checks](../devtools/tests/test_amide_direction.py) |
| Linearized angular response and amplitude dependence | [NH-R6 replay](validation/README.md#offline-nh-r6-replay) and [derivative and finite-fit checks](../devtools/tests/test_amide_linear.py) |
| Local angular gaps on signed ANM proposals | [NH-R7 replay](validation/README.md#offline-nh-r7-replay) and [mode, unit, amplitude and weighting checks](../devtools/tests/test_amide_modal.py) |
| Local priorities for finite checks | [NH-R8 replay](validation/README.md#offline-nh-r8-replay), [synthetic turns and budget tests](../devtools/tests/test_amide_screen.py) and [independent eigenvector check](../devtools/amide_screen_check.py) |
| Signed mixtures and actual finite checks | [NH-R9 replay](validation/README.md#offline-nh-r9-replay) and [allocation, timing and paired replay tests](../devtools/tests/test_amide_mixtures.py) |
| Cookbook notebooks or source examples | [Examples catalogue](examples.md), [source checks](../tests/documentation/test_example_catalogue.py) and [strict notebook execution](../docs/README.md) |
| Guide reports or indexes | [Offline checks](reporting_protocol.md) |

Include a regression that reproduces each corrected failure. Record the
commit, source origins, local changes, command and pass, skip or failure
counts. The Studio worker test needs access to the local asyncio socket.

## Complete source validation

Follow the [resource policy](../MOLSYSSUITE_GUIDE.md#resource-aware-execution)
and coordinate the full run with the site operator. Use
`python -m pytest --receptor=llm tests/` for the complete suite.
For a coverage run, add `--cov=elastnetmt`.

Maintained CI uses `--receptor=ci` and pytest-receptor 1.2.1. Scientific
collection remains the complete `tests` directory. The test environments
include Numba so the accelerated parity test executes a real backend;
dependency-absence tests separately verify explicit failures. The default
dense path uses Rust for assembly and NumPy LAPACK for the solve.
GPU execution requires suitable hardware and is not claimed by
the CPU matrix.

The historical hosted inputs predate these interfaces. MolSysMT `8ae160fc`
lacks the writer's `format_version` option and MolSysViewer `ec4c71e5` lacks
the molecular-change callbacks and the new `View` constructor. The
[stabilization issue](https://git.uibcdf.org/MolI/elastnetmt/issues/15)
tracks requalification. Before resuming the hosted lanes, select compatible
revisions accessible to those runners and repeat the checks on each lane.

Reference tests resolve `molsysmt/data/pdb/1tcd.pdb` through installed package
resources. Small physical-contract tests use the deterministic eight-node
PDB fixture in `tests/conftest.py`. Both inputs are available offline.

## Developer tests and the pinned SDK

The separate `devtools/tests/` run includes dependency and distribution
contracts. Prepare a clean MolSysSuite checkout at the exact revision
in [the SDK loader](../devtools/dependency_sdk.py) and
[CI configuration](../.github/workflows/CI.yaml). A clean clone of
ElastNetMT alone lacks this second checkout. Use a dedicated copy to
avoid switching an active MolSysSuite workspace. Set
`ELASTNETMT_SUITE_ROOT` to its absolute path, or use the CI location
`.molsyssuite` at the root of ElastNetMT.

```bash
export ELASTNETMT_SUITE_ROOT=/path/to/pinned/MolSysSuite
git -C "$ELASTNETMT_SUITE_ROOT" rev-parse HEAD
git -C "$ELASTNETMT_SUITE_ROOT" status --short
python devtools/check_dependency_routes.py --declared-only
python devtools/broadcast_requirements.py --check
python -m pytest --receptor=llm devtools/tests/
```

Keep the scientific and developer counts separate. Report the first
attempt and any rerun after resolving a setup failure. Use the test
case count for modules with unittest subtests. JUnit summary attributes
can count subtests separately.

## Optional imports

The optional-import architecture audit has one narrow adapter exemption.

```bash
depdigest audit --src-root elastnetmt --soft-deps numba,cupy,lindelint,nglview,sklearn \
  --exempt-file elastnetmt/_private/numba_kernels.py
```

This requested module imports Numba at module scope to define its decorated
kernels. It is imported only inside the Numba-guarded helpers in
`elastnetmt/_private/engines.py`; the package/model import paths never import
it. The exemption applies only to this file. Pair the syntax-only audit with
`tests/smoke/test_optional_engines.py`, which verifies additional imports in
a fresh process and explicit dependency/transitive-failure behavior.
