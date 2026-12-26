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
| Molecular conversion, archives, Studio or rendering | [Integration tests](../tests/integration/) and the provider selection above |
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
