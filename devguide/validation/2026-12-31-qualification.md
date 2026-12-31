# Linux qualification of the local 95c0108 candidate

Use the [machine-readable receipt](2026-12-31-qualification.json) for
source, artifact and dependency identifiers, exit codes, test counts and
systemd measurements. The [scientific report](2026-12-31-development-cycle.md)
distinguishes the public operations from later calibration studies.
This is private development evidence for [ElastNetMT #15](https://git.uibcdf.org/MolI/elastnetmt/issues/15).
The [component delivery record](https://github.com/uibcdf/elastnetmt/issues/19)
has a separate scope.

## Candidate and environment

The clean local clone and two independent source copies were at
`95c010845ec56468ae3e26f5992de29884e72f3e`. Source archive generation used
`git archive --format=tar.gz --prefix=elastnetmt-95c0108/ HEAD`.
The development package still has fallback metadata `0.3.1`. Identify
the tested code by commit and wheel digest. No tag, release or package
upload was made.

Linux x86-64, CPython 3.14.10 and the shared development environment
provided the scientific dependencies. The receipt distinguishes installed
distribution metadata from the actual Git revisions of editable providers.
A private build path supplied Versioningit 2.3.0 to satisfy the declared
build requirement. The development environment's default version is 3.3.0.
Cargo used a private cache in offline mode with two jobs. Numerical
libraries used one thread. The build set `SOURCE_DATE_EPOCH=1798739607`.
The installed tests ran outside the source tree against a private target
directory. The source suite used the extension extracted from that wheel.

## Results

| Step | Result |
| --- | --- |
| Source suite | 973 passed, 2 skipped, 10 warnings across 975 collected cases. |
| Installed wheel | 171 selected physical and integration cases passed. All 103 runtime inventory entries matched before and after the tests, including one CPython 3.11 ABI3 extension. |
| Second build | A fresh build from the same sdist, with the pip cache disabled, reproduced the wheel byte for byte. A second private installation passed the inventory and native import checks. |
| Optional checks | Both omitted cases passed separately against the installed wheel with a private Cooler 0.10.4 installation and MembraneMT source `605a7d5`. One Cooler deprecation warning. |
| Developer tests | First run had 355 passes, 10 failures and 23 setup errors. All 388 cases passed on replay with the required SDK. |
| Independent checks | Standalone import, three reporting tests, generated indexes, declared routes and generated environment inputs passed. |
| Documentation | Strict HTML build passed. All 28 source notebooks have matching rendered and executed files. All 113 nonempty code cells in 25 notebooks have execution counts and no error outputs. Three contain no executable cells. |
| Environment | `pip check` exits 1. The existing OpenFF Toolkit 0.19.1 installation lacks `openff-forcefields`, `openff-nagl` and `openff-nagl-models`. |

Counts overlap and must remain separate. The source warnings cover
bioassembly identifiers, overlapping viewer regions, one dropped
structural attribute during capping and a NumPy deprecation. The Jupyter
kernel emitted local transport warnings independently of Sphinx's
strict reference checks.

The first service exited 1 because its developer checks lacked the second
checkout. A private, clean MolSysSuite checkout at
`c866f0aa85f5fa0aec91973421eb23080daefdcc` supplied the SDK on the
[documented developer path](../testing_strategy.md#developer-tests-and-the-pinned-sdk).
All project checks passed on the same candidate after providing that input.
The separate dependency diagnostic remains open. No changes were made to
shared packages. The two larger [ligand comparisons](2026-12-31-ligand-panel.md#larger-inputs)
used this installed wheel with the later study script at `048e8fc`.
The two follow-up studies added five developer tests after the package
source was frozen. They passed separately with the two example catalogue
checks. Exclude those five from the 388-case SDK run.

The coordinated Ixtlilton turn ran from 12:21 to 12:38 Mexico City time.
All four services ran in sequence. The observed peaks were 1,482,801,152
bytes of memory and 109 tasks, with no swap use or memory limit events.
All units and process groups had exited at release. The receipt records
individual CPU times and exit statuses. The host's lowest sampled available
memory remained above 34 GiB.

## Commands and scope

Use [the current provider setup](../testing_strategy.md#check-the-molecular-providers)
and a coordinated validation turn. Run the following steps in sequence
with independent source, installation and output directories.

```bash
python -m build --sdist --no-isolation --outdir "$sdist_dir"
python -m pip wheel "$sdist_dir"/*.tar.gz --no-deps --no-build-isolation --wheel-dir "$wheel_dir"
python -m pip install --target "$installed" --no-deps "$wheel_dir"/*.whl
```

On a copy of the tests **outside** the source tree with the target on
`PYTHONPATH`, run the inventory command before and after the selected
tests. The test copy also contains the supporting project metadata.

```bash
python "$checkout/devtools/native_wheel.py" "$wheel_dir"/*.whl --inventory "$checkout/devtools/conda-build/native_resources.toml" --checkout "$checkout"
python -m pytest --receptor=llm tests/physical/test_{atomic_contacts,mutation_sensitivity,anchored_fluctuations,partner_mobility,mode_sampling}.py tests/integration/test_provider_contract.py tests/physical/test_{atomic_distance_spring,partner_mutation_cycle,representative_convergence,sampled_access}.py
```

In a separate source copy, remove the private installation from
`PYTHONPATH` and supply the wheel's native extension in the package.
Run the [developer checks](../testing_strategy.md#developer-tests-and-the-pinned-sdk)
after the full source suite. Use the optional providers only in the
separate installed rerun of the two named cases in the receipt.

```bash
python -m pytest --receptor=llm tests/
python -m pytest --receptor=llm tests/test_import.py
python devtools/devguide_index.py --check
python -m unittest discover -s tests -p test_reporting_protocol.py
python -m pip check
```

The documentation used the installed wheel and private Sphinx dependencies
from the package cache. The build extended the already initialized
`sphinxcontrib` namespace to that directory, selected HTML with
`-n -W --keep-going` and forced notebook execution. Verify the notebook
paths, code cells, outputs and generated HTML after a successful build.
This run covers one Linux interpreter and the stated providers. Other
platforms, hosted jobs and package publication remain outside its scope.
