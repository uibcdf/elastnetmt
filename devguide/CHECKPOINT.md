# ElastNetMT development checkpoint

**26 December 2026 · Linux x86_64 · Python 3.14**

Resume on [Forgejo main](https://git.uibcdf.org/MolI/elastnetmt/src/branch/main).
The last implementation covered here is `437b2f2`.
The next scientific question is whether the ClustENMD representatives
remain consistent after minimization reaches the requested tolerance.
The working target is **0.4.0**. The latest source tag is
[`0.3.1`](https://git.uibcdf.org/MolI/elastnetmt/src/tag/0.3.1).
Use the commit to identify development builds, since their version string
can still read `0.3.1`.

## Resume from a clone

Run these from the repository root. The guide checks use the Python
standard library and work before installing the scientific dependencies.

```bash
git status --short --branch
git log -1 --oneline
git rev-parse '0.3.1^{commit}'
git log --oneline 0.3.1..HEAD
python -V
python devtools/devguide_index.py --check
python -m unittest discover -s tests -p test_reporting_protocol.py
```

The tag resolves to `cd0d9835b3fc5c63bda22c1f21fb4eea04637cf7`.
Inspect subsequent changes with `git log --oneline 437b2f2..HEAD`.
The [validation records](validation/README.md) travel with the clone.
Local native binaries, environments and raw run logs are outside Git.

The shared `MolI_dev@3.14` environment passed the focused checks but
has [four missing OpenFF Toolkit dependencies](validation/README.md#development-check-on-26-december-2026).
For scientific work, use the [development setup](README.md#installation-for-development)
and the [provider checks](testing_strategy.md#check-the-molecular-providers).
The [Forgejo source manifest](../devtools/requirements/forgejo_py314.txt)
selects a compatible MolSysMT and MolSysViewer together. The add-on uses
`molsysviewer.View` directly and reads the normalized system from
`view.molsys`. Earlier viewer releases lack this constructor.

## What changed after the tag

| Commit | What to keep when extending the code |
| --- | --- |
| `c83110c` | MolSysMT handles bounded integration, force-group queries, minimizer history and crystal neighbors. Preserve the [capability checks](scientific_development_plan.md#local-implementation-checkpoint) for older providers. |
| `e9be148` | Reopened samples retain crystal copy mappings and optimizer diagnostics. The [scientific record](validation/2026-12-14-scientific.json) includes the seven reference commands and their results. |
| `437b2f2` | The demo, figure export, examples and tests use `View` without an alias. The [viewer record](validation/2026-12-25-view.json) identifies the tested pairs and individual cases. |

## Next experiment

1. Reproduce the [181L control](anm_sampling_plan.md#two-generations-with-dynamics-on-the-selected-representatives)
   with `python devtools/clustenm_reference.py --lineage` and the
   [recorded ProDy checkout](validation/README.md#reference-calculations-on-14-december-2026).
   Two generations produced 39 proposals and four representatives. The
   saved parent indices were `[-1, 0, 0, 2, 1]`. All four minimizations
   exhausted the four-iteration budget.
2. Keep that short regression. Add a separate convergence case, starting
   with the smaller HP35 fixture used by [ANMD](../devtools/anmd_reference.py).
   Match the starting coordinates, mechanical system and seeds in each
   comparison. Record the iteration budget, stopping reason, gradient RMS
   and constraint error for each representative.
3. Compare the reopened parent indices, coordinates and energies with
   the independent replay. Report exhausted budgets separately. Then vary
   the seeds to measure stability. Agreement under matched initialization
   alone cannot establish equilibrium or equivalence to ProDy heating.

The [roadmap](roadmap.md) separates these controls from longer-term work.
The [181L screening study](modernization_plan.md#current-implementation-priority)
remains deferred.

## Outstanding checks

The last complete source and installed test runs covered `ce976cc`.
Later checks were focused. Arrange the next complete Linux/Python 3.14
run through the [manual validation procedure](https://git.uibcdf.org/MolI/MolI-git/src/branch/main/MOLI_GIT_GUIDE.md#interim-manual-linux-validation)
and record its exact revision in [ElastNetMT #15](https://git.uibcdf.org/MolI/elastnetmt/issues/15).
The historical hosted inputs still need compatible providers. Other
interpreters, other operating systems and Conda publication are outside
this development checkpoint.

See [open defects](pending_bugs/README.md), [proposals](pending_proposals/README.md)
and [tracker identities](ISSUE_TRACKING.md). When advancing the checkpoint,
update the implementation revision, the evidence and the next experiment
together. Keep earlier measurements attached to their tested commits.
