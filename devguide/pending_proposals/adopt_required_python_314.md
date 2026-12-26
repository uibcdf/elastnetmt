---
summary: Adopt the mandatory four-minor contract and qualify normal installed delivery
issue: uibcdf/elastnetmt#19
status: partial
opened: 2026-10-03
closed:
verification: inspected
area: [compatibility, packaging, ci, governance]
guard:
normative:
blocked_by: []
supersedes: []
---

# Required Python 3.14 adoption

## What

The suite maintainer requires Python 3.11–3.14 from every Python member under
uibcdf/molsyssuite#51 and immutable `policy-v1.5.3`. Inspected source `e1c560621a54e32cd23741813cfdc477298203fe`
still excluded 3.14. This record separates required adoption from scientific
qualification and public delivery.

## How

Metadata, contributor instructions, required full CI, applicable recipe and
installed-candidate matrices cover `>=3.11,<3.15`. Routine development
uses Python 3.14. See the [development checkpoint](../CHECKPOINT.md) for
the current Linux scope. Recovery requires successful **executed** Linux full tests on
all four minors before advancing its watermark. PR/internal-push schedules
and all existing scientific assertions/test selection are preserved.

The original 3.14 lane used the controlled-source mechanism with MolSysMT
`3eb5afd1de087f775b78d7fa45ad69cca3a02d43` and MolSysViewer
`ec4c71e574d798b7c8675b7e7e983da878ce9889`. Their metadata allowed Python
3.14 and the suite transition recorded that pair. Older minors kept
their prior source revisions. Where needed, the 3.14 environment kept the
3.13 scientific dependencies and used published Pytest Receptor 1.1.0.
ElastNetMT's LinDelInt provider migration is owned by uibcdf/lindelint#14.
These source routes remain test evidence, not publicly delivered closure;
replace them after reviewed compatible public packages are independently
installed. Do not bypass Requires-Python.

## Why

Old provider revisions cap Python below 3.14, so changing only the consumer
bound would leave ordinary installation blocked. A three-minor matrix must
not clear the new required four-minor CI debt.

## What is measured and what is assumed

Source metadata, exact provider bounds, existing CI and prior recipe/resource
gates have been inspected. New solver, installation and full-test outcomes
are recorded as obtained; configuration alone proves none of them.

## Alternatives and refuted paths

Metadata overrides and tolerated/skipped scientific failures cannot establish
support. Replacing older-minor dependency generations globally would expand
the compatibility surface unnecessarily; the new route is scoped to 3.14.

## Scope and exclusions

Governance and ecosystem compatibility only. Scientific defects remain with
the owning component team and are neither suppressed nor fixed here. Source
configuration does not authorize public upload or a delivered-support badge.

## Acceptance criteria

- Coherent four-minor metadata/recipe/full-CI/installed-artifact contract.
- Ordinary installed 3.14 import and full relevant tests, or concrete owned
  blockers that preserve actual failure and bounded pending adoption.
- Historical three-minor evidence cannot clear skipped-CI debt.
- Candidate/channel and fresh public clean-install evidence precede admission.

The recovery regression is
`tests/test_ci_backlog.py::test_a_previous_three_minor_matrix_cannot_clear_314_debt`.

### Test-results publisher condition inspected on 2026-10-03

Expanding the matrix exposed an existing malformed mixed expression in the
test-results upload condition. Actionlint reported that surrounding text made the
condition always true. The complete condition is now one GitHub expression,
retaining test-results publication only from Linux/Python 3.13 after failed tests
as well as successful tests, unless the run is cancelled. Python 3.14 cells
run the suite without publishing additional test-results uploads. The separate
coverage report publisher was already correctly scoped to Linux/Python 3.13.

### First hosted results and administrative corrections — 2026-10-03

The first hosted run 37105616453 reproduced one stale administrative
expectation of the previous three-minor matrix in
`devtools/tests/test_ci_routes.py`. The guard now covers all four minors and
the existing 3.13 / new 3.14 environment selection. All four 3.13/3.14
scientific jobs passed; the unchanged 3.11/3.12 lanes failed in
`tests/integration/test_anm_trajectory.py::test_anm_trajectory_generation`.
Those scientific results remain visible for the component team.

### Qualification checkpoint — 2026-10-03

Source `062d6347a142476067ffdb86c06c6cfd9478e51a`: [CI run 37106324494](https://github.com/uibcdf/elastnetmt/actions/runs/37106324494).
Reporting governance passes. All four 3.13/3.14 scientific cells pass; the
four 3.11/3.12 cells retain the known trajectory-generation failures tracked
by uibcdf/elastnetmt#14/#17. No failing matrix is accepted as a recovery
watermark. Public noarch delivery remains under uibcdf/elastnetmt#18.

Main now retains strict PR protection with 11 checks, adding Linux and
macOS ARM Python 3.14 to the prior checks. Existing administrator bypass for
internal direct pushes is preserved. Source feasibility is recorded centrally
as `authorized`, not public `admitted` support; the badge remains unchanged.
A documentary skipped push must remain visible to nightly recovery.

## Routine policy 1.5.4 adoption — 2026-10-03

The maintainer authorized publication and adoption of policy-v1.5.4 under
uibcdf/molsyssuite#39. The immutable tag points to central e459ea0; the
component now calls that published gate and receives the byte-identical
canonical guide through the suite synchronizer. Routine development uses
Python 3.14. The existing full Python 3.11–3.14 matrices and skipped-commit
recovery semantics are preserved; no public package is published here.
Local conformance and changed-workflow Actionlint checks pass. Hosted
policy and applicable routine checks are dispatched separately from skipped
direct pushes; their exact commits and outcomes remain to be measured.

The independent reporting/governance interpreter moves to 3.14. Complete
scientific matrices already contain 3.14; coverage-only publication retains
its existing measured 3.13 lane. A configured development environment is
not fresh installed-artifact or public-channel qualification. Scientific
failures and remaining distribution gates remain owned by their existing issues.



## Installed cache CI follow-up, 2026-10-10

Actual installed CI at c7d85a2 (run 38053683540) exposed a missing Viewer
bootstrap on 3.13 and 16 cache failures on 3.14 with old MolSysMT 3eb5afd1.
The former does not qualify complete scientific collection; the latter ran
218 tests with 202 passes, so earlier successful local evidence with a newer
molecular provider could not qualify the older pinned source context.

All source scientific minors now select MolSysMT
8ae160fc93ed5bc815bcc24b37c2875ba735623d, containing the owner fixes for empty
native connectivity (#283) and undefined comparison metadata (#345), together
with the previously selected Viewer ec4c71e574d798b7c8675b7e7e983da878ce9889.
Both metadata contracts admit 3.11–3.14. Add-on dependencies are explicit test
scope, the generated ordinary test/development environments are synchronized,
and fixed-source SDK preflight verifies actual installation before science.
A source-context guard requires both providers in every minor. Keep #19 open
until hosted and original native Conda/public evidence is complete.


The selected molecular provider requires PyUnitWizard >=0.28.1; its old
controlled source c7a9ff0 installed version 0.26.0+13 and cannot satisfy that
contract. Use qualified release source 25a4bc2468da4ef3af2a638c0bf068becf2acfb4
(PyUnitWizard 0.28.1). That release requires ArgDigest >=0.14.0, so use its
qualified 0.14.0 source 0fa776af2d271065c60727c28480b20c3ce09aee instead of
c604ce3 (installed 0.13.0+13). Existing DepDigest 0.11.0+13 and SMonitor
0.16.0+20 source versions satisfy these selected floors. This is a reviewed
source bootstrap correction, not a public Conda dependency-closure claim.


The final local source probe selects exact Viewer ec4c71e5, PyUnitWizard
25a4bc24 and ArgDigest 0fa776af Python code in a task-owned temporary path,
with the primary corrected MolSysMT Python/native context and remaining
primary dependencies. All 218 tests pass without skips (68.72 s). This proves
those scientific source APIs together; it is not a normally installed
selected-provider matrix or Conda qualification. All 61 administrative guards
also pass (24 CI/native, 10 source routes, 10 distribution, 14 environment,
3 reporting), together with Ruff, indexes, environment generation and suite
conformance. Subsequent hosted qualification remains necessary for every
supported interpreter/platform and original package bytes.

## Private Python 3.14 provider check, 2026-12-11

The [current source check](https://git.uibcdf.org/MolI/elastnetmt/issues/15)
uses the new `forgejo-3.14` context. The hosted inputs recorded above predate
the H5MSM 1.0 write option and the viewer's molecular-change callbacks.
The [private manifest](../../devtools/requirements/forgejo_py314.txt) selects
MolSysMT 0.24.0, MolSysViewer 0.25.0, PyUnitWizard 0.29.6, DepDigest 0.15.2,
ArgDigest 0.17.1, SMonitor 0.27.0 and LinDelInt 0.3.0. MolSysMT 0.24.0
requires PyUnitWizard >=0.29.2 and DepDigest >=0.15.1.

All seven tag commits were verified against Forgejo. On Linux x86_64 with
Python 3.14.10, clean source checkouts of those commits passed 40 focused
checks covering molecular snapshots, viewer notifications, model caching,
calibrated covariance response and prepared interpolation. The source probe
verified the imported paths and versions without the editable providers'
distribution metadata. It reused the local MolSysMT native extension with
SHA-256 `0a0d24ae5f1c15c47eae91b22a089ff2f2f5f25a66762825437786f6e3e4a78a`.
The Rust source trees matched. The extension was not rebuilt for this probe.

The declaration audit passed. The installed-context check correctly rejected
the shared editable environment at SMonitor. Keep the report open for a
[normal isolated installation](../../devtools/conda-envs/README.md#private-forgejo-provider-check),
full candidate checks and public delivery. The preserved GitHub contexts
retain their original status.

## View integration, 2026-12-25

The add-on, examples and controls now use `molsysviewer.View` directly.
On Linux x86_64 with Python 3.14.10, 29 focused checks passed with
MolSysViewer `f91a6164a9f23205e59bba85f8cd427e498fc652` and MolSysMT
`4c120436103b1086668e751b2431c5b71cadd73a`. The [demo and figure tests](../../tests/integration/test_molsysviewer_addon.py)
verify the registered form, the normalized molecular system and a preset
export that excludes a region while preserving the source scene. Other
checks cover model caching, Studio, rendering and molecular notifications.
The Studio worker check needs the local asyncio socket to wake its event loop.

The [private source manifest](../../devtools/requirements/forgejo_py314.txt)
pairs the same MolSysMT commit with MolSysViewer
`cc5dbd34a04a58983410d76318735e9f3edee8c3`, available on Forgejo.
Both Viewer revisions have the same `molsysviewer/` Git tree and
`pyproject.toml`. With the five retained support tags, 33 checks passed,
including the 29 above and the rest of the provider contract. Both runs
used existing local native extensions. The declaration audit passed.

The historical GitHub pins predate this API. Keep the viewer optional for
ElastNetMT and review the public minimum against the first compatible
published pair. Installed distributions and hosted workflows remain unverified.
