# ElastNetMT Developer Guide

**[Resume development from the checkpoint](CHECKPOINT.md)** for the latest
source tag, changes on `main`, verification commands and next experiment.
The [validation records](validation/README.md) tie results to exact revisions.

[Issue tracking](ISSUE_TRACKING.md) records the internal tracker,
GitHub issue mappings and recovery status.

## Guiding Principles

- Validate the numerical models against analytic cases and independent implementations.
- Use MolSysMT for molecular systems and MolSysViewer for presentation.
- Handle physical quantities with PyUnitWizard and diagnostics with SMonitor.

## Installation for Development

Use the [suite development environment](../MOLSYSSUITE_GUIDE.md#local-development-workspace)
on Linux with Python 3.14. For a new clone, provision the scientific
dependencies and [Rust build tools](../rust/README.md) before installing
the local source. The default matrix builder requires `elastnetmt._rust`.

```bash
python -V
python -m pip install --no-deps --editable .
python -m pip check
python - <<'PY'
import elastnetmt, molsysmt, molsysviewer
from elastnetmt import _rust

for module in (elastnetmt, _rust, molsysmt, molsysviewer):
    print(module.__file__)
PY
```

Check that each import comes from the intended checkout or environment.
Run the [focused provider checks](testing_strategy.md#check-the-molecular-providers).
For a separate installation with exact provider commits, follow the
[Forgejo instructions](../devtools/conda-envs/README.md#private-forgejo-provider-check)
in a disposable environment.

## Guide map

- [Contribution workflow](contribution_workflow.md)
- [Architecture and data flow](architecture.md)
- [Roadmap and priorities](roadmap.md)
- [Scientific development plan](scientific_development_plan.md)
- [ProDy and APOP implementations and reference controls](prody_apop_followup_plan.md)
- [Elastic-network sampling and atomistic reconstruction plan](anm_sampling_plan.md)
- [MolSysViewer add-on plan](elastnetmt_addon_plan.md), [demo](elastnetmt_addon_demo.md)
  and [initial integration notes](elastnetmt_addon_follow_up.md)
- [Mathematical foundations](mathematical_foundations.md) and [numerical performance](performance_and_scalability.md)
- [SMonitor diagnostics](smonitor_integration.md)
- [Units and conventions](units_and_conventions.md)
- [Visualization protocols](visualization_protocols.md)
- [Testing strategy](testing_strategy.md)
- [Pending proposals](pending_proposals/README.md), [defects](pending_bugs/README.md)
  and [archived reports](archive/README.md)
- [Local reporting protocol](reporting_protocol.md) and
  [MolSysSuite reporting protocol](https://git.uibcdf.org/MolI/MolSysSuite/src/branch/main/devguide/reporting_protocol.md)
