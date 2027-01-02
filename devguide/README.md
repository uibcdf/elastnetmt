# ElastNetMT Developer Guide

**[Resume development from the checkpoint](CHECKPOINT.md)** for the latest
source tag, changes on `main`, verification commands and next experiment.
The [validation records](validation/README.md) tie results to exact revisions.

The [capability and delivery audit of 1 January 2027](capability_audit_2027-01-01.md)
records the current model coverage, reproducible defects and proposed
order of work. The [29 December inventory](capability_audit_2026-12-29.md)
retains the model-by-model comparison and the earlier source state.
The [subsequent spanning-tree work](validation/README.md#weighted-spanning-trees-on-29-december-2026)
adds contact and path probabilities on a connected molecular GNM.
The [bounded route searches](validation/README.md#bounded-path-searches-on-29-december-2026)
compare those probabilities across structures, variants and partner deletions.

**[Integrated research plan for mutations, binding and cryptic pockets](integrated_research_plan.md)**
starts with the [common controls](integrated_research_plan.md#p0-common-controls).
Use the [comparison record](templates/research_comparison.md) to specify
each experiment and preserve its evaluation criteria.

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

- [Examples, Cookbook notebooks, research comparisons and regression tests](examples.md)
- [Contribution workflow](contribution_workflow.md)
- [Architecture and data flow](architecture.md)
- [Roadmap and priorities](roadmap.md)
- [Integrated research plan and first experiments](integrated_research_plan.md#start-here)
- [Numerical methods and scientific development](scientific_development_plan.md)
- [ProDy and APOP implementations and reference controls](prody_apop_followup_plan.md)
- [Elastic-network sampling and atomistic reconstruction plan](anm_sampling_plan.md)
- [Tracking candidate cryptic pockets across molecular structures](cryptic_pocket_tracking_plan.md)
- [Effects of ligands, peptides and protein partners on elastic networks](binding_partner_effects_plan.md)
- [Representation benchmark across ligands, peptides, interfaces, antibodies and mutations](binding_partner_effects_plan.md#representation-benchmark)
- [PDZ3 peptide resolution and mutation cycles with figure and method credits](validation/2026-12-27-pdz3-resolution.md)
- [1TCD interface models, internal distances and transfer between subunits](validation/2026-12-27-1tcd-interface.md)
- [3PGF antibody models, maltose and transfer from 1TCD](validation/2026-12-27-3pgf-antibody.md)
- [Experimental pilot on ligand-induced changes in backbone amide order](validation/2026-12-27-amide-order.md)
- [Repeatability across structures, free-protein order and mode contributions](validation/2026-12-27-amide-repeatability.md)
- [Free-protein order, site rankings and the FCCH soft modes](validation/2026-12-27-amide-free.md)
- [Choice of reference axes for predicted amide order](validation/2026-12-27-amide-orientation.md)
- [Local Cα rotations and deposited amide directions](validation/2026-12-27-amide-direction.md)
- [Finite and linearized rotations at five amplitudes](validation/2026-12-27-amide-linear.md)
- [Signed ANM samples, nodal amplitudes and local angular gaps](validation/2026-12-27-amide-modal.md)
- [Which sampled sites warrant a finite rotation check?](validation/2026-12-27-amide-screen.md)
- [Signed mixtures, inspection budgets and measured fit costs](validation/2026-12-28-amide-mixtures.md)
- [Molecular calculations shared with MolSysMT and pending provider requests](molecular_reuse_audit.md)
- [Erman's mutation and binding studies and the PDZ3 peptide comparison](erman_mutation_binding_review.md)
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
