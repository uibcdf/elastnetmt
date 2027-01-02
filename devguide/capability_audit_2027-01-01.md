# ElastNetMT capability and delivery audit

**1 January 2027 · local source `6770b2e`**

For the newer implementation and delivery state, see the
[2 January checkpoint](CHECKPOINT.md) and its archive, pocket access and
FKBP qualification records. The figures and defects below describe the
audit revision.

The numerical core and the principal analysis workflows are usable in the
qualified Linux development environment. The immediate priorities are
archive portability, a shared integration checkpoint and one molecular
workflow received by another component. The main scientific question
is whether a predicted change improves a prespecified, independently
measured endpoint over a simple baseline.

This audit updates the [29 December inventory](capability_audit_2026-12-29.md).
It checks public entry points, selected local regressions, the January
qualification receipt and the affected remote trackers. It assesses
tested operations and scientific claims separately from delivery.

## Source and delivery

| Layer | Observed state |
| --- | --- |
| Local main | Clean at audit entry, 47 commits ahead of the main branch read from Forgejo. The five recent cycles are committed locally. |
| Shared source | Forgejo main and the GitHub mirror both reported `ef376ef`. The development tag `0.3.1` resolves to `cd0d983`. |
| Current code checks | The January Linux x86-64/Python 3.14.10 candidate passed 1,008 source checks and 204 installed checks. Two optional skips passed in an isolated replay. The successor passed 417 developer checks and reproduced the wheel byte for byte. Strict Sphinx rendered 32 notebooks. The shared environment still has three OpenFF Toolkit dependency gaps. |
| Hosted coverage | The 30 November GitHub CI run at `c960d49` built two ABI3 platform wheels and executed eight Linux/macOS source test lanes on Python 3.11–3.14. This is historical evidence. |
| Public installation | GitHub marks release `0.1.0` as latest, with an empty asset list. The queried UIBCDF Conda and PyPI package endpoints returned HTTP 404. These checks cover the named endpoints on the audit date. |
| Suite adoption | Package metadata declares Python 3.11–3.14. The suite records ElastNetMT as authorized for the source transition. Public installed qualification and admission remain open in GitHub #18 and #19. The workflow still calls policy-v1.5.4. Forgejo #6 tracks the reviewed policy-v1.5.12 adoption. |

[January receipt](validation/2027-01-01-linux-qualification.json) ·
[Forgejo source](https://git.uibcdf.org/MolI/elastnetmt/commit/ef376ef07f1d6bdc6edf22191d323d86a8744622) ·
[Hosted CI](https://github.com/uibcdf/elastnetmt/actions/runs/46525836496) ·
[GitHub release](https://github.com/uibcdf/elastnetmt/releases/tag/0.1.0) ·
[Conda API](https://api.anaconda.org/package/uibcdf/elastnetmt) ·
[PyPI API](https://pypi.org/pypi/elastnetmt/json) ·
[GitHub #18](https://github.com/uibcdf/elastnetmt/issues/18) ·
[GitHub #19](https://github.com/uibcdf/elastnetmt/issues/19) ·
[Forgejo #6](https://git.uibcdf.org/MolI/elastnetmt/issues/6)

The public export list contains 175 names locally and 120 on shared main.
These include functions, results, diagnostics and models. The respective
NPZ dispatchers recognize 58 and 40 schema entries across 47 and 30
reader classes. The cookbook has grown from one to 25 notebooks. The
counts are from `__all__`, the `load_result` dispatch table and Git-tracked
cookbook notebooks. They measure the documented handoff surface only.
The local wheel metadata still reads `0.3.1`. Use the source revision and
artifact SHA-256 when sharing a candidate.

## Model and workflow maturity

| Surface | Assessment | Boundary or next evidence |
| --- | --- | --- |
| Weighted GNM and ANM | Established core. Spectral, singular-network and physical invariants have executable controls. Includes covariance, mechanical response, PRS, DFI/DCI and B-factor calibration. Rust assembly with LAPACK by default and native dense and sparse alternatives. | Explicit node, cutoff, spring, boundary and mode conventions. A normalized frequency requires physical parameters for conversion to Hz. Larger use cases need measured memory and cost on the requested operation. |
| VSA, RTB, generalized and tensorial ANM | Implemented and numerically tested. Covers relaxed subsystems, finite block motion, bending and twist. | Qualify the selected partition, target nodes and chemical-state assumptions for the consuming workflow. Sparse support is narrower than dense. |
| Membranes, crystal environments and covalent motion | Implemented on supported geometries. Oriented implicit membrane, explicit or fixed environments and finite torsional sampling have specific references. Hi-C GNM has an optional Cooler route. | Placement, atom correspondence and state assignment are part of the input. The latest qualification includes the optional Cooler and MembraneMT receiving checks. |
| ENCoM and specialized spring laws | Prepared ENCoM has numerical agreement with NRGTEN on 2VVO and 181L. Atom contacts, atomic distance, mixed resolution and interface reinforcement are usable. | Automatic ENCoM surface inputs depend on [TopoMT #157](https://git.uibcdf.org/MolI/topomt/issues/157). The RESPEC and uANM plans still require their published definitions and an independent reference calculation before using those method names. |
| Structural sampling and atomistic reconstruction | Signed traversals and mixtures, adaptive ANM, generational sampling, mapped reconstruction, refinement, representative dynamics and density filtering. The archive can retain parent, proposal and final coordinates. | ClustENM and ClustENMD are adapted workflows with comparison by stage. HP35 convergence remains sensitive to protocol. Keep optimizer outcome and mode sign conventions with the archive. |
| Ligands, peptides, mutations and interfaces | Reusable comparisons include partner deletion, fitted B-factor transfer, contact changes, site derivatives, representation controls and mutation cycles. | Transfer is system dependent. Assembly inclusion reversed the uniform Cα predictor ordering on 1STP. A165 sensitivity in 3PGF depends on cutoff. PDZ3 has a valid Phe→Thr placement on 5HF1, with the reciprocal 5HEY placement unresolved. |
| Pockets and consumer handoffs | ESSA/ESSA2 and matched APOP settings rank supplied sites. Access summaries pair states with retained proposals and local motion. Deposited 3PGF has eight confirmed open observations. | TopoMT owns detection and matched physical geometry. The static, single-mode and mixed-mode arms each localized one of two targets in the sealed pilot. 1HCK was open after ATP deletion and remained a localization miss in the frozen top three. |
| Allostery, landscapes and negative pharmacophores | Mechanical comparisons and mapped sample handoffs are exercised. The FKBP receiving study independently rechecked 117 endpoint measurements in the nm policy. | The FKBP comparison found no destination-class hit and all 14 relaxations stopped at their budget. AlloMT paused further HiSiaP/SBD2 spring redistribution pending a discriminating measurement. Report designed sampling coverage. Population, free energy and kinetic estimates require separately qualified data. |

[Model catalogue](../docs/contents/user/models/catalogue.md) ·
[Scientific controls](scientific_development_plan.md#local-implementation-checkpoint) ·
[Rust solver contract](../rust/README.md#kernel-contract) ·
[Sampling and citation rules](../docs/contents/user/models/analysis_workflows.md#which-sampling-methods-should-i-cite) ·
[Representation and assembly evidence](validation/2027-01-01-assembly-and-refinement.md) ·
[Blind pilot](validation/2026-12-31-development-cycle.md#10-blind-localization) ·
[PharmacophoreMT #219](https://git.uibcdf.org/MolI/pharmacophoremt/issues/219) ·
[AlloMT #41](https://git.uibcdf.org/MolI/allomt/issues/41) ·
[LandscapeMT data requirements](integrated_research_plan.md#4-allostery-and-conformational-landscapes)

## Confirmed defects and integration risks

**Archive portability blocks a consumer.** The bundled HP35 replay
on the current checkout saves and reopens under nm. Under the ångström
PyUnitWizard policy it fails during save with the proposal lineage
diagnostic. The maximum residual is `1.1102230246251565e-16 nm` over
429 differing scalars. The unrefined-draw check in `_check_proposals`
uses exact equality after the molecular coordinates have passed
through a unit conversion. The existing 48 focused tests passed
alongside this reproduction. That selection does not exercise this
unit-policy branch. Verify a fix in both unit policies and through
cross-policy readback. Protect rejection of genuinely modified
coordinates and the original-coordinate digest.
[Forgejo #21](https://git.uibcdf.org/MolI/elastnetmt/issues/21) ·
[Archive guard](../elastnetmt/dynamics.py) ·
[Current local motion tests](../tests/physical/test_sampled_motion.py)

**Studio handles only a subset of Python archives.** The Results panel
has explicit handlers for 33 result classes. In a small bundled synthetic
test, a real `BFactorPrediction` NPZ saved and reopened in Python.
Loading the same bytes through the Studio panel callback raised
`KeyError` at the type lookup. The test exercises the panel callback
through the upload decoding and Python reader, before any rendering.
Accept selected result types for the user workflows and return an
actionable message for other valid archives. This is especially relevant
for the new comparison tools.
[Studio result handler](../molsysviewer_elastnetmt/panels/results.py) ·
[Python archive dispatcher](../elastnetmt/archives.py)

**Provider and issue checks need reconciliation.** Forgejo #10 and #12
still hold acceptance checklists for tools that now have local code and
controls. #13 has a consumer replay and the unresolved unit-policy
branch. Forgejo #4 and #5 remain the routes for cache/snapshot validity
and the ChemicalStates/Topology split. Forgejo #18 still appears open
although this checkout declares `channel` in DepDigest. Exercise the
dependent diagnostics and check their merge evidence before closing.
[Forgejo #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10) ·
[#12](https://git.uibcdf.org/MolI/elastnetmt/issues/12) ·
[#13](https://git.uibcdf.org/MolI/elastnetmt/issues/13) ·
[#4](https://git.uibcdf.org/MolI/elastnetmt/issues/4) ·
[#5](https://git.uibcdf.org/MolI/elastnetmt/issues/5) ·
[#18](https://git.uibcdf.org/MolI/elastnetmt/issues/18)

## Recommended sequence

1. **Repair the sample handoff.** Close the nm/Å round trip on #21,
   then replay one archived ensemble from the chosen receiving
   revision with PharmacophoreMT. Check source atom and chemical-state
   identities, parent, mode signs and the agreement of before/after geometry.
2. **Establish a shared development candidate.** Review the 47 local
   commits in coherent groups and record a revision that another
   component can retrieve. Give each workflow a short receiving
   example. Adopt the reviewed suite policy and qualify the supported
   provider pairing, the current installed artifact and the matrix
   before any public delivery claim. Keep the local and hosted receipts.
3. **Finish the user's path through Python and Studio.** Start with a
   B-factor profile, one partner comparison, and one ensemble replay.
   State which results each interface opens, identify the unit and
   source axes and make unsupported uploads explicit.
4. **Qualify a mapped opening from an independent example.** Start on
   calibration positives, known closed or exposed controls, and one
   frozen probe. Measure location rank, point fit and access separately.
   Use TopoMT's physical-wall evidence from
   [#154](https://git.uibcdf.org/MolI/topomt/issues/154) and
   [#204](https://git.uibcdf.org/MolI/topomt/issues/204) as they arrive.
   Then compare fixed-geometry, signed and mixed arms at equal budget on
   additional held-out families. The frozen pilot remains a pilot.
5. **Test a prediction with an external reporter.** Prepare the
   missing 5HEY control under a geometric criterion frozen in advance,
   then use a complete mapped peptide/mutation comparison with an
   independent structural or functional observable. Compare against
   deletion, unchanged graph, inverse degree and matched reinforcement
   where relevant. Include each independent family and missing cases
   explicitly. Agree the observable and receiving check with AlloMT or
   BindingMT. Treat the results as coverage when handing designed
   structures to LandscapeMT.
6. **Extend methods where the comparison justifies it.** Keep RESPEC,
   uANM, larger sparse benchmarks and additional Studio coverage in
   the plan. Promote one when a priority observable or a measured
   resource bottleneck requires it. Record the original method, any
   adaptation, the reference implementation and executed software
   with Ackredit.

## Checks for this audit

- The Devguide index, three reporting tests, Ruff lint and format checks
  passed. The 48 focused checks cover local motion, access, B-factor
  predictions, partner frequencies and the assembly and refinement receipts.
- The HP35 and Studio reproductions were executed separately and exposed
  the defects above. The full Linux and installed counts are from the
  January qualification run. A new full run was outside this audit's scope.
- Public CI was verified through the native GitHub CLI. The receptor's
  installed CLI version was below its floor. The native job records
  confirmed execution of the eight scientific test lanes.
