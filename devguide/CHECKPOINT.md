# ElastNetMT development checkpoint

**2 January 2027 · Linux x86_64 · Python 3.14**

Resume development on [Forgejo `main`](https://git.uibcdf.org/MolI/elastnetmt/src/branch/main).
The latest full Linux qualification covers code revision
[`2175c0a`](https://git.uibcdf.org/MolI/elastnetmt/src/commit/2175c0a65affa1e794e8f3babbe3ea85a9ba6205).
The [FKBP qualification](validation/2027-01-01-fkbp-reconstruction-cycle.md#linux-qualification)
identifies the tested wheel, providers, scope and retained evidence.
This checkpoint update changes only developer documentation. The working
target is **0.4.0**. The latest source tag is
[`0.3.1`](https://git.uibcdf.org/MolI/elastnetmt/src/tag/0.3.1).
Use the commit to identify development builds that still report `0.3.1`.

## Work completed at the pause

| Workstream | Available workflow and evidence |
| --- | --- |
| Archives and Studio | The [receiving cycle](validation/2027-01-01-receiving-cycle.md) verifies cross-unit archives, result reopening and Studio intake. The proposal-history roundoff defect is closed in [ElastNetMT #21](https://git.uibcdf.org/MolI/elastnetmt/issues/21). |
| Relaxation and pocket access | `inspect_sampled_motion` and `compare_refinement_access` accept independently relaxed controls matched by saved parent. The [pocket benchmark](validation/2027-01-01-pocket-benchmark-cycle.md) records paired arm scoring, family separation and the TopoMT gate and occlusion control. |
| Atomistic geometry and finite torsions | `screen_sampled_geometry` checks archived Cartesian and covalent proposals. `sample_torsional_directions` bounds signed directions by a common angle. The [FKBP cycle](validation/2027-01-01-fkbp-reconstruction-cycle.md) checked 960 Cartesian proposals on 24 parents, reopened 20 torsional structures and measured 80 new controls on two development parents. Its results reproduced from the isolated wheel. |
| Binding and mutation comparisons | The [assembly and refinement cycle](validation/2027-01-01-assembly-and-refinement.md) records 1STP tetramer and crystal controls, a successful reciprocal PDZ3 placement on one template and the sensitivity of Fab site A165 to the contact cutoff. The [integrated plan](integrated_research_plan.md#start-here) and [example catalogue](examples.md) link the ligand, peptide, antibody, interface and mutation workflows. |

## Where to resume

1. Extend the [ElastNetMT #13 receiving fixture](https://git.uibcdf.org/MolI/elastnetmt/issues/13)
   with the multi-parent torsional comparison from
   [PharmacophoreMT #228](https://git.uibcdf.org/MolI/pharmacophoremt/issues/228).
   Retain a witness for the held hydroxyl torsion and the exact parent,
   atom, bond and clearance labels. Keep fresh trajectory validation and
   prospective ranking under
   [PharmacophoreMT #226](https://git.uibcdf.org/MolI/pharmacophoremt/issues/226).
2. Reopen the [pocket benchmark](validation/2027-01-01-pocket-benchmark-cycle.md)
   when independent molecular wall and same-site receipts are available.
   Request any missing TopoMT work through the owning issues
   [#154](https://git.uibcdf.org/MolI/topomt/issues/154),
   [#204](https://git.uibcdf.org/MolI/topomt/issues/204) and
   [#207](https://git.uibcdf.org/MolI/topomt/issues/207).
   Preserve separate outcomes for localization, opening and persistence.
3. Use the [roadmap](roadmap.md) for work that can proceed independently.
   Track Linux candidate checks in
   [ElastNetMT #15](https://git.uibcdf.org/MolI/elastnetmt/issues/15).

## Resume from a clone

Run these from the repository root. The guide checks use the Python
standard library and work before installing the scientific dependencies.

```bash
git status --short --branch
git log -1 --oneline
git rev-list --left-right --count origin/main...HEAD
git rev-parse '0.3.1^{commit}'
python -V
python -B devtools/devguide_index.py --check
python -B -m unittest discover -s tests -p test_reporting_protocol.py
```

The tag resolves to `cd0d9835b3fc5c63bda22c1f21fb4eea04637cf7`.
Use `git log --oneline 0.3.1..HEAD` for the development history.
The [validation index](validation/README.md) links the versioned receipts.
Locate the site's shared data root using the
[MolI shared development data policy](https://git.uibcdf.org/MolI/MolI/src/branch/main/devguide/governance/shared_development_data.md#repeat-a-check-from-a-clean-checkout).
Under that root, `elastnetmt/local_data/checkpoint-20270102-2175c0a/clone/`
retains the former checkout-relative paths, including older `dist/`
receipts. The [FKBP qualification](validation/2027-01-01-fkbp-reconstruction-cycle.md#linux-qualification)
gives the latest receipt's identity. Build the native extension in the
intended environment before running the scientific workflows.

The shared `MolI_dev@3.14` environment passed the focused checks and
has [incomplete OpenFF Toolkit dependencies](validation/README.md#development-check-on-26-december-2026).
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
| `8e6ec39`–`7339cdc` | Reusable partner, mutation, pocket and sampling calculations share the development line with the reviewed DepDigest channel hints. |
| `eb3fb4c`–`28c03bc` | Preserve [group contacts](molecular_reuse_audit.md#group-contact-receipt), both mutation backgrounds, ANM coordinate checks and each parent's signed coefficients. |
| `bbe8aae`–`421a9bf` | [Mobility and anchored fluctuations](validation/2026-12-31-development-cycle.md#4-ligand-and-higher-order-measurements) retain the reference convention and original atom identities. |
| `890e340`–`95c0108` | Keep missing access observations, study inputs, [worked examples](examples.md) and the matched HP35 heating control together. |
| `9fc0aa5`–`9b111fe` | [Matched controls, anchored scans, preparation sensitivity and access evidence](validation/2026-12-31-mobility-followup.md) with three matched HP35 replicas. |
| `d48c3a6`–`6120b79` | [Measured B factors, ANM blocks, ligand occupancy, PDZ3 preparations and equal-time endpoints](validation/2026-12-31-representation.md). |
| `de3e3f7`–`aff73bf` | [Frozen transfer, interface sensitivity, matched peptide edits, ATP access and motion before and after refinement](validation/2026-12-31-transfer.md). |
| `e41ffbc`–`6770b2e` | [Assembly, local access, peptide preparation and independent crystal controls](validation/2027-01-01-assembly-and-refinement.md). |
| `1fde8e6`–`7a99d71` | [Archive portability](validation/2027-01-01-receiving-cycle.md) and [independently relaxed parents](validation/2027-01-01-fkbp-consumer-refinement.md). |
| `62ad4cd`–`2175c0a` | [Matched pocket access and sealed evaluation](validation/2027-01-01-pocket-benchmark-cycle.md) and [Cartesian and torsional FKBP controls](validation/2027-01-01-fkbp-reconstruction-cycle.md). |

## Current controls

1. Keep the [181L regression](anm_sampling_plan.md#two-generations-with-dynamics-on-the-selected-representatives)
   with `python devtools/clustenm_reference.py --lineage`. The guard checks
   the four budget stops, selected proposals and parents `[-1, 0, 0, 2, 1]`.
2. Repeat the [HP35 controls](anm_sampling_plan.md#hp35-convergence-and-seed-sensitivity)
   with the pinned ProDy checkout. Check the mechanical fingerprint, optimizer
   reports, endpoint energies and coordinates after reopening. The default
   cutoff and the separate `--no-cutoff` control give different outcomes.
3. Verify the [strict policy](anm_sampling_plan.md#require-convergence-before-integration)
   with the [representative checks](../tests/physical/test_representative_convergence.py).
   An unconfirmed minimization raises before thermal initialization when
   `require_convergence=True`. Continuation remains the default.
4. Open a dynamics archive in Studio. Compare **Convergence by generation**
   with `saved.minimization_by_generation` and **Inspect representatives**
   with the records and parent indices. Both tables exclude structure zero.

## HP35 restart result

The [matched 1 nm replay](validation/2026-12-31-five-milestones.md#hp35-optimization-at-1-nm)
uses the same system fingerprint and proposal coordinates. A single
restart reduced both objective-gradient RMS values. The
[bounded continuation](validation/2026-12-31-development-cycle.md#5-parent-modes-and-dynamics)
stopped at a worsening gradient on both structures. Both final values
remain above the 10 kJ/mol/nm threshold. The [equal-time comparison](validation/2026-12-31-representation.md#9-match-hp35-elapsed-time)
on the converged all-pairs control gives seed-dependent differences.
Keep the existing initialization until testing independent proposals
and fixed observation times.

The [roadmap](roadmap.md) separates these controls from longer-term work.
The [181L screening study](modernization_plan.md#current-implementation-priority)
remains deferred.

## Pocket and binding partner studies

The [configurational work recipe](../docs/contents/user/cookbook/configurational_work.ipynb)
compares the same Cα geometry before and after restraining the ATP site.
The [1ATP record](validation/README.md#configurational-work-after-site-restraints-on-30-december-2026)
preserves the equations, mode-window controls and comparison with the
value reported in the publication.

The [atomic distance spring](validation/README.md#mixed-resolution-atomic-distance-springs-on-30-december-2026)
combines protein residues and atomistic ligands with a fixed distance
kernel. The [1ATP recipe](../docs/contents/user/cookbook/atomic_distance.ipynb)
shows how to keep manganese while deleting ATP and measures the
response with the previously prepared receptor springs.

For the [weighted spanning-tree calculation](validation/README.md#weighted-spanning-trees-on-29-december-2026)
run the [Trp-Cage recipe](../docs/contents/user/cookbook/spanning_trees.ipynb).
It tests two routes between the same endpoints and the probability
outside that selection for uniform and exponential spring weights.
The [1ATP deletion control](validation/README.md#receptor-routes-in-1atp)
tests the same measurement across two graphs at fixed geometry.
The [villin F47G recipe](../docs/contents/user/cookbook/tree_path_changes.ipynb)
now searches each graph independently. Check the
[matched routes](validation/README.md#bounded-path-searches-on-29-december-2026)
before interpreting a change in entropy. A path lost to a missing
spring and a route without an atom match require different treatment.

The [public partner comparison](../docs/contents/user/models/analysis_workflows.md#remove-one-partner-at-fixed-geometry)
now measures C − B at fixed geometry. Start with the [1ATP notebook](../docs/contents/user/cookbook/partner_response.ipynb)
and [regression evidence](validation/README.md#partner-response-on-28-december-2026).
The [1TCD notebook](../docs/contents/user/cookbook/partner_effects.ipynb)
compares two saved effects using the [four-condition workflow](validation/README.md#partner-effects-on-28-december-2026).
The [peptide representation recipe](../docs/contents/user/cookbook/partner_representations.ipynb)
and [controls](validation/README.md#partner-representations-on-28-december-2026)
compare detailed and reduced mobile partners and a local footprint.
The [relaxed comparison](validation/README.md#effective-stiffness-on-28-december-2026)
separates nominal interface weight from the stiffness added to the
receptor. [Contact changes and perturbations](integrated_research_plan.md#local-changes-and-substitutions)
now report gained, lost and reweighted springs across mapped variants.
The [1VII control](validation/README.md#local-contact-changes-on-28-december-2026)
replays those changes on a fixed backbone. The [1ATP pair comparison](validation/README.md#partner-pair-fluctuations-on-28-december-2026)
retains both contact tables and all four relative fluctuations for
each receptor pair. The [double substitution workflow](integrated_research_plan.md#double-substitution-cycles)
adds cycles of raw weights and pair fluctuations. The [PDZ3 replay](validation/README.md#partner-mutation-cycles-on-29-december-2026)
reproduced both observed and shared-node estimates. The [GNM decomposition](validation/README.md#mutation-cycle-decomposition-on-29-december-2026)
compares effective receptor operators on the same sites and separates
spring, relaxation and inversion terms where both predictions exist.
The [robustness workflow](../docs/contents/user/models/analysis_workflows.md#check-mutation-cycles-across-model-settings)
compares these contributions on matched pairs. The [twelve PDZ3 settings](validation/README.md#mutation-cycle-robustness-on-29-december-2026)
show that a binary graph can miss a substitution entirely. The
[per-edit replays](validation/2026-12-31-five-milestones.md#pdz3-edit-visibility)
find zero raw, stiffness and response changes for the binary 372 edit
at 5 Å on both sequence backgrounds of the 5HF1 template. The same
comparison has nonzero changes by atom contact count. Independent
prepared pairs show where that observation depends on the backbone.

Follow the [research priorities](integrated_research_plan.md#start-here)
alongside the HP35 convergence experiment. The [P0 arithmetic](validation/README.md#research-controls-on-26-december-2026)
passed and the [PDZ3 baseline](validation/README.md#pdz3-peptide-control-on-26-december-2026)
replayed byte for byte. The [first two P1 experiments](validation/2026-12-26-p1.md)
now have executable controls. [Reopen the records](validation/README.md#first-p1-controls-on-26-december-2026)
before changing the models.
The [sealed PocketMiner pilot](validation/2026-12-31-five-milestones.md#apo-only-pocket-localization)
compares static, signed and mixed-mode localization on two held-out
targets. Each strategy localizes 1TVQ A and misses 2FJY A. The larger
panel still needs the registered family-level and independent-access
design, with negative controls.

1. **Mutations and partners.** The [PDZ3 comparison](validation/2026-12-26-p1.md#pdz3-results)
   changed sign on a common backbone. Repeat with independent backbones
   and side-chain preparations. Preserve the failed 5HED preparation and
   check stiffness additivity before interpreting a fluctuation cycle.
   The published fourth-order peak remains unresolved. The
   [1TCD comparison](validation/2026-12-27-1tcd-interface.md) reproduced
   the GNM reference and verified the ANM rotation and copy-label controls.
2. **Pocket tracking.** The [synthetic DFND replay](validation/2026-12-26-p1.md#branching-chamber-results)
   passed at 1.4 and 1 Å. Inspect `sample.proposal_history` after reopening.
   The [MBP study](validation/2026-12-26-mbp.md#local-access) follows
   matched proposals before and after geometric relaxation. Keep
   [coverage bounds](cryptic_pocket_tracking_plan.md#coverage-and-missing-observations)
   separate from physical populations.
3. **Joint example.** Reopen the [3PGF comparison](validation/2026-12-26-mbp.md).
   The variance cycle agreed with the independent stiffness prediction.
   The [footprint study](validation/2026-12-26-footprint.md) compared
   the mobile antibody with three local representations and seven other
   regions. Reuse `FootprintSpring` and check the effective stiffness
   before comparing sites. The [three-structure comparison](validation/2026-12-26-mbp-geometry.md)
   separates changing geometry from adding partner springs. Restoring
   direct interdomain contacts recovered the ordering of the native
   networks. The [spring comparison](validation/2026-12-26-mbp-laws.md)
   preserved that domain result across eleven laws. The sugar wall
   showed three exceptions to the ordering under restoration of other
   contacts. The [two-protein comparison](validation/2026-12-27-distant-springs.md)
   matched weight by distance and by domain separately. The
   [signed bridge transfers](validation/2026-12-27-bridge-weight.md)
   preserve the distance totals in both directions. Keep the
   attainable ranges, both Ap5A positions and the different signs of
   the NMP–LID and LID–core responses. The [ligand pilot](validation/2026-12-27-ligand-resolution.md)
   compares nominal and effective stiffness on a common receptor axis.
   [PDZ3-R1](validation/2026-12-27-pdz3-resolution.md) compares T-2F
   representations on all four variants. [3PGF-R1](validation/2026-12-27-3pgf-antibody.md#primary-comparison)
   compares both antibody chains together with and without maltose.
   The cycle changed sign when the load excluded direct contacts.
   [Reopen the transfer](validation/README.md#3pgf-antibody-resolution-on-27-december-2026)
   before choosing weights. Reserve both 1TCD and MBP for calibration.
   The [deposited access check](validation/2026-12-31-mobility-followup.md#7-deposited-3pgf-access)
   agrees with TopoMT at both ring centers. Track physical walls and
   transformed structures in [TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204).
   Verify chemical preparation before interpreting relaxed structures.
4. **Experimental order parameters.** [NH-R1](validation/2026-12-27-amide-order.md)
   scored FKBP12 and HBP D24R, with lysozyme as a sensitivity check.
   The explicit ligand increased the primary error at both cutoffs.
   [NH-R2](validation/2026-12-27-amide-repeatability.md) repeated the
   comparison with two structures per state. All four pairs per primary
   family preserved the loss at both cutoffs. The free-protein model
   also lost to inverse degree. [NH-R3](validation/2026-12-27-amide-free.md)
   tested four new primary families and two shortened constructs.
   Inverse degree won both primary comparisons in each complete family.
   [NH-R4](validation/2026-12-27-amide-orientation.md) isolated the
   contribution of the fitted reference to the FCCH failure. Both
   alternative references still trailed inverse degree on average.
   [NH-R5](validation/2026-12-27-amide-direction.md) tested finite
   rotations against deposited N–H directions. [NH-R6](validation/2026-12-27-amide-linear.md)
   measured the additional error from the linear approximation.
   [NH-R7](validation/2026-12-27-amide-modal.md) found large individual
   angular gaps even at a nodal RMS of 0.25 Å. [NH-R8](validation/2026-12-27-amide-screen.md)
   found that ranking local length changes missed two of 1,405 primary
   events at a 5% budget. [NH-R9](validation/2026-12-28-amide-mixtures.md)
   detected all 5,119 primary events in mixtures by ranking directed
   side changes across proposals. The gain over separate budgets fell
   short of the five-point margin. [Replay the measurements](validation/README.md#offline-nh-r9-replay)
   and [measure the cost per fit call](integrated_research_plan.md#cost-of-local-checks).
   Keep CRBP-I and calmodulin order values unseen.

Use the [current molecular preparation](molecular_reuse_audit.md#migration-and-reproducibility)
for new amide work. The [compatibility check](validation/README.md#molecular-reuse-on-27-december-2026)
reproduced NH-R1 and NH-R2 after the extension to multiple structures.
Review [the five MolSysMT proposals](molecular_reuse_audit.md#open-measurements)
before extending any of those measurements.

## Outstanding checks

The [assembly and refinement experiments](validation/2027-01-01-assembly-and-refinement.md)
leave the 5HEY Thr→Phe preparation, physical walls for 1HCK, transformed
3PGF captures and convergence of HP35 draw zero unresolved. Check the
Fab site ranking across cutoffs before interpreting it as a biological
prediction. Compare the paired access tool on independently measured
sample labels when the provider route is available.

The [latest Linux qualification](validation/2027-01-01-fkbp-reconstruction-cycle.md#linux-qualification)
records the remaining environment gaps. Use the
[manual validation procedure](https://git.uibcdf.org/MolI/MolI-git/src/branch/main/MOLI_GIT_GUIDE.md#interim-manual-linux-validation)
for a new candidate. Hosted checks need compatible providers. Other
interpreters, operating systems and Conda publication still require
their own qualification.

See [open defects](pending_bugs/README.md), [proposals](pending_proposals/README.md)
and [tracker identities](ISSUE_TRACKING.md). When advancing the checkpoint,
update the implementation revision, the evidence and the next experiment
together. Keep earlier measurements attached to their tested commits.
