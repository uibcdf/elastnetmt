# Matched pocket access and benchmark intake

The seventh cycle starts from the [FKBP receiving revision](2027-01-01-fkbp-consumer-refinement.md)
at `7a99d71`. The endpoints below are fixed before the new replays.

| # | Milestone | Acceptance |
| --- | --- | --- |
| 1 | Match access and independently relaxed parents | Reuse `inspect_sampled_motion` in `compare_refinement_access`. Pair each child with the control of its saved parent. Preserve the existing proposal-to-final output. Report gains, losses and coverage against relaxation alone. |
| 2 | Verify lineage and missing control evidence | Cover a branched ensemble, reversed control order, an unmeasured parent, rounded lengths and inconsistent labels. Distinguish a measured closed point from an unavailable observation. |
| 3 | Cross gate and occlusion on a fixed probe | Use the single-chamber TopoMT fixture and a 1.4 Å probe. Measure open and closed gate positions with an outside or occupying sphere. Preserve point fit, route and ranked localization independently. |
| 4 | Join ranked sites to independent access observations | Keep the existing top-three localization rule. Require a closed apo and mapped open candidate for a new opening. Assess persistence only at the corresponding refined site. Bind each observation to a sealed arm, rank, structure, probe and residue axis. |
| 5 | Aggregate paired evaluations by family | Give families equal weight after averaging comparable targets within each family. Keep unresolved observations in the possible score bounds. Show coverage and negative controls alongside the mixed-minus-single comparison. |
| 6 | Declare eligible panel inputs before scoring | Record target identity, family, role, exact apo bytes, chain and evaluator-owned reference. Reject reuse across calibration and evaluation. Preserve a sealed apo-only route for future labels. |
| 7 | Replay the historical molecular calibration | Reopen the two sealed PocketMiner forecasts. Reproduce their published localization counts. Retain missing opening and survival evidence as unresolved. Scope the next molecular receipt through TopoMT #154, #204 and #207. |
| 8 | Set the next independent ligand benchmark boundary | Reconcile the AlloMT PDZ3 and CAP–cAMP cases with the ElastNetMT observables. Record one executable structural calibration and the exact measurements a future held-out family must carry. |
| 9 | Connect the executable workflows to the guide | Extend the existing pocket-access documentation and the validation index. Preserve method and data attribution. Provide commands for the factorial control, sealed scorer and molecular replay. |
| 10 | Qualify the exact receiving revision | Run the affected tests, verify the built documentation, record provider and source identities and publish the validated internal candidate. Use a confirmed Ixtlilton turn for the full Linux suite and native wheel. |

For milestone 4, a completed localization miss is a miss on the
opening endpoint. A localized candidate with incomplete access evidence
remains unresolved unless another mapped candidate establishes an
opening or persistence. A constitutively exposed site can pass
localization and is a negative for newly opening a closed apo site.
An independently closed control is a negative for newly opening under
the allowed intervention. Report false openings on the negative
controls and unresolved coverage separately.

The historical two-family pilot and every compound or protein already
inspected remain in calibration. Molecular evaluation requires a
separate frozen family panel and evaluator-owned labels.

## 1–2. Use the independently relaxed parent for access

`compare_refinement_access` joins each proposal and final access label
with the independently relaxed control of its saved parent. Supply the
MolSysMT control structures, their saved parent indices in input order
and optional access labels keyed by those saved indices. The returned
control table lists each measured parent once. The adjusted comparison
counts draws, so siblings can share a control. Missing geometry or access
labels stay unknown in the full-denominator bounds.

The [branched tests](../../tests/physical/test_sampled_motion.py) exercise
reversed control order, an absent observation, a mislabeled input,
an invalid observation and the nm/Å policy change. The earlier
proposal-to-final access report remains available on the same inputs.
The [analysis guide](../../docs/contents/user/models/analysis_workflows.md#follow-retained-motion-through-refinement)
shows the optional arguments.

## 3. Cross gate position with steric occupancy

The [factorial record](2027-01-01-pocket-factorial.json) replays the same
25-atom fixture at 1.4 Å using TopoMT `15d50d7d070c7f9bd07633af36d1ed2bc3c9f3cc`.
The two cap positions and the two sphere positions define all four layouts.
Each comparison keeps the other coordinates fixed.

| Gate | Sphere | Point fit | Route | Local-capacity localization |
| --- | --- | --- | --- | --- |
| Closed | Outside | Free | Enclosed | Hit |
| Open | Outside | Free | Open | Hit |
| Closed | Occupying | Overlap | Excluded | Miss |
| Open | Occupying | Overlap | Excluded | Hit |

The open cap only gives access when the point is unoccupied. Moving the
sphere outside cannot open the closed cap. A localization hit can coexist
with an excluded anchor. These are synthetic geometric measurements with
Ackredit provenance. Molecular wall and correspondence work remains
tracked in [TopoMT #154](https://git.uibcdf.org/MolI/topomt/issues/154),
[TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204) and
[TopoMT #207](https://git.uibcdf.org/MolI/topomt/issues/207).

## 4–6. Freeze the panel, rank candidates and score mapped access

Use one JSON panel with `schema="elastnetmt.pocket_benchmark@1"`,
`view`, `criteria`, `frames` and `targets`. Freeze the apo dataset before
prediction. Each target records a stable ID, family, partition,
role, apo SHA-256, chain, the evaluator's reference ID and its SHA-256.
Use `calibration` or `evaluation` for the partition. The roles are
`candidate`, `exposed_control` and `sealed_control`. Keep any already
inspected family in calibration. The panel rejects the same family
across partitions, duplicate apo chains and inconsistent structure budgets.

The predictor receives the apo inputs and settings. Record the SHA-256
of each forecast before receiving the target geometry. Submissions
supply each input file and its expected SHA-256. Resolve the receptor
mapping on the evaluator side. A checksum mismatch or substituted reference
fails before scoring. Missing submissions remain unresolved.

Optional point access data are keyed by forecast digest, apo digest,
reference ID, reference source digest, ordered lining-axis digest,
probe, molecular view and chain. Record the apo point and one
observation per measured arm, rank and forecast structure. Measured
point states carry the provider's result key. A measured final point
also requires explicit same-site correspondence. The evaluator reports
localization, newly verified opening and persistent opening separately.
A completed localization miss contributes a miss to the corresponding
recovery endpoints. An uncertain match or missing point stays unresolved
when it could change the decision.

The mixed-minus-single report averages paired targets within family and
then averages families equally. The displayed bounds include all
submitted and missing targets on each family axis. Separate control
rows expose the coverage and the number of new openings on known
negatives. These are descriptive pilot summaries.

## 7. Reopen two sealed apo forecasts and a provider point

The [historical calibration panel](2027-01-01-pocket-calibration-panel.json)
and [input receipts](2027-01-01-pocket-calibration-inputs.json) bind the two
prior forecasts to their original measured references. Static, signed
single modes and mixed modes each localize one of two targets. TopoMT
access was unavailable at the localized candidates. The new scoring
[receipt](2027-01-01-pocket-calibration-replay.json) preserves those cases
in the opening and persistence bounds. No held-out evaluation target
has been admitted to this panel.

The [1STP provider replay](2027-01-01-1stp-point-intake.json) reopens the
1,001-atom original PDB payload that matches the ElastNetMT input digest.
MolSysMT distances and radii independently identify atom 727 as limiting
and give a clearance of 0.144755394 nm at the provider point. This falls
inside TopoMT's interval for its reported 1.4 Å open point in POC-1.
That route and opening ID come from the original provider receipt.
[TopoMT BenchLab source](https://git.uibcdf.org/MolI/topomt/src/commit/da2e1e05074c17b4203d2c763df696f09e3dd59d/docs/content/benchlab/molecular/1stp/provider_panel_v1.json)

## 8. Calibrate the next ligand and mutation comparison

The [PDZ3 replay](2027-01-01-pdz3-reporter-replay.json) uses the two native
peptide templates and the same 117 receptor Cα sites. All 48 reported
mechanical numbers at each of 4.5 and 5.0 Å match the prior archive
exactly. The output retains separate contact-only and count-weighted
changes, generated-atom checks in the original result and the Ackredit
references. This is a structural calibration. The affinity preference
has its [own measured reference](2027-01-01-pdz3-affinity-reference.json).
AlloMT's separate PDZ3 test puts contact hops or distance ahead of the
weighted route scores in the comparisons it reports. Use these baselines
when considering a later route model. [AlloMT #100](https://git.uibcdf.org/MolI/allomt/issues/100)

The CAP–cAMP case refers to the isolated 1–138 homodimer. Its first
and second binding steps, slow exchange and fast backbone dynamics
are separate published outcomes. Current shared inputs give fitted
calorimetry and figure-level NMR observations. Use CAP as qualitative
calibration for the ligand representation and preserve its construct
and occupancy. [AlloMT #101](https://git.uibcdf.org/MolI/allomt/issues/101) ·
[Popovych and colleagues](https://doi.org/10.1038/nsmb1132)

For an independent fast-dynamics benchmark, require a previously unused
family with matched apo and bound constructs and assembly, explicit
ligand occupancy, numerical backbone order parameters, mapped sites,
uncertainty and the experimental conditions. Freeze the eligible sites
and the N–H reporter with the same calibration for each arm before
receiving the numerical labels. Compare the paired error in order
parameters for explicit partner, matched footprint, deletion and the
local inverse-degree control. Keep experimental affinity and slow
exchange on their own axes. This task needs an evaluator-owned input
commitment before a predictive claim.

## 9–10. Reproduce and validate the receiving tools

```bash
python -m devtools.pocket_point_handoff --factorial
python -m devtools.pocket_benchmark \
    devguide/validation/2027-01-01-pocket-calibration-panel.json \
    devguide/validation/2027-01-01-pocket-calibration-inputs.json
python -m devtools.replay_topomt_point \
    ../topomt/docs/content/benchlab/molecular/1stp/provider_panel_v1.json \
    ../topomt/topomt/data/CASTpFold_server/1stp.zip
python -m devtools.pdz3_native_templates /data/pdz3 --atomic-cutoff 4.5
python -m devtools.pdz3_native_templates /data/pdz3 --atomic-cutoff 5.0
```

The [reports index](README.md) and [recipe catalogue](../examples.md)
link to these controls. The Ixtlilton run keeps exact source, provider
identities and machine-readable qualification evidence with its
receiving revision. [Ixtlilton coordination](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/1)
