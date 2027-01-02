# Archive portability and receiving controls

Sixth development cycle, set on 1 January 2027 from the
[capability audit](../capability_audit_2027-01-01.md) at `9cd5aab`.
The scientific endpoints below precede the new measurements.

| # | Milestone | Acceptance |
| --- | --- | --- |
| 1 | Fix retained-archive unit conversion | Write and reopen the reported HP35 case in nm and Å, including cross-policy readback. Verify that the raw digest, lineage and identities are stable and that a genuinely changed atom is still rejected. |
| 2 | Receive pre-refinement coordinates | Offer a public MolSysMT system for the saved proposal stage. Preserve topology, atom order, the reference and the parent map. Reopen an available immutable PharmacophoreMT archive and compare the proposal and final axes in both unit policies. |
| 3 | Diagnose unsupported Studio archives | A valid Python archive without a Studio presentation receives a specific argument diagnostic. Preserve prior Results state when loading it fails. |
| 4 | Show B-factor results in Studio | Open prediction-only and measured comparisons. Page values in Å² on original atom identities. Show the calibration provenance and report measured RMSE and Pearson when available. |
| 5 | Show a partner comparison in Studio | Open a saved partner representation comparison. Display matched configurations, reporter coordinates and common coverage with their native units. Document the three receiving workflows in the cookbook or analysis guide. |
| 6 | Exercise the access handoff with independent controls | Use a deterministic small TopoMT calibration with one open, one enclosed or excluded point and an intentionally missing state. Keep point fit, route, localization and stage labels separate. Replay the parent join. Preserve the open requests for the complete molecular wall support. |
| 7 | Test both PDZ3 substitutions with local flexibility | Freeze the same 0.04 nm steric screen and the same GNM reporter as before. Start with only peptide residue 7 and receptor His372 eligible for side-chain rotations, leave every backbone atom and all other residues fixed, and use one 64-attempt bound per reciprocal edit. Keep the native and previous single-site controls. Score geometry before consulting the GNM. Report the rejected placements. |
| 8 | Register a measured functional reference | Recover the four PDZ3 backgrounds and both peptide conditions from the published equilibrium dissociation constants. Compute preference on the natural log ratio scale, with a twofold neutral window and reported error ranges. Preserve conflicts and censored values. Use the affinity readout to define a future paired comparison. The GNM reporter remains a mechanical measurement. |
| 9 | Provide an internal receiving revision | Review the commits, include the scripts and evidence, check against upstream main, and publish a dedicated branch to the authorized internal repository. Preserve the current caller pin while recording the current suite adoption path. |
| 10 | Qualify the candidate and leave a receipt | Check the focused gates and run Linux source, developer, native build, installation and documentation in the confirmed turn. Report the candidate SHA, wheel digest, skipped cases and environmental limitations. Release the turn once the services exit. |

## 1–5. Receive archived results in Python and Studio

The [HP35 regression](../../tests/physical/test_sampled_motion.py) checks
both directions of the nm and Å round trip. A changed output atom still
fails the unrefined geometry check. The digest covers the exact array
of retained proposals and its existing identity records.

The [FKBP replay](2027-01-01-fkbp-archive-replay.json) uses the immutable
`2ppp_A/0.04-relaxed.zip` from PharmacophoreMT #219. Its source manifest
has SHA-256 `083bc810c02dd2d5f05f2dbbc6b2cd5477ed4c70b1bf8f16dfb6e04802750f42`.
The replay preserves topology, atom indices, parents and all 14
structures at both stages on the same 1,665 atoms. The largest Å-policy
readback difference is `4.44e-16` nm. All 13 final children differ from
their retained proposals, with a maximum per-atom displacement of
0.182 nm. [PharmacophoreMT study](https://git.uibcdf.org/MolI/pharmacophoremt/issues/219)

Studio opens B-factor archives and partner representation comparisons as
numeric tables. The [Studio round trip](../../tests/integration/test_addon_studio.py)
checks units, scale provenance, measured error and correlation, common
pairs and the selected result after an unsupported archive is rejected.
The [analysis workflows](../../docs/contents/user/models/analysis_workflows.md)
cover those receiving routes and how to read both ensemble stages.

## 6. Separate point fit, route and ranked localization

The [point-access receipt](2027-01-01-pocket-point-handoff.json) uses
TopoMT `a53d9ae71648447d30fb4be3ab7964db54be7a0b`, Python shared-face
clipping and a 1.4 Å probe. The single-chamber carbon-sphere control gives
a free point with one opening, a free enclosed point with zero openings
and an excluded point with no component assignment. The independent
local-capacity ranking reports a localization hit in all three cases.
The excluded center counts as closed in the sampled access summary.

The synthetic proposal and final labels replay a five-node parent tree.
There is one gain, one persistently open child, one persistently closed
child and one missing final observation. Paired coverage is 3/4. The
fixture assigns controlled geometries to branch positions to exercise the
receiving join. It contains no measurement of rates or refinement effects.

The initial two-chamber geometry reached the ranking and was rejected
by strict mesh validation. The three accepted measurements use the
single chamber. The full molecular wall support and paired occlusion
benchmark remain open. [Tracked access #154](https://git.uibcdf.org/MolI/topomt/issues/154) · [Occlusion #204](https://git.uibcdf.org/MolI/topomt/issues/204) · [Synthetic mesh #207](https://git.uibcdf.org/MolI/topomt/issues/207)

## 7. Move peptide residue 7 and His372

The [placement receipt](2027-01-01-pdz3-two-site-rotamers.json) contains
the MolSysMT search, steric screens at 0.04 nm, every returned placement
and the Ackredit references. The prior
[single-site run](2027-01-01-assembly-and-refinement.md#4-resample-the-reciprocal-pdz3-peptide-edits)
provides the comparator. Both searches completed within 64 attempts.

| Template and edit | Attempted | Independently screened | Accepted | Lowest maximum overlap |
| --- | ---: | ---: | ---: | ---: |
| 5HF1 Phe→Thr | 35 | 34 | 2 | 0.0235 nm |
| 5HEY Thr→Phe | 44 | 43 | 0 | 0.0908 nm |

The two accepted 5HF1 placements give 0.067282 inverse spring units, an
increase of 0.003533 over native Phe. The bare-receptor and backbone
controls reproduce their fixed-site values. Every 5HEY placement retains
a clash above threshold, so the mechanical estimate is available in
one direction. [Raman et al., deposited structural series](https://doi.org/10.1016/j.cell.2016.05.047)

## 8. Independent equilibrium-affinity reference

The [assay reference](2027-01-01-pdz3-affinity-reference.json) keeps all
eight equilibrium dissociation constants and their standard deviations
in µM. The log ratio `ln(Kd_CRIPT / Kd_T-2F)` is positive when T-2F has
higher affinity. The bounds use opposite endpoints of mean ± one SD and
carry no confidence level. The twofold neutral band was fixed before
computing these ratios. All eight measurements are uncensored.
[Poelwijk, Krishna and Ranganathan, Figure 2B](https://doi.org/10.1371/journal.pcbi.1004771.g002)

| Receptor | Log ratio | Endpoint range | Assay preference |
| --- | ---: | --- | --- |
| WT | −3.807 | [−3.983, −3.640] | CRIPT |
| G330T | +0.201 | [−0.130, +0.543] | Within twofold |
| H372A | +2.650 | [+2.237, +3.033] | T-2F |
| G330T/H372A | +3.789 | [+3.568, +4.005] | T-2F |

The future functional comparison pairs both peptides within each receptor
background. Freeze the mechanical reporter and preparation before the
held-out assay. This published panel supplies a functional reference for
the pilot. Affinity values played no role in selecting the rotamers or
setting the steric threshold.

## 9. Receiving and suite policy

The internal handoff is `candidate/2027-01-01-archive-receiving` on
Forgejo, based on `ef376ef07f1d6bdc6edf22191d323d86a8744622`.
The reviewed workflow caller stays pinned to `policy-v1.5.4` under the
repository instructions. Internal #6 records the `policy-v1.5.12`
handoff. The current suite manifest requests `policy-v1.6.0` at peeled
source `698fbdfd4b0a53b6b7cc49815e1102cd9c117749`. That adoption
requires review of the current handoff and separate public delivery
evidence. [Internal adoption #6](https://git.uibcdf.org/MolI/elastnetmt/issues/6) · [Component qualification #19](https://github.com/uibcdf/elastnetmt/issues/19)

## 10. Linux qualification

The Ixtlilton run covers the exact source tree, developer tests, an
offline Rust wheel, installed tests away from the checkout, optional
Cooler and MembraneMT replays and strict Sphinx with notebook execution.
The receipt and logs are retained as `dist/cycle6-20270101` in the
[checkpoint archive](../CHECKPOINT.md#resume-from-a-clone). The operator's
postflight records the tested SHA, active turn and result.
[Ixtlilton coordination](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/1)

## Reproduce the scientific receipts

```bash
python -m devtools.replay_proposal_archive /data/fkbp/2ppp_A/0.04-relaxed.zip
python -m devtools.pocket_point_handoff
python -m devtools.pdz3_peptide_rotamers /data/pdz3 --move-his372
python -m devtools.pdz3_affinity_reference
```

Use the SHA-256 checked `5HF1.pdb` and `5HEY.pdb` from the previous PDZ3
control and MolSysMT `a76597dd3dd6fb8adf6b5a955085ed9ee2563097`.
PyUnitWizard was `0185077ff7654830a2f58be71b4d999e76f034a1` and Ackredit
was `cf7d8951c883126ccd6e25007d8b18fa806eb1d8`.
