# Ten development milestones on 31 December 2026

Use these results with the [integrated research plan](../integrated_research_plan.md)
and the [previous five checks](2026-12-31-five-milestones.md).
The package source for this cycle is
`95c010845ec56468ae3e26f5992de29884e72f3e`.
The earlier package receipt describes a different snapshot.
The ligand panel and four-site profile scans extend the study evidence
after the package build inputs were frozen.
The studies below are development and calibration results. Only the
[sealed predictions](2026-12-31-pocket-pilot-seal.json) were frozen before
opening their respective holo inputs. Repeated settings within a family
share observations.

## 1. Source and installation

The source history now includes the partner, sampling and pocket workflows
from the previous snapshot, the declared Conda channels for DepDigest
installation hints and the changes below. The [clean-clone qualification](2026-12-31-qualification.md)
includes chemical-state propagation in [mode sampling](../../tests/physical/test_mode_sampling.py),
[add-on cache invalidation](../../tests/integration/test_addon_model_cache.py)
and the package's attribution tests. Identify development artifacts
by revision and digest. The fallback version still reads `0.3.1`.
Keep the [source qualification](https://github.com/uibcdf/elastnetmt/issues/19)
and [Linux run](https://git.uibcdf.org/MolI/elastnetmt/issues/15)
distinct from any release decision.

## 2. Molecular contacts

The [MolSysMT receipt](../molecular_reuse_audit.md#group-contact-receipt)
covers `AtomicContactSpring` on the single-node-per-group axis.
The [rapamycin controls](2026-12-31-group-contacts.json) match a separate
distance-matrix calculation at 4.5 Å. 2DG3 and 1FKB have 188 and 190
atom pairs respectively and 14 contacting receptor groups each. The
provider determines atom membership and reports the contacts. ElastNetMT
assigns count or binary weights. An older provider without the group API
uses the existing neighbour path. Errors from an available API propagate.
Keep [the four other molecular operations](../molecular_reuse_audit.md#open-measurements)
on their own provider schedules.

## 3. Mutation visibility and Cartesian cycles

Use [the cycle recipe](../../docs/contents/user/cookbook/mutation_cycle_decomposition.ipynb)
to separate three questions. Did the edit change mapped springs? Did
relaxation change the common receptor operator? Did the measured reporter
change in each background? `summarize_mutation_sensitivity` distinguishes
missing observations, unchanged graphs and nonzero responses that cancel.
The [5HF1 replay](2026-12-31-five-milestones.md#pdz3-edit-visibility)
recovers the 16 edit contrasts at 5 Å. Both backgrounds lose the 372 edit
with binary weights. Count weights retain it with and without peptide.

`decompose_mutation_cycle` also accepts a central-spring ANM. Supply the
reference model, all positive modes, complete atom maps and exactly the
same geometry after mapping. The [Cartesian controls](../../tests/physical/test_mutation_sensitivity.py)
check the rigid null space, coordinate frame, permutations and comparison
with direct pseudoinverses. Across independently prepared structures,
retain the matched pair measurements and evaluate preparation sensitivity
separately. A missing operator prediction is an unavailable result.

## 4. Ligand and higher-order measurements

The [mobility recipe](../../docs/contents/user/cookbook/partner_mobility.ipynb)
compares the complex C with a fixed-geometry deletion B. For each graph
take the diagonal of the full GNM pseudoinverse. Also subtract the mean
displacement of the **same receptor** in each mode before squaring. The
two C − B profiles isolate the effect of a moving reference. In
[1TCD](2026-12-31-1tcd-mobility.json) at 7.5 Å the raw diagonal increases
at 188 and 190 sites in chains A and B respectively. Recentring eliminates
these increases. Use pair variances and relaxed stiffness as cross-checks.

The [glucokinase control](2026-12-31-glucose-mobility.json) follows the
uniform 7.5 Å construction of [Kumar and Jernigan](https://doi.org/10.3389/fmolb.2021.733148)
on 448 Cα nodes of 1V4S and 12 glucose atoms. All 448 raw and centred
changes are negative, including residues 117–137. Retaining MRK as
background or increasing the cutoff to 10 Å preserves this finding.
1V4T supplies a mapping check with 424 shared positions. Figure 1 remains
unreproduced. The post hoc one-, ten-, twenty- and fifty-mode windows give
105, 20, 16 and 13 raw increases, all outside that helix. Dividing each
diagonal by its receptor trace gives increases at 310 sites including
11 of the 21 helix positions. This measures relative shares of the total.
Recover the original preparations, mode selection and scaling before a
quantitative claim. Ackredit records the paper as scientific background.
The [nine-complex follow-up](2026-12-31-ligand-panel.md) tests the
same raw and common-origin calculations across the published Table 1.

For three or four positions `anchored_fluctuations` reports the normalized
Gram determinant and its complement. [PDZ3](2026-12-31-anchored-pdz3.json)
recovers the full Laplacian minor calculation to within 1.1 × 10⁻¹³.
With anchor 320 and sites 330, 372 and 332 the 5HED minus 5HEB difference
is −0.03832. The [Figure 4 discrepancy](../erman_mutation_binding_review.md)
in [Senguler Ciftci and Erman](https://doi.org/10.1002/prot.70188)
persists. [Scanning both reported triads](../erman_mutation_binding_review.md#two-readings-of-figure-4)
changes the sign, but neither reading produces the dominant 332 peak.
Preserve the anchor, atom set, index convention and plotting transformation.
The [RESPEC and uANM specifications](../binding_partner_effects_plan.md#residue-specific-and-unified-networks)
and [1ATP work magnitude](README.md#configurational-work-after-site-restraints-on-30-december-2026)
still require independent reference inputs.

## 5. Parent modes and dynamics

[Explicit mixtures](../../docs/contents/user/cookbook/mode_mixtures.ipynb)
record the signs, individual mode RMS values and coefficients on the
parent's unit-RMS mode basis before reconstruction and refinement.
The [187L replay](2026-12-31-187l-parent-signs.json) uses modes 0, 2 and 5,
164 Cα nodes, 12 Å, no PBC and 0.40 Å nodal RMS. The first input
`[1, 0, 0]` reproduces the negative endpoint at structure index 0 of
the mode 0 traversal across all 2,637 atoms. The second projects to
`[0, −0.928477, −0.371391]` in the saved basis. Recompute signs for each
parent. Older archives without these data remain readable.

The [181L replay](2026-12-31-181l-sampling.json) preserves 39 proposals
and parents `[-1, 0, 0, 2, 1]`. Its four budget stops remain visible.
At 1 nm the [HP35 restarts](2026-12-31-hp35-bounded-restarts.json) stop
when the objective-gradient RMS worsens. Both proposals stay above
10 kJ/mol/nm within 2,200 observations. Leave the production policy
unchanged. The [all-pairs heating comparison](2026-12-31-hp35-heating.json)
uses the identical minimized first representative, ProDy revision
`cfbbacc60722074c9e91f802f04dba0caee2f1f9` and one OpenMM CPU thread.
The ProDy heating schedule uses 1,306 steps before four production steps.
The endpoint differs from the thermal initialization by 0.09636 nm nodal
RMS. This is one protocol comparison. Retain the adaptation label and
compare several matched seeds before generalizing.

## 6. Representation benchmark

[Thirty-nine comparisons](2026-12-31-representation-controls.json) reuse
ligand, peptide, interface and antibody studies at matched effective
stiffness. In 3PGF with maltose at 12 Å, the binary model gives lower
domain error than Cα (0.070 versus 0.092 percentage points). At the
interface Cα gives lower error (0.445 versus 1.802 percentage points).
For the PDZ3 Cα receptor law the backbone peptide gives a smaller cycle
error and the Cα peptide a smaller maximum error across variants. For
the other two receptor laws the backbone peptide wins both comparisons.
Preserve units and both endpoints per setting. These are discrepancies
against a detailed calculation. Select
an independent experimental endpoint and reserve new families for tests
of predictive accuracy.

## 7. Paired access

[Paired access](../../docs/contents/user/cookbook/pocket_access.ipynb)
compares views or refinement stages on a common sampled tree. Keep unknown
outcomes in the bounds and measure persistence among initially open
structures. The [3PGF comparisons](2026-12-31-paired-access.json) cover
two rings, two probes and four paired contrasts. Both proposals retain
the measured straight rays in all 16 rows. A ray is a local geometric
witness. Global access, split openings and correspondence await
[TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204).
Keep receptor-only, Fab and sugar-exclusion views separate.

## 8. Remote observations

The [MBP record](2026-12-31-mbp-mode-projection.json) keeps AlloMT route
scores, configurational work, geometry and the independent 278–322
[tmFRET measurements](https://doi.org/10.1016/j.bpj.2024.01.033) separate.
The Cα distance increases by 3.18 Å and the two probe distances by
about 6.46 and 5.90 Å. Test route specificity using matched distance and
degree controls and an independent intervention. The current distance
measurements alone cannot establish causality.

## 9. Coordinates and equilibrium weights

Fit 357 common Cα positions with MolSysMT. Calibrate the projection on
1OMP = 0 and 1ANF = 1. The first ten positive 1OMP ANM modes at 12 Å give
−0.0576 for 1LLS and 1.0255 for 3PGF. The corresponding Cartesian values
are −0.0437 and 1.0338. Retain extrapolations. The
[LandscapeMT control](2026-12-31-mbp-mode-projection.json) assigns
analytic closed, open and unresolved weights of 3, 1 and 2 to source
indices 10, 21 and 37. Reordering the inputs preserves identity.
Conditional on assignment, the open fraction is 1/4 and the open minus
closed free energy is kT ln(3). Including unresolved weight gives bounds
[1/6, 1/2] on the open fraction. None of these weights come from ENM
proposals. Physical populations require a justified sampling measure.

## 10. Blind localization

The [sealed pilot](2026-12-31-five-milestones.md#apo-only-pocket-localization)
and [verification](2026-12-31-paired-access.json) agree. Static, signed
and mixed arms recover 1TVQ A and miss 2FJY A. Each hit requires one
top-three candidate within 5 Å and with lining Jaccard at least 0.30.
The ligand-deleted holo controls meet the distance criterion at rank 1
but fail the lining criterion for both targets. Freeze the original
scores. Qualify the detector on separate positive and negative controls
before opening a larger panel. Keep [TopoMT #203](https://git.uibcdf.org/MolI/topomt/issues/203)
as the tracking reference for blind localization.

## Replaying the measurements

Use the indicated structure IDs and input hashes in each record. The
187L command takes the original saved ensemble. The MBP command requires
the AlloMT and LandscapeMT providers. The last two commands use the
committed records without downloading structures.

```bash
python -m devtools.group_contact_replay /data/contacts
python -m devtools.pdz3_edit_visibility /data/structures 5HF1 --atomic-cutoff 5
python -m devtools.glucose_mobility /data/structures
python -m devtools.gnm_partner_reference
python -m devtools.pdz3_partner_check /data/structures
python -m devtools.signed_sampling_replay /data/187L/elastic.zip
OPENMM_CPU_THREADS=1 python -m devtools.hp35_restart --max-restarts 5
OPENMM_CPU_THREADS=1 python devtools/clustenm_reference.py --lineage
OPENMM_CPU_THREADS=1 python devtools/clustenm_reference.py --lineage --case villin --no-cutoff --max-iterations 2200 --require-convergence --compare-heating
python -m devtools.mbp_remote_projection /data/structures /data/1LLS.pdb /data/3PGF.cif
python -m devtools.representation_controls
python -m devtools.pocket_controls
```

Follow the [sampling setup](../anm_sampling_plan.md#hp35-convergence-and-seed-sensitivity)
for the pinned ProDy environment. The [study guards](../../devtools/tests/test_study_controls.py)
cover identity, missing rays, the paired localization criteria and the
units of the representation comparisons.
