# Cross-family transfer and local controls

Fixed on December 31 before computing the new endpoints. Start from
[the third cycle](2026-12-31-representation.md) at `29b1101`. Existing
3UUO fits, PDZ3 results, 1TCD and 3PGF calibration studies are known.
Keep failures, undefined correlations and missing evidence visible.
The tests below are diagnostics on selected structures. They do not
constitute a random sample of protein families.

## Transfer without target fitting

Train each scale once on 3UUO A and verify all eight coefficients against
the [prior record](2026-12-31-3uuo.json). Keep the same isolated ANMs,
all positive modes, 12 Å uniform springs or 10 Å atomic springs with
4 Å decay length and exponent two. Use only protein heavy atoms and the
one indicated ligand in chain A. Select alternate A when present.
Mark the ligand nodes by one shared expression after extraction.
Use atomic Cα observations and arithmetic group heavy-atom means.
Retain the same ligand occupancy for each training and target pair.
Exclude waters, metals and other groups in every case.

Evaluate [1HCK](https://www.rcsb.org/structure/1HCK) with ATP 400,
[1STP](https://www.rcsb.org/structure/1STP) with BTN 300 and
[3HS4](https://www.rcsb.org/structure/3HS4) with the zinc-linked AZM 701.
The 1STP single-chain model omits its quaternary context. The 3HS4 model
omits zinc and the two surface ligands. This tests a chain representation.
Score predictions on exactly the same receptor sites within each target.
Report transferred RMSE, mean signed error, Pearson correlation and
site wins, losses and ties. First compare ligand retention against
deletion for each observable and law. Compare a second predictor using
inverse weighted degree, with its own through-origin scale trained only
on 3UUO A. Keep each target separate. No new parameter search.

## Interface response

Scale only the crossing springs by 0.5, 1 and 2. Measure the mean
log frequency ratio of the ten lowest positive ranks, relative to
deleting the partner. Check the derivative with respect to log scale
by finite differences on a small weighted network. Retain site
contributions on each side. Analyze 1TCD with chains A and B exchanged,
and 3PGF with both Fab chains as one partner, without and with maltose
retained on the receptor side. Use 12 Å Cα ANMs with explicit sugar
heavy atoms. Report failed spectra without adjusting the cutoff.

## Peptide and access checks

Use the 117 shared PDZ3 Cα sites from 5HEY and 5HF1. Keep each
receptor fixed and edit only peptide residue 7. Test reciprocal Thr/Phe
substitutions and a common Ala truncation on each template. Use public
MolSysMT preparation and the prior 0.04 nm generated-atom screen.
Compare the 330–372 GNM relative fluctuation with uniform 7.8 Å
contacts on the receptor Cα and peptide heavy atoms. Keep an
unchanged backbone-only peptide control, a receptor deletion and
each native peptide. No rotamer tuning.

On 1HCK, score the ATP heavy-atom center and 4.5 Å wall before and
after deletion with the [existing localization thresholds](2026-12-31-representation-protocol.md).
Use a 1.4 Å probe, independently query the shared-face TopoMT path
and test a straight-ray witness. Failure to find a ray leaves the
independent access result unknown unless the center itself is excluded.
Preserve both observations when they disagree. Keep this calibration
apart from the sealed blind pilot.

## Sample provenance

For [ElastNetMT #13](https://git.uibcdf.org/MolI/elastnetmt/issues/13)
track retained draws, parent displacements on specified original atoms,
the limiting mapped bond and new short heavy-atom pairs. Use a bundled
structure and an explicit mode mixture. Test the same witnesses before
and after an optional refinement on the same proposals. Do not apply
a universal accept or reject threshold to molecular systems.
