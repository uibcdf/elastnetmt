# Mobility, mediator and sampling controls

Recorded before the new measurements on 31 December 2026. Existing pilot
outcomes, preparation failures, the paired TopoMT result and the first
HP35 comparison are known. These are follow-up checks with fixed
comparisons, not a blinded discovery cohort.

## Common receptor and matched controls

Use chain A Cα atoms 1–370 of 1OMP and 1ANF, the deposited 1ANF sugar
contact wall from the [geometry study](2026-12-26-mbp-geometry.md) and the
previously selected MBP reporter positions 278 and 322. Match all other
non-wall, non-reporter receptor positions within 2 Å of the reporter's
minimum Cα distance to the wall and one incident edge of its degree.
Measure eligibility on each receptor alone at 8 Å (GNM) and 12 Å (ANM)
separately. Retain the intersection by residue identity across structures
within each model. Report empty pools. No replacement by a nearest neighbor.

For 1ANF only, add the 23 sugar atoms with mobile degrees of freedom.
Use the full positive spectrum and compare raw, receptor-centered and
rigid-motion-projected changes. Record controls individually and count
changes above 1e-10 in normalized units. Avoid pooling model units or
interpreting ranks as independent tests.

## PDZ3

Replay all four triads, seven deposits and five transitions in the
[quartet record](2026-12-31-pdz3-quartets.json). Check every mediator
against the relative-fluctuation formula and site 332 against a direct
minor. Retain the two endpoint axes and signed second-minus-first
differences. Keep the anchor fixed.

For [edit visibility](2026-12-31-pdz3-edit-visibility.json), stratify by
directed edit, binary or count weights and 4.5 or 5 Å heavy-atom cutoff.
Compare the reporter change on each available single-backbone preparation
against the matching deposited contrast. Keep partial pairs. Preserve
missing preparations separately from resolved zeros (absolute tolerance
1e-8). No imputation of rotamers or pooling across backgrounds.

## Pocket detection

Reconcile the four paired 3PGF records at TopoMT revision 70365b15
against the [mapped fit](2026-12-31-mbp-mapped-fit.json). Require the same
structure, view, probe, atom identities and both individual ring probes.
Count a shared component once per view and probe. Keep opening locations
distinct from query points. Leave ray access and sampling unresolved.

Use the existing seeded three-ring chamber as a geometric positive at the
origin (cap radii 2.65 and 4.4 Å), plus the displaced decoy. For negatives
remove the target chamber, or occupy its center with an additional sphere.
Use 1.88 Å radii and the same blind detector, volume ordering, deduplication
and scoring as the frozen pilots. Require centroid distance at most 5 Å
and lining Jaccard at least 0.30 on one of the top three candidates.
Use one synthetic key per wall atom and the known 24 target wall keys.
Keep failures and false localizations. Do not use these geometries for
biological sensitivity or specificity estimates.

## HP35

Use the first identical all-pairs proposal, the pinned ProDy revision
and a 2200-iteration minimization budget. Replay root seed 11 and add 12
and 13. Compare the actual ProDy heating loop and four production steps
to the thermal-start branch on the same minimized coordinates, system,
integrator seed and time step. Keep heating length, energies and unaligned
nodal RMS difference per seed. Check convergence before accepting an
endpoint. This tests initialization sensitivity at a single starting
structure. Keep the separate 1 nm convergence problem open.
