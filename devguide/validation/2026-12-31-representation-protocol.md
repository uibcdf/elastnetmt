# Representation and initialization controls

Frozen before the measurements in the third cycle on December 31, 2026.
The baseline is [the mobility follow-up](2026-12-31-mobility-followup.md)
at `a28cae5`. This is a paired diagnostic design. Keep failures and
disagreements. Do not select cutoffs or sites using the outcomes.

## Crystal B factors and frequencies

Use [3UUO](https://www.rcsb.org/structure/3UUO) chains A and B separately.
Use the protein heavy atoms and either retain all heavy 0CV atoms as
nodes or omit the ligand. Exclude solvent, ions and other hetero groups.
Build isolated ANMs on Cα nodes with a uniform 12 Å cutoff or the existing
atomic-distance law with a 10 Å atomic cutoff and 4 Å decay length.
Compare receptor site traces from all positive modes against either Cα
B factors or arithmetic heavy-atom means within the represented residues.
Fit one scale through the origin on A for each law, occupancy and observable.
Apply it unchanged to B. Report site counts, Pearson correlation and RMSE
in Å², alongside the within-copy fits. Both copies share a crystal.

Compare the first ten positive frequencies by rank, reporting natural
log ratios for retention versus deletion, normalized squared subspace
overlap on shared coordinates and summed curvature in each of the three
spring classes. Verify closure against the eigenvalue sum and against
independent block quadratic forms on a small network. Equal node masses,
no physical frequency calibration. See the
[method inventory](../binding_partner_effects_plan.md) for the remaining
conditions on named implementations.

## Site localization and free volume

Use [181L](https://www.rcsb.org/structure/181L) and
[1L83](https://www.rcsb.org/structure/1L83) separately. Keep protein
coordinates frozen for paired benzene deletion and retention. Use the
blind pilot ranking and the same top-three, 5 Å center and 0.30 protein
wall Jaccard rule on a single candidate. Define the reference at the
benzene centroid with protein contacts within 4.5 Å of any benzene
heavy atom. Evaluate the free radius there independently with a 1.4 Å
probe. Retention controls center occlusion. It does not establish the
absence of a site or a solvent path. These related structures are a
control pair within one family. Do not add them to the sealed blind panel.

## Preparation and time

Repeat the PDZ3 330 × 372 edit panel on 5HEY with its native peptide
and compare with the 5HF1 preparation. Check receptor-only results
separately from peptide-dependent effects. Use binary and count
contacts at 4.5 and 5 Å. Keep the deposited peptide identity explicit.

On HP35 use the previous NoCutoff protocol and seeds 11, 12 and 13.
Preserve the four-step direct endpoint, then continue its live context
without resetting velocities for as many additional steps as ProDy
spent heating. Compare energies and Cartesian Cα RMS differences at
equal total step counts. Retain the original endpoints and require
agreement with their archived controls. Do not infer equilibrium.
