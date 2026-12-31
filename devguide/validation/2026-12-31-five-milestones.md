# Five ElastNetMT milestone checks

The [protocol](2026-12-30-five-milestones-protocol.md) records the declared
criteria for these controls. The candidate is local to this validation.
The [component qualification issue](https://github.com/uibcdf/elastnetmt/issues/19)
tracks delivery for the project.

## Linux source and wheel candidate

The [candidate manifest receipt](2026-12-31-source-candidate.json) identifies
659 files, their sealed archive and the wheel built from the generated
sdist. The base commit is `ef376ef07f1d6bdc6edf22191d323d86a8744622`.
The source archive uses fixed timestamps and normalized file modes.
The private build used cached Versioningit 2.3.0 as declared in the
build requirements. Its metadata carries the fallback version 0.3.1.

On Linux x86-64 and Python 3.14.10, the full source suite passed 952
tests, with two optional skips for Cooler and MembraneMT. The first
source attempt found that the synthetic ionic example's two draws
both retained the contact. The revised example uses the signed
second positive mode. The regression checks the distance threshold
and the evaluated-empty frame for either eigensolver orientation.

The package inventory includes the 16 newly qualified Python files.
The wheel contains one `cp311-abi3` extension and the recorded
runtime files match the isolated installation both before and after
75 selected physical and provider tests. Rebuilding the same sdist
produced a byte-identical wheel. A wheel from the earlier candidate
archive differed in the extension and its RECORD entry.
The environment's independent
`pip check` still reports three missing OpenFF Toolkit dependencies.
The strict Sphinx HTML build executed and rendered all 27 notebooks
with the verified installed wheel and a private documentation overlay.

## PDZ3 edit visibility

The [per-edit data](2026-12-31-pdz3-edit-visibility.json) retain B without
peptide, C with peptide and the relative fluctuation at residues 330–372.
They include the raw edge changes and maximum absolute differences in
the effective operator and pair response. The complete common-backbone
quartet uses 5HF1. Each substitution is evaluated with the other site
both in its reference and alternate state.

| Model on 5HF1 | Gly330→Thr on the two backgrounds | His372→Ala on the two backgrounds |
| --- | --- | --- |
| Counts at 4.5 Å | 6 and 6 changed edges | 5 and 5 changed edges |
| Binary at 4.5 Å | 2 and 2 | 1 and 1 |
| Counts at 5 Å | 8 and 7 | 5 and 5 |
| Binary at 5 Å | 2 and 2 | 0 and 0 |

At 5 Å the binary network gives identical raw weights, effective operators
and relative-fluctuation responses for both 372 contrasts, in B and C.
The count network measures reporter changes of +0.01039 and +0.00913 in B
and +0.00669 and +0.00602 in C, in inverse spring units. Visibility of the
372 edit depends on contact law and preparation. The deposited quartet shows changes under both
laws, with substantially more altered edges and different reporter signs.
It also includes changes of experimental geometry.

5HED retains the 372 comparison on the reference 330 background. At 5 Å
the binary graph there changes one edge. 5HFF retains the 330 comparison
on the alternate 372 background. 5HFC supplied no accepted paired
comparison. Failed placements, screened clashes and missing quartet
members remain explicit. A complete mutation cycle requires all four
prepared identities on the same backbone. A faithful RESPEC/uANM
benchmark still needs the documented reference-model qualification.

Replay each preparation at both cutoffs from the four pinned PDB files.

```bash
python -m devtools.pdz3_edit_visibility /data/pdz3 5HF1 --atomic-cutoff 4.5
python -m devtools.pdz3_edit_visibility /data/pdz3 5HED --atomic-cutoff 5
```

## HP35 optimization at 1 nm

The [matched HP35 record](2026-12-31-hp35-cutoff-restart.json) matches
the earlier system fingerprint and both deposited-fixture-derived proposal
coordinate hashes. It uses the 306 H-bond constraints, 1 nm nonbonded
and GBSA cutoffs, and the same 2,200-observation budget per structure.
Each restart begins at the previous projected coordinates and only
spends the observations left after the first call.

| Proposal index | First / restart observations | Objective RMS before / after restart (kJ/mol/nm) | Energy change on restart (kJ/mol) | Final stop |
| --- | --- | --- | --- | --- |
| 1 | 83 / 13 | 254.07 / 37.35 | −0.00295 | Engine return |
| 5 | 160 / 5 | 267.66 / 15.85 | −0.00302 | Engine return |

Both projected structures remain above the 10 kJ/mol/nm tolerance.
The full reports preserve the constraint errors, energies and geometry
deviations. The same budget and tolerance apply in
`OPENMM_CPU_THREADS=1 python -m devtools.hp35_restart`. This control
checks the minimization stage of the documented sampling comparison.
With `--budget 1` both starts used one observation and triggered no restart.
The [budget receipt](2026-12-31-hp35-budget-1.json) retains both stops.

## Fit of the mapped probes in 3PGF

The [3PGF fit record](2026-12-31-mbp-mapped-fit.json) compares an
unchanged receptor geometry for each of R, RS, RF and RSF. The two ring
centres are available in the deposited parent, the two signed proposals
and the two elastically relaxed structures. Both relaxations converged
in 31 observations. Within each structure, the four views use the same
centre coordinates and MolSysMT van der Waals radii.

The centres on each proposal come from a least-RMSD fit of the reference
on the 63 mapped receptor wall atoms. The transferred centres lie within
0.019 Å of the current ligand ring centres. The distance to the nearest
receptor surface is 2.24–2.56 Å over the
two centres and five structures. It is unchanged on adding Fab to these
views. With maltose present, each centre overlaps a sugar atom by
0.26–0.30 Å before expanding the surface by the probe radius. Both probes
therefore fit locally without sugar and are excluded with sugar.

Two straight rays supply constructive exterior-access witnesses. We
selected the directions from 4,096 sphere directions on the deposited
receptor-plus-Fab structure and froze them before following the four
derived structures. For each selected atom at displacement `d` from
the mapped centre and unit ray direction `u`, the nearest point on the
ray is at parameter `max(0, dot(d, u))`. Subtract the atom radius and
probe radius from that distance. A strictly positive minimum over the
complete atom selection certifies a free path to infinity.

Both frozen rays remain clear across all five structures with and without
Fab. At 1.4 Å their remaining margin lies between 0.838 and 1.018 Å.
The same witnesses therefore work at 1.0 Å. The limiting atoms and
distances along the rays are stored per structure in the fit record.
These witnesses establish that Fab leaves exterior access from both
mapped centres in the tested geometries. Assignment of specific DFND
openings and their wall support remains a separate measurement.

The complete receptor capture has 2,777 atoms. The single-worker
1.0 Å strict query with positive-area dry adjacency was stopped after
342 seconds in its first receptor view. At 1.4 Å the face-adjacency
control reached its 290-second wall limit in the first view. The two
initial runs used the installed Rust companion. A final attempt at 1.4 Å
reserved twelve minutes for the two complete views that differ only by
Fab. It reached that limit in the first receptor capture. Each attempt
retains an unavailable strict profile. TopoMT has the molecular
anchors and timing evidence in the receiving issue. [TopoMT #204](https://git.uibcdf.org/MolI/topomt/issues/204)

The ElastNetMT receiver reproduced the synthetic chamber control with
both Python and Rust DFND. At 1.4 Å the centre is open in the receptor
and enclosed after adding the obstacle. Both backends return the same
three receptor opening atoms and the assembly wall with the obstacle.

```bash
python -m devtools.mbp_paired_access 3PGF.cif --stage relaxed-1 --steric-only
```

## MBP remote reporter and structural projection

The [route and projection record](2026-12-31-mbp-remote-projection.json)
uses the measured tmFRET pair 278–322 and documents independent structure
sources. The Cα anchor distance increases from 30.07 to 33.25 Å.
The published Ru and Fe probe distances increase by about 6.46 and 5.90 Å
in the AlloMT measurements. The Cα control captures the direction of the
change and gives a smaller shift in a different observable.
[Zagotta et al.](https://doi.org/10.1016/j.bpj.2024.01.033)

AlloMT gives the leading GNM-supported routes 111–321–322 in 1OMP
and 111–112–321–322 in 1ANF. The distance-cost control favours a shorter
route through 324 in 1ANF. The pooled ranking recovers residue 322 in
both structures. An exploratory replay forced the other endpoint.
For residue 278 the leading distances-only path has five residues in
both structures. The GNM path has 16 in 1OMP and 14 in 1ANF.
Local configurational work after site stiffening changes from +2.72 to
+1.89 kJ/mol at 278 and from −2.31 to −3.50 kJ/mol at 322.
The routes and local work are model observables. The tmFRET distance
change supplies no intervention-specific validation of a route or a
residue's local work.

On the identity-preserving common receptor axis, 1LLS projects to −0.010
and 3PGF to 0.967 on the scalar domain-centre coordinate calibrated from
1OMP = 0 and 1ANF = 1. 1LLS contains xenon and has no maltose.
3PGF contains maltose and Fab. These are two independently deposited
structural observations under distinct conditions.
[1LLS](https://www.rcsb.org/structure/1LLS) ·
[3PGF](https://www.rcsb.org/structure/3PGF)

The installed LandscapeMT control receives source structures 10 and 21
with analytic weights 3 and 1. It returns populations 0.75 and 0.25
and a relative free energy of `kT ln(3)` for closed versus open. The
two crystal projections are geometry measurements. The record compares
static geometry and mechanics in a calibration family whose experimental
distances were known before this work.

## Apo-only pocket localization

The [sealed apo panel](2026-12-31-pocket-pilot-seal.json) records the
PocketMiner test input digest, selection order and hashes of all three
arm rankings per target. The size restriction of 50–160 residues made
the first pilot tractable. A 30% identity filter with 80% shorter-chain
coverage checked 123 local reference chains and the previously selected
target. Published CATH codes 2.40.128 and 1.10.238 belong to distinct
superfamilies. The local comparison approximates the calibration-family
exclusion. It has limited coverage of historical studies.
[PocketMiner dataset](https://doi.org/10.1038/s41467-023-36699-3)

The [post-seal score](2026-12-31-pocket-pilot-score.json) uses the two
ligand copies listed for each site, mapped together by MolSysMT to the
apo coordinate frame. The steric detector uses local-capacity DFND at
1.4 Å. The signed and mixed designs use four structures each and
0.5 Å Cα RMS displacement. All arms use the same geometry-only ranking
and deduplication. The recorded times cover DFND and ranking.

| Apo | Holo | Static | Signed single modes | Mixed modes |
| --- | --- | --- | --- | --- |
| 1TVQ A | 1TW4 A | Hit, rank 2 | Hit, rank 2 | Hit, rank 2 |
| 2FJY A | 2P70 A | Miss | Miss | Miss |

The search produced no qualifying candidate at any rank for 2FJY A
in the exploratory review. Applying the same detector to the aligned
holo receptors after deleting the ligands also missed both sites.
For 2P70 the top-ranked support reached 3.47 Å from the ligand centroid
with a lining Jaccard of 0.14. For 1TW4 the corresponding estimates were
3.41 Å and 0.24. This post-score diagnostic identifies a limitation of the
detector and lining endpoint even on the deposited bound geometry.
The original two-target result gives one localization
in each arm. The larger family-level comparison, negative controls and
independent opening outcomes are still pending.

Use the downloaded apo and holo inputs checked against their recorded
hashes. Execute prediction before the reference commands when preparing a
new blinded panel.

```bash
python -m devtools.blind_pocket_pilot predict 1TVQ.pdb A > prediction.json
sha256sum prediction.json
python -m devtools.blind_pocket_pilot reference 1TVQ.pdb A 1TW4.pdb A CHD 2 > reference.json
python -m devtools.blind_pocket_pilot score prediction.json "$prediction_sha256" reference.json
python -m devtools.blind_pocket_pilot reference 2FJY.pdb A 2P70.pdb A PRZ 2 --holo-diagnostic
```
