# Free-protein amide order · NH-R3 protocol, 27 December 2026

Can the **unchanged** angular ANM predict absolute amide S² and rank
sites on new free proteins better than packing alone? This pilot follows
[NH-R2](2026-12-27-amide-repeatability.md#implications-for-the-next-experiment)
under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
It tests the free-state premise of the
[partner study](../binding_partner_effects_plan.md#experimental-test-of-ligand-models).
There is no binding contrast in this experiment.

## Separation of inputs

This is a local prospective analysis of existing public data. The
selection used deposit metadata, N counts, sequence and numbering,
temperature, pH, available coordinate files and a structure-only
stability check. The experimental order columns have not been inspected.
Keep the source files separate from the prediction directory. Freeze this
protocol, the [input metadata and digests](../../devtools/amide_free_inputs.json),
the prediction and scoring rules, and the numerical predictions with
SHA-256 before reading any evaluation values. This is an internal record
without an external timestamp or blinding service.

Use only the archived [ubiquitin calibration](2026-12-27-amide-order-predictions.json)
from NH-R1 (1UBQ and BMRB 6470, 63 measured eligible amides, median
0.851). Recompute its two normalizers from that file. No new fit, donor,
parameter selection, family rescaling or site imputation. The FKBP12, HBP
and lysozyme observations informed the question and are excluded from
scoring. Leave CRBP-I and calmodulin reserved.

## Evaluation panel

Select isolated, single-chain solution NMR deposits with a linked
backbone order list, matching constructs and reported sample conditions
within 0.2 K and 0.05 pH units. Use chain A and the entire modelled
segment. The first four proteins have complete sequence matches. The
last two test terminal omissions separately. Columns give inclusive
structure group IDs, one-based BMRB sequence positions, number of
structures, and **BMRB** temperature and pH.

| Protein | Coordinates | BMRB | Group IDs → positions | Structures | K | pH |
| --- | --- | --- | --- | ---: | ---: | ---: |
| GABPα OST | [2JUO](https://www.rcsb.org/structure/2JUO) | [15451](https://bmrb.io/data_library/summary/index.php?bmrbId=15451) | 34–122 → 1–89 | 10 | 298 | 7.0 |
| E1 FCCH | [2LZJ](https://www.rcsb.org/structure/2LZJ) | [18758](https://bmrb.io/data_library/summary/index.php?bmrbId=18758) | 201–312 → 1–112 | 20 | 298 | 6.5 |
| CsPin | [2RQS](https://www.rcsb.org/structure/2RQS) | [11080](https://bmrb.io/data_library/summary/index.php?bmrbId=11080) | 1–97 → 1–97 | 20 | 289 | 7.5 |
| Homer1 EVH1 | [9QUX](https://www.rcsb.org/structure/9QUX) | [34990](https://bmrb.io/data_library/summary/index.php?bmrbId=34990) | 1–121 → 1–121 | 20 | 298 | 7.36 |
| NR1C, sensitivity | [2L6B](https://www.rcsb.org/structure/2L6B) | [17306](https://bmrb.io/data_library/summary/index.php?bmrbId=17306) | 4–109 → 4–109 of 115 | 20 | 298 | 6.5 |
| Sigma 1.1, sensitivity | [5MWW](https://www.rcsb.org/structure/5MWW) | [27011](https://bmrb.io/data_library/summary/index.php?bmrbId=27011) | 1–76 → 1–76 of 79 | 20 | 298.2 | 6.6 |

Use BMRB entity 1, list 1 and atom N (¹⁵N). Use sample condition list 2
for FCCH and 1 elsewhere. 2JUO specifies 298.1 K. The 5MWW coordinate
deposit cites BMRB 34089. The relaxation entry 27011 links 5MWW, with
the same publication and three additional terminal histidines in its
sequence. Keep it in the sensitivity panel. The structure and NMR
measurements often come from the same study. Residual dependence on
structure determination is possible.

This is a selected panel. [2JWT](https://www.rcsb.org/structure/2JWT)
was measured at 278 K while the [15536](https://bmrb.io/data_library/summary/index.php?bmrbId=15536)
order list specifies 298 K. Its crystal alternative 1ENH is incomplete.
1Z7L lacks the matched FCCH sequence on chain A. No matched independent
second deposits are used. Assess sensitivity **within** each solution
ensemble. Deposited structures share restraints and observations. They
are neither independent experiments nor population-weighted samples.

## Predictions

Use all deposited structures in source order, each with its own ANM.
Use [MolSysMT preparation](../molecular_reuse_audit.md#migration-and-reproducibility)
and the [NH-R1 Jacobian and exponential mapping](2026-12-27-amide-order-protocol.md#from-an-anm-to-a-prediction).
Require matching contiguous sequence, a C–N distance at most 2 Å,
finite local derivatives and exactly six rigid modes. Use all Cα nodes,
uniform springs, no PBC, a 12 Å cutoff and a complete spectrum.
Repeat at 14 Å as sensitivity. Retain every structure and every site
common to all methods. A changed axis or an invalid solve stops the
experiment. Bound a measurement to one CPU thread, 3 GiB of address
space and 165 seconds. Record partial runs separately.

For each cutoff use m = 0.851. Predict m raised to the ratio of the
site mobility to its ubiquitin median. Mobility is either the angular
variance (ANM) or the reciprocal of the Cα degree (packing). Include
the constant m. To test the effect of dispersion, also move each varying
estimate halfway toward m. These two fixed transformations preserve
order. They cannot rescue a rank failure. The half step is a diagnostic
motivated by the NH-R2 interquartile ranges, with no fitted coefficient.

## Scoring and decisions

1. Reconcile the six original NMR-STAR loops with the BMRB relational
   export. Match identity by entry, list, entity, sequence index, residue
   name and atom. Reject duplicate or incompatible records. Use S² as
   deposited. Omit termini and prolines, absent values and nonfinite
   or out-of-range estimates outside [0, 1]. Retain fit errors separately.
   Use the same mask in all structures, methods and cutoffs.
2. Require at least 30 valid sites and 60% of eligible sites in each
   primary protein for a combined result. Missing coverage or undefined
   correlation makes that combined endpoint unavailable. Retain all
   available individual scores. Report exclusions and counts by protein.
3. At 12 Å compare ANM against inverse degree on two separate endpoints.
   For absolute error use **MAE(packing) − MAE(ANM)** with margin 0.010
   S². For site ordering use **Spearman ρ(ANM) − ρ(packing)** with
   margin 0.05. Give equal ranks their mean rank. A constant has undefined
   correlation. Positive gains favour ANM. The margins are practical
   pilot choices. Also require ANM to beat the constant for absolute error.
4. Compute metrics within each structure first, average them within
   protein, then give each of the four primary families weight ¼.
   Report individual results, ranges across structures and means omitting
   one family at a time. Flag an endpoint for follow-up only if the full
   mean and each omission reach its margin and, for MAE, also beat the
   constant. With four families, give descriptive results only. There is
   no powered inference, bootstrap claim or negative-class endpoint.
5. Report bias (prediction minus measurement), interquartile ranges,
   the half-step controls, and mean absolute variation across structures
   per site (maximum minus minimum). Score the mean prediction per site
   separately. Repeat the primary metrics after dropping the first and
   last five modelled positions to check terminal effects. These and the
   14 Å and shortened-construct checks cannot replace a primary outcome.
   Reserve new families for any revised model and new pairs for ΔS².
