# How should mixed modes share a finite fit budget? · NH-R9

**28 December 2026.** Ranking the sites of 100 mixtures together
detected all 5,119 angular gaps of at least 5° on the four complete
proteins. Checking 5% of sites separately in each proposal gave
95.04% mean recall and took about half the time. **The gain of 4.96
percentage points fell short of the preset five-point margin.**
Both allocations remain useful controls.

[Cookbook](../../docs/contents/user/cookbook/mode_mixtures.ipynb) ·
[Protocol](2026-12-28-amide-mixtures-protocol.md) ·
[Freeze](2026-12-28-amide-mixtures-freeze.sha256) ·
[Results](2026-12-28-amide-mixtures.json) ·
[All strata](2026-12-28-amide-mixtures.csv) ·
[Timings](2026-12-28-amide-mixtures-clock.csv) ·
[Plot script](../../examples/amide_mixtures.py) ·
[Replay](README.md#offline-nh-r9-replay) ·
[Ackredit](2026-12-28-amide-mixtures.bib)

![Shared checks concentrate at large amplitudes. Splitting the budget equally across proposals uses fewer fit calls and less time.](2026-12-28-amide-mixtures.svg)

## What changed from single modes?

We kept the [NH-R8 rules](2026-12-27-amide-screen-protocol.md#frozen-ranking-rules)
and the six known deposits. We combined the three lowest positive
modes of each 12 Å ANM in pairs and triples. Normalizing the signed
coefficients kept nodal RMS equal across directions. We checked the
vectors from `sample_modes` against the corresponding eigenvector
sums. The single-mode controls reproduced the original rankings,
RMS and peaks. The [frozen priorities](2026-12-28-amide-mixtures-predictions.json.gz)
preceded computation of the [mixed-mode angles](2026-12-28-amide-mixtures-gaps.json.gz).

Each case follows a deposited N–H direction at one site in a signed
proposal. An event is an angle of at least 5° between two estimates
of the new direction. One uses the finite rotation fitted to the Cα
triplet. The other normalizes the linear estimate. For each directed
side vector we divide the norm of its change by its initial length.
The largest of the three ratios sets the priority. No experimental
N–H measurement exists for these proposed structures.

All 110 starting structures resolved, giving 11,000 mixtures and
1,055,000 site comparisons. We retained the 3,300 single-mode controls
and reused their 316,500 [NH-R7 measurements](2026-12-27-amide-modal.md)
separately. The 70 primary structures account for 705,000 mixed cases.
Each allocation reviews 35,250 of them. The shared allocation ranks
within each starting structure. It never transfers checks across
networks. The separate allocation ranks sites within each signed
proposal. Both split the remaining quota uniformly at a tie.

## Paired comparison

Each primary protein has the same weight. Recall is the fraction of
events checked. The false positive rate (FPR) is the fraction of
non-events checked. The counts below are expectations over ties.
The last two rows are shortened constructs outside the primary means.

| Protein | Checks | Events | Shared misses | Separate misses | Shared recall | Separate recall | Shared FPR |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2JUO · OST | 4,150 | 1,408 | 0 | 118.90 | 100% | 91.56% | 3.36% |
| 2LZJ · FCCH | 10,400 | 937 | 0 | 100.30 | 100% | 89.30% | 4.57% |
| 2RQS · CsPin | 9,200 | 1,227 | 0 | 1.60 | 100% | 99.87% | 4.36% |
| 9QUX · EVH1 | 11,500 | 1,547 | 0 | 8.75 | 100% | 99.43% | 4.36% |
| 2L6B · NR1C | 10,100 | 1,161 | 0 | 49.825 | 100% | 95.71% | 4.45% |
| 5MWW · Sigma 1.1 | 7,400 | 1,008 | 0 | 77.40 | 100% | 92.32% | 4.35% |

Omitting 2JUO, 2LZJ, 2RQS and 9QUX in turn gave gains of 3.80,
3.05, 6.57 and 6.43 percentage points. Whether the gain cleared the
margin depended on the protein set. At FCCH structure indices 8 and
15, where one mode is especially soft, sharing recovered all 32 and
78 events. Separate budgets missed an expected 0 and 18.40. Both
allocations used 520 checks at each index.

The shared rule met the coverage, recall, FPR and cost targets in each
primary protein. Separate budgets fell below 90% recall on FCCH.
Charging one unit per check and 20 per miss gave a mean cost per
1,000 cases of 50.00 shared, 59.81 separate, 174.32 without checks
and 1,000 for exhaustive inspection. This illustrative penalty
counts individual checks. It ignores the number of calls.

## Where did the checks go?

Each amplitude had 141,000 primary cases. Separate budgets assigned
7,050 expected checks to each level. The shared rule moved checks to
larger displacements without seeing the angles. We kept each ranking
intact when separating the rows below.

| Nodal RMS | Events | Shared checks | Shared misses | Separate misses |
| --- | ---: | ---: | ---: | ---: |
| 0.05 Å | 0 | 828 | 0 | 0 |
| 0.10 Å | 0 | 2,673 | 0 | 0 |
| 0.25 Å | 221 | 5,695 | 0 | 0 |
| 0.50 Å | 1,301 | 9,389 | 0 | 17.375 |
| 1.00 Å | 3,597 | 16,665 | 0 | 212.175 |

Recall is undefined at the two smallest amplitudes. Pooled over
amplitudes, only **14.52%** of shared checks reached 5°. The other
30,131 checks fell below the threshold. A low FPR is compatible
with low yield when most cases have small gaps. The proteins differ
in size. With equal protein weights, mean yield was 17.43% and mean
FPR was 4.16%.

Sharing caught all 3,047 pair events and 2,072 triple events. Separate
budgets missed an expected 141.575 and 87.975 respectively. The negative
and positive signs accounted for 2,592 and 2,527 events. Separate
budgets missed 121.975 and 107.575. Opposite signs have the same vector
priority and can give different finite rotations.

For the matched single modes, sharing recovered all 1,405 events
in 10,575 reviews as in NH-R8. The separate budgets gave 95.00% mean
recall on those controls. On mixtures, sharing by side length change
missed 13 events, 12 in 2JUO and one in 9QUX. Sharing by central
displacement missed 592. These secondary results are descriptive.

## What did the fits cost?

We timed one pass per policy and starting structure on one CPU thread
(Intel Xeon E5-2630 v4). We rotated the order after a synthetic warm-up.
These are sums over the same 70 primary structures. Each selected
site needs one public MolSysMT fit call across its selected proposals.
The timed draw uses whole checks and a fixed seed. It found 4,886
events under separate budgets, compared with the expectation of
4,889.45. Every selected gap agreed with its exhaustive counterpart
within 10⁻⁶ degrees.

| Workflow | Checks | Fit calls | Events found | Transfer (s) | Linear (s) | Rank (s) | Prepare (s) | Fit (s) | Total (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Linear only | 0 | 0 | 0 | 0.74 | 0.71 | <0.01 | 0 | 0 | 1.47 |
| Per proposal | 35,250 | 614 | 4,886 | 0.81 | 0.75 | 2.06 | 0.36 | 23.43 | 27.52 |
| Shared | 35,250 | 2,115 | 5,119 | 0.74 | 0.71 | 1.58 | 1.16 | 49.11 | 53.62 |
| Exhaustive | 705,000 | 7,050 | 5,119 | 0.73 | 0.72 | <0.01 | 4.15 | 374.92 | 381.94 |

Totals include carrying directions and collecting gaps. They exclude
shared input loading, network solution, proposal generation, initial
probe setup and archiving. Sharing saved 86.0% of the measured time
relative to exhaustive checks. It took longer than separate budgets
on all 70 structures. The number of calls and targets per call varied
together. One pass per structure cannot separate their individual
effects or establish an end-to-end simulation speedup.

## Decision and credit

Keep the current public behavior and ligand weights. The four known
families provide a descriptive test of different displacements.
The measured agreement supplies no evidence for experimental S²,
binding, cavity access or transfer to new families. [Next compare
the cost of grouping sites](../integrated_research_plan.md#cost-of-local-checks)
before considering another rule.

The [Ackredit export](2026-12-28-amide-mixtures.bib) covers the ANM
used for solution and sampling, Kabsch fits, reference sensitivity,
MolSysMT, the six PDB entries and their associated publications.
The allocation and penalty are local design choices. We used no new
NMR labels. The [manifest](2026-12-28-amide-mixtures.sha256) covers
the deterministic evidence and the separately saved
[timing observations](2026-12-28-amide-mixtures-times.json).
