# Which local rotations merit a finite check? · NH-R8, 27 December 2026

**Reviewing 5% of the signed site proposals by change in triangle side
lengths caught 1,403 of 1,405 large angular discrepancies.** Reviewing
the same number by central node displacement caught 1,225. A secondary
rule using changes in the directed sides caught all 1,405. The latter
also required 9,170 reviews below the threshold.

[Cookbook](../../docs/contents/user/cookbook/inspect_triangles.ipynb) ·
[Protocol](2026-12-27-amide-screen-protocol.md) ·
[Frozen decisions](2026-12-27-amide-screen-predictions.json.gz) ·
[Results](2026-12-27-amide-screen.json) ·
[Strata and missed positions](2026-12-27-amide-screen.csv) ·
[Plot script](../../examples/amide_inspection.py) ·
[Replay](README.md#offline-nh-r8-replay) ·
[Ackredit](2026-12-27-amide-screen.bib)

![Length and vector changes detect almost all gaps above threshold, though many reviewed cases fall below it.](2026-12-27-amide-screen.svg)

## What the screen detects

[NH-R7](2026-12-27-amide-modal.md) measured the angle between two
ways of carrying an initial N–H direction with a Cα triplet. One
used a finite rotation, the other its normalized first-order estimate.
A case here is one site in one signed proposal. We labelled a gap of
at least 5° an event for this pilot. Both directions are estimates.
There is no observed N–H target for a sampled structure.

We [froze](2026-12-27-amide-screen-freeze.sha256) the seven rankings
before matching them to the site labels. The original panel, summary
results and 2JUO example were already known. We kept all 110 starting
structures and 633,000 comparisons across the two designs, including
the repeated mode zero. Each starting structure had its own 5% budget
per design, shared across modes, amplitudes, signs and sites. We
split any remaining budget equally among tied cases at the cutoff.

### Why compare lengths and vectors?

For each of the three sides, let v be the initial directed side, L
its length, and v′ and L′ their values after displacement. The **length**
rule takes the largest abs(L′ / L − 1). The **vector** rule takes the
largest ‖v′ − v‖ / L. The second score also responds to a rigid turn.
Both ignore a common translation.

In the synthetic controls a 60° rigid turn preserved all lengths and
the central angle. The vector score was 1 and the gap was 19.11°.
Uniform expansion by 25% gave a length score of 0.25 with zero gap.
A length change is therefore neither necessary nor sufficient for
a large gap. For an isolated mode, reversing its sign leaves the
vector score unchanged while the length change can differ.

## Primary comparison at fixed nodal RMS

The four complete proteins contribute equally to the means below.
Recall is the fraction of events reviewed. The false positive rate
is the fraction of **non-events** reviewed. The illustrative cost charges
one unit per review and 20 per missed event. With no inspection the
mean cost was 158.31 per 1,000 cases. The calculation excludes the
time spent producing the indicators.

| Ranking rule | Mean recall | Mean false positive rate | Cost per 1,000 | Recall at equal modal load |
| --- | ---: | ---: | ---: | ---: |
| Side length change | 99.87% | 4.24% | 50.40 | 100.00% |
| Central node displacement | 87.44% | 4.36% | 73.37 | 90.85% |
| Central angle change | 94.00% | 4.29% | 60.34 | 98.60% |
| Directed side change | 100.00% | 4.24% | 50.00 | 100.00% |
| First or last five positions | 45.42% | 4.77% | 153.74 | 48.31% |
| Peak nodal displacement | 19.89% | 4.91% | 181.83 | 46.92% |
| Global RMS | 17.56% | 4.91% | 182.50 | 46.98% |

The primary paired advantage was **12.43 percentage points** for
side lengths versus the central node. Omitting 2JUO, 2LZJ, 2RQS or
9QUX in turn gave 10.23, 13.39, 13.04 and 13.07 points. The mean
exceeded the chosen 10-point margin. Each complete protein met the
90% recall, 5% false positive ceiling and cost targets for side
lengths. The four known families provide descriptive evidence only.
There is no independent estimate of generalization.

### Counts and misses

The following counts pool sites within each protein. The final two
rows are the shortened constructs, held outside the primary means.

| Protein | Cases | Reviews | Events | Missed by length | Missed by node | Missed by vector |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2JUO · OST | 24,900 | 1,245 | 378 | 2 | 74 | 0 |
| 2LZJ · FCCH | 62,400 | 3,120 | 241 | 0 | 23 | 0 |
| 2RQS · CsPin | 55,200 | 2,760 | 339 | 0 | 36 | 0 |
| 9QUX · EVH1 | 69,000 | 3,450 | 447 | 0 | 47 | 0 |
| 2L6B · NR1C | 60,600 | 3,030 | 313 | 1 | 48 | 0 |
| 5MWW · Sigma 1.1 | 44,400 | 2,220 | 303 | 3 | 30 | 0 |

The length rule caught all 482 negative and 470 positive terminal
events in the primary panel. It missed one of 224 negative and one
of 229 positive internal events. Both were in 2JUO. At position 68,
structure index 1, mode 1 and +1 Å, the gap was 6.74°. At position 69,
structure index 5, mode 0 and −0.50 Å, it was 5.39°. The central
node and vector rules caught both. All four local scores flagged the
known 50.03° example at position 71. Neither global displacement score
nor the terminal flag selected it.

For the two soft FCCH structures the length and vector rules caught
all six events at index 8 and all 24 at index 15. The central node
missed two in each. At equal modal load index 8 had zero events,
so recall there is undefined. At index 15 all six were caught by the
length and vector rules.

## Burden of inspection

The primary panel has 211,500 cases per design. With fixed RMS, the
vector rule found 1,405 events in 10,575 inspections, a yield of 13.29%.
The remaining 86.71% of inspections fell below 5°. This is compatible
with a low false positive rate because events are rare. The yield is
a pooled count ratio, whereas the primary recall averages proteins.

At equal projected force magnitude within each network, the stiffer
modes have smaller RMS. Only 486 of 10,575 vector reviews reached 5°
(4.60%). The length advantage over central displacement fell to 9.15
points. Even perfect detection with 5% inspection cost more than no
inspection on 2LZJ, 2RQS and 9QUX under this illustrative penalty.

## Decision

Keep the two local scores as candidates for prioritizing finite
checks. The secondary vector result on this known panel supplies no
universal guarantee. No public default, ligand weight, S² calibration
or pocket criterion changes. [Next](../integrated_research_plan.md#inspection-of-mixed-modes)
test mixtures and measure the work saved, including the cost of ranking.

The [independent check](../../devtools/amide_screen_check.py) reconstructed
the node, length and vector priorities from eigenvectors and a separate
MolSysMT paired-distance calculation. All three matched every decision.
Ackredit recorded the ANM, two Kabsch references for the synthetic
controls, MolSysMT and six structure entries with their associated
papers. The [original calculation](2026-12-27-amide-modal.bib) retains
credit for the angular labels. See the [manifest](2026-12-27-amide-screen.sha256)
for the complete record.
