# Local rotations on ANM proposals · NH-R7, 27 December 2026

**At 0.25 Å nodal RMS, the two angular estimates differed by 0.064°
on average and by 50.03° at one internal site.** A small global displacement
can hide a large local change. Inspect the actual proposal at the site
of interest before using its linearized rotation.

[Cookbook](../../docs/contents/user/cookbook/modal_amplitudes.ipynb) ·
[Protocol](2026-12-27-amide-modal-protocol.md) ·
[Site records](2026-12-27-amide-modal.json.gz) ·
[Table](2026-12-27-amide-modal.csv) ·
[Plot script](../../examples/amide_modal_gaps.py) ·
[Replay](README.md#offline-nh-r7-replay) ·
[Ackredit bibliography](2026-12-27-amide-modal.bib)

![Gap between estimates at fixed nodal RMS and equal projected force magnitude. Individual sites can differ by orders of magnitude from the mean.](2026-12-27-amide-modal.svg)

## What we measured

[NH-R6](2026-12-27-amide-linear.md) shortened the displacements between
deposited structures. Here ElastNetMT generated the displacements. We
started each network with its own deposited Cα coordinates and explicit
modelled N–H directions. For every site and proposal we carried the
initial direction with a finite fit of the three neighbouring Cα nodes
and separately with the normalized first derivative of that rotation.
Their directed angular difference is the **gap**. Both are estimates.
The generated Cα structures have no independently measured N–H target.

We used the isolated 12 Å ANM and the first three positive modes of
each of the 110 networks. No spectrum was unresolved and no selected
mode was tied. Both signs, five amplitudes and two designs
gave 6,600 signed proposals, counting the common mode zero in each
design. The 633,000 site comparisons are repeated measurements of
geometry. Each protein contributed equally to the primary means after
averaging over signs, sites, modes and starting structures. We kept
the two shortened constructs separate.

## Fixed RMS

These results use the four complete proteins. The terminal group covers
eligible sites in the first and last five modelled positions. The peak
column gives the largest Cα displacement across **all** proposals at
each level. The last column is the largest individual angular gap.
Those maxima can occur in different structures.

| RMS (Å) | Largest peak (Å) | Mean gap (°) | Terminal (°) | Internal (°) | Largest gap (°) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.05 | 0.537 | 0.0029 | 0.0176 | 0.0017 | 0.74 |
| 0.10 | 1.074 | 0.0113 | 0.0687 | 0.0068 | 3.69 |
| 0.25 | 2.686 | 0.0642 | 0.3830 | 0.0387 | 50.03 |
| 0.50 | 5.372 | 0.2007 | 1.2431 | 0.1167 | 107.69 |
| 1.00 | 10.745 | 0.5234 | 3.2670 | 0.3014 | 108.71 |

At 1 Å RMS the primary mean gaps for modes 0, 1 and 2 were 0.406°,
0.493° and 0.671°. A mode index gives a rank within the starting
network. It does not identify a homologous motion across structures.

| Protein | Structures | Sites per structure | Mean gap at 1 Å (°) | Terminal (°) | Internal (°) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2JUO · OST | 10 | 83 | 0.943 | 1.639 | 0.869 |
| 2LZJ · FCCH | 20 | 104 | 0.333 | 2.584 | 0.146 |
| 2RQS · CsPin | 20 | 92 | 0.364 | 3.762 | 0.084 |
| 9QUX · EVH1 | 20 | 115 | 0.453 | 5.083 | 0.107 |
| 2L6B · NR1C, shortened | 20 | 101 | 0.390 | 3.981 | 0.082 |
| 5MWW · Sigma 1.1, shortened | 20 | 74 | 0.545 | 3.446 | 0.194 |

## Inspecting the 2JUO outlier

After seeing the primary results, we [retraced](../../devtools/amide_modal_site.py)
mode 2 in structure index 9 with `traverse_modes` at 0.05 Å intervals.
For sequence position 71 the ten gaps from this second sampling route
matched the corresponding `sample_modes` values within 10⁻⁶ degrees.
The starting Cα angle at the middle node was 137.69°.

| Signed coefficient (Å) | Cα angle (°) | Gap (°) |
| ---: | ---: | ---: |
| −0.25 | 103.92 | 7.84 |
| +0.25 | 166.08 | 50.03 |
| −0.50 | 78.10 | 19.29 |
| +0.50 | 143.11 | 107.69 |

At +0.25 Å the triangle was closer to a straight line. The ratio of
the second to first singular values of the centred triplet fell from
0.223 to 0.070. The two directions still span a plane. At +0.50 Å
the ratio rose to 0.190 while the gap grew further. Checking only
the final triangle's proximity to collinearity could miss a large
change along the path. The two signs give the same nodal RMS and peak
but different local geometry. This [post hoc inspection](2026-12-27-amide-modal-site.csv)
explores one case. The two sampling routes share the same eigensolver
and angular estimator.

## Equal projected load within a network

The second design scales the RMS of mode k by λ₀ / λₖ. Only mode
zero is guaranteed the nominal RMS. The force magnitude is shared
across directions in one network and calibrated separately for each
starting structure. Smaller displacements in the stiffer modes account
for the change in the comparison. The probe approximation is identical.

| Mode zero RMS (Å) | Mean RMS (Å) | Mean gap (°) | Terminal (°) | Internal (°) | Largest gap (°) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.05 | 0.027 | 0.0009 | 0.0046 | 0.0006 | 0.50 |
| 0.10 | 0.054 | 0.0035 | 0.0184 | 0.0023 | 1.89 |
| 0.25 | 0.135 | 0.0209 | 0.1079 | 0.0139 | 9.02 |
| 0.50 | 0.270 | 0.0733 | 0.3771 | 0.0490 | 23.27 |
| 1.00 | 0.540 | 0.2226 | 1.1558 | 0.1472 | 59.82 |

The two [soft FCCH structures](2026-12-27-amide-orientation.md)
remain in every primary result. At a mode zero RMS of 1 Å, the
loads gave the following displacements. Peak and gap refer to mode
zero and are shared by both designs. Structure indices start at zero.

| 2LZJ index | λ₀ | Mode 1 RMS (Å) | Mode 2 RMS (Å) | Mode 0 peak (Å) | Mode 0 mean gap (°) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 3.344 × 10⁻⁷ | 0.00580 | 0.00042 | 6.025 | 0.278 |
| 15 | 3.755 × 10⁻⁷ | 0.00173 | 0.00077 | 3.805 | 0.444 |

## Decision

Keep the derivative for infinitesimal predictions. For a finite proposal,
record the achieved RMS and peak, and compare against the finite fit at
important sites. The amplitudes here are geometric controls. Large
excursions have undergone no physical refinement. These results give
neither a universal safe RMS nor an estimate of experimental S² error.

[Next test](../integrated_research_plan.md#local-checks-on-sampled-structures)
whether local geometry can flag the largest discrepancies at a fixed
inspection budget. Keep partner weights and reserved families unchanged.

Ackredit captured the ANM method at the solve and sampling steps, the
two Kabsch references, background on reference sensitivity, six PDB
entries and their associated publications, and MolSysMT. The
[manifest](2026-12-27-amide-modal.sha256) covers the study and links to
the previous evidence.
