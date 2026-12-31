# Full-spectrum mobility on nine ligand complexes

The [protocol](2026-12-31-ligand-panel-protocol.md) in `9a05432` fixes
the inputs and observable before retrieval. This check extends the
[glucokinase comparison](2026-12-31-development-cycle.md#4-ligand-and-higher-order-measurements)
to the entire Table 1 panel of [Kumar and Jernigan](https://doi.org/10.3389/fmolb.2021.733148).
It uses the [development implementation](../../elastnetmt/partner_mobility.py)
at `95c0108`. The code credits the published study through Ackredit as
scientific background for the raw profile. The common-origin and
trace-normalized comparisons are separate diagnostics.

**All nine complexes were evaluable.** Five have at least one increase
in the raw diagonal. None has an increase with the common receptor
origin. All nine have some sites with a larger fraction of total
receptor fluctuations. The latter comparison measures redistribution
by construction. These three outcomes give different answers to the
question of what becomes more mobile when a ligand binds.

## First pass

The [input hashes and measurements](2026-12-31-ligand-panel.json) and
[per-site profiles](2026-12-31-ligand-panel-profiles.json.gz) include
the 1,800-node budget. The second run reproduced the compressed profiles
byte for byte. Maximum absolute deviation from the independent matrix
control was below 1.4 × 10⁻¹³. All seven measured receptor networks were
connected before and after adding the ligand nodes.

| PDB | Cα | Ligand atoms | Raw increases | Centred increases | Increases in share of trace |
| --- | ---: | ---: | ---: | ---: | ---: |
| [3O2M](https://www.rcsb.org/structure/3O2M) | 736 | 62 | 0 | 0 | 435 |
| [4JAF](https://www.rcsb.org/structure/4JAF) | 852 | 88 | 275 | 0 | 668 |
| [2RDE](https://www.rcsb.org/structure/2RDE) | 449 | 92 | 0 | 0 | 270 |
| [1M8P](https://www.rcsb.org/structure/1M8P) | 1,719 | 93 | Deferred | Deferred | Deferred |
| [3ETE](https://www.rcsb.org/structure/3ETE) | 2,976 | 192 | Deferred | Deferred | Deferred |
| [1W96](https://www.rcsb.org/structure/1W96) | 1,627 | 111 | 270 | 0 | 1,241 |
| [3EPS](https://www.rcsb.org/structure/3EPS) | 1,125 | 110 | 0 | 0 | 755 |
| [3H30](https://www.rcsb.org/structure/3H30) | 666 | 60 | 48 | 0 | 505 |
| [2LDB](https://www.rcsb.org/structure/2LDB) | 1,204 | 40 | 0 | 0 | 972 |

Three of seven measured complexes had at least one raw increase. All
three lost the increase when the same receptor mean was removed. In
3O2M, for example, the raw values fell at all 736 positions and the share
of trace rose at 435 positions. Relative redistribution is compatible
with lower absolute mobility at every site.

For any receptor displacement contrast with coefficients summing to
zero, the variance is a quadratic form on the translation-free subspace.
Eliminating a passive connected partner adds a positive semidefinite
stiffness there. Inversion on that subspace can only lower the variance
or preserve it. The displacement of a receptor site relative to the
unweighted receptor mean is one such contrast. A raw diagonal referenced
to the whole complex uses a different set of coefficients after deletion.
Changes in that diagonal alone cannot establish local softening.

## Larger inputs

The first pass deferred 1M8P (1,812 nodes) and 3ETE (3,168). The separate
[larger run](2026-12-31-ligand-panel-deferred.json) used the installed
wheel from `95c0108`, the script at `048e8fc`, a limit of 3,200 nodes and
a 512 MiB dense spectrum estimate per graph. The node sets, threshold,
sign tolerance and independent control are unchanged. The
[per-site profiles](2026-12-31-ligand-panel-deferred-profiles.json.gz)
include all three PPS and six GTP copies respectively.

| PDB | Cα | Ligand atoms | Raw increases | Centred increases | Increases in share of trace |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1M8P | 1,719 | 93 | 1,158 | 0 | 1,466 |
| 3ETE | 2,976 | 192 | 203 | 0 | 2,335 |

The raw calculation recovered some increases in 4JAF, 1M8P, 3ETE,
1W96 and 3H30. For 3O2M, 2RDE, 3EPS and 2LDB every raw change was
negative. The strongest raw gain in 3ETE is only 7.39 × 10⁻⁵ in
normalized units. Its independent numerical error is below 1.7 × 10⁻¹⁴.
The sign test measures existence. It leaves the location, physical scale
and experimental relevance of the change open.

## Reproduction

Place the nine unmodified RCSB PDB files with upper-case identifiers
in one directory. The [script](../../devtools/ligand_mobility_panel.py)
checks each input digest before conversion. Use the separate run for the
larger inputs under a suitable resource budget.

```bash
python -m devtools.ligand_mobility_panel /data/pdb profiles.json.gz > panel.json
python -m devtools.ligand_mobility_panel /data/pdb larger.json.gz --deferred > larger.json
python -m pytest --receptor=llm devtools/tests/test_ligand_mobility_panel.py
```

The compressed JSON retains the four profiles, original atom indices,
group indices, chain and group IDs. `maximum_position` indexes the
ordered receptor axis starting at zero. For a receptor residue with
insertion codes use the input group index to resolve the original group.
The [offline checks](../../devtools/tests/test_ligand_mobility_panel.py)
verify coverage, signs, deletion origins, primary credit and the hash of
the uncompressed data. Before comparing spatial patterns, recover the
authors' assembly choices and the transformations used to draw Figure 3.
