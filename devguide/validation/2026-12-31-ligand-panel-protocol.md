# Ligand fluctuation panel protocol

Set on 31 December 2026 after the [1V4S and 1TCD controls](2026-12-31-development-cycle.md#4-ligand-and-higher-order-measurements)
and before retrieving the nine panel structures. The question is whether
the simple, full-spectrum deletion calculation produces **any** increase
in raw receptor mobility for each complex. The second question is how
many of those increases remain when both graphs use the same unweighted
receptor mean. This is an exploratory literature check with known claims.

## Inputs and primary calculation

Use the complete set of PDB identifiers and compound codes in Table 1 of
[Kumar and Jernigan](https://doi.org/10.3389/fmolb.2021.733148). Include
all copies of each indicated compound.

| Input | Compound codes |
| --- | --- |
| 3O2M | 46A |
| 4JAF | NAI |
| 2RDE | C2E |
| 1M8P | PPS |
| 3ETE | GTP |
| 1W96 | S1A |
| 3EPS | ATP, AMP, MG |
| 3H30 | RFZ |
| 2LDB | FBP |

Use the deposited asymmetric unit, first structure, no crystal neighbours,
no periodic wrapping and no coordinate completion. Use the RCSB PDB
format and preserve the input SHA-256. Resolve alternate A where present
and retain the MolSysMT default elsewhere. Record the choice. Use one Cα
per amino acid, all chains and all heavy atoms of the named compounds.
Exclude other atoms, including water and unlisted cofactors. Treat 3EPS
as one joint deletion. Keep the receptor coordinates unchanged.
The article does not settle every assembly or preparation choice.

Use the GNM with uniform unit springs, an inclusive 7.5 Å cutoff and
all positive modes. For a connected graph let C be the Laplacian
pseudoinverse, R its receptor block, and H the projector that removes
the unweighted receptor mean. Compute differences between complex and
deletion for diag(R) and diag(H R H). Use absolute tolerance 10⁻¹⁰ in
normalized model units for the sign. Report positive, negative and
within-tolerance counts, extrema and the site of the maximum. Preserve
the input axes and per-site profiles. The per-complex endpoint is the
presence of at least one positive change. Report the individual complexes
and coverage over all nine. Do not pool residues as independent replicates.

## Controls and limits

Build a separate distance matrix through MolSysMT and compare both
profiles against the inverse of L + J minus J, where J has every entry
1/N for a graph of size N. Require one connected component in both
graphs and agreement within 10⁻¹⁰. A positive centred change beyond
tolerance is a failed numerical control for an unchanged receptor with
passive added springs. Keep missing compounds, disconnected graphs,
ambiguous positions and unavailable inputs visible. Defer inputs above
1,800 nodes to a separate resource budget. Preserve the complete panel
if any case is ineligible.

As a secondary diagnostic report the fraction of the receptor trace
per site in each graph. Its differences sum to zero by construction.
Keep this separate from the raw result regardless of agreement with
the article. No fitted cutoffs, mode windows, alternative structures,
distance thresholds for a remote site or retuned ligand lists enter the
primary comparison. The existence of a positive difference alone cannot
establish spatial localization, a mechanism or population changes.
