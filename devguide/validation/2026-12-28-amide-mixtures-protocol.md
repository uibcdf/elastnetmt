# NH-R9 · Which sites should get the finite fits in a mixture of modes?

**28 December 2026** · [Question](../integrated_research_plan.md#inspection-of-mixed-modes)
· [NH-R8](2026-12-27-amide-screen.md)
· [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)

Freeze this design before generating mixtures. This pilot changes the
displacements on a known panel. It cannot assess independent proteins,
experimental S², binding effects or cavity opening. Keep the six
coordinate digests, 110 structures, NH-R5 probes, NH-R7 12 Å networks
and NH-R8 rules. Keep CRBP-I, calmodulin and fresh families reserved.

## Displacements

Use the three positive modes of lowest rank, in the NH-R7 canonical
sign convention. Require the same resolved, untied window. Express
each direction in the basis with unit nodal RMS. Use each pair of
modes with weights (1, ±1), then all three with (1, ±1, ±1), varying
the signs independently. Divide each coefficient row by its Euclidean
norm. Use both overall signs and the NH-R7 RMS grid of 0.05, 0.10,
0.25, 0.50 and 1 Å. This gives 60 two-mode and 40 three-mode proposals
per structure. Include the 30 corresponding single-mode proposals
as a separate control. Use `sample_modes` with explicit coefficients
and node-only output. Check the resulting MolSysMT vectors against
the weighted eigenvectors and the requested RMS within 10⁻⁸ Å.

Check the single-mode RMS, peaks, eigenvalues and batch decisions
against the sealed NH-R8 record. Use the original NH-R7 fixed RMS
gaps for the single-mode control. Freeze all new decisions, source
hashes and proposal identities before computing mixture gaps. Verify
the same displacements on replay. Reject changed ordering. Retain
the two soft FCCH structures and both shortened constructs. Stop the
pooled analysis on unresolved observations and report their source.

## Paired decision

Keep the seven [NH-R8 indicators](2026-12-27-amide-screen-protocol.md#frozen-ranking-rules)
and eight-decimal priorities. The event remains a gap of at least 5°
between a finite fit and the normalized first derivative. Review 5% of
site opportunities under each of two allocations.

- **Batch** ranks all 100 signed proposals together within one starting
  structure. Rank the 30 single-mode controls in their own batch.
- **Per proposal** ranks the sites within each signed proposal.

Use the exact expected review fraction at tied boundaries under both
allocations. A constant score gives every tied case the same probability.
Charge one unit per review and 20 per missed event. Include the costs
of inspecting every site and inspecting none. Report recall, yield
(events per inspection), inspections, misses, false positive rate and
cost per 1,000 opportunities. Leave rates with no denominator undefined.

The primary contrast is **batch minus per-proposal recall for the
directed side change** on all mixtures. Use within-protein counts
and average the four complete proteins equally. The practical margin
is 5 percentage points. Require complete coverage, at least 90% recall,
at most 5% false positive rate and lower cost than no review in each
complete protein as pilot targets. Omit each protein in turn, report
both mixture sizes, the sign and amplitude strata, single modes and
the two shortened constructs separately. Keep all other comparisons
descriptive. With only four known complete families there is no
bootstrap or decision to promote a public default.

## Timed replay

Time four workflows on each starting structure's 100 mixtures. Include
the linear estimate in all four. Compare no finite checks, all finite
checks, batch selection by directed side change and per-proposal
selection by that same indicator. Use the same site grouping for the
finite fits. Each site with any selected proposals incurs one public
MolSysMT fit over its selected targets. Never charge a fraction of an
actual call. Check that selected results agree with the all-site run
within 10⁻⁶ degrees.

For timing only, realize the fractional review budget as exactly
5 × number of sites per starting structure. Sample tied cases uniformly
without replacement. For per-proposal reviews distribute the remaining
whole checks after taking the floor of each quota uniformly across
proposals without replacement. Use NumPy's default generator seeded
by 928, the deposit number in NH-R3 order, the structure index and
allocation index. The statistical comparison always uses expected
counts. Preserve full gaps for classification within 10⁻⁶ degrees.
Never round an event across the threshold.

Use a synthetic warm-up before measuring. Rotate workflow order by
starting structure and deposit. Use one timed pass per workflow per
structure on one CPU thread, with a monotonic clock. Report wall
seconds for reading displacement vectors, linear estimates, ranking
including local vectors and selection, building triplet structures,
calling the fit provider and the whole check. Include the work of
carrying the probe and collecting gaps in total time. Exclude shared
CIF loading, network solution, proposal generation, initial probe
preparation, archival checks and serialization. Report paired totals
and actual numbers of fits. These measurements apply to this local
implementation and machine load. They do not estimate total simulation
speed. Preserve the timing samples separately from deterministic
evidence. Limit each serial job to 3 GiB address space and 165 seconds
wall time. Record fit and ANM credits through Ackredit.
