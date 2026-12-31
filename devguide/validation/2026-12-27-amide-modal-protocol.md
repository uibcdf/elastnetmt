# NH-R7 · When does a mode move a local probe too far for the derivative?

**27 December 2026** · [Question](../integrated_research_plan.md#mode-amplitudes-and-local-rotations)
· [NH-R6](2026-12-27-amide-linear.md)
· [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)

Freeze this design before measuring any modal gaps. The outcome is
the angle between two ways of transporting the same directed probe.
There is no independently observed N–H direction at a proposed structure.
Keep the calculation separate from S², site selection by NMR coverage,
binding contrasts, ligand weights and calibration. Use no new families,
CRBP-I or calmodulin.

## Starting structures and mode window

Use all 110 structures from the six [NH-R3 deposits](../../devtools/amide_free_inputs.json).
Check the coordinate digests, NH-R3 Cα indices and [NH-R5 pairs](2026-12-27-amide-direction.md).
Use the explicit modelled N→H direction in **each starting structure**.
Use public MolSysMT operations for molecular data, vectors and fits.

For each structure solve the isolated, unit-spring 12 Å Cα
[ANM](https://doi.org/10.1016/S0006-3495(01)76033-X) with ElastNetMT.
Use the whole-network axes. Check orthogonality to translation and
rotation before sampling. Keep these axes throughout, given the
[reference sensitivity](2026-12-27-amide-orientation.md) in NH-R4.
Check for six null modes at 10⁻⁸ and match the lowest positive
eigenvalue to NH-R4. Select the first three positive modes, zero-based.
Extend through adjacent ties at absolute tolerance 10⁻¹⁰ and relative
tolerance 10⁻⁸. Retain all members and label tied blocks as basis
dependent. Flag unresolved spectra or invalid fits with deposit and
structure index. Stop the pooled comparison on any incomplete structure.
Use the sign for which the largest absolute Cartesian component is
positive as the positive branch. Include both signs in all summaries.

## Two amplitude conventions

At A = 0.05, 0.10, 0.25, 0.50 and 1.00 Å, use explicit coefficients
with `elastnetmt.sample_modes` on the modelled nodes only. Sample
each mode separately. For a Euclidean unit eigenvector vₖ on N nodes
the displacement is ±√N aₖ vₖ. Use two designs.

1. **Fixed RMS**, the primary design. Set aₖ = A.
2. **Equal modal load within one network**. Set aₖ = A λ₀ / λₖ.
   This makes the magnitude of the projected static force √N A λ₀
   in the model's stiffness convention for each selected mode.
   The softest mode anchors the scale and is identical in both designs.
   Force directions change with the mode and magnitudes change with
   the structure. This is a sensitivity analysis. It cannot replace
   the [common Cartesian force experiment](../anm_sampling_plan.md#matched-motion-and-matched-load)
   or represent thermal sampling.

Measure actual Cα displacements from the generated structures. Verify
the directions and lengths against the solved eigenvectors and requested
coefficients to 10⁻⁸ Å. Record RMS over nodes, largest node displacement
and angular gaps for every branch. Retain large excursions. There is
no relaxation, peak clipping, fitting of a new reference, interpolation
to hydrogen atoms or assumption of physical accessibility.

## Readout and checks

Run the [NH-R6 controls](2026-12-27-amide-linear-protocol.md#synthetic-checks-first)
before the comparisons. Reuse its normalized first derivative and finite
three-Cα fit, including its checks on the starting triangle. For each
proposed structure, independently fit the three moved nodes to the
starting nodes with equal weights and carry the probe forward. Use the
directed angle between predictions in degrees. Check that the common
mode zero agrees between designs within 10⁻⁶ degrees.

Report the mean over signs and sites, then modes within a structure,
structures within a protein and finally equally over 2JUO, 2LZJ,
2RQS and 9QUX. Report 2L6B and 5MWW separately. Split the first and
last five modelled positions from the internal sites. Retain per-mode
results and the largest individual angular gap at each level. Inspect
2LZJ structure indices 8 and 15 separately without removing them from
the primary result. Modes are ranked within a structure. The two signs,
sites, modes and deposited structures are repeated diagnostics, with no
independent sample size or hypothesis test implied.

Use one bounded serial job per deposit with one numerical thread,
3 GiB address space and 165 s wall time. Save the attribution through
Ackredit and retain site-level evidence with explicit units and axes.
