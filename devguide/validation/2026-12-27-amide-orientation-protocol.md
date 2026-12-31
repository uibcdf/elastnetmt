# NH-R4 · Changing the orientation reference, 27 December 2026

Follow the [NH-R3 finding](2026-12-27-amide-free.md#why-fcch-is-sensitive-to-the-softest-mode)
under [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10).
Can a terminal motion make an internally rigid region appear labile
when orientation is measured in whole-protein axes? Can a reference
chosen without experimental site coverage remove that contribution while
retaining a genuine hinge rotation?

The six NH-R3 proteins are known cases. This specification precedes
the new reference calculations. They are diagnostic comparisons.
Reserve CRBP-I, calmodulin and all new evaluation families. Keep the
original measurements, spectra, baseline predictions and scores intact.

## Scientific basis

- [Kabsch, 1976](https://doi.org/10.1107/S0567739476001873) and
  [1978](https://doi.org/10.1107/S0567739478001680) give the least-squares
  alignment and proper rotation used in the finite-displacement check.
  Use MolSysMT for those fits. The infinitesimal calculation below acts
  on elastic modes.
- [Abseher and Nilges, 1998](https://doi.org/10.1006/jmbi.1998.1807)
  showed that the fitted atoms affect Cartesian covariances in proteins.
  This motivates varying only the reference while keeping the mechanical
  problem fixed. Their least-mobile selection differs from both rules here.
- [Musselman et al., 2010](https://doi.org/10.1021/jp905286h)
  referenced trajectories to a domain chosen to match an RNA experiment.
  The principle motivates the hinge control. The protein data here lack
  an equivalent experimental domain anchor.
- [Prompers and Brüschweiler, 2002](https://doi.org/10.1021/ja012750u)
  developed iRED to examine reorientation without requiring prior separation
  of overall and internal motion. [Hamaneh et al., 2011](https://doi.org/10.1016/j.bpj.2011.05.041)
  found little direct coupling in their single-domain MD study. Sensitivity
  to a fit alone cannot establish physical coupling. Neither analysis is
  implemented here.
- [Ming and Brüschweiler, 2006](https://doi.org/10.1529/biophysj.105.071902)
  worked with a potential on bond orientations. We retain the
  [NH-R1 adaptation](2026-12-27-amide-order-protocol.md#from-an-anm-to-a-prediction)
  using Cartesian modes and a local three-Cα derivative. The static
  calculation carries no relaxation times. The
  [Lipari–Szabo framework](https://doi.org/10.1021/ja00381a009)
  motivates the observable. A comparison with NMR S² needs independent
  evidence for any chosen reference.

## Mode transformation

Use equal node weights. For coordinates x and displacement v define
B as an orthonormal basis for the three translations and three
infinitesimal rotations on all Cα nodes. For an anchor set A select all
three Cartesian rows per node. Solve the six-column least-squares problem

    c = argmin ||B[A] c − v[A]||²
    v(relative) = v − B c

Require unique, in-range, non-collinear anchors and full rank. Extend
the fitted rigid field to **all** nodes, including sites outside A.
Use the unchanged local Jacobian Jᵢ and sum
‖Jᵢ vₖ(relative)‖² / λₖ over all positive modes. Subtract the field
before squaring so the cross term is retained. Apply no renormalization
or rediagonalization to the transformed vectors. Keep the absolute
displacement derivative as the control. For internal modes of a free,
uniform-mass network, fitting the whole protein should recover it.

## Synthetic controls before receptor analysis

1. Construct two inversion-related non-coplanar four-node bodies and
   one triplet per body, each with a proxy along x. Use fixed Cartesian
   coordinates in Å. Pure translation must give zero signal. A global
   unit rotation about z must give unit absolute derivative magnitude
   and zero relative signal. Rotating the right body alone must give
   signed y responses (0, 1) in left-body axes, (−1, 0) in right-body
   axes and (−½, ½) in whole-body axes. Require errors below 10⁻¹⁰.
2. Repeat after a proper rotation and translation of the coordinates.
   For translation, rotation, hinge and an internally deforming field,
   compare the analytic derivatives to a central difference of local
   and reference Kabsch rotations at steps ±10⁻⁵. The local fit carries
   the original direction forward, the reference fit brings it back.
   Require maximum component error below 10⁻⁷.
3. Keep a fully connected eight-node centre fixed. Append 4, 8 or 12
   nodes in four-node layers. Connect all terminal nodes to one another
   with unit springs and connect the nearest layer to four central nodes
   with 16 equal springs of strength 1, 0.1 or 0.01. Include the isolated
   centre. Keep the same two central probes. Compare whole and centre
   references on each unchanged operator. Report conditioning, nullity,
   stiffness, angular contributions by mode and total variance. Equal
   eigenvalues admit basis changes, so compare tied contributions as a
   sum. Check the mode sum against a direct covariance contraction.

## Diagnostic transfer

Use all 110 [NH-R3 structures](2026-12-27-amide-free-protocol.md#evaluation-panel)
at 12 and 14 Å and 1UBQ structure zero at each cutoff. Solve each ANM
once. Select anchors without reading the experimental mask, using

- **Whole** · every Cα in the model.
- **Interior** · remove ceil(0.10 N) nodes at each end from the fit only.
- **Packed** · include every node whose Cα contact degree is at least
  the median degree in this structure at this cutoff, including ties.

Retain all nodes, springs, modes and evaluated sites for each rule.
Use the same one-based experimental positions and zero-based source
structure indices as NH-R3. Require six rigid modes and lowest internal
stiffness above 10⁻⁸. Verify whole-reference variances against the
previous calculation to absolute tolerance 10⁻⁸ plus relative tolerance
10⁻⁶, including both soft FCCH structures. Stop on incompatible axes,
missing inputs or failed checks. Retain modal contributions for the two
previously flagged structures (2LZJ indices 8 and 15) and the synthetic
cases. Report the first stiffness block and full sums on all proteins.

Keep the NH-R3 exponential mapping. First use the original ubiquitin
scale for every reference to isolate geometry. Then recalibrate each
reference and cutoff on the same 63 ubiquitin positions using only
the median angular variance. Keep the median order 0.851. Compare with
the original inverse degree and constant. Use mean absolute error (MAE),
signed bias and Spearman ρ within each structure, average over structures
per protein, then weight each of the four complete proteins equally.
Use negative variance to rank the ANM estimates before numerical
rounding of a monotone exponential. Verify agreement with the original
ranks in the whole reference. Record zero predictions due to underflow.
Report mean per-site range, results excluding FCCH and the two shortened
constructs separately. Retain every comparison, with no choice of rule,
cutoff or reweighting from these data. Do not remove soft modes.
Bound each run to one numerical thread, 3 GiB address space and 165 s.
