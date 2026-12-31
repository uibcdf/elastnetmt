# NH-R5 · Does the local rotation follow the amide direction?

**27 December 2026** · [Research question](../integrated_research_plan.md#local-direction-control)
· [Previous controls](2026-12-27-amide-orientation.md)
· [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)

In NH-R4 we verified the derivative of a three-Cα fit. Here we test
the geometric assumption behind carrying a direction with that fit.
Fix this comparison after inspecting the hydrogen inventory and the
MolSysMT interfaces and before comparing angular errors. Use the six
previously seen coordinate deposits. Reserve new families, CRBP-I and
calmodulin. Use no S² observations, masks, fitted scales or elastic modes.

## Inputs and pair rule

Use the [NH-R3 inputs](../../devtools/amide_free_inputs.json) and the
eligible positions from its [frozen predictions](2026-12-27-amide-free-predictions.json).
Match the file digests, sequences and full Cα axis. Reject alternate sites,
changed numbering, a broken peptide junction using the previous 2 Å
C–N screen, or a degenerate triplet. Use the internal, non-proline sites
with two neighbours. Require one explicit H named H and one backbone N
in the same residue. Reject missing or duplicated atoms and zero or
nonfinite vectors. Keep the deposited, **modelled** N–H directions
separate from experimentally located H, rebuilt H and virtual bisectors.
Use only the deposited coordinates. Use no periodic images.

Use structure zero as the common starting structure. Pair it once with
each subsequent structure in the deposit. This yields nine comparisons
in OST and nineteen in each other protein. The shared reference limits
interpretation. These pairs have no time order. Use the same eligible
positions in every structure and both estimates.

## Predictions and controls

Fit each target onto structure zero using the whole Cα axis, then repeat
as a sensitivity check using the [NH-R4 interior](2026-12-27-amide-orientation-protocol.md#diagnostic-transfer).
Let G map the target to the starting axes and L be a separate fit of
the target triplet onto its starting triplet. Use proper least-squares
rotations with equal weights from MolSysMT
([Kabsch 1976](https://doi.org/10.1107/S0567739476001873),
[1978](https://doi.org/10.1107/S0567739478001680)).
Let u and v be the directed unit N–H vectors at start and target.

- The comparison direction is G v.
- The unchanged prediction is u in the common axes.
- The triplet prediction is G Lᵀ u. Its residual angle must equal
  the angle between u and L v in either reference to within 10⁻⁶ degrees.

Measure the unsigned angle between directed vectors in degrees from
0 to 180 using atan2 of cross-product norm and dot product. Reversing
a single vector changes its direction. Test rigid motion, co-rotation
of the triplet and vector, a direction rotating alone at fixed Cα
positions and unequal rotations. Require agreement within 10⁻⁶ degrees
for these prescribed cases before using the deposits. Keep the fitting
anchors separate from the triplet in the schematic controls.

## Endpoint

Average angular errors over sites for each structure pair and then
over pairs for each protein. Keep the 10th and 90th percentiles of
pair means. Positive gain is unchanged error minus triplet error.
Report the equal-protein mean on the four complete constructs, individual
protein results and the two shortened constructs separately. Report
the first and last five modelled positions as one terminal stratum
and the rest as interior, using the same sites for both predictions.
Use the whole fit and all eligible positions for the primary comparison.
Keep all sensitivities irrespective of the primary outcome.

A positive primary mean gain supports a geometric advantage in this panel.
Report any reversals. A loss calls for checking the local representation
before changing partner springs. Neither outcome validates S², exchange
times, the predicted amplitude of a mode or an effect of binding.
The protocol is diagnostic and uses one thread with a 3 GiB address-space
limit and a 165 s wall limit per calculation.
