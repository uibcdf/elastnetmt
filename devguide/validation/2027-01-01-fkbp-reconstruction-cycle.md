# FKBP reconstruction and finite-torsion receiving cycle

This cycle starts from `8ee1b02` and uses the
[PharmacophoreMT reconstruction study](https://git.uibcdf.org/MolI/pharmacophoremt/src/commit/a9373ec4dbc7315375ecfddc7475e0cef7aa0d5c/devguide/fkbp_elastic_nomination_results.md).
The receiver's atom identities, geometric thresholds and evaluation
inputs remain fixed. The objectives below were registered before these
new measurements.

| # | Milestone | Acceptance |
| --- | --- | --- |
| 1 | Add a geometry screen for saved Cartesian draws | Report the limiting heavy bond and new short heavy pairs against each actual parent. Use 0.03 nm and 0.10 nm for the FKBP replay. Retain every archived draw, including unavailable outputs. |
| 2 | Run the same geometry screen on finite covalent samples | Require the original reference, its coordinate identity and the same covalent atom axis. Keep missing bond support and a measured pass distinct. |
| 3 | Expose normalized signed torsional directions | Accept one nonzero direction per structure and a maximum absolute angular increment. Scale the entire direction before calling the existing finite sampler. Preserve requested and realized angles and mode coefficients. |
| 4 | Verify interoperability | Exercise signs, a mixed direction, angle units, rejected inputs, original reference identity and multiunit archive readback. Keep the existing torsional and generational archive schemas and entry points. |
| 5 | Recover Cartesian admissibility on the 24 saved FKBP parents | Verify the manifests and compare reconstructed bond and contact gates with all recorded outputs for the shared, signed and clearance-guided budgets. Count the shared probes once. |
| 6 | Reopen the two independent torsional capability archives | Reuse the restrained inputs and verify the original 20 structures, ordering, heavy-bond lengths and geometry counts. Keep the consumer's donor and clearance checks as separate observations. |
| 7 | Measure finite angle sensitivity on those two parents | Use the five existing Tyr/Asp torsions. Run each finite mode in both signs at 5°, 10° and 15°. Hold the mode basis, topology, atom selections and gates fixed. |
| 8 | Compare single modes and mixtures at a common angle budget | At 15°, use five fixed unit directions and their opposites in each arm. Record realized Cα RMS, modeled-atom RMS, bond, contact, donor and clearance outcomes. The primary outcomes are geometry and coverage on these development parents. |
| 9 | Make the receiving example executable | Version the reproducers, input hashes, acceptance counts and attributed methods. Link the public API and recipe from the existing guide. |
| 10 | Qualify the exact internal candidate | Run focused gates and the full Linux source, native wheel, isolated installed tests and strict notebooks on the confirmed Ixtlilton turn. Record the tested SHA and release the turn on exit. |

The torsional mixture directions are the five cyclic adjacent mode pairs
with equal positive coefficients and the negative of each direction.
Both arms retain ten structures per parent. The same 15° maximum
torsion change bounds the requested directions. Realized Cartesian
displacement remains an outcome. The original donor geometry gate and
the frozen +0.005 nm clearance threshold belong to PharmacophoreMT.
No new trajectories or held-out opening labels enter this cycle.
