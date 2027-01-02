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

## 1–4. Public reconstruction controls

`screen_sampled_geometry` reads a `SampledConformations` or
`TorsionalSamples` archive. For Cartesian draws it uses the saved parent
and measures the requested proposal or final stage. For torsional
samples, supply the original single structure on the recorded atom and
coordinate axes. The report keeps the draw identities, limiting heavy
bond, new short pairs and overlapping rejection counts. A discarded
proposal or absent bond measurement stays visible in the denominator.
See the [analysis workflow](../../docs/contents/user/models/analysis_workflows.md#sample-internal-coordinate-modes)
and [geometry guards](../../tests/physical/test_sampled_motion.py).

`sample_torsional_directions` scales each signed mode combination to a
fixed maximum absolute angular increment before finite covalent
rotation. The archived amplitudes are in nm. The archive also records
the reference torsions, angular budget and realized angles. The
[torsional guards](../../tests/physical/test_torsional_modes.py) cover
relative scaling of opposite signs, mixtures, invalid input, reference
identity and readback under the ångström policy.

## 5. Reopen the Cartesian reconstruction benchmark

The [Cartesian receipt](2027-01-01-fkbp-cartesian-geometry.json) binds
the original manifest and verifies all 24 isolated parents. All 960
unique saved proposals agree with the consumer's recorded geometry
gate and new short-pair identities. The maximum absolute difference
in limiting bond-length change is `1.11e-16` nm. Shared probes are
included once.

| Arm and Cα RMS | Admissible / measured | Bond strain | New short pairs |
| --- | ---: | ---: | ---: |
| Shared 0.02 nm | 86 / 192 | 103 | 35 |
| Unguided 0.04 nm | 0 / 192 | 191 | 119 |
| Clearance-guided 0.04 nm | 4 / 192 | 188 | 94 |
| Unguided 0.08 nm | 0 / 192 | 192 | 187 |
| Clearance-guided 0.08 nm | 0 / 192 | 192 | 182 |

The bond and contact columns count overlapping reasons. These
thresholds reproduce the receiver's development controls. Donor
geometry, clearance and prospective recovery retain their own
measurements. [PharmacophoreMT #226](https://git.uibcdf.org/MolI/pharmacophoremt/issues/226)

## 6–8. Finite torsional benchmark on the two fixed parents

The [finite receipt](2027-01-01-fkbp-finite-geometry.json) reopens the 20
original torsional proposals and compares them with 80 new draws.
The 15° single-mode replay reproduces the originally requested angles
and clearance counts. All 80 new draws satisfy the geometric gates.
The largest measured heavy-bond change is below `1.73e-15` nm. The
independent PharmacophoreMT readback checks realized angles, donor
geometry and the original projected clearance.

| Draws per parent | 2PPP clear / 10 | 3KZ7 clear / 10 |
| --- | ---: | ---: |
| Individual modes, 5° | 0 | 0 |
| Individual modes, 10° | 0 | 1 |
| Individual modes, 15° | 0 | 1 |
| Adjacent pairs, 15° | 0 | 0 |

Clearance uses the receiver's 0.005 nm threshold. At the same 15°
maximum torsion change, achieved Cartesian motion differs across modes
and mixtures. The largest Cα RMS is 0.00742 nm, below the smallest
0.02 nm Cartesian budget. These dry geometric proposals provide an
admissibility and clearance comparison on the two development starts.
The independent trajectory replication and prospective ranking stay
with the consumer. [ElastNetMT #13](https://git.uibcdf.org/MolI/elastnetmt/issues/13)

## 9–10. Reproduce and qualify the receiving revision

Use the group-readable `phmt-elastic-nomination-20270101.h0R4MnOt` run
and `phmt-receptor-nomination-20270101.dauyErhM/frozen` parent package.
Place PharmacophoreMT `a9373ec4dbc7315375ecfddc7475e0cef7aa0d5c` and
this checkout on the Python path. The runner reuses the consumer's
independent geometry and clearance checks in its torsional branch.

```bash
PYTHONPATH="$PWD:/path/to/pharmacophoremt" \
  python -m devtools.replay_fkbp_reconstruction \
  /data/phmt-elastic-nomination-20270101.h0R4MnOt \
  /data/phmt-receptor-nomination-20270101.dauyErhM/frozen /scratch/fkbp-replay
```

The receipts include SHA-256 hashes of the original manifest, parent
package and finite outputs. Both preserve Ackredit records for the
data and executed methods. Keep the shared ATLAS data under their
[original noncommercial terms](https://doi.org/10.1093/nar/gkad1084).

## Linux qualification

Ixtlilton tested `2175c0a65affa1e794e8f3babbe3ea85a9ba6205` on Linux
x86_64 with Python 3.14.10. The offline source distribution and native
wheel built successfully. The source suite passed 1,015 tests, with two
skips that passed in a separate Cooler and MembraneMT installation.
The isolated wheel passed 215 checks and its installed inventory stayed
identical. The 420 developer tests and strict Sphinx checks passed.
All 32 notebooks rendered with zero execution errors. An isolated run of
the wheel reproduced the Cartesian and finite-torsion source outcomes
with the frozen PharmacophoreMT tools. Ixtlilton was released after the
last run, ahead of the 01:15 CDMX limit.
[Ixtlilton coordination](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/1)

The verified wheel is `elastnetmt-0.3.1-cp311-abi3-linux_x86_64.whl`,
SHA-256 `f0dbd323c5b90a4641a5f3226b478d243e2df4be059bbb6b76c04d1c17fd5ebb`.
The provider pins were MolSysMT `a76597dd3`, MolSysViewer `8407a860`
and MolSysSuite SDK `c866f0aa`. The separate `pip check` reported the
shared OpenFF Toolkit 0.19.1 gaps `openff-forcefields`, `openff-nagl`
and `openff-nagl-models`.

Under the site's shared data root, the retained source distribution,
wheel, provider records and logs are at
`elastnetmt/local_data/checkpoint-20270102-2175c0a/clone/dist/cycle9-20270101/`.
Follow the [checkpoint storage instructions](../CHECKPOINT.md#resume-from-a-clone)
to locate that root.
The `qualification.json` there has SHA-256
`bd804da4a9d47a38441a86ea4849c94e03de4d1898e7e1722db17c2497ee954f`.
Validation scripts and logs retain their historical workspace paths.
Use the command above with explicit inputs for a new replay.
