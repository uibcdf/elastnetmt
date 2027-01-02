# FKBP12 consumer replay and matching relaxation control

## Verify the archive with PharmacophoreMT

The [consumer receipt](2027-01-01-fkbp-consumer-receipt.json) uses the
PharmacophoreMT verifier at `457d82386d5e6ee7710199417f8618f6d292b866` with
the installed ElastNetMT wheel from `abc697895650ba35f30ed87216d481489a70f707`.
The verifier reconstructed all 117 endpoints independently in each
length policy. The largest difference from its original receipt was
`6.66e-15` nm in both policies. All five archives could be saved in one
policy and reopened in the other. The coordinate digests, atoms, parents,
generation indices and proposal records survived the round trip.

The tolerance applies to coordinate comparisons after unit conversion.
The proposal digest still compares the exact saved payload. The [HP35
regression](../../tests/physical/test_sampled_motion.py) mutates a final
coordinate and verifies that the archive guard rejects the change.
[Forgejo #21](https://git.uibcdf.org/MolI/elastnetmt/issues/21)

The replays used the published internal candidate and the unchanged
[shared inputs for PharmacophoreMT #219](https://git.uibcdf.org/MolI/pharmacophoremt/src/commit/457d82386d5e6ee7710199417f8618f6d292b866/devguide/archive/fkbp_elastic_opening.md).
The run manifest SHA-256 is
`083bc810c02dd2d5f05f2dbbc6b2cd5477ed4c70b1bf8f16dfb6e04802750f42`.
Replay the original verifier using `pyunitwizard.context(standard_units=...)`
with nm and Å as the first unit, followed by ps, radians, K, kJ/mol,
kJ/mol/nm and 1/ps. Use the recorded wheel SHA-256 to identify the
installation. The cross-policy archive guard can also be rerun with
`python -m devtools.replay_proposal_archive ARCHIVE` from ElastNetMT.
The retained geometry is derived from [ATLAS](https://doi.org/10.1093/nar/gkad1084)
under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

## Compare four stages on the same parent edge

`inspect_sampled_motion` accepts a MolSysMT system of independently
relaxed parents and the ordered indices identifying those parents in
the saved ensemble. Each control is matched to its children by the
saved parent index. The report compares the proposal and the final
structure to that saved parent as before. It adds the change due to
relaxing the parent by itself and the final structure's displacement
relative to the relaxed parent. An unmatched parent has an unavailable
control comparison. Input topology and atom order are checked before
measuring control coordinates.

The [FKBP12 control receipt](2027-01-01-fkbp-relaxed-parent.json) compares
all 13 draws in the retained 0.04 nm Cα RMS batch with the independently
relaxed copy of structure zero. A separate SciPy alignment on the same
seven anchors reproduced the new projected endpoints within
`7.55e-15` nm. Repeating the measurement under the Å policy changed
the projected coordinates by at most `4.44e-15` nm. The study also
retains the original signed distances along the frozen destination
direction from the PharmacophoreMT alignment.

| Stage | Guided draw, signed progress along the frozen direction |
| --- | ---: |
| Saved parent | 0 nm |
| Parent relaxed independently | +0.07590 nm |
| Proposal before refinement | +0.02818 nm |
| Final structure | +0.17340 nm |
| Final relative to independently relaxed parent | +0.09750 nm |

The parent and all 13 proposals reached the same 60-iteration limit.
The independent parent control stopped at 66.56 kJ/mol/nm and the
guided final structure at 77.94 kJ/mol/nm on the recorded objective
gradient measure. No final structure reproduced the destination class.
[ElastNetMT #13](https://git.uibcdf.org/MolI/elastnetmt/issues/13)

```bash
python -m devtools.replay_fkbp_relaxation /data/phmt-elastic-opening/run --unit nm
python -m devtools.replay_fkbp_relaxation /data/phmt-elastic-opening/run --unit angstrom
python -m pytest tests/physical/test_sampled_motion.py
```

The replay reads the original archive, relaxed-parent coordinates and
PharmacophoreMT report by checksum. Its JSON retains the atom ids,
parent indices, limiting bonds, added short pairs, projected vectors,
optimizer records and citations. Keep the mechanics and its
convergence record with every independently relaxed input in new
studies. [Analysis guide](../../docs/contents/user/models/analysis_workflows.md#follow-retained-motion-through-refinement)
