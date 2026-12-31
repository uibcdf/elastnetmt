# Molecular measurements shared with MolSysMT

**28 December 2026 · [ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)**

General geometry, topology and correspondence measurements on molecular
systems belong in MolSysMT. ElastNetMT decides how a
measurement contributes to an elastic network, a perturbation or its
evaluation. This distinction applies to development experiments too.
See the [suite ownership policy](../MOLSYSSUITE_GUIDE.md#modular-reusable-tools)
and the [research plan](integrated_research_plan.md#what-each-library-receives).

## Inventory

The initial review on 27 December covered 62 Python files under
`elastnetmt/` and 52 non-test Python files under `devtools/`.
It traced public provider calls, coordinate arithmetic, topology
maps and reductions. The [executed checks](validation/README.md#molecular-reuse-on-27-december-2026)
cover a subset. MolSysMT ran from `942c8483c`. We also inspected the public
surface at `89bc65449`, 78 commits ahead of that checkout. Compatibility
at the latter revision still needs a run. Later entries below record
the provider calls in each new study. NH-R9 measures the cost of public
fits over selected targets and adds no new molecular operation.

| Use | Molecular operation | ElastNetMT decision |
| --- | --- | --- |
| [Network edges](../elastnetmt/_private/contacts.py) | Existing `get_neighbors`, `get_vectors` and public minimum-image wrapping | Unique node edges, sign on reordering, physical cutoff and spring weights |
| [Partner comparison](../elastnetmt/partners.py) | Reuse the model's MolSysMT `select` calls and original atom indices. The [recipe](../docs/contents/user/cookbook/partner_response.ipynb) obtains residue labels with `get`. | Remove selected nodes from the prepared graph, preserve the other spring weights and measure both responses on the ordered receptor axes |
| [Partner effects](../elastnetmt/partner_effects.py) | The [1TCD recipe](../docs/contents/user/cookbook/partner_effects.ipynb) checks the deposited copy labels with `get`. MolSysMT supplies sequence alignments for independently numbered proteins. | Apply the supplied correspondence separately to PRS rows and columns, check comparable protocols and average the signed changes over common finite pairs |
| [Partner representations](../elastnetmt/partner_representations.py) | MolSysMT owns molecular selection and the source system. The [1ATP recipe](../docs/contents/user/cookbook/partner_representations.ipynb) checks the retained ATP and ion atoms with `select`. | Classify prepared ENM edges, scale direct interface weights, [match the relaxed receptor half-trace](../elastnetmt/_private/partner_stiffness.py) and reuse `FootprintSpring` on retained receptor edges |
| [Local perturbations](../elastnetmt/contact_changes.py) | The [1VII recipe](../docs/contents/user/cookbook/contact_changes.ipynb) uses MolSysMT extraction, `build.mutate`, the preparation report, atom correspondence and coordinate checks. Added edges reuse the model's MolSysMT displacement operation. | Compare weighted ENM contacts on a supplied map, override selected springs and calculate pairwise relative fluctuations on each native network |
| [Partner fluctuations](../elastnetmt/partner_fluctuations.py) | The [1ATP recipe](../docs/contents/user/cookbook/partner_fluctuations.ipynb) uses MolSysMT selections, the mutation report, retained coordinates and group labels. | Remove a partner from each prepared network, project ANM mode factors on the shared receptor, and compare relative fluctuations on mapped pairs |
| [Mutation cycle](../elastnetmt/partner_mutation_cycle.py) | MolSysMT supplies the three independent edit reports in the [1ATP cycle](../docs/contents/user/cookbook/partner_mutation_cycle.ipynb) and the selections, alternate locations and residue identifiers in the [PDZ3 replay](../devtools/pdz3_mutation_cycle.py). | Reuse reference spectra across comparisons, align ANM mode factors on shared sites and measure the cycle for contacts and receptor pairs |
| [Cycle decomposition](../elastnetmt/mutation_cycle_decomposition.py) | Reuse the source cycle's atom indices and correspondence. The [calibration](../devtools/pdz3_cycle_stiffness.py) checks the original MolSysMT preparation reports before measuring new graphs. | Reorder recorded GNM edges, eliminate mobile nodes and test two additive predictions on a shared receptor |
| [Cycle robustness](../elastnetmt/mutation_cycle_robustness.py) | The [PDZ3 script](../devtools/pdz3_cycle_robustness.py) uses the same MolSysMT atom selections and author identifiers to match the references. | Compose reporter maps with the three variant maps, preserve the native fluctuations and compare signs on common support |
| [Structure sampling](../elastnetmt/dynamics.py) | Now measure unfitted positional RMSD with `get_pairwise_rmsd` or `get_rmsd` | Common ordered ENM nodes, seed, cluster definitions, representatives, stop and parent history |
| [Family comparisons](../elastnetmt/signatures.py) | Now use group indices and gaps from `get_sequence_alignment(return_report=True)` | Require one atom per mapped group and translate to the reference atom axis with −1 for gaps |
| [Torsions](../elastnetmt/torsion.py) | Now take ordered central bond directions from `get_vectors` alongside covalent blocks and dihedral operations | Moving nodes, mass weighting, Jacobian, rigid motions and projected spectrum |
| [ESSA2](../elastnetmt/rotamers.py) | Now match N, Cα and C with `get_atom_name_correspondence` and use `get_minimum_distances` across systems | Choose sites and torsions, verify preserved anchors, apply the clash threshold and score accepted poses |
| [Observed motion](../elastnetmt/empirical.py) and [directional response](../elastnetmt/directional.py) | Existing `principal_component_analysis` and `least_rmsd_fit` | Compare subspaces, construct forces and interpret projections |
| [Amide inputs](../devtools/amide_structures.py) | Now use `assess_peptide_junctions`, group contacts and atom correspondence together with the existing fit and RMSD operations | Construct mapping, site eligibility, experimental positions, mechanical prediction and controls |
| [NH-R4 orientation checks](validation/2026-12-27-amide-orientation.md) | MolSysMT `Structures` and `least_rmsd_fit` supply the finite transformations of the local triplets and reference nodes | Fit an infinitesimal rigid displacement to each ANM eigenvector, propagate its residual to the direction derivative and sum angular variances |
| [NH-R5 direction checks](validation/2026-12-27-amide-direction.md) | MolSysMT `get_vectors` supplies the explicit deposited N–H directions. `least_rmsd_fit` supplies the reference and local rotations. | Compare a fixed and a carried direction with the same target, measure residual angle and keep terminal sites separate |
| [NH-R6 linearization](validation/2026-12-27-amide-linear.md) | MolSysMT supplies aligned displacements, N–H directions, finite triplet fits and construction of the interpolated structures | Apply the model derivative to those displacements and compare normalized directions at matched amplitudes |
| [NH-R7 signed samples](validation/2026-12-27-amide-modal.md) | MolSysMT extracts each structure, measures nodal displacements and N–H vectors, and fits the moved Cα triplets | Solve the ANM, keep complete mode blocks, sample both signs and compare angular estimates at fixed RMS and equal modal load |
| [NH-R8 inspection rules](validation/2026-12-27-amide-screen.md) | MolSysMT supplies the three directed sides and lengths with `get_vectors`, the central angle with `get_angles` and independent paired lengths with `get_distances` | Rank signed proposals within each network and compare missed angular discrepancies at equal inspection budgets |
| [NH-R9 mixed modes](validation/2026-12-28-amide-mixtures.md) | MolSysMT supplies directed displacements on the sampled nodes, triplet structures, and finite rotations via `least_rmsd_fit` | Normalize signed coefficient rows, assign the inspection budget, group selected fits by site and time the public operations |
| [Domain anchors](../devtools/distant_springs.py), [ENCoM](../devtools/encom_reference.py) and [membrane](../devtools/membrane_reference.py) | Now use `get_distances` between centroids or explicit pairs, and `get_center` | Select domains, interaction landmarks and lattice origin. Keep the independent reference operators |

For sampling, the Cα or other selected node coordinates already share
Cartesian axes. Re-fitting each pair would change the criterion. Average
linkage uses the square RMSD matrix in nm and follows MolSysMT's work and
memory limits. Check these before scaling up. The provider's default work
limit here is 100 million pair–atom evaluations. Leader selection compares
each new representative to the remaining unassigned structures. It records
only proposals reached before the cap. Single and complete linkage in
`get_distance_clusters` would change the scientific definition.
RMS displacement normalization, adaptive modal steps and validation of
saved path residuals remain model arithmetic.

## Open measurements

The five proposals link back to the consumer study. They request an
operation or a supported way to obtain it. MolSysMT owns the final API.

| Provider issue | Evidence and current limit | Consumer acceptance check |
| --- | --- | --- |
| [#790 · contact counts](https://git.uibcdf.org/MolI/molsysmt/issues/790) | [AtomicContactSpring](../elastnetmt/springs.py) uses the experimental group report when present. The earlier neighbour reduction supports older installations. | [Consumer replay](#group-contact-receipt) with original indices, thresholds, order, PBC and receptor–partner controls. |
| [#791 · distance statistics](https://git.uibcdf.org/MolI/molsysmt/issues/791) | [Domains](../elastnetmt/domains.py) still merges centred sums for blocks of eight structures after `get_distances`. | Recover mapped means and population deviations in nm with bounded storage, repeated indices and no PBC. Compare the [independent calculation](../devtools/bridging_reference.py) and bridge scores. |
| [#792 · peptide connectivity](https://git.uibcdf.org/MolI/molsysmt/issues/792) | [Spring laws](../elastnetmt/springs.py) and [twist terms](../elastnetmt/variants.py) use directed C–N links and bounded group paths. An atom walk or a chain terminus report does not give these separations. | Keep chemical state, direction and source indices. Verify breaks within one chain, cycles, disjoint chains and non-peptide crosslinks before comparing operators. |
| [#793 · virtual amide direction](https://git.uibcdf.org/MolI/molsysmt/issues/793) | The [pilot Jacobian](../devtools/amide_order.py) still uses the negative unit bisector from N towards the previous carbonyl C and current Cα. | Match sign and normalization for eligible sites, handle degenerate geometry explicitly and distinguish observed H. Recheck the derivative and order predictions. |
| [#794 · orientational order](https://git.uibcdf.org/MolI/molsysmt/issues/794) | Future measurement from explicitly aligned structures. The pilot predicts S² from elastic fluctuations and compares with deposited NMR values. | Check direction reversal, orthogonal axes, common rotations, support counts and weights. Report structural order separately from the ENM prediction and NMR estimate. |

### Group contact receipt

On 31 December 2026, MolSysMT `a76597dd3` supplied the single-population
group pairs to both spring laws. The [molecular replay](../devtools/group_contact_replay.py)
also requests directed receptor–ligand pairs and checks the individual
atom identities against the MolSysMT distance matrix. At 4.5 Å, the
[recorded weights](validation/2026-12-31-group-contacts.json) sum to 188
and 190 for 2DG3 and 1FKB. The binary projection sums to 14 in each.
The Kirchhoff matrices retain those sums on the ligand diagonal.
Run `python -m devtools.group_contact_replay INPUT_DIRECTORY` on the
two original mmCIF files. The script verifies both hashes.

The contact provider is recorded separately from the scientific law.
The [guards](../tests/physical/test_atomic_contacts.py) check missing
provider compatibility and reject malformed pairs. A failed report
propagates to the caller. Remove the compatibility branch after the
supported MolSysMT floor supplies this report. The other four proposals
remain open as of this review. Retain the current consumers under #10
and review them again by 27 January 2027.

### Why distinct pairs and counts both matter

On the six bound axes of [NH-R2](validation/2026-12-27-amide-repeatability.md),
the set of group pairs projected from the atomic neighbours exactly matched
`get_contacts(output_indices="group")`. Use structure zero, alternate A,
the mapped receptor segment, ligand heavy atoms, 4.5 Å and no PBC.

| Receptor and ligand chains | Atom pairs | Distinct group pairs |
| --- | ---: | ---: |
| 2DG3 A/B | 188 | 14 |
| 1FKB A/B | 190 | 14 |
| 3G7X A/C | 102 | 10 |
| 3G7X B/F | 94 | 10 |
| 1HEW A/B | 112 | 18 |
| 1LZB A/B | 144 | 19 |

The amide footprint needs only the unique receptor positions. The spring
law needs the number of contributing atom pairs for each group pair.
Chitotriose has three NAG groups, so the number of distinct group pairs
can exceed the number of receptor positions.

## Migration and reproducibility

**Owner and review.** The ElastNetMT maintainers own the consumer changes
under [#10](https://git.uibcdf.org/MolI/elastnetmt/issues/10). Review the
four retained calculations when each provider responds or by **27 January
2027**, whichever comes first. Check the fifth proposal before designing an
ensemble-order comparison. Keep each existing definition scoped to its
current consumers while the provider contract is open. Retire the local
calculation from active code after a supported release passes its row's
checks and the matching archive replay. Record provider version, results
and any scientific difference before adopting a new definition.

**New amide experiments.** Use [the current preparation](../devtools/amide_structures.py)
on a contiguous sequence segment with explicit crystal-to-experiment
offset and optional ligand inventory. Require the recorded Cα order and
the pilot's 2 Å C–N break screen. Pair ligand groups by deposited order
and map exact names and elements inside each group. This assumes a known
group correspondence. Fitting uses the receptor once. Measure the ligand
in that same aligned structure. A changed inventory, ambiguous label,
incompatible sequence or backbone break invalidates the comparison.

**Historical inputs.** SHA-256 manifests protect the PDZ3, 1TCD,
3PGF and amide records and their dependencies. Preserve the original
entry points for replay. In particular, retain the original amide
preparations and the MBP, peptide, interface and antibody scripts they
share. Keep a retrievable snapshot of any covered production source
before replacing it. Use a new record for subsequent measurements and
compare it with the original. Regenerating a manifest in place would
erase evidence of a change.

**Consumer interpretation.** The [MBP observations](../devtools/mbp_observations.py)
compare sets of already mapped contacts for retention, loss and gain.
BindingMT owns interface analysis. TopoMT owns cavity detection and
access geometry. [Access summaries](../elastnetmt/access.py) and
[pocket ranking](../elastnetmt/pocket_ranking.py) consume supplied
observations. AlloMT and LandscapeMT own the proposed downstream
inferences in the [joint plan](integrated_research_plan.md#what-each-library-receives).
Keep independent numerical controls in reference scripts separate from
the molecular input measurements. Capture the methods, adaptations,
software and experimental sources actually used with Ackredit. Opening
saved evidence should leave an enclosing capture unchanged.
