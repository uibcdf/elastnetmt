# Examples, recipes and research comparisons

Start with the [Cookbook](../docs/contents/user/cookbook/index.md) for a
small calculation you can run locally. Browse the [analysis guide](../docs/contents/user/models/analysis_workflows.md)
for API choices. To reproduce a particular study, use the corresponding
[validation record](validation/README.md) for commands, input files,
versions and limits. The [research plan](integrated_research_plan.md)
explains which observations were reserved.

## Run a notebook

Use a Python kernel with ElastNetMT and MolSysMT from the same
[development environment](README.md#installation-for-development).
Run from the first cell. The examples below use CPU calculations and
local inputs. Assertions check the expected outputs.

| Question | Notebook | Check |
| --- | --- | --- |
| How do I turn a structure into modes? | [Quickstart](../docs/contents/showcase/Quickstart.ipynb) and [GNM foundations](../docs/contents/showcase/GNM_Foundations.ipynb) | Connectivity, fluctuations and null modes |
| How do I compare B factors or request a physical displacement? | [GNM](../docs/contents/user/models/gnm/Test_GNM.ipynb) and [ANM](../docs/contents/user/models/anm/Test_ANM.ipynb) | Calibration and length units |
| Can I transfer a scale and inspect the effect of a ligand on frequency ranks? | [1ATP calibration and curvature](../docs/contents/user/cookbook/ligand_frequencies.ipynb) | [Independent blocks](../tests/physical/test_partner_frequencies.py) and [two 3UUO copies](validation/2026-12-31-3uuo.json) |
| Where does the response to ATP come from and how well does a local predictor work? | [Interface sensitivity and paired errors](../docs/contents/user/cookbook/interface_sensitivity.ipynb) | [Three held-out families](validation/2026-12-31-transfer.md#3-transfer-across-families) and [finite differences](../tests/physical/test_partner_frequencies.py) |
| Which local changes survive refinement? | [HP35 projection and limiting bonds](../docs/contents/user/cookbook/sampled_motion.ipynb) | [Two generations](../tests/physical/test_sampled_motion.py) and [short relaxation](validation/2026-12-31-hp35-motion.json) |
| How do I compare GNM cutoffs? | [Cutoff search](../docs/contents/user/cookbook/Test1.ipynb) | Refit the selected model |
| Which routes connect two GNM sites? | [Weighted spanning trees on Trp-Cage](../docs/contents/user/cookbook/spanning_trees.ipynb) | [Enumerate 21 trees and test route coverage](../tests/physical/test_spanning_trees.py) |
| What happens to the short routes after a substitution? | [Bounded path searches for villin F47G](../docs/contents/user/cookbook/tree_path_changes.ipynb) | [Mapped gains, losses and coverage in 1VII and 1ATP](validation/README.md#bounded-path-searches-on-29-december-2026) |
| How can a ligand stay atomistic in a residue network? | [Atomic distances with ATP in 1ATP](../docs/contents/user/cookbook/atomic_distance.ipynb) | [Analytical matrices and mixed-resolution controls](validation/README.md#mixed-resolution-atomic-distance-springs-on-30-december-2026) |
| Which changes depend on the fluctuation origin? | [ATP mobility and anchored quartets](../docs/contents/user/cookbook/partner_mobility.ipynb) | [Deletion controls](../tests/physical/test_partner_mobility.py) and [principal minors](../tests/physical/test_anchored_fluctuations.py) |
| Which fourth sites change after a substitution? | [Scan villin F47G with a fixed anchor](../docs/contents/user/cookbook/anchored_scans.ipynb) | [Reindexing controls](../tests/physical/test_atomic_contacts.py) and [PDZ3 mediator ranks](validation/2026-12-31-pdz3-scan-check.json) |
| How does restraining a binding site change configurational work? | [Site restraints in 1ATP](../docs/contents/user/cookbook/configurational_work.ipynb) | [Independent partition and mode-window controls](validation/README.md#configurational-work-after-site-restraints-on-30-december-2026) |
| How do missing measurements affect a pocket opening count? | [Branched access](../docs/contents/user/cookbook/pocket_access.ipynb) | [State and edge tests](../tests/physical/test_sampled_access.py) |
| How can I reinforce two sites equally? | [Matched reinforcement](../docs/contents/user/cookbook/matched_reinforcement.ipynb) | [Contact and half-trace checks](../tests/physical/test_footprint_spring.py) |
| How does a local contact change affect another pair? | [Villin F47G at fixed geometry](../docs/contents/user/cookbook/contact_changes.ipynb) | [Independent GNM and ANM controls](../tests/physical/test_contact_changes.py) and [1VII record](validation/README.md#local-contact-changes-on-28-december-2026) |
| Does a substitution change a peptide's effect on pair fluctuations? | [Four networks of 1ATP](../docs/contents/user/cookbook/partner_fluctuations.ipynb) | [Independent graph, projection and archive controls](../tests/physical/test_partner_fluctuations.py) and [four-condition record](validation/README.md#partner-pair-fluctuations-on-28-december-2026) |
| Does a double substitution behave additively? | [The 1ATP cycle with F18G and F26G](../docs/contents/user/cookbook/partner_mutation_cycle.ipynb) | [Analytical controls](../tests/physical/test_partner_mutation_cycle.py) and [PDZ3 replay](validation/README.md#partner-mutation-cycles-on-29-december-2026) |
| Which step explains a nonzero cycle? | [Isolate three sources in GNM and ANM](../docs/contents/user/cookbook/mutation_cycle_decomposition.ipynb) | [Exact responses](../tests/physical/test_mutation_cycle_decomposition.py), [Cartesian and edit controls](../tests/physical/test_mutation_sensitivity.py) and [PDZ3 results](validation/README.md#mutation-cycle-decomposition-on-29-december-2026) |
| Does a missing prediction hide a sign reversal? | [Check coverage across contact rules](../docs/contents/user/cookbook/mutation_cycle_robustness.ipynb) | [Mapped pairs and signed ranges](../tests/physical/test_mutation_cycle_robustness.py) and [twelve PDZ3 settings](validation/README.md#mutation-cycle-robustness-on-29-december-2026) |
| How does one partner change the response while others stay mobile? | [Remove a peptide from 1ATP](../docs/contents/user/cookbook/partner_response.ipynb) | [Fixed weights, atom maps and paired PRS](../tests/physical/test_partner_response.py) |
| What if two receptors differ in site coverage? | [Compare the two copies of 1TCD](../docs/contents/user/cookbook/partner_effects.ipynb) | [Four-condition comparison, gaps and reversed roles](../tests/physical/test_partner_effects.py) |
| What changes when partner resolution decreases? | [Compare the peptide models in 1ATP at equal weight or stiffness](../docs/contents/user/cookbook/partner_representations.ipynb) | [Independent GNM and ANM operators](../tests/physical/test_partner_representations.py) and [relaxation checks](validation/README.md#effective-stiffness-on-28-december-2026) |
| Can three Cα positions follow a local bond? | [Direction control](../docs/contents/user/cookbook/local_direction.ipynb) | [Prescribed rotations and real deposits](../devtools/tests/test_amide_direction.py) |
| How quickly does a small-turn approximation converge? | [Linearized rotation](../docs/contents/user/cookbook/linear_rotation.ipynb) | [Rigid and deforming triplets](../devtools/tests/test_amide_linear.py) |
| How far does one node move at a fixed RMS? | [Mode amplitudes](../docs/contents/user/cookbook/modal_amplitudes.ipynb) | [Signed samples and force scaling](../devtools/tests/test_amide_modal.py) |
| Which local changes warrant a closer look? | [Rank Cα triangles](../docs/contents/user/cookbook/inspect_triangles.ipynb) | [Rigid turns, expansion and tied priorities](../devtools/tests/test_amide_screen.py) |
| How can I spend the same review budget across mode mixtures? | [Combine signed modes](../docs/contents/user/cookbook/mode_mixtures.ipynb) | [Normalized coefficients, costs and actual fit counts](../devtools/tests/test_amide_mixtures.py) |

## Run a source example

These programs live in the checkout. Check each script's input and
optional dependency requirements before running a calculation. For example,
from the repository root use `python examples/ensemble_interface_181l.py --help`.
The [installation guide](../docs/contents/about/installation.md) describes
the current delivery status.

| System or task | Entry points | What to compare |
| --- | --- | --- |
| TcTIM 1TCD | [Notebook](../examples/subsystem_prs_1tcd.ipynb) and [script](../examples/subsystem_prs_1tcd.py) | Perturbation response and pocket rankings under different mechanical environments |
| 181L and 1L17 | [Family PRS](../examples/family_prs_181l.py) and [sensitivity sweep](../examples/prs_robustness.py) | Homologous core and setting dependence, including the 1BRS chain comparison |
| 181L benzene pose | [Sample the interface](../examples/ensemble_interface_181l.py), [calibrate](../examples/cavity_calibration_181l.py) and [fit mixtures](../examples/cavity_mixtures_181l.py) | Fixed pose, structural controls and held-out cavity states |
| Peptide and acetate | [Sample ionic contacts](../examples/ensemble_ionic_interface.py) | Contact persistence along sampled structures |
| 181L paths | [Refine a path](../examples/refinement_181l.py), [include benzene](../examples/refinement_181l_complex.py) and [guide dynamics](../examples/guided_dynamics_181l.py) | Restraints, parameters and step dependence |
| Umbrella windows | [Validate the handoff](../examples/umbrella_validation.py) | Window sampling and MBAR inputs |
| Amide direction errors | [Plot the NH-R5 CSV](../examples/amide_directions.py) | Three Cα atoms versus a fixed direction, with terminal sites separate |
| Small-rotation approximation | [Plot the NH-R6 CSV](../examples/amide_linearization.py) | Compare target errors at full displacement and the gap between estimates at five amplitudes |
| Signed ANM samples | [Plot the NH-R7 CSV](../examples/amide_modal_gaps.py) | Compare local angular gaps at fixed RMS and equal modal load |
| Prioritizing finite checks | [Plot the NH-R8 CSV](../examples/amide_inspection.py) | Compare detection rates at an equal inspection budget and count false alarms |
| Review budgets and measured times | [Plot the NH-R9 tables](../examples/amide_mixtures.py) | Compare coverage by amplitude and time for four inspection strategies |

## Reproduce a research comparison

These worked examples use development scripts. Use the linked record to
distinguish an offline replay from regenerating molecular inputs. Some
calculations require coordinates, other packages or an optimized build.
The accompanying tests often use small synthetic cases suitable for
future tutorials. Every row links to evidence for the stated question.

### Sampling and pocket tracking

| Question | Record and inputs | Code or regression test |
| --- | --- | --- |
| How do I distinguish a missing observation from a closure? | [P1 chamber and PDZ3 controls](validation/2026-12-26-p1.md) and [saved branches](validation/2026-12-26-branching-pocket.json) | [P1 tests](../devtools/tests/test_p1_calibration.py) |
| Does a positive coefficient reproduce a positive traversal endpoint? | [187L mode signs and all-atom outputs](validation/2026-12-31-187l-parent-signs.json) | [Reopen the saved 187L ensemble](../devtools/signed_sampling_replay.py) |
| Can a ray persist after refinement while global access remains unresolved? | [Paired views, missingness and detector controls](validation/2026-12-31-paired-access.json) | [Replay the archived measurements](../devtools/pocket_controls.py) |
| What can a projected structure tell us about a state? | [MBP probes, modes and analytic weights](validation/2026-12-31-mbp-mode-projection.json) | [AlloMT and LandscapeMT control](../devtools/mbp_remote_projection.py) |
| How do clustering and dynamics affect the accepted structures? | [ClustENMD replay](validation/README.md#clustenmd-on-26-december-2026), [convergence](validation/README.md#representative-convergence-on-26-december-2026) and [HP35 cutoff](validation/README.md#hp35-cutoff-study-on-26-december-2026) | [Reference](../devtools/clustenm_reference.py), [convergence](../tests/physical/test_representative_convergence.py) and [cutoff tests](../devtools/tests/test_clustenm_cutoff.py) |
| Does access survive relaxation with different partners? | [3PGF with maltose and antibody](validation/2026-12-26-mbp.md) | [Generate structures](../devtools/mbp_partner.py) and [measure](../devtools/mbp_observations.py) |
| Does a restart reach the HP35 optimizer tolerance? | [Two matched 1 nm proposals](validation/2026-12-31-five-milestones.md#hp35-optimization-at-1-nm) | [Replay with one shared observation budget](../devtools/hp35_restart.py) |
| Can a blind search localize a pocket from the apo structure? | [Sealed two-family localization pilot](validation/2026-12-31-five-milestones.md#apo-only-pocket-localization) | [Predict and score](../devtools/blind_pocket_pilot.py) and [seal and scoring guards](../devtools/tests/test_blind_pocket_pilot.py) |
| Does a localized and opened pocket survive refinement? | [Matched pocket access and benchmark intake](validation/2027-01-01-pocket-benchmark-cycle.md) | [TopoMT chamber controls](../devtools/pocket_point_handoff.py) and [sealed family evaluation](../devtools/pocket_benchmark.py) |
| Which elastic proposals preserve covalent geometry? | [FKBP reconstruction and finite torsions](validation/2027-01-01-fkbp-reconstruction-cycle.md) | [Replay the checked ensembles](../devtools/replay_fkbp_reconstruction.py) |

### Ligands, peptides, mutations and interfaces

| Question | Record | Implementation and checks |
| --- | --- | --- |
| Can additive springs give a non-additive response? | [PDZ3 T-2F comparison](validation/2026-12-26-p1.md#pdz3-design) and [mutation background](erman_mutation_binding_review.md) | [Partner control](../devtools/pdz3_partner_check.py) and [P1 tests](../devtools/tests/test_p1_calibration.py) |
| Does changing the anchor reverse a four-site contrast? | [Two readings of Figure 4](erman_mutation_binding_review.md#two-readings-of-figure-4) | [Scan mapped mediator sites](../devtools/pdz3_quartets.py) and [replay every contrast](../devtools/tests/test_pdz3_quartets.py) |
| Do ligand-induced mobility changes depend on the origin? | [Glucokinase and 1TCD](validation/2026-12-31-development-cycle.md#4-ligand-and-higher-order-measurements) | [Glucose](../devtools/glucose_mobility.py) and [two protein chains](../devtools/gnm_partner_reference.py) |
| Can the share of fluctuations rise while absolute mobility falls? | [Nine ligand complexes](validation/2026-12-31-ligand-panel.md) | [Full spectra](../devtools/ligand_mobility_panel.py) and [offline checks](../devtools/tests/test_ligand_mobility_panel.py) |
| Does one partner model give the lowest error for every observable? | [Matched stiffness across studies](validation/2026-12-31-representation-controls.json) | [Replay the four studies](../devtools/representation_controls.py) |
| Which terms survive a change in preparation or atomic cutoff? | [Six PDZ3 panels and predictions](validation/README.md#mutation-cycle-decomposition-on-29-december-2026) | [Replay](../devtools/pdz3_cycle_stiffness.py), [data](validation/2026-12-29-pdz3-cycle-stiffness.json) and [offline checks](../devtools/tests/test_pdz3_cycle_stiffness.py) |
| Can a contact rule hide a substitution? | [PDZ3 robustness across twelve settings](validation/README.md#mutation-cycle-robustness-on-29-december-2026) | [Replay](../devtools/pdz3_cycle_robustness.py), [data](validation/2026-12-29-pdz3-cycle-robustness.json) and [offline checks](../devtools/tests/test_pdz3_cycle_robustness.py) |
| Does the same edit disappear on both sequence backgrounds? | [Per-edit PDZ3 record](validation/2026-12-31-five-milestones.md#pdz3-edit-visibility) | [Replay](../devtools/pdz3_edit_visibility.py) and [observed and prepared contrasts](validation/2026-12-31-pdz3-edit-visibility.json) |
| Does the representation of a partner matter? | [Ligands](validation/2026-12-27-ligand-resolution.md), [PDZ3 peptide](validation/2026-12-27-pdz3-resolution.md), [1TCD interface](validation/2026-12-27-1tcd-interface.md) and [3PGF antibody](validation/2026-12-27-3pgf-antibody.md) | [Ligand](../devtools/tests/test_ligand_resolution.py), [peptide](../devtools/tests/test_pdz3_resolution.py), [interface](../devtools/tests/test_interface_resolution.py) and [antibody](../devtools/tests/test_antibody_resolution.py) tests |
| Can a reinforced receptor reproduce a mobile partner's effect? | [Footprint](validation/2026-12-26-footprint.md), [matched geometry](validation/2026-12-26-mbp-geometry.md) and [spring laws](validation/2026-12-26-mbp-laws.md) | [Footprint](../devtools/mbp_footprint.py), [geometry](../devtools/mbp_geometry.py) and [laws](../devtools/mbp_laws.py) |
| Which contacts carry distant responses? | [Distant springs](validation/2026-12-27-distant-springs.md) and [interdomain weight](validation/2026-12-27-bridge-weight.md) | [Distance controls](../devtools/tests/test_distant_springs.py) and [weight transfer](../devtools/tests/test_bridge_weight.py) |

### Amide order and direction

| Question | Study | Replay and checks |
| --- | --- | --- |
| Can ligand binding explain a signed change in S²? | [NH-R1](validation/2026-12-27-amide-order.md) | [Offline commands](validation/README.md#offline-nh-r1-replay) and [tests](../devtools/tests/test_amide_order.py) |
| Does the result persist across structures? | [NH-R2](validation/2026-12-27-amide-repeatability.md) | [Offline commands](validation/README.md#offline-nh-r2-replay) and [tests](../devtools/tests/test_amide_repeatability.py) |
| Can an angular ANM beat inverse degree on free proteins? | [NH-R3](validation/2026-12-27-amide-free.md) | [Offline commands](validation/README.md#offline-nh-r3-replay) and [tests](../devtools/tests/test_amide_free.py) |
| Which rotations disappear when I change the fitted nodes? | [NH-R4](validation/2026-12-27-amide-orientation.md) | [Offline commands](validation/README.md#offline-nh-r4-replay) and [tests](../devtools/tests/test_amide_orientation.py) |
| Can a local rotation recover deposited N–H directions? | [NH-R5](validation/2026-12-27-amide-direction.md) | [Offline commands](validation/README.md#offline-nh-r5-replay) and [tests](../devtools/tests/test_amide_direction.py) |
| How much error comes from linearization? | [NH-R6](validation/2026-12-27-amide-linear.md) | [Offline commands](validation/README.md#offline-nh-r6-replay) and [tests](../devtools/tests/test_amide_linear.py) |
| How far apart are the estimates for actual ANM proposals? | [NH-R7](validation/2026-12-27-amide-modal.md) | [Offline commands](validation/README.md#offline-nh-r7-replay) and [tests](../devtools/tests/test_amide_modal.py) |
| Can local geometry identify large discrepancies? | [NH-R8](validation/2026-12-27-amide-screen.md) | [Offline commands](validation/README.md#offline-nh-r8-replay) and [tests](../devtools/tests/test_amide_screen.py) |
| Which proposals should share an inspection budget? | [NH-R9](validation/2026-12-28-amide-mixtures.md) | [Offline commands](validation/README.md#offline-nh-r9-replay) and [tests](../devtools/tests/test_amide_mixtures.py) |

NH-R1 through NH-R3 compare predictions with measurements. NH-R4 through
NH-R7 diagnose four assumptions on known cases. NH-R8 uses those cases
to test inspection priorities at a fixed budget. NH-R9 changes the
displacement design and measures actual fit costs. These controls teach
geometry without establishing predictive performance on new proteins.
For attribution, use each study's Ackredit record and distinguish the
sources of coordinates, methods and experimental observations.
