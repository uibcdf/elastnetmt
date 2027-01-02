# Cookbook

Each recipe runs from the first cell with local inputs and CPU calculations.
The [quickstart](../../showcase/Quickstart.ipynb) introduces the network
models. The [analysis guide](../models/analysis_workflows.md) covers longer
workflows and the [model catalogue](../models/catalogue.md) lists references.

| Question | Recipe | Input |
| --- | --- | --- |
| How do I choose a contact cutoff? | [Calibrate a GNM against B factors](Test1.ipynb) | 1TCD from MolSysMT |
| How does spring weighting change the preferred route between nodes? | [Compare weighted spanning trees](spanning_trees.ipynb) | Trp-Cage (1L2Y) from MolSysMT |
| How can a substitution remove routes and increase their total probability? | [Find and compare short routes](tree_path_changes.ipynb) | Villin F47G (1VII) from MolSysMT |
| How can a ligand stay atomistic in a residue network? | [Sum atomic distance contributions](atomic_distance.ipynb) | ATP and protein kinase A (1ATP) from MolSysMT |
| How do ATP frequency shifts and B-factor predictions compare? | [Partition spring curvature and transfer a B-factor scale](ligand_frequencies.ipynb) | 1ATP from MolSysMT |
| Which contacts drive the frequency response to ATP? | [Vary the interface and compare predictors](interface_sensitivity.ipynb) | 1ATP from MolSysMT |
| How much of a local motion survives refinement? | [Track a projected point, bond lengths and close pairs](sampled_motion.ipynb) | HP35 from MolSysMT and OpenMM |
| Does the origin affect a fluctuation profile? | [Compare GNM and ANM frames and match controls](partner_mobility.ipynb) | ATP and protein kinase A (1ATP) from MolSysMT |
| Which fourth sites change after a substitution? | [Scan anchored quartets and rank mapped changes](anchored_scans.ipynb) | Villin F47G in 1VII from MolSysMT |
| How does restraining a binding site change configurational work? | [Restrain the ATP site](configurational_work.ipynb) | Protein kinase A (1ATP) from MolSysMT |
| How many openings did we observe if some structures could not be measured? | [Count access along a branching sample](pocket_access.ipynb) | Four proposals and one reference |
| How can I compare contact regions at equal total added stiffness? | [Reinforce two regions](matched_reinforcement.ipynb) | 1TCD from MolSysMT |
| What changes if I remove just one binding partner? | [Keep ATP and the ions while removing a peptide](partner_response.ipynb) | 1ATP from MolSysMT |
| How can I compare two partner effects when a site is missing? | [Match the two sides of an interface](partner_effects.ipynb) | 1TCD from MolSysMT |
| Which contacts change after a substitution? | [Separate lost contacts from weakened springs](contact_changes.ipynb) | 1VII from MolSysMT |
| Does a substitution change the effect of a peptide? | [Measure receptor pair fluctuations in four networks](partner_fluctuations.ipynb) | 1ATP from MolSysMT |
| Do two substitutions act additively? | [Compare contact weights and a peptide effect across eight graphs](partner_mutation_cycle.ipynb) | 1ATP from MolSysMT |
| Where does the departure from additivity arise? | [Separate changes in springs, relaxation and inversion](mutation_cycle_decomposition.ipynb) | Five nodes with known pair responses |
| Does the sign of a mutation cycle depend on the model? | [Compare contact rules on matched pairs](mutation_cycle_robustness.ipynb) | Three contact rules and one missing calculation |
| Does a simpler partner preserve the receptor response? | [Compare a peptide, its Cα nodes and local reinforcement at equal weight or stiffness](partner_representations.ipynb) | 1ATP from MolSysMT |
| Which local rotations are visible to a Cα model? | [Follow a bond direction](local_direction.ipynb) | Three prescribed structures |
| How large is the error from a linearized rotation? | [Check a small-rotation approximation](linear_rotation.ipynb) | Six prescribed turns |
| How far can a single node move at a fixed RMS? | [Measure mode amplitudes](modal_amplitudes.ipynb) | Three modes of 1TCD from MolSysMT |
| Which sites should I inspect first? | [Rank local changes](inspect_triangles.ipynb) | Both signs of a mode on 1TCD |
| How do I compare mixtures and allocate checks? | [Mix modes at a fixed RMS](mode_mixtures.ipynb) | Two and three modes on 1TCD |

For larger examples in a source checkout, see `devguide/examples.md`.
The catalogue connects each question with its scripts, input requirements,
numerical checks and limits on interpretation.
The [refinement workflow](../models/analysis_workflows.md#follow-retained-motion-through-refinement)
extends the pocket-access recipe with an independently relaxed parent.

```{toctree}
:maxdepth: 1
:hidden:

Test1
spanning_trees
tree_path_changes
atomic_distance
ligand_frequencies
interface_sensitivity
sampled_motion
partner_mobility
anchored_scans
configurational_work
pocket_access
matched_reinforcement
partner_response
partner_effects
contact_changes
partner_fluctuations
partner_mutation_cycle
mutation_cycle_decomposition
mutation_cycle_robustness
partner_representations
local_direction
linear_rotation
modal_amplitudes
inspect_triangles
mode_mixtures
```
