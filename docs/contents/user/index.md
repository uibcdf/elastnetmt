# User guide

## Quickstart guide

If you are wondering what ElastNetMT can do for you, start with the [Quickstart
in the Showcase](../showcase/Quickstart.ipynb) for a hands-on first
look. The [analysis guide](models/analysis_workflows.md) covers the public
network, response and conformational workflows.

## Compare paths between two sites

Use a weighted GNM to [compare direct and indirect connections](cookbook/spanning_trees.ipynb).
Check the [contact probabilities and path coverage](models/analysis_workflows.md#compare-routes-in-a-weighted-spanning-tree-ensemble)
before comparing spring laws.
To [find all short routes and compare two models](models/analysis_workflows.md#find-and-compare-routes-between-two-sites),
try the [villin F47G example](cookbook/tree_path_changes.ipynb). It
separates lost contacts from changes on surviving paths.

## Measure the effect of a binding partner

[Compare the same receptor with and without a partner](models/analysis_workflows.md#remove-one-partner-at-fixed-geometry)
on an existing network. In the [1ATP recipe](cookbook/partner_response.ipynb),
remove a peptide while keeping ATP and two ions, map the response to
residue labels and compare the changes at two contact cutoffs.

To [compare partner effects across receptor variants](models/analysis_workflows.md#compare-partner-effects-across-receptor-variants),
bring two results and a map of equivalent receptor atoms. The
[1TCD recipe](cookbook/partner_effects.ipynb) shows how one missing site
affects the choice of perturbation sources.

To [compare two contact graphs](models/analysis_workflows.md#compare-contact-changes-and-local-perturbations),
use the [villin example](cookbook/contact_changes.ipynb). Check the atom
map and replay the changes from a substitution on the original network.

To [measure how a substitution changes a partner's effect on relative motion](models/analysis_workflows.md#compare-partner-effects-on-pair-fluctuations),
follow the [four networks of 1ATP](cookbook/partner_fluctuations.ipynb).
Compare a reference and a variant with and without the same peptide.
For two substitutions, [measure a double substitution cycle](models/analysis_workflows.md#measure-a-double-substitution-cycle)
and [check additivity of the individual springs](cookbook/partner_mutation_cycle.ipynb).
If the cycle is nonzero, [separate the effects of springs, relaxation
and inversion](cookbook/mutation_cycle_decomposition.ipynb) in a GNM.
Then [check the sign across model settings](cookbook/mutation_cycle_robustness.ipynb)
and see which observations remain when you require all three contributions.

To [compare different representations of a partner](models/analysis_workflows.md#compare-partner-representations),
use the same prepared complex and deletion control. The [peptide example](cookbook/partner_representations.ipynb)
compares heavy atoms, Cα nodes and local reinforcement. Inspect the
response at each receptor site and compare matching total interface
weight with [matching effective stiffness](models/analysis_workflows.md#match-effective-stiffness-after-relaxation).

## From a mode to a local direction

1. [Generate an ANM displacement](models/anm/Test_ANM.ipynb) and check
   its physical amplitude on the model nodes.
2. [Carry a bond with three nodes](cookbook/local_direction.ipynb).
   See which part of a local turn a Cα triangle can recover.
3. [Check the small-rotation approximation](cookbook/linear_rotation.ipynb).
   Vary the amplitude and distinguish a rigid turn from interpolation
   along a Cartesian displacement.
4. [Compare RMS and maximum displacement](cookbook/modal_amplitudes.ipynb)
   on the same three modes. Set a peak limit and check both signs.
5. [Choose sites for closer inspection](cookbook/inspect_triangles.ipynb)
   by measuring how the sides of each three-node neighbourhood change.
6. [Mix two or three modes](cookbook/mode_mixtures.ipynb), verify the
   achieved RMS and compare two ways to share an inspection budget.

These checks isolate two sources of error, the choice of nodes and the
approximation used to carry a direction. Predicting an experimental
observable also requires a model for the motions themselves.

## Sections

::::{grid} 3

:::{grid-item-card} Introduction
:columns: 4
:link: intro/index
:link-type: doc
Get familiar with ElastNetMT’s principles and **installation
steps**.
:::

:::{grid-item-card} Models
:columns: 4
:link: models/index
:link-type: doc
Explore the different elastic network models offered by ElastNetMT.
:::


:::{grid-item-card} Cookbook
:columns: 4
:link: cookbook/index
:link-type: doc
Practical “recipes” and short examples to solve common tasks and real-world scenarios.
:::

::::

```{eval-rst}
.. toctree::
   :hidden:

   intro/index.md
   models/index.md
   cookbook/index.md
```
