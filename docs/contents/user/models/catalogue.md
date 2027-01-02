# Elastic network models in ElastNetMT

Choose a model by the observable and the available calibration. Use a common
node selection, cutoff, structure and boundary when comparing implementations.

| Scientific question | Python entry point | Studio access | What to report |
| --- | --- | --- | --- |
| Which nodes fluctuate together? | `GaussianNetworkModel`, `AnisotropicNetworkModel` | Model, Modes, Response | Node map, boundary, cutoff and positive mode window |
| Which contacts and routes connect two sites? | [`spanning_tree_statistics`](analysis_workflows.md#compare-routes-in-a-weighted-spanning-tree-ensemble) | Results opens Python archives | Spring weights, tree entropy, path probabilities and coverage |
| Which short routes are gained or lost? | [`find_spanning_tree_paths` and `compare_spanning_tree_paths`](analysis_workflows.md#find-and-compare-routes-between-two-sites) | Results opens both archive types | Length bound, search selection, atom map, absolute probabilities and shared routes |
| How does a site restraint change configurational work? | [`site_restraint_work`](analysis_workflows.md#measure-configurational-work-after-restraining-a-site) | Results opens Python archives | Site, spring law, mode count, neighborhood, temperature and signed work |
| How does the environment affect a subsystem? | `reduce`, `get_relaxed_modes`, `rigid_blocks`, explicit-environment models | VSA, RTB and implicit membrane in Model | Retained atoms, relaxed environment or block membership |
| What changes when one partner is present? | [`compare_partner_response`](analysis_workflows.md#remove-one-partner-at-fixed-geometry) | Python | Receptor, removed nodes, retained components, normalization and paired changes |
| Does a receptor variant change the partner effect? | [`compare_partner_effects`](analysis_workflows.md#compare-partner-effects-across-receptor-variants) | Python | Atom correspondence, four matched responses, shared counts and missing sites |
| Which springs change and how does the network respond? | [`compare_contact_changes` and `perturb_contacts`](analysis_workflows.md#compare-contact-changes-and-local-perturbations) | Python | Mapped pairs, losses, gains, weight changes and mean-square relative motion |
| Does a variant change how a partner affects relative motion? | [`compare_partner_fluctuations`](analysis_workflows.md#compare-partner-effects-on-pair-fluctuations) | Python | Four graphs, contact changes, aligned receptor pairs and signed differences |
| How does the double substitution compare with the sum of two single changes? | [`compare_partner_mutation_cycle`](analysis_workflows.md#measure-a-double-substitution-cycle) | Python | Eight graphs, shared sites, raw spring weights and three fluctuation cycles |
| Which step contributes to the departure from additivity? | [`decompose_mutation_cycle`](analysis_workflows.md#separate-the-sources-of-a-mutation-cycle) | Python | Full-mode GNM, effective receptor stiffness and two predictions for each double |
| Which conclusions survive changes in the model? | [`summarize_mutation_cycle_robustness`](analysis_workflows.md#check-mutation-cycles-across-model-settings) | Python | Paired configurations, signed ranges, missing predictions, reversals and measured zeros |
| How much partner detail does the model need? | [`compare_partner_representations`](analysis_workflows.md#compare-partner-representations) | Python | Mobile nodes, interface contacts, total weight, relaxed stiffness, reinforced edges and coverage |
| What do additional interactions change? | Generalized ANM, tensorial ANM, spring laws and prepared ENCoM | Generalized and tensorial in Model | Spring law, term units and contact source |
| How does a fitted force or partition compare across sites? | `fit_directional_response`, `dynamic_domains` | Results opens Python archives | Mapped site, rank or membership, and normalization |
| Which law recovers observed motion? | `compare_empirical_dynamics`, `compare_spring_laws` | Results opens Python archives | Per-replicate scores, baseline and paired uncertainty |
| Which internal movements preserve covalent geometry? | `torsional_modes`, `sample_torsional_modes`, `sample_torsional_directions`, `screen_sampled_geometry` | Results opens sampled structures | Chemical state, quartets, angular budget and achieved geometry |

Use the result's `save(path)` method and reopen it with `enm.load_result(path)`
or **Studio → ElastNetMT → Results → Open archive**. Stored contact-force
fits retain the identities of both endpoints. Vibrational spectra keep
their frequencies in Hz and their nodal masses. Torsional spectra can be
reused for sampling on the original covalent state and geometry. Fitted
heterogeneous springs can be reused on the original contact set.

GNM and ANM have independent numerical controls. ENCoM has matched
prepared-surface controls. Heterogeneous fitting and multiscale springs
need evaluation for the system and observable under study.
[Analysis workflows](analysis_workflows.md)

## 1. Gaussian network model (GNM)

GNM uses a weighted contact Laplacian with one scalar degree of freedom per
node. It describes isotropic fluctuations, correlations and relative
flexibility. With suitable experimental B factors, the model can fit the
scale of its fluctuation profile.

**Try it.** Select **Gaussian network (GNM)** in Studio or use
`GaussianNetworkModel(...)` in Python. On 181L, inspect the scalar mode colors
and the fluctuation profile. The cutoff defaults to 7 Å in the Python
constructor, while the Studio form starts at 12 Å for both GNM and ANM.

**Read.** Bahar, Atilgan and Erman (1997) derive the fluctuation model and
compare it with crystallographic data. [GNM paper](https://doi.org/10.1016/S1359-0278(97)00024-2)

## 2. Anisotropic network model (ANM)

ANM uses central springs and a Cartesian Hessian with three coordinates per
node. Its modes give the directions and relative amplitudes of collective
motion. A well-constrained isolated network has six rigid-body zero modes.
The default normalized springs give eigenvalues in model units.

**Try it.** Select **Anisotropic network (ANM)** in Studio or use
`AnisotropicNetworkModel(...)`. Draw the lowest modes and generate structures
along a signed combination of modes.

**Read.** Atilgan et al. (2001) derive the directional model and compare
predicted fluctuation directions with experimental data. [ANM paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC1301252/)
Eyal, Yang and Bahar (2006) assess how ANM parameter choices, including
the cutoff, affect predicted protein motions. [Systematic evaluation of ANM](https://academic.oup.com/bioinformatics/article/22/21/2619/251345)

## 3. Relaxed subsystems and vibrational subsystem analysis (VSA)

Partition a network into retained nodes and an environment. Eliminating the
environment by Schur complement gives the effective stiffness felt by the
retained nodes after the environment relaxes. Supplying per-node masses also
accounts for the inertia of that displaced environment. Study how the same
sites behave in the full, relaxed and isolated networks.

**Try it.** Select **Relaxed subsystem (VSA)** to reduce an ANM in Studio. In
Python, use `model.reduce(nodes, masses=...)` on GNM or ANM. For a few low modes
with static relaxation on supported finite-cutoff networks, use
`model.get_relaxed_modes(nodes, n_modes)`. [Subsystem examples](analysis_workflows.md#calculate-low-modes-of-a-relaxed-subsystem)

**Read.** Woodcock et al. (2008) derive the effective force and mass matrices
and explain the circumstances in which environmental inertia matters.
[VSA paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC2676147/)

## 4. Rotation and translation of blocks (RTB)

Project an ANM onto rigid-body motions of defined groups of nodes. Each
block contributes its independent translations and rotations. A rigid
partition makes it possible to ask which low modes survive when internal
deformation within each block is suppressed.

**Try it.** Select **Rigid blocks (RTB)** and enter a partition of model node
positions in Studio. In Python, call `rigid_blocks(model, blocks)` with an
isolated ANM and a disjoint partition covering all nodes. Compare the
low-mode subspaces of the full and block models on the same atom mapping.

**Read.** Tama et al. (2000) evaluate how block size affects the low normal
modes of proteins. [Building-Block Approach for Determining Low-Frequency Normal Modes of Macromolecules](https://web.stanford.edu/class/sbio228/public/readings/Molecular_Simulation_II_Lecture5/Tama_PRO_00_Normal_Modes.pdf)

## 5. Generalized ANM

Add harmonic distance, angle, torsion or curvature terms about their
values in the reference structure. Each term specifies ordered model
node positions and a weight. Setting `backbone=True` requires a
consecutive peptide path assigned by MolSysMT. The model uses unwrapped,
nonperiodic coordinates.

**Try it.** Select **Generalized ANM** and enter the terms in Studio. In
Python, pass `HarmonicTerm` objects to `GeneralizedAnisotropicNetworkModel`.
Start by adding one term so its effect on the spectrum is easy to trace.

**Read.** Srivastava et al. (2012) give a published example of adding angular
and twist contributions to an ANM energy. ProDy's generalized ANM is the
software reference for the configurable formulation. [Tensorial energy paper](https://doi.org/10.1002/prot.24153) · [Pinned ProDy reference](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/generalized_anm.py)

## 6. Tensorial elastic network model

Start from an isolated ANM with uniform central springs. Add bending
terms for pairs of contacts sharing a Cα and twist terms along consecutive
Cα quartets linked by assigned peptide bonds. The bending and twist ratios
`B/γ` and `K/γ` have squared-length units. Setting both to zero recovers
the underlying ANM on the same nodes.

**Try it.** Select **Tensorial ANM** in Studio or use `TensorialNetworkModel`.
On 181L, use the same 8 Å cutoff for the base ANM, bending-only model and
bending-plus-twist model. Try a ratio of `1 angstrom**2` for each enabled
term. Use the complete spectrum for this comparison.
[Tensorial example](analysis_workflows.md#build-a-tensorial-network)

**Read.** Srivastava et al. (2012) give the energy and discuss how the added
terms affect the modes. Start with Eq. 1 when comparing formulations.
[Tensorial elastic network model for protein dynamics](https://doi.org/10.1002/prot.24153)

## 7. Implicit membrane ANM (imANM)

Represent a membrane by an oriented slab. The model reinforces the
in-plane components of springs whose endpoints are in the slab.
The slab bounds, normal and reinforcement scale determine how the
membrane changes the directional modes.

**Try it.** Select **Implicit membrane ANM** in Studio or use
`ImplicitMembraneANM(..., slab=..., normal=..., scale=...)` in Python.
Use an oriented membrane protein and compare it with the corresponding
ANM. A scale of 1 gives a reference with the reinforcement disabled.

**Read.** Lezon and Bahar (2012) compare membrane models and examine how
they change the motions of the glutamate transporter GltPh.
[Membrane ANM paper](https://doi.org/10.1016/j.bpj.2012.02.028)

## 8. GNM and ANM with explicit environments (exGNM and exANM)

Add prepared environment nodes in the same Cartesian coordinates as the
system of interest. Build contacts across the combined system and reduce
the operator onto the original nodes with either fixed or relaxed environment
motion. GNM gives scalar fluctuations and ANM retains directional motions.
In the relaxed model optional masses account for displaced environment inertia.

**Try it.** Use `explicit_environment(model, environment, ...)` in Python
with an isolated GNM or ANM and a built-in spring law. Prepare the
environment with MolSysMT. For Cartesian sampling, set
`retain_environment=True` to retain the environment coordinates in the output.
Set `environment_motion="fixed"` for a fixed-contact control.
For an oriented membrane lattice, `prepared_membrane` saves the sites and
orientation together, and `explicit_membrane` couples the saved lattice.
For a PDB with explicit crystal symmetry, use
[`crystal_environment(model, lattice_shell=2)`](analysis_workflows.md#compare-crystal-contacts-with-an-isolated-network)
with a MolSysMT version that provides crystal neighbors. The default keeps
the neighboring sites fixed.
[Environment implementation](https://git.uibcdf.org/MolI/elastnetmt/src/branch/main/elastnetmt/variants.py)

**Read.** Lezon and Bahar describe explicit and implicit membrane modeling.
The ProDy tutorial shows how the explicit membrane version is assembled and
reduced. [Membrane ANM paper](https://doi.org/10.1016/j.bpj.2012.02.028) · [ProDy exANM tutorial](https://www.bahargroup.org/prody/tutorials/membrane_anm/exanm.html)
Kondrashov et al. compare models of contacts and motion in protein crystals.
[Crystal-environment ENMs](https://doi.org/10.1016/j.bpj.2008.10.010)

## 9. Internal-coordinate ANM modes

Project a Cartesian ANM onto the displacements induced by independently
rotatable covalent torsions. The model uses MolSysMT to identify covalent
blocks and to apply finite changes. Use `torsional_modes` followed by
`sample_torsional_modes` to mix signed directions. Starting from prepared
chemistry, `refine_mode_path(..., initialization="proposal", independent=True)`
uses the finite structures as the actual initial coordinates.
[iMod paper](https://doi.org/10.1093/bioinformatics/btr497)

Use `masses=` for a kinetic metric and `modes.frequencies(spring_constant)`
for frequencies calibrated in Hz. Finite structures use a Cartesian fit on
the modeled atoms.

## 10. Prepared-contact ENCoM

`PreparedENCoM` combines peptide stretching, bending and torsion terms with
longer-range interactions weighted by typed atomic contact surfaces. Use
`encom_contact_coefficients` to aggregate prepared directed atomic areas to
the Cα axis, or pass a B matrix prepared by a reference implementation. The
contact convention and reference atom axis matter when comparing models.
[Frappier and Najmanovich](https://doi.org/10.1371/journal.pcbi.1003569) ·
[NRGTEN](https://doi.org/10.1093/bioinformatics/btab189)

## 11. GNM on genomic Hi-C contacts

Use measured contact weights as springs connecting chromosome bins. The
Kirchhoff operator is the weighted graph Laplacian with self contacts
removed. The result labels each bin by assembly, chromosome and genomic
interval. It reports mobility, correlations and expected walk times.
[Chromosomal GNM](https://doi.org/10.1093/nar/gkx172) · [Hi-C workflow](analysis_workflows.md#analyze-gnm-observables-on-hi-c-contacts)

## Spring-law variants of GNM and ANM

### Uniform springs

All contacts within the cutoff get the same relative weight. Use this as
the baseline for testing distance, sequence or structure effects. Studio
labels it **Uniform** and Python accepts a positive constant in `spring`.
Tirion (1996) is a starting point for the single-parameter harmonic
approximation. [Tirion's atomic elastic network](https://doi.org/10.1103/PhysRevLett.77.1905)

### Distance-dependent springs with a finite cutoff

`InversePowerSpring(exponent=...)` makes nearer contacts stiffer, with
weight proportional to `(reference_distance / distance)**exponent`.
The cutoff still determines which contacts exist. In Studio use **Inverse
distance squared** for the default exponent of 2. Yang, Song and Jernigan
(2009) discuss how the exponent changes the range of mechanical coupling.
[Distance-weighted ENM paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC2718344/)

### Parameter-free GNM and ANM (pfGNM and pfANM)

Use all node pairs with inverse-square distance weighting. This removes
the finite distance cutoff. In Python call `.parameter_free(...)` on either
model class. In Studio combine **Cutoff** `all` with **Inverse distance squared**.
Compare the low modes and fluctuation profiles with your finite-cutoff
baseline. [Yang, Song and Jernigan (2009)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2718344/)

### Atomic distances in mixed-resolution networks

`AtomicDistanceSpring` sums an exponential distance law over atomic pairs
assigned to two distinct model nodes. A coarse residue node represents
selected atoms in its group. An atomistic ligand node represents only
its own atom. The [mixed-resolution workflow](analysis_workflows.md#use-atomic-distances-in-a-mixed-resolution-network)
uses the same weights in GNM and ANM.

### Sequence-dependent springs

`SequenceSpring` reinforces contacts connected by short paths of assigned
peptide bonds within the same chain. It uses the topology to follow chain
breaks and by default reinforces directly linked residues by a factor of
10. In Studio choose **Strengthen peptide neighbors**. Lezon and Bahar
provide context for the effects of stronger local interactions. ProDy's
spring code is the direct software reference for the weighting rule.
[Lezon and Bahar (2010)](https://doi.org/10.1371/journal.pcbi.1000816) · [ProDy spring code](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/gamma.py#L35)

### Secondary-structure-dependent springs

`SecondaryStructureSpring` reinforces protein Cα contacts according to
peptide links, continuous helices and contacts between distinct β strands.
The peptide rule takes precedence. Other contacts keep the base weight.
MolSysMT can assign DSSP on the reference structure, or Python can accept
preassigned codes. In Studio choose **Secondary-structure weights**.
Read Kabsch and Sander for the DSSP assignment and compare the
spring rules with ProDy's `GammaStructureBased`.
[DSSP paper](https://doi.org/10.1002/bip.360221211) · [ProDy spring code](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/gamma.py#L35)

### Atomic contacts between groups

`AtomicContactSpring` assigns a spring between two modeled groups when
at least one pair of contributing atoms lies within the atomic cutoff.
Use one node per group, `cutoff="all"` on the model, and a positive length
on the spring. Choose `weighting="binary"` for presence or `"count"` for
multiplicity. The default includes heavy atoms. Cα nodes still define the
directions of ANM springs. The [comparison example](analysis_workflows.md#compare-residue-contacts-and-atomic-contact-counts)
uses the contact principle of [Erman (2022)](https://doi.org/10.1088/1478-3975/ac50ba)
with explicit local choices for atom coverage and distance.

### Local reinforcement of an interface

`FootprintSpring` spreads a fixed total increment evenly over existing
contacts inside a set of selected source atoms. Use it to compare locations
or to measure how much of a mobile partner's effect a local stiffness
change reproduces. The [matched weight example](analysis_workflows.md#compare-reinforcement-at-different-sites)
adapts the [AlloMT partner comparison](https://git.uibcdf.org/MolI/allomt/issues/41).

### ED-ENM, typed radii and multiscale kernels

- `EDENMSpring` combines a short peptide-path law with a spatial
  inverse-power law for more distant residue pairs.
  [Orellana et al.](https://doi.org/10.1021/ct100208e)
- `TypedRadiusSpring` admits pairs strictly inside the sum of their
  atom-name radii. Use `candidate_cutoff` to cover the configured types.
  [ProDy spring code](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/gamma.py)
- `MultiscaleSpring` combines exponential or Lorentz kernels at several
  lengths. Compare the prototype against the uniform and inverse-square
  baselines on a common atom axis. [Xia, Opron and Wei](https://doi.org/10.1063/1.4936132)
- `fit_heterogeneous_springs` is an experimental calibration to pair-distance
  variances. Inspect the optimization status and sensitivity before using the
  fitted weights. [Lyman, Pfaendtner and Voth](https://doi.org/10.1529/biophysj.108.139733)

### Custom contact weights

Python GNM and ANM accept a `spring` callable. It receives a quantity of
contact distances and pairs of source atom indices, and returns one
dimensionless weight per contact. Use this to test a proposed weighting
rule on a fixed set of contacts. Lezon and Bahar give a published example
of studying stiffness beyond native contact topology.
[Lezon and Bahar (2010)](https://doi.org/10.1371/journal.pcbi.1000816)

## Resolution and boundary variants

### Cα or atomic nodes

Use the `selection` argument or the Studio **Nodes** field to choose Cα
atoms, a subset of atoms or an atomic representation. Each selected atom
is a node. When comparing resolutions, evaluate the predictions on a
shared set of sites. Tirion introduced the atomic single-parameter model.
Atilgan et al. describe the Cα directional representation.
[Tirion (1996)](https://doi.org/10.1103/PhysRevLett.77.1905) · [Atilgan et al. (2001)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1301252/)

### Isolated or periodic networks

Set `pbc=False` for an isolated model. With `pbc=True` and a defined box,
GNM and ANM use minimum-image contact distances, and ANM uses the
corresponding vectors for its spring directions. In Studio use **Use
periodic box**. Riccardi et al. discuss how crystal environments and
boundary assumptions change the predicted fluctuations.
[Riccardi, Cui and Phillips (2009)](https://doi.org/10.1016/j.bpj.2008.10.010)

## Applications and further reading

### Perturbation-response scanning (PRS)

PRS applies a force at one source node at a time and records the response
at the receiver nodes. In Studio, **Response → Calculate PRS** uses the active
network and its solved modes. On 181L, compare the receiver profiles for
Ala99 and Met102. Inspect each source separately before interpreting their
mean sensitivity. [Interpreting PRS results](analysis_workflows.md#interpret-the-response)

- **Canan Atilgan and Ali Rana Atilgan (2009).** The original PRS paper
  explains the residue-by-residue force scan, the magnitude and direction
  of the response, and its application to iron release. *PLOS Computational
  Biology* 5(10), e1000544. [Perturbation-Response Scanning Reveals Ligand Entry-Exit Mechanisms of Ferric Binding Protein](https://doi.org/10.1371/journal.pcbi.1000544)
- **Ikeguchi et al. (2005).** Read this for the linear-response theory that
  connects an applied perturbation to a structural displacement.
  [Protein Structural Change Upon Ligand Binding](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.94.078102)
- **Atilgan et al. (2010).** Compare the predicted response with a measured
  conformational change and see how its agreement depends on the source
  residue and force direction.
  [Manipulation of Conformational Change in Proteins by Single-Residue Perturbations](https://pmc.ncbi.nlm.nih.gov/articles/PMC2913187/)
- **Abdizadeh et al. (2015).** A case study that uses PRS and molecular dynamics
  to examine how subtilisin responds to inhibitor binding.
  [Perturbation response scanning in subtilisin](https://www.tandfonline.com/doi/full/10.3109/14756366.2014.979345)

### Dynamic flexibility and coupling (DFI and DCI)

Use `response.dfi()` to study relative flexibility across the selected
receivers. Use `response.dci(functional_atoms=...)` to compare a receiver's
response to selected functional sources with its response across all
included sources. [Interpretation and normalization](analysis_workflows.md#interpret-the-response)

- **Gerek, Kumar and Ozkan (2013).** Introduces DFI and tests it against
  functional and evolutionary patterns in human proteins.
  [Structural dynamics flexibility informs function and evolution at a proteome scale](https://pmc.ncbi.nlm.nih.gov/articles/PMC3673471/)
- **Kumar, Glembo and Ozkan (2015).** Uses DCI to examine the coupling of
  ferritin residues to functional sites.
  [The Role of Conformational Dynamics and Allostery in the Disease Development of Human Ferritin](https://pmc.ncbi.nlm.nih.gov/articles/PMC4576160/)

### Residue and pocket perturbations (ESSA and APOP)

`scan_residues` measures changes in the low-mode spectrum under local residue
perturbations. `scan_pockets` evaluates how stiffening contacts at a candidate
pocket changes low modes, and can use a pocket's local hydrophobic density in
the ranking. [Pocket scan example](analysis_workflows.md#compare-pocket-perturbations)

- **Kaynak, Bahar and Doruker (2020).** Introduces ESSA and shows how residue
  scores can be aggregated over pockets.
  [Essential site scanning analysis](https://doi.org/10.1016/j.csbj.2020.06.020)
- **Kumar et al. (2023).** Introduces APOP for prioritizing candidate allosteric
  pockets in proteins and their biological assemblies.
  [Predicting allosteric pockets in protein biological assemblages](https://academic.oup.com/bioinformatics/article/39/5/btad275/7146498)

### Conformational exploration with normal modes

Use `traverse_modes` and `sample_modes` to explore displacements on one model.
For iterative exploration with modes recalculated along the path, see
`adaptive_anm` and `sample_conformations`.
[Mode traversals and sampling](analysis_workflows.md#traverse-or-sample-selected-modes)

- **Suhre and Sanejouand (2004).** ElNémo illustrates how low-frequency modes
  can be visualized as motions or used to generate alternative structures.
  [ElNémo](https://pmc.ncbi.nlm.nih.gov/articles/PMC441506/)
- **Yang, Májek and Bahar (2009).** Introduces adaptive ANM and illustrates
  successive updates to the normal modes along a path between known structures
  of GroEL. [Allosteric Transitions of Supramolecular Systems Explored by Network Models](https://doi.org/10.1371/journal.pcbi.1000360)
- **Kurkcuoglu et al. (2016).** ClustENM provides a reference for generating
  structures from combinations of low modes and using clustering and energy
  minimization to carry representatives into later generations.
  [ClustENM](https://pubs.acs.org/doi/10.1021/acs.jctc.6b00319)
- **Kaynak et al. (2021).** ClustENMD uses short molecular dynamics
  trajectories to relax selected representatives before the next generation.
  [ClustENMD](https://doi.org/10.1093/bioinformatics/btab496)

## Suggested study order

1. Use 181L with one Cα selection and an explicit cutoff. Start with GNM
   fluctuation profiles and ANM displacement directions.
2. Hold the geometry and cutoff fixed while comparing spring laws.
   Compare the all-pair variants in a separate pass.
3. Add bending and twist to the same ANM. Then test how VSA and RTB
   change the modes under different choices of subsystem or block partition.
4. Compare implicit and explicit environments on an oriented membrane
   protein such as the GltPh structure used in the membrane paper.
5. Return to the 181L ANM to compare PRS receiver profiles and explore a
   signed combination of low modes on the same reference structure.

The source records references with Ackredit during supported analyses.
For the RTB and membrane papers, this guide uses the published titles
associated with the catalog's existing PMIDs. [Attribution catalog](https://git.uibcdf.org/MolI/elastnetmt/src/branch/main/elastnetmt/_ackredit.py)
