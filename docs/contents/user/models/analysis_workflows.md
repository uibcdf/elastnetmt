# Analyse an elastic network

Build a model once, then request modes, fluctuations and responses on the same
molecular node axis. Rust runs assembly, response and reduction kernels. The default
diagonalizes the complete dense operator through NumPy LAPACK. Select
`engine="rust"` for the portable, serial Faer eigensolver. See
{download}`the native build documentation <../../../../rust/README.md>` for its numerical
and memory characteristics.

```python
from elastnetmt import AnisotropicNetworkModel, attribution

model = AnisotropicNetworkModel(
    "structure.pdb",
    selection='atom_name == "CA"',
    cutoff="12 angstrom",
    pbc=False,
)

with attribution():
    response = model.perturbation_response(sources=[0, 8, 15])
    displacement = model.respond_to_force([[1, 0, 0]], sources=[8])

print(model.node_map())
print(response.effectiveness)
response.plot()
response.save("response.npz")
```

Node positions are zero-based positions on the model axis. Methods also accept
MolSysMT selection expressions. Result objects retain their source atom indices
and the original structure position. Set `pbc=False` for an isolated assembly.
The default `pbc=True` applies minimum images when the input has a box.

For a dense GNM or ANM, `response.metadata` records `engine_requested`,
`assembly_engine` and `solver`. The `vectorized` and `parallel` settings build
the base matrix with NumPy and Numba respectively, including weighted and
periodic edges. The `gpu` setting builds it with NumPy and solves it with CuPy.

Use `model.spring = 2.0` followed by `model.calculate_contacts()` to change
the spring law. Until the rebuild succeeds, `model.spring_parameters` and
all results refer to the previous network. The cached contacts, atom
indices and eigenpairs are read-only. Use `model.get_force_constant_matrix()`
for an independent matrix.

When several modes share an eigenvalue, a solver can choose different bases
for the same subspace. For covariance, fluctuations, B factors and perturbation
responses, choose an `n_modes` that includes the whole final cluster. Cutting a
cluster raises `ArgumentError`. Use `n_modes="all"` for the full positive
spectrum or inspect `mode_convergence` for flagged boundaries.

## Directional perturbations and dynamic domains

Pass plain numerical forces in normalized spring units to `respond_to_force`,
`directional_response` and `sample_force_response`. Quantities with physical
units raise `ArgumentError`. The amplitudes for sampled structures still
require units of length.

Use `directional_response` for independent force trials at each source.
`fit_directional_response` finds the minimum-norm force at each source for
the specified receiver displacement. The fit also accepts a target system
and an explicit reference-to-target atom map.

```python
import elastnetmt as enm

with enm.attribution():
    scan = enm.directional_response(
        model, [[1, 0, 0], [0, 1, 0]], sources=[0, 8], n_modes=20,
        include_vectors=True,
    )
    vector = enm.pyunitwizard.quantity(scan.displacements[0, 0], "nm")
    fit = enm.fit_directional_response(model, vector, n_modes=20)

print(fit.overlap, fit.residual_rms_nm)
fit.save("force-fit.npz")

domains = enm.dynamic_domains(model, 3, cutoff="10 angstroms", n_modes=20)
rtb = domains.rigid_blocks(model)
```

Each scan vector is in receiver-node order and normalized model units. The
example assigns a length scale to one vector as an inverse-fit target.
The best-fit force uses the corresponding normalized force scale. Use
`fit_contact_forces(model, vector, pairs=[[0, 8]])` when you want a balanced
pair of forces on an active contact. A positive fitted coefficient pulls
the two nodes apart along the reference contact vector. For a
disconnected affinity graph, supply one domain count per component or use
`n_domains="auto"` with a `max_domains` bound. The automatic count uses the
largest normalized Laplacian eigengap in each component.

## Compare pocket scores from ESSA, ESSA2 and APOP

Give `rank_essa_pockets` a residue scan from `scan_residues` or `scan_essa2`
and a TopoMT topography attached to the same source structure. A plain mapping
from pocket labels to original MolSysMT `group_index` values also works.
Each scored group contributes once. The result preserves raw local hydrophobic
density, both scores and the groups that went into each score.

```python
from elastnetmt import rank_essa_pockets, scan_pockets, scan_residues

residues = scan_residues(gnm, nodes=[3, 5, 8, 10])
ranking = rank_essa_pockets(residues, topography)
print(ranking.by_maximum, ranking.by_median)
ranking.save("essa-pocket-ranking.npz")

apop = scan_pockets(gnm, topography, apop_preset="reference")
```

The named APOP settings select the reference program's five reference modes
and nine candidates, the published window of five and fifteen, or five and
fifteen with ElastNetMT's one-to-one matching. For a reference run supply an
isolated unit-spring Cα GNM with a 10 Å cutoff. The reference program and
ElastNetMT both support explicitly changing that cutoff.

## Measure access along branches of a sampled ensemble

Start with separate evidence for localization, probe clearance and access
from the exterior. `evaluate_pocket_localization` takes a ranked list of
candidate measurements from a detector such as TopoMT. Match lining residues
on a common axis before computing their Jaccard index. Measure centroid
distances in one aligned frame. A single candidate must pass both tests.

```python
import elastnetmt as enm

ranked = [dict(rank=1, distance_angstrom=3.2, lining_jaccard=0.42)]
site = enm.evaluate_pocket_localization(
    ranked, top_k=3, distance_tolerance="5 angstrom", min_lining_jaccard=0.30,
    center_margin="-0.3 angstrom",
)
assert site["localization"] == "hit" and not site["probe_fits_center"]
assert site["access_state"] == "unknown"
```

The signed margin is the minimum distance from the reference center to
an atomic surface, minus the probe radius. This describes one point.
Supply `access_state` only with independent path evidence for the same
site, structure, view and probe. An unavailable ranking (`None`) remains
unknown. A completed search with zero candidates (`[]`) is a miss.

After matching one site with a fixed probe and view, use the
`parents` array of `SampledConformations`. Supply each structure index
once, even when a site has two mouths. Here the measurement of structure
2 failed. Its child 3 still has an independent site assignment.

```python
from elastnetmt import summarize_sampled_access

parents = [-1, 0, 0, 2, 1]
observations = {0: "closed", 1: "open", 3: "open", 4: "closed"}
result = summarize_sampled_access(parents, observations)
assert result["counts"] == {"open": 2, "closed": 1, "unknown": 1}
assert result["open_fraction_bounds"] == [0.5, 0.75]
print(result["transitions"])
```

The reference contributes to transitions only. Both edges touching
structure 2 are unknown. Pass `unresolved_edges=[(1, 4)]` if the
correspondence on that edge is uncertain despite two measured endpoints.
These fractions describe the submitted sample. Estimating a population
requires a separately justified sampling distribution.

To compare the same site before and after refinement or in two occupancy
views, pass the shared parents and both observation tables to
`enm.compare_sampled_access(parents, first, second)`. The paired difference
uses structures measured in both views. The bounds allow every unmeasured
outcome, including observations missing on opposite sides. The
[branch example](../cookbook/pocket_access.ipynb) also counts persistence
among structures open in the first view. Check exclusion by an occupied
ligand separately from the connectivity of a free center to the exterior.

## Compare routes in a weighted spanning tree ensemble

Which contacts occur most often when the network has to connect all
nodes without cycles? How much of the connection between two sites
follows a specific route? Start with the
[Trp-Cage example](../cookbook/spanning_trees.ipynb).

```python
import elastnetmt as enm
import molsysmt as msm

gnm = enm.GaussianNetworkModel(
    msm.systems["Trp-Cage"]["1l2y.pdb"],
    selection='atom_name == "CA"',
    structure_index=0,
    cutoff="7.8 angstrom",
    pbc=False,
    spring=enm.MultiscaleSpring(("1 angstrom",), (1.0,), exponent=1),
)
with enm.attribution():
    trees = enm.spanning_tree_statistics(gnm, paths=[[0, 2], [0, 1, 2]])

print(trees.path_atoms, trees.path_probabilities)
print(trees.covered_probability, trees.conditional_path_probabilities)
```

Each spanning tree receives the product of its GNM spring weights.
This example uses the exponential weight in [Senguler Ciftci and Erman
(2026)](https://doi.org/10.1088/1478-3975/ae9e79). The decay scale is
a length. Use `spring=1.0` for the uniform comparison. Custom laws act
on the prepared graph with their original weights.

* `edge_nodes` maps each row to model positions. `edge_atoms` gives
  original atom indices. An edge has inclusion probability equal to
  its weight times the full GNM mean-square relative displacement.
  These probabilities sum to the node count minus one.
* `log_partition` is the natural logarithm of total tree weight,
  calculated from all positive eigenvalues using the
  [matrix-tree theorem](https://doi.org/10.1002/andp.18471481202).
  `tree_entropy` is Shannon entropy in nats. Multiplying all weights
  by a constant changes total weight and preserves probabilities.
* Each path is a list of distinct, zero-based model node positions.
  Supply paths only once, use the same ordered endpoints and follow
  active springs. The [transfer-current theorem](https://doi.org/10.1214/aop/1176989121)
  gives a joint probability for the springs on a route. A tree can
  contain only one simple route between the endpoints.
* `path_probabilities` are absolute. Their sum `covered_probability`
  can be less than one. `conditional_path_probabilities` and
  `conditional_path_entropy` refer only to the routes supplied,
  following the [pathway analysis](https://doi.org/10.1103/wsf9-5b8b).
  A single supplied route has conditional probability one regardless
  of its absolute probability. Use `path_log_probabilities` and
  `log_covered_probability` when absolute probabilities underflow.
* Omit `paths` to evaluate all contacts without querying any paths.
  Coverage and conditional entropy are then `None`. Empty lists,
  repeated nodes, absent edges and mixed endpoint pairs are rejected.
  Disconnected graphs have no spanning tree. The calculation requires
  a connected molecular GNM and the complete spectrum, even after
  a sparse low-mode query.

Save with `trees.save(path)` and reopen with `enm.load_result(path)`
or Studio **Results**. The archive preserves the node map, source
structure index, edge weights, paths, probabilities and attribution.
A path probability describes a graph ensemble. To test an allosteric interpretation,
specify an independent functional measurement and compare against a
matched control.

## Find and compare routes between two sites

Use [automatic route searches](../cookbook/tree_path_changes.ipynb) when
the list of short paths is itself a result. Choose the sites, eligible
nodes and length bound before calculating scores. For example, compare
the first two structures of Trp-Cage under the same spring law.

```python
import elastnetmt as enm
import molsysmt as msm

def search(structure_index):
    model = enm.GaussianNetworkModel(
        msm.systems["Trp-Cage"]["1l2y.pdb"],
        structure_index=structure_index, cutoff="7.8 angstrom", pbc=False,
    )
    return enm.find_spanning_tree_paths(model, 0, 2, max_path_nodes=5)

with enm.attribution():
    first, second = search(0), search(1)
change = enm.compare_spanning_tree_paths(first, second)
print(change.summary())
for row in change.rows():
    if row["status"] == "lost":
        print(row["reference_path"], row["delta"])
```

**Length and cost.** Endpoints are zero-based model positions.
`max_path_nodes` counts both endpoints, following the length convention
of [Senguler Ciftci and Erman](https://doi.org/10.1088/1478-3975/ae9e79).
A direct spring has two nodes. The search returns every simple path
within this bound, ordered by length and then by node positions. No
threshold on probability is applied. The number of paths can grow
exponentially. Exceeding `max_paths` (10,000 by default) raises an error
before scoring. Reduce the bound, narrow the eligible sites or choose a
larger budget. Report the probability covered at successive bounds.

**Search domain.** Pass `nodes` as model positions or a MolSysMT selection
to restrict the search. For example, `nodes='chain_id=="E" and group_type=="amino acid"'`
in the [1ATP network](../cookbook/partner_response.ipynb) limits paths
to the receptor. ATP, ions and any peptide remain in the full GNM used
for probabilities. Inspect `path_search` for the resolved positions,
`path_nodes` for routes and `path_atoms` for their original atom indices.
An empty search has zero coverage, log coverage of negative infinity
and undefined conditional entropy. A finite log coverage with zero
displayed probability indicates numerical underflow.

**Mapping and support.** Omitting `atom_map` asserts identical atom
indexing and requires equal atom sets. After a mutation or partner
deletion, supply a one-to-one dictionary of original reference atom
indices to variant atom indices. Map both endpoints in order. Both
searches must use the same length bound and agree on eligibility for
each mapped atom. Native contacts, weights and node order can change.
Manual path lists do not establish which routes are absent.

| Status in `change.rows()` | Meaning of the reported probabilities |
| --- | --- |
| `shared` | Both graphs contain the route. Compare absolute probabilities, variant minus reference, and the natural log ratio. |
| `lost` or `gained` | All atoms map. A required spring is absent in one graph, giving probability zero on that side. |
| `unmapped_reference` or `unmapped_variant` | A route includes an atom without a counterpart. Only the measured side is available. Paired differences are `None`. |

`summary()` counts these cases and gives each graph's coverage,
unmapped probability, shared coverage and entropy conditioned on the
shared routes. Compare that entropy with each search's
`conditional_path_entropy`, which includes all its own routes. With
no shared route, both shared entropies are undefined. Report coverage
alongside entropy to avoid confusing a subset with the full ensemble.

Save either search or the comparison with `save(path)`. Reopen it
with `enm.load_result(path)` or Studio **Results**. You can also pass
two saved searches directly to `compare_spanning_tree_paths`. Matching
and reopening preserve each calculation's original method credit.

## Measure communication and mechanical connectivity

`passage_times` follows a random walk on the full weighted GNM. Rows are
sources and columns are destinations. A walk between disconnected components
has infinite duration. `entropy_transfer` gives directed and net transfer in
nats on the declared lag grid. Supply reduced lags or set `relaxation_time` and
provide a temporal quantity. `mechanical_bridging_scores` ranks perturbations
that preserve assigned covalent links and reports any changes in graph
connectivity.

```python
from elastnetmt import entropy_transfer, mechanical_bridging_scores, passage_times

walk = passage_times(gnm, sources=[3, 8], receivers=[10, 14])
entropy = entropy_transfer(gnm, [[3, 10], [10, 3]], [0, 0.1, 1.0])
bridges = mechanical_bridging_scores(anm, nodes=[3, 8, 10], bridging_modes=15)
print(walk.first_passage, entropy.integrated_net, bridges.connected_ranking)
```

Use `mechanical_bridging_scores_from_affinity` to audit an already prepared
graph. Provide a finite symmetric matrix with a zero diagonal and the pairs
of node positions to protect. The result records the graph fingerprint, the
intact trace, and both the trace and nullity of each perturbed graph.

```python
from elastnetmt import mechanical_bridging_scores_from_affinity

comparison = mechanical_bridging_scores_from_affinity(
    affinity_matrix, protected_pairs=[(0, 1), (1, 2)], nodes=[0, 2]
)
```

`nodes` selects perturbations on the supplied graph. To evaluate an induced
subgraph, first slice both axes of the affinity matrix and remap the protected
pairs. The μ-opioid table deposited by Ponzoni et al. is reproduced by
using the 195 annotated residues as the subgraph, `bridging_modes=19` and
reading `perturbed_trace`. The `scores` field reports the change relative to
the intact trace on the supplied graph. [Ponzoni et al., supplementary data](https://doi.org/10.1371/journal.pcbi.1005381.s003)

## Compare models with observed structures

Pass the ordered atom correspondence and, optionally, an alignment selection
on the model axis. MolSysMT aligns the observed structures and computes their
population PCA. ANM reports Cartesian principal angles and captured variance.
Both ANM and GNM report scalar fluctuation profiles. The archive records the
two atom axes, bases, units and citations.

```python
comparison = enm.compare_empirical_dynamics(
    model, observed_system, atom_map=reference_to_observed, n_modes=20,
    n_components=5,
)
comparison.save("empirical-comparison.npz")

convergence = enm.mode_convergence(
    model, [5, 10, 20, 40], pairs=[[0, 8], [0, 15]], relative_tolerance=0.05,
)
print(convergence["converged_windows"])
print(convergence["parameters"]["reference_is_complete"])
```

The convergence reference is the largest supplied window. The report flags
mode counts that split a near-degenerate group. For a pair of nodes,
`model.get_pair_stiffness` returns inverse longitudinal compliance.
`model.get_modal_pair_stiffness` returns the amplitude-weighted modal
average of Eyal and Bahar. It returns NaN when the selected modes produce
zero longitudinal motion. [Eyal and Bahar](https://doi.org/10.1529/biophysj.107.120733)

### Compare spring laws across independent replicates

Give each experimental ensemble or independent simulation its own name and
map reference atoms to target atoms for that replicate. Define the candidate
models on the same reference coordinates and ordered node selection.

```python
report = enm.compare_spring_laws(
    {"uniform": uniform_anm, "inverse_square": inverse_square_anm},
    {"run_1": ensemble_1, "run_2": ensemble_2, "run_3": ensemble_3},
    atom_maps={"run_1": map_1, "run_2": map_2, "run_3": map_3},
    n_modes=10, seed=173,
)
print(report.parameters["observables"], report.mean_difference)
report.save("spring-laws.npz")
restored = enm.load_result("spring-laws.npz")
```

Scores retain replicate, model and observable order. Negative differences
favor the candidate for normalized profile RMSE. Positive differences favor
it for Cartesian RMSIP and captured variance fraction. Each replicate has
equal weight. The percentile interval resamples paired replicate differences.
One replicate yields scores and `interval=None`. Reserve independent data
for evaluation when fitting spring weights. Adjacent windows of one simulation
measure time-window transfer. Supply independent simulations for inference
across replicates. [Bootstrap method](https://doi.org/10.1214/aos/1176344552)

Identical aligned structures have no resolved empirical motion. In
`mode_convergence`, inspect `valid_counts` and `reference_is_complete`.
An observable with zero finite reference values returns an undefined
convergence window (`None`).

## Compare PRS on a covariance and on an ENM

Use `prs_from_ensemble` to align the observed structures with MolSysMT
and compare their mapped PRS with the network calculation. Use
`prs_from_covariance` for a square displacement covariance or an external
PCA eigensystem. Declare its coordinate layout and alignment. The raw
response is in nm⁴ and the self-normalized response is dimensionless.
`covariance_force_response` evaluates the mean Cartesian displacement
under a physical molar force at a specified temperature.

```python
from elastnetmt import prs_from_ensemble

atom_map = {int(atom): int(atom) for atom in anm.atom_indices}
observed = prs_from_ensemble(anm, ensemble, atom_map=atom_map,
                             sources=[0, 4], receivers=[3, 8])
observed.save("empirical-prs.npz")
modeled = anm.perturbation_response([0, 4], [3, 8])
```

## Compare subfamilies on a homologous core

```python
from elastnetmt import compare_subfamilies, family_signatures

family = family_signatures({"a": protein_a, "b": protein_b, "c": protein_c})
comparison = compare_subfamilies(family, {"a": "A", "b": "A", "c": "B"}, metric="hess")
print(comparison.overlap, comparison.contributing_pairs("A", "B"))
```

The two supported overlap definitions are covariance-factor overlap and Hess
spectral overlap. Both operate on the aligned common core. Each reported
within-group mean uses distinct unordered pairs by default. An empty cell
has zero pairs and an undefined mean.

## Couple explicit membranes and compare samples with density

With the MembraneMT development lattice API, prepare the geometry in the
same Cartesian coordinates as the model. For a Cα network, pass its node
indices to reproduce the Cα-only exclusion used by ProDy with `hull=False`.
Use a broader atom selection when exclusion should consider the full protein.
[Tested MembraneMT revision](https://git.uibcdf.org/MolI/membranemt/commit/605a7d57c21c101d6b75cb7a422958968699b1ef)

```python
from elastnetmt import PreparedMembrane, explicit_membrane
from membranemt import prepare_membrane_lattice, rebuild_membrane_lattice

lattice = prepare_membrane_lattice(
    anm.molecular_system,
    selection=anm.atom_indices,
    center=membrane_center,
    normal=membrane_normal,
    slab_bounds="[-13, 13] angstrom",
    lattice="fcc",
    inner_radius="4 angstrom",
    outer_radius="25 angstrom",
)
membrane = PreparedMembrane.from_lattice(lattice)
membrane.save("membrane.npz")
reopened = PreparedMembrane.load("membrane.npz")
reduced = explicit_membrane(anm, reopened)
rebuilt = rebuild_membrane_lattice(anm.molecular_system, reopened.parameters["lattice"])
```

The archive preserves the ordered sites, orientation, recipe and preparer's
bibliography. Loading archived coordinates needs only ElastNetMT and its
regular dependencies. Rebuilding them from the recipe uses MembraneMT and
the corresponding source coordinates and atom indices.

For exGNM and exANM, wrap an oriented lattice supplied by your preparation
workflow with `prepared_membrane`. Its basis rows specify the two in-plane
directions and the normal. Supply a center as a length vector. Save the
prepared environment to replay its exact sites with `explicit_membrane`.
If the protein has an assigned MolSysMT chemical state and the lattice
contains only coordinates, coupling represents those positions as independent
sites. The saved coordinates and basis are preserved.

```python
from elastnetmt import explicit_membrane, prepared_membrane

membrane = prepared_membrane(lattice_system, basis=membrane_basis,
                             center=membrane_center, lattice_parameters=recipe)
reduced = explicit_membrane(anm, membrane)
```

For density scoring, use a prepared `DensityMap` or load an orthogonal
MRC map using the optional `mrcfile` reader. State the Gaussian full width
at half maximum used to render the selected atoms. Give a boolean mask
on the input grid to restrict the correlation. A sampler can apply the
same criterion to every proposal before clustering.

```python
from elastnetmt import rank_sampled_density, read_density_map, sample_conformations

grid = read_density_map("map.mrc", resolution="5 angstrom")
ranking = rank_sampled_density(mode_samples, grid, minimum_density_score=0.6)
selected = sample_conformations(anm, density_map=grid, minimum_density_score=0.6,
                                density_replacements=4, seed=27)
```

## Analyze GNM observables on Hi-C contacts

Supply a matrix with one ordered bin table or use the optional Cooler
reader for a bounded region. Use zero-based, half-open genomic coordinates.
Set unavailable bins explicitly for a prepared matrix. An available
bin whose row contains only zeros represents an isolated node. A missing
bin has undefined observables. Disconnected available bins have infinite
passage times.

```python
from elastnetmt import read_cooler_gnm

network = read_cooler_gnm("contacts.mcool::/resolutions/100000",
                          "chr22:25000000-30000000", assembly="hg19", balancing="weight")
analysis = network.analyze(sources=[0, 10], receivers=[12, 20])
analysis.save("hic-gnm.npz")
```

The saved pocket ranking, step counts, entropy curves, domain scores,
covariance PRS, subfamily matrix, prepared environment, density rankings and
genomic results can be reopened through `load_result` or Studio's Results
panel.

## Choose spring laws and calibrate frequencies

Pass `EDENMSpring()` to weight nearby peptide positions separately from
spatial contacts. `MultiscaleSpring` combines positive distance kernels in
one network. `TypedRadiusSpring` accepts an atom-name mapping and uses
contacts strictly inside the sum of the two radii.

```python
spring = enm.TypedRadiusSpring({"P": "10 angstroms"}, default_radius="7.5 angstroms")
mixed = enm.AnisotropicNetworkModel(
    "protein-and-dna.pdb", selection='atom_name in ["CA", "P"]',
    spring=spring, cutoff=spring.candidate_cutoff, pbc=False,
)

frequencies = enm.vibrational_modes(
    model, nodal_masses, "2 kJ/mol/nm**2", n_modes=10,
)
print(frequencies.frequencies)
```

Set `nodal_masses` to one physical mass per ordered model node, for example
as a PyUnitWizard quantity in dalton or g/mol. Use a stiffness calibrated
for the chosen model when interpreting the resulting frequencies in Hz.

Generalized ANM accepts physically scaled harmonic weights. For example,
`HarmonicTerm("angle", (0, 1, 2), weight="0.5 nm**2/rad**2")` specifies
the bending constant divided by the central spring stiffness. Torsions use
the same ratio unit, curvature uses nm⁴ and distances use dimensionless
weights. A bare angular or curvature weight defines a normalized model.
Thermal covariance, Cartesian frequencies and torsional frequencies use
the same calibration criterion.

`fit_heterogeneous_springs` is an experimental dense calibration. Pass one
normalized target variance per active upper-triangle contact. The result
records the fitted variance and singular values of the data sensitivity.
You can pass the fitted result as `spring` when rebuilding the original
network. Compare its `get_distance_fluctuations` predictions with independent
observed structures to evaluate the calibration. [Lyman, Pfaendtner and Voth](https://doi.org/10.1529/biophysj.108.139733)

## Compare residue contacts and atomic contact counts

Use the complete structure for contact detection. Select one node per
modeled group and let MolSysMT find atomic neighbours. For example, the
following models use identical Cα nodes and the same atomic contacts.
Only the edge weights change.

```python
import elastnetmt as enm
import molsysmt as msm
import numpy as np

source = msm.systems["TcTIM"]["1tcd.pdb"]
models = {}
for weighting in ("binary", "count"):
    law = enm.AtomicContactSpring(cutoff="4.5 angstrom", weighting=weighting)
    models[weighting] = enm.GaussianNetworkModel(
        source, selection='group_type == "amino acid" and atom_name == "CA"',
        cutoff="all", spring=law, pbc=False,
    )
binary, counts = models["binary"], models["count"]
np.testing.assert_array_equal(binary.contacts, counts.contacts)
print(counts.spring_parameters["cutoff"])
print(counts.get_relative_fluctuations()[0, 10])
```

The model considers all node pairs because the Cα distance can exceed
the atomic cutoff. This requires quadratic candidate storage. On the
spring, use `selection` to change the contributing atoms and `scale` to
apply a positive multiplier. To match total stiffness, set the count
scale to the ratio of binary to count Kirchhoff traces. Keep both raw
and matched results. Check missing atoms and alternate locations first.
Rebuild on each complete structure. Node-only reassembly and adding new
nodes to an existing spring map are unsupported.

## Use atomic distances in a mixed-resolution network

Use one Cα node per amino acid and one node per specified ligand atom.
The same law can be used with GNM and ANM. It applies an exponential
kernel to distances between contributing atoms. The idea of assigning
virtual sites to coarse residues comes from [Kaynak, Findik and Doruker](https://doi.org/10.1021/acs.jpcb.7b10325).

```python
import elastnetmt as enm

receptor = 'chain_id=="E" and group_type=="amino acid" and atom_name=="CA"'
atp = 'group_name=="ATP" and atom_type!="H" and atom_type!="D"'
model = enm.GaussianNetworkModel(
    system,
    selection=f'({receptor}) or ({atp}) or group_name=="MN"',
    cutoff="all",
    pbc=False,
    spring=enm.AtomicDistanceSpring(
        cutoff="10 angstrom", decay_length="4 angstrom", atomistic_selection=atp,
    ),
)
with enm.attribution():
    response = enm.compare_partner_response(model, receptor, atp, normalize=False)
```

- The model's selection defines its node axis. The spring's `selection`
  defines contributing atoms. It defaults to excluding hydrogen and deuterium.
  Every coarse group must have one model node and at least one contributing
  atom. Each atomistic node must itself be a contributing atom. A group
  uses either the coarse or the atomistic representation.
- For a pair at distance r within the atomic cutoff, the contribution is
  `scale * exp(-(r / decay_length)**exponent)`. The exponent defaults
  to two and the scale to one. The cutoff and decay length accept explicit
  length units. In ANM the direction is along the two representative
  nodes. The atomic contribution supplies the weight.
- The model uses `cutoff="all"` to admit all representative pairs.
  The atomic cutoff then determines which edges have nonzero weight.
  Use resolved alternate locations and build each network from the
  full source structure. This candidate set scales quadratically with
  the number of model nodes.
- Inspect `model.spring_parameters` for the resolved original atom
  indices, length units and kernel. The paired response keeps the
  manganese ions mobile when it deletes ATP. The archive carries the
  method credit and the original spring settings.

The [1ATP cookbook](../cookbook/atomic_distance.ipynb) runs this calculation
and compares two fluctuation profiles on the same Cα sites. The
parameters here define an exploratory exponential model.

## Measure configurational work after restraining a site

The structure-based statistical mechanical model of allostery compares
the local mode intensities before and after constraining a binding site
at fixed receptor coordinates. Use a Cα ANM with the Hinsen curvature
and a 25 Å model cutoff. The [ATP recipe](../cookbook/configurational_work.ipynb)
shows how to choose a site from ligand contacts and test the mode
window. [Guarnera and Berezovsky (2016)](https://doi.org/10.1371/journal.pcbi.1004678)

```python
import elastnetmt as enm

# system supplies the receptor Cα atoms and binding_site is a MolSysMT
# selection or a list of local model node positions.
model = enm.AnisotropicNetworkModel(
    system, cutoff="25 angstrom", spring=enm.HinsenSpring(), pbc=False,
)
with enm.attribution():
    result = enm.site_restraint_work(model, [binding_site], n_modes=10)
print(result.node_atoms[result.supported], result.work[result.supported])
```

- Each pair in a site gains a spring with curvature equal to half the
  Hinsen curvature times the stiffening factor. The half follows the
  energy conventions of equations 7 and 8. Include all site pairs,
  including pairs beyond the base cutoff. Multiple sites contribute
  independently, including where they share pairs.
- For each node and mode, sum squared vector differences to neighbors
  strictly closer than 11 Å by default. This is the intensity in
  equation 11 with a fixed local curvature of 1 kcal/mol/Å².
  The local work uses the log intensity ratios in equation 16. The
  global spectral work uses the log eigenvalue ratios in equation 13.
  Both use kJ/mol at the requested temperature, which defaults to 300 K.
- A zero intensity in either state leaves the node's work undefined.
  Use `supported` before averaging a site. Distinct modes are required
  because these diagonal intensities depend on the eigenbasis when
  eigenvalues repeat. Use the same positive mode count in both states.
  Report the count and site definition alongside the result.
- Use `compare_configurational_work(reference, variant)` for two
  prepared nonperiodic central-spring ANMs with identical ordered nodes
  and coordinates. To apply the original binding-site construction to
  one ANM, use `site_restraint_work`.

Save the result with `result.save(path)` and reopen it with
`enm.load_result(path)` or Studio **Results**. The archive retains
the atom axis, mode intensities, neighborhood, model settings and
references. The local profile measures work within this harmonic model
at frozen coordinates. Estimating binding affinity requires additional
thermodynamic information.

## Compare spring weights across contact laws

Retrieve `model.contact_weights` on a GNM or ANM to inspect the active
scalar springs in `model.atom_indices` order. This gives a fresh read-only
matrix. Use it before solving to diagnose low-degree sites as well.

```python
import elastnetmt as enm
import molsysmt as msm
import numpy as np

model = enm.AnisotropicNetworkModel(
    msm.systems["TcTIM"]["1tcd.pdb"],
    selection='atom_name == "CA"',
    cutoff="12 angstrom",
    spring=enm.InversePowerSpring(),
    pbc=False,
)
weights = model.contact_weights
np.testing.assert_array_equal(weights > 0, model.contacts)
total_weight = np.triu(weights, k=1).sum()
print(total_weight, model.atom_indices[(weights > 0).sum(axis=1) < 3])
```

For ordinary central springs the total equals half the trace of the
unscaled force constant matrix. To compare two structures, map the
node axes to common positions first. Keep the edge sets and the total
weights of each structure alongside the results after scaling. A node
with fewer than three neighbours in a 3D ANM warrants checking the
null modes. Higher degree alone cannot guarantee stability.

## Compare reinforcement at different sites

Use the original atom indices of selected nodes. The example compares
two illustrative regions with the same added weight. Choose controls
matched for exposure, contact degree and distance to the measurement
site before drawing conclusions about specificity.

```python
import elastnetmt as enm
import molsysmt as msm
import numpy as np

source = msm.systems["TcTIM"]["1tcd.pdb"]
options = dict(selection='atom_name == "CA"', cutoff="12 angstrom", pbc=False)
reference = enm.GaussianNetworkModel(source, **options)
matrix = reference.get_force_constant_matrix()
for site in (reference.atom_indices[:12], reference.atom_indices[40:52]):
    law = enm.FootprintSpring(atom_indices=site, added_weight=16)
    model = enm.GaussianNetworkModel(source, spring=law, **options)
    np.testing.assert_array_equal(model.contacts, reference.contacts)
    change = model.get_force_constant_matrix() - matrix
    np.testing.assert_allclose(np.trace(change) / 2, 16)
    print(model.get_relative_fluctuations()[20, 80])
```

All contacts start at `base_scale` (default 1). The dimensionless
`added_weight` is divided by the number of contacts with both endpoints in
the site. The model repeats the division whenever it rebuilds the graph.
Select at least two distinct nodes. A positive increment requires at least
one internal contact. Zero reproduces a uniform baseline. The half-trace
check applies to ordinary GNM and ANM matrices before mass weighting.
For a mobile partner, eliminating its degrees of freedom can change how
much stiffness reaches the receptor. Report which trace you matched.

## Build ENCoM with prepared atomic contacts

Use the same prepared protein and original atom indices for the node
selection, directed contact pairs and atom classes. Supply contact areas with
units and a Sobolev class from 1 to 8 for each modeled contact endpoint.
ElastNetMT aggregates the directed areas into residue coefficients and builds
the ENCoM Hessian with MolSysMT-assigned peptide links. The model uses the
reference contact preparation throughout its spectral analysis.

```python
import molsysmt as msm

selection = 'atom_name == "CA"'
nodes = msm.select(protein, selection=selection)
coefficients = enm.encom_contact_coefficients(
    protein, source_atoms=nodes, contact_pairs=atomic_pairs,
    contact_areas=surface_areas, atom_classes=sobolev_classes,
)
chemical_model = enm.PreparedENCoM(
    protein, selection=selection, source_atoms=nodes,
    contact_coefficients=coefficients, surface_method=provider_and_version,
)
chemical_model.get_eigenvalues()
```

`atomic_pairs`, `surface_areas` and `sobolev_classes` come from the prepared
contact calculation. You can also pass a precomputed symmetric B matrix
directly. The Hessian is expressed in nanometer coordinates with the numeric
energy convention of NRGTEN. Use the same convention for matrix comparisons.
[ENCoM](https://doi.org/10.1371/journal.pcbi.1003569)

## Sample internal-coordinate modes

Provide source-system atom quartets with independently rotatable central
bonds. The mode solver removes rigid motion on the modeled atom axis.
MolSysMT applies finite torsions and returns the sampled molecular system.
Each row of amplitudes may combine signed contributions from several modes.

```python
modes = enm.torsional_modes(model, chosen_dihedral_quartets, n_modes=3)
amplitudes = enm.pyunitwizard.quantity(
    [[0.01, -0.02, 0.0], [0.02, 0.0, -0.01]], "nm",
)
samples = enm.sample_torsional_modes(model, modes, amplitudes)
print(samples.nodal_rms_nm, samples.tangent_rms_error_nm)
samples.save("torsional-samples.npz")
```

Select quartets outside covalent cycles for this model. The length
coefficients scale unit-norm Cartesian tangent modes. The result reports
the realized nodal RMS after finite rotation and alignment. [iMod](https://doi.org/10.1093/bioinformatics/btr497)

To match the largest requested torsion change across directions, supply
dimensionless signed vectors. Every direction uses a single positive
amplitude scale. The realized displacement can vary across modeled
atoms and across directions at the same angular budget.

```python
samples = enm.sample_torsional_directions(
    model, modes, [[1, 0, 0], [-1, 0, 0], [1, 1, 0]],
    max_torsion_change="15 degrees",
)
report = enm.screen_sampled_geometry(
    samples, reference_system=model.molecular_system,
    max_bond_change="0.03 nm", close_distance="0.10 nm",
)
print(report["counts"])
```

Pass the original reference structure with the coordinate identity
recorded by the torsional spectrum. For a Cartesian ensemble, pass its
archive alone and choose the proposal or final stage. The screen uses
the actual saved parent of each draw. It reports the heavy bond with
largest absolute length change and new heavy pairs at the distance
cutoff, including bonded pairs. The per-reason counts can overlap.
A discarded draw or unavailable bond measurement retains its own
status. Select thresholds appropriate for the receiving experiment.

Pass `masses=nodal_masses` to `torsional_modes` for the kinetic metric, with
a physical mass per ordered node. The weights are divided by the mean mass
when normalizing mode amplitudes. For a calibrated stiffness, use
`modes.frequencies("2 kJ/mol/nm**2")` to obtain frequencies in Hz.
MolSysMT superposes the finite structures with an unweighted Cartesian fit.
The positional error compares tangents in that same alignment convention.

To keep those finite structures as the actual starts for restrained
minimization, pass them directly to `refine_mode_path`. If you supply a
separately prepared system, provide a complete atom correspondence.

```python
refined = enm.refine_mode_path(
    samples, initialization="proposal", independent=True,
    restraint_strength="5000 kJ/mol/nm**2",
)
refined.save("refined-torsional-samples.npz")
```

## Include an explicit environment

Supply a prepared environmental structure in the same Cartesian coordinates
as the model. To compare how contacts affect the retained model nodes, build
both environmental responses from the same inputs.

```python
fixed = enm.explicit_environment(model, environment, environment_motion="fixed")
relaxed = enm.explicit_environment(model, environment, environment_motion="relaxed")
```

Fixed nodes contribute contact stiffness and have zero modal displacement.
Relaxed nodes respond harmonically. Use `retain_environment=True` to
include their positions in Cartesian samples.

### Compare crystal contacts with an isolated network

With a MolSysMT installation that provides `msm.pbc.get_crystal_neighbors`,
start from the original PDB file or its parsed PDBFileHandler. The file must
specify the unit cell and crystal symmetry operations. Use a finite cutoff
and `pbc=False` so each transformed copy contributes exactly once.

```python
import elastnetmt as enm
import molsysmt as msm

pdb = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
isolated = enm.GaussianNetworkModel(pdb, cutoff="12 angstrom", pbc=False)
fixed = enm.crystal_environment(isolated, lattice_shell=2)
relaxed = enm.crystal_environment(isolated, lattice_shell=2, environment_motion="relaxed")
print(len(fixed.crystal["copies"]), len(fixed.environment_atom_indices))  # 6 144
```

MolSysMT searches integer cell shifts from `-lattice_shell` to
`+lattice_shell` on each axis, excluding the unshifted identity. The model
includes only selected atoms within the cutoff of a reference node. Each
entry in `fixed.crystal["copies"]` records the operation, shift and mapping
from PDB atom indices to the merged environment. The same source atom can
occur in several copies.

Check how the result changes with a larger shell. For these 162 Cα nodes,
the default shell of one gives 138 neighboring sites and 794 contacts to
the reference. Shells two through four each give 144 sites and 816 contacts.
Fixed sites supply stiffness. Relaxed sites can move independently, so this
finite model imposes no symmetry constraint on their displacements.

For a crystal ANM, `sample_conformations` rebuilds contacts on each parent
using the sites chosen on the original structure. The set of copies stays
fixed across generations. Use `output_selection="all"` to save their
coordinates. The correspondence is in `ensemble.parameters["crystal"]`
even when the output contains only the reference nodes. Each copy maps
`source_atom_indices` in the PDB to `environment_atom_indices` in the merged
system. Use `ensemble.atom_indices` to locate those sites in a subset.

## Explore a network in MolSysViewer Studio

Open **Studio → Add-ons → ElastNetMT** with a molecular system loaded.
In Jupyter, display the `View` itself (put `view` on the last line
of the cell) to make its independent result surface available.

In **Model**, enter a MolSysMT node selection or use `active` for the
current Studio selection. Use **Preview nodes** to confirm the count before
calculating. In **Modes**, use the row's **Show** or **Hide** button to
toggle its arrows or signed GNM colors. The dot is green when the mode is
visible and gray when it is hidden. Select the mode index to open or collapse
its settings. For Cartesian modes, choose an arrow palette or solid color,
set **Arrow length (Å RMS)** and use **Reverse arrows** to change the sign.
**Color protein groups** assigns each modeled protein group a color from the
RMS displacement of its modeled atoms and applies it to the whole group.

In **Spectrum details**, choose which quantity **Plot spectrum** shows.
Eigenvalues are in normalized model units. For ANM, the vibrational frequency
is `sqrt(eigenvalue) / (2π)` with equal unit masses, in cycles per model time
unit. Converting it to hertz requires physically calibrated spring stiffness
and a nodal mass scale.

**Swing** generates a sinusoidal cycle with the chosen peak nodal RMS
for isolated Cartesian models. Choose **Open in window**, **Open below
notebook** or **Play on this canvas**. **Stop swing** closes the result view
or removes the temporary structures from the source canvas and returns to
its original structure. Use **Show contacts** and **Hide contacts** in the
toolbar to toggle the mesh. **Overlay settings** controls the contact link
radius and color and the anisotropy ellipsoid scale. **Show anisotropy** draws
ellipsoids from up to 20 low modes. Their orientation follows the principal
axes of the local displacement covariance and their semiaxis lengths are
proportional to its principal standard deviations. At scale 1 the median
nonzero major semiaxis is 1 Å for display. **Show fluctuations** colors the
existing molecular representation from purple to yellow by mean-square
motion in model units. It uses the solved positive modes and averages the
modeled nodes of each group. Hide either overlay from the same toolbar.
For canvas shortcuts, right-click the molecule or an overlay and open **Add-ons**.

In **Response**, choose the active selection, a saved selection, a MolSysMT
expression or all model nodes, then use **Calculate PRS**. With multiple
sources, switch between mean sensitivity and individual sources under
**Profile**. Browse receiver pages and select a row to focus the corresponding
residue. **Show plot on canvas** collapses Studio to reveal the chart, which
fits the points to its card width. The horizontal labels identify residues by
chain and `group_id`. Each point also reports its `group_index` and atom index.

In **Sampling**, choose a task to see its inputs. A Cartesian traversal takes
one to three mode indices and matching signed coefficients. The generated
structures can open in an independent view. **Two generations with RMSD
clustering** tests both signs of the specified mode mixture at each parent
and keeps representative structures after clustering. GNM uses dimensionless
fields on one reference structure. In **Results**, select a run to see its
available actions, scientific metadata and citations.

In **Compare**, choose **Perturbation responses** and two saved responses
whose structures are loaded and whose source and receiver atoms correspond.
Choose **Self-response ratio** for normalized results or **Mean-square
response** for results with matching model types and spring units. The summary
shows both mode windows. Browse the receiver pages and use the symmetric
color scale to read changes on the reference structure. Positive values
mean greater sensitivity in the comparison result.

Mode overlaps and paired PRS comparisons appear in **Results** when the
calculation completes. Select the comparison and use **Download result**.
The archive retains the atom correspondence, both input models and their
mode windows, and the original attribution. For PRS it records the measure
and configuration pairs. Open the archive in another Studio session to
inspect signed mode overlaps or color the PRS changes on the matching
reference structure.

**Figures** exports the current scene or a selected overlay preset as HTML.
The presets preserve the underlying molecular representation. Studio's
image export captures the live canvas as PNG.

## Compute a few low modes

Use `spectrum = model.solve_modes(10)` for the automatic choice shared with
Studio. Calling `spectrum.get_covariance()` then uses exactly ten positive
modes with either solver. `model.select_mode_solver(10, dense_memory_mib=128)`
reports the choice under a specified dense workspace budget. A dense run
caches the complete basis on the original model. Request `model.solve_modes()`
or choose **Complete spectrum** in Studio to analyze every positive mode.
A sparse run attaches its numerical certification to the returned window.

Use `model.get_low_modes(k)` for a finite-cutoff GNM or central-spring ANM.
The returned `diagnostics.factor_ordering` names the sparse ordering used
for the certified result. `diagnostics.factor_entries` counts the stored
entries in its factor.
It builds a sparse operator and returns a reusable partial spectrum without
allocating the dense Hessian or Kirchhoff matrix. The solver checks the
residuals and rejects a window that cuts through an unresolved eigenvalue
cluster. Request enough modes to include that cluster. The result records
the retained modes, the verified nullity, and the number of available positive
modes in the original network.

```python
low = model.get_low_modes(12)
print(low.get_eigenvalues())
print(low.diagnostics.residuals)
response = low.perturbation_response(sources=[0, 8], receivers=[3, 4, 5])
```

Shift-invert is the default. For a densely connected network and a small mode
window, try `model.get_low_modes(10, solver="lanczos")`. This route applies the
sparse operator directly and verifies the same spectrum boundary by inertia.
It requires the analytic rigid motions to span the entire numerical null
space. It can take more iterations when the lowest modes are tightly spaced.
For Lanczos, `max_iterations` counts restart rounds, and
`diagnostics.operator_applications` reports the number of individual vectors
to which the operator was applied, including for certification.

Analyses on `low` use the retained modes. For the complete response, use
`model.perturbation_response(...)`. For a targeted block, give both sets of nodes
to avoid evaluating unrelated response pairs.

## Calculate low modes of a relaxed subsystem

`model.get_relaxed_modes(nodes, n_modes)` calculates a partial spectrum after
statically relaxing the environment of a finite-cutoff GNM or central-spring
ANM. The result preserves the node selection's order. On
the 162-node Cα ANM of 181L with a 15 Å cutoff, use
`model.get_relaxed_modes(list(range(128)), 15)` to retain 128 nodes. Use the
same fluctuation, covariance and PRS methods on the returned spectrum.

The solver admits a singular environment when its zero modes are decoupled
from the retained nodes. It then diagonalizes the environment block and
represents its positive eigenspace in the augmented sparse operator.
`result.diagnostics.environment_nullity` counts the eliminated zero modes.
The requested window must contain its entire terminal cluster. GNM requires
one zero mode on the retained subsystem. ANM reports the numerical count,
including additional retained zero modes. Use `model.reduce(nodes)` for
the complete spectrum and `model.reduce(nodes, masses=...)` to include
environmental inertia.

## Compare a subsystem in three mechanical contexts

Use `compare_subsystem_response` to keep the same perturbation sources and
receivers while changing how the model treats the rest of the structure.

```python
with attribution():
    comparison = model.compare_subsystem_response(
        'chain_id == "A"',
        sources='group_id in ["15", "18", "21"]',
        n_modes=10,
    )

for context, response in comparison.responses.items():
    print(context, response.metadata["solver"], response.n_modes)
    response.save(f"{context}.npz")
```

- `full` uses the global modes and evaluates PRS on the specified sites.
- `relaxed` lets the other nodes relax statically by Schur complement.
- `isolated` keeps the springs within the subsystem with their original
  weights and coordinates.

The operation accepts a proper subset of a nonperiodic, finite-cutoff GNM or
central-spring ANM. Integer `sources` and `receivers` are positions on the
ordered retained axis. MolSysMT selections intersect that axis and preserve its
order. Both default to all retained nodes. Each result independently certifies
the same number of positive modes and preserves the original atom indices. A
spectral error identifies the context that failed. The reported modes describe
three operators and are ordered by each operator's eigenvalues.
`comparison.fluctuations` gives mean-square fluctuations in model units on
the full ordered `retained_atoms` axis, using those same modes.

The {download}`1TCD example <../../../../examples/subsystem_prs_1tcd.py>` detects
the pockets once on A+B with TopoMT. It compares the two chains across three
cutoffs and three mode windows, saving certified within-chain and cross-chain
PRS archives, mapped fluctuations, pocket summaries and Ackredit references. The
{download}`companion notebook <../../../../examples/subsystem_prs_1tcd.ipynb>`
reads those archives and compares a pocket on a shared color scale.

## Compare measured B factors and frequency shifts

The [ATP recipe](../cookbook/ligand_frequencies.ipynb) separates two
questions. First, can a scale fitted on some sites predict B factors
elsewhere? For an isolated GNM use the diagonal of the normalized
Kirchhoff pseudoinverse. For an isolated ANM use the trace of each
three-coordinate diagonal block of the Hessian pseudoinverse. Restrict
the sum with `n_modes` to test a complete low-frequency subspace.

```python
fit = enm.compare_b_factors(training_model, receptor)
fit.save("calibration.npz")
test = enm.compare_b_factors(test_model, receptor, scale_from="calibration.npz")
print(test.correlation, test.rmse)
print(next(test.rows()))
```

Use model positions or a MolSysMT selection for `receptor` in each
structure. The reported site order follows the supplied positions.
The default experimental value is the node atom's B factor. Set
`observation="group_heavy_mean"` on both calls for an unweighted mean
over each selected group's non-H, non-D atoms. Supply one representative
per group. Use the same preparation, occupancy, spring settings and mode
window for transfer. The archive tracks the original fit by digest.

For measured values $b_i$ and raw traces $x_i$ the fitted scale is
$s=\sum_i x_i b_i/\sum_i x_i^2$. Predictions are $s x_i$ in Å².
The fit leaves the input model unchanged. Positive rescaling preserves
Pearson correlation and can change RMSE. Keep both measurements.

To predict a target with **no measured B factors**, use
`predict_b_factors(test_model, fit, nodes=receptor)`. A saved calibration
path also works. The prediction inherits the observation, mode window,
predictor and original fit digest and allows a single site. Save it
with `.save(path)` and reopen with `enm.load_result(path)`.

In Studio, open either archive in **Results** and choose **Show result**.
The table uses original atom indices and square angstroms. A measured
comparison adds the observed values, contributing atom counts, RMSE and
Pearson correlation. A transferred result identifies the original fit by
its saved digest.

For a local control, set `predictor="inverse_degree"` and use the default
`n_modes="all"`. This predictor uses the reciprocal sum of incident spring
weights without solving the spectrum. Calibrate it separately. When
these weights sum to the same value at every selected site, the local
prediction has a defined RMSE and `correlation` returns `None`. The
[packing analysis by Halle](https://doi.org/10.1073/pnas.032522499)
provides scientific background for the control. Test both predictors on
the same held-out sites. The [worked example](../cookbook/interface_sensitivity.ipynb)
includes a split within one crystal.

```python
local_fit = enm.compare_b_factors(training_model, receptor, predictor="inverse_degree")
local = enm.compare_b_factors(
    test_model, receptor, predictor="inverse_degree", scale_from=local_fit
)
paired = enm.compare_b_factor_errors(local, test)
print(paired["delta_rmse_angstrom2"], paired["improved"], paired["sites"])
```

The comparison matches source indices and atom labels, checks the
structure index, observations and contributing atom counts, then
restores reference order. It cannot verify the experimental origin of
the structures. Use the same measurement for both. Negative RMSE change
favors the second predictor. The site counts compare absolute errors.

Second, does adding a mobile ligand raise frequencies at fixed rank?
Pass a complex ANM with equal node masses and specify the partner to
delete. All other nodes remain in the comparison.

```python
result = enm.compare_partner_frequencies(complex_anm, ligand, n_modes=10)
print(result["log_frequency_ratios"], result["subspace_overlap"])
print(result["spring_blocks"]["interface"])
```

Each shift equals half the natural logarithm of the ratio of the complex
and deletion eigenvalues at that positive rank. Compare subspaces to
assess displacement similarity. The squared overlap divides the summed
squared inner products of the two mode sets by the number of ranks.
The control has zero displacement at the removed atoms. `n_modes="all"`
uses as many positive ranks as the deletion control contains.
Both windows must end on a complete eigenvalue cluster.

The receptor, interface and partner curvatures sum to the selected
complex eigenvalue sum. They describe motion of the complex. A causal
attribution of a shift to one block would also require recomputing
the modes under changes to that block.

Use `scan_interface_stiffness` to vary only crossing springs while
retaining the same deletion control. For example, compare half,
nominal and double stiffness.

```python
import numpy as np

scan = enm.scan_interface_stiffness(complex_anm, ligand, interface_scales=[0.5, 1, 2])
for row in scan["rows"]:
    print(row["interface_scale"], row["mean_log_frequency_ratio"],
          row["log_scale_derivative"])
    index = np.argmax(row["receptor_slopes"])
    print("Most sensitive receptor atom", scan["receptor_atoms"][index])
```

The derivative measures how the mean log frequency ratio changes per
unit change in log interface stiffness. Each site term describes
rescaling just its incident crossing springs. Each side sums to the
same derivative, so use one side at a time. Interpret these as local
mechanical sensitivities. A large value alone cannot establish binding
affinity or an allosteric pathway.

## Compare fluctuation origins and anchored sites

The [ATP example](../cookbook/partner_mobility.ipynb) uses a GNM with protein
Cα nodes, explicit ligand atoms and 7.5 Å springs. For a connected complex
and its connected deletion control, compute the full positive spectrum.

```python
pair = enm.compare_partner_mobility(model, receptor, partner)
print(pair.receptor_atoms, pair.delta, pair.centered_delta)
print(pair.origin_contribution)
quartet = enm.anchored_fluctuations(model, [0, 31, 65, 300])
print(quartet.node_atoms, quartet.normalized_determinant, quartet.complement)
```

The raw profile uses the diagonal of each graph's pseudoinverse, following
[Kumar and Jernigan](https://doi.org/10.3389/fmolb.2021.733148). Both
differences are complex minus deletion. The centered profile subtracts
the unweighted mean displacement of the selected receptor in each mode
before squaring. The resulting change cannot be positive beyond rounding
when adding passive springs to an unchanged network. Additional components
present in both graphs are excluded from that mean. The contribution
of the origin splits into a common change in variance of the mean and
twice the change in covariance of each site residual with that mean.

For a central-spring ANM, each site contributes a trace over three
Cartesian coordinates. Subtracting the receptor mean leaves rotations.
Use at least three noncollinear receptor nodes to fit the six rigid
motions. Only the internal comparison has the same nonincrease guarantee
as the centered GNM. Both networks must have exactly the rigid null space.

```python
cartesian = enm.compare_partner_mobility(complex_anm, receptor, partner)
np.testing.assert_allclose(
    cartesian.delta,
    cartesian.internal_delta + cartesian.rotation_contribution
    + cartesian.translation_variance_delta + cartesian.translation_cross_delta,
    atol=1e-12,
)
```

The rotation term includes cross terms. The translation cross term
sums to zero over the receptor. The change in each site's share of
the raw receptor trace, `trace_share_delta`, also sums to zero. A larger
share alone cannot establish a local increase in absolute fluctuations.

### Match controls before comparing profiles

Use the isolated receptor to avoid selecting controls on the observed
effect. For example, require a distance to the nearest site node within
2 Å of the reporter distance and at most one contact more or less.

```python
matched = enm.match_reporter_controls(
    receptor_model, site_nodes=[0, 1], reporter_nodes=[5, 8],
    distance_tolerance="2 angstrom", degree_tolerance=1,
)
for row in matched["reporters"]:
    print(row["atom_index"], [c["atom_index"] for c in row["controls"]])
```

The inputs use model positions or MolSysMT expressions. Results use
original atom indices and distances in nm. Degree counts positive
springs regardless of weight. An empty pool records a missing control.
The same atom can qualify for more than one reporter. For comparisons
across structures, intersect eligible controls by mapped identity.

### Compare anchored scans

For three or four distinct model positions, the first is the anchor.
The [normalized Gram determinant](https://doi.org/10.1002/prot.70188)
measures how close the relative displacements are to orthogonality.
Preserve the anchor under atom mapping. Changing to its complement reverses
the sign of a difference. These measurements support `save` and `load_result`.

The [villin example](../cookbook/anchored_scans.ipynb) scans the last
member of a quartet with a fixed first group. Supply two fixed nodes
for triples, three for quartets. Each scan reuses one complete spectrum.

```python
first = enm.scan_anchored_fluctuations(reference_gnm, fixed_reference)
second = enm.scan_anchored_fluctuations(variant_gnm, fixed_variant)
change = enm.compare_anchored_scans(first, second, atom_map=atom_map)
leaders = [row for row in change["rows"] if row["absolute_rank"] == 1]
```

The map pairs original reference atoms with variant atoms. Omitting
it asserts identical indexing and atom sets. Keep the same anchor,
other fixed sites, model type, cutoff and spring law. Within each row,
`delta` is the variant value minus the reference. Only observed pairs
receive ranks, with the largest signed or absolute change ranked first.
Unmatched sites retain their observed values. The term *mediator*
denotes a candidate fourth or third site. Interpreting the site as a
functional mediator requires independent evidence.

## Remove one partner at fixed geometry

Use `compare_partner_response` when an assembly includes one component
you want to remove and others that should remain mobile. For example,
start with a nonperiodic GNM or central-spring ANM containing both
proteins and any cofactors you want to keep. On a model of chains A and
B, the following comparison removes the protein nodes of B.

```python
import elastnetmt as enm

with enm.attribution():
    pair = enm.compare_partner_response(
        model,
        receptor='chain_id=="A" and group_type=="amino acid"',
        partner='chain_id=="B" and group_type=="amino acid"',
        n_modes="all",
    )

print(pair.background_atoms)
print(pair.receiver_atoms, pair.delta_sensitivity, pair.paired_counts)
pair.save("partner.npz")
restored = enm.load_result("partner.npz")
```

Both selections act on **model nodes**. A Cα-only model omits a small
ligand. To compare an explicit ligand, include its chosen atoms in the
model selection, then select them as the partner. A peptide, several
chains or a set of ligand nodes can be removed in one call. All
unselected nodes stay mobile. Removing the partner drops its incident
springs while preserving every surviving weight and coordinate.
Overlapping components, empty selections and disconnected controls
raise an error. The [1ATP recipe](../cookbook/partner_response.ipynb)
shows the entire calculation with a bundled input.

Integer `receptor` and `partner` values index the model. Integer
`sources` and `receivers` index the ordered receptor. For example, with
`receptor=[7, 2, 5]`, `sources=[1]` selects model node 2. A selection
expression for either response axis intersects the receptor in receptor
order. Output arrays use the original atom indices. `structure_index`
identifies the input structure.

| Result | Interpretation |
| --- | --- |
| `with_partner`, `without_partner` | Two standard PRS results on identical source and receiver axes. |
| `delta` | Matrix with the partner minus the matrix without it. Rows perturb sources and columns report receivers. |
| `delta_sensitivity`, `paired_counts` | Mean change and number of contributing sources per receiver. Only finite pairs in both conditions count. Self responses are excluded. Zero support gives a NaN mean. |

The default normalizes each source row by its own response in each
condition. Use `normalize=False` for raw squared responses in shared
model units. With an integer `n_modes`, each network uses its own
lowest positive modes and must preserve the last eigenvalue cluster.
Use the two PRS results directly in the [paired summary](#find-robust-receiver-changes-across-configurations)
to check sensitivity to model settings.

The control keeps the bound geometry. A change in the rigid-motion
reference can change PRS even if internal relative fluctuations stay
constant. Interpret this as a mechanical comparison. Binding affinity,
functional allostery and the response of an independently prepared free
receptor require separate evidence.

## Compare partner effects across receptor variants

Use `compare_partner_effects` to ask how a partner's mechanical effect
changes between two receptors. Start with one [partner response](#remove-one-partner-at-fixed-geometry)
per complex. For each matched source and receiver, compute the change
with the partner minus without it in both systems. Subtract the reference
change from the variant change. A positive result means the partner
effect is more positive in the variant.

```python
import elastnetmt as enm

# Keys and values are original receptor atom indices in the two systems.
correspondence = {2: 7, 6: 10, 9: 15}
with enm.attribution():
    comparison = enm.compare_partner_effects(
        reference="reference.npz",
        variant="variant.npz",
        atom_map=correspondence,
    )

for site in comparison.rows():
    print(site["reference_atom"], site["paired_count"], site["delta_sensitivity"])

comparison.save("comparison.npz")
restored = enm.load_result("comparison.npz")
```

Inputs can also be in-memory `PartnerResponse` objects. Supply a one-to-one
map from reference to variant receptor atoms. Omit unmatched sites from
the map. Omit the entire argument only for shared atom indexing with
identical receptor atom sets. Equal integer labels in independent files
do not establish molecular correspondence. For differently numbered
proteins, use a reviewed alignment such as the group pairs from MolSysMT's
`topology.get_sequence_alignment(..., return_report=True)` and translate
them to the selected receptor atoms.

| Output | Meaning |
| --- | --- |
| `source_atoms`, `receiver_atoms` | Original reference atom indices in row and column order. |
| `variant_source_atoms`, `variant_receiver_atoms` | Corresponding variant atoms in the same order. A value of −1 indicates no match on that axis. Mask these entries before indexing. |
| `delta` | Variant effect minus reference effect by pair. Self responses, missing matches and pairs with an undefined response in any condition are NaN. |
| `delta_sensitivity`, `paired_counts` | Mean change and contributing source count per reference receiver. A count of zero gives NaN. |
| `rows()` | Receiver records with both effects averaged over exactly the same sources. Unavailable values are `None`. |
| `reference`, `variant`, `atom_map` | Both original results with settings and credits, plus the correspondence. The archive contains all four matrices. |

Subtracting separately averaged profiles can mix different sources.
The [1TCD recipe](../cookbook/partner_effects.ipynb) shows how to retain
an unmatched site and check that reversing the comparison reverses the sign.

Use the same network family, cutoff, spring law and parameters, PRS
normalization, units and requested mode window. With `n_modes="all"`,
the actual positive mode counts may differ. Check the biological identity
of the partner, retained components, node representation, local spring
assignments and any custom spring function yourself. The saved settings
cannot establish that those preparations are equivalent. Differences in
geometry or contact coverage can contribute to this contrast even when
the sequence is unchanged. The result is a mechanical response and has
no binding free-energy interpretation on its own.

## Compare partner effects on pair fluctuations

Use `compare_partner_fluctuations` to ask how a variant changes the
effect of a ligand, peptide or other binding partner on the relative
motion of two receptor sites. Start with two prepared nonperiodic GNMs
or two nonperiodic central-spring ANMs. Match the cutoff, spring law,
parameters and preparation protocol. For custom functions, verify the
parameters yourself because the recorded function name can be shared.
The [1ATP recipe](../cookbook/partner_fluctuations.ipynb) follows a
peptide while ATP and two ions remain mobile.

```python
with enm.attribution():
    result = enm.compare_partner_fluctuations(
        original, modified,
        receptor='chain_id=="E" and group_type=="amino acid"',
        partner='chain_id=="I"',
        atom_map=atom_map,
    )
print(next(result.rows()))
print(result.without_partner.summary(), result.with_partner.summary())
result.save("pair_effects.npz")
restored = enm.load_result("pair_effects.npz")
```

Each prepared complex supplies a graph C. Delete only the selected
partner nodes and their incident springs to form the corresponding
control B. Both graphs retain the same receptor coordinates and the
same background components. A disconnected graph or additional free
motions invalidate the comparison.

For each pair, measure the mean-square relative displacement $R$ in
inverse model spring units. In GNM this is the sum of the two variances
minus twice their covariance. ANM uses the corresponding Cartesian
block traces. The partner effect is $D = R_C - R_B$. Thus a negative
effect means less relative motion with the partner. Use
[`compare_partner_effects`](#compare-partner-effects-across-receptor-variants)
for directed perturbation responses.

| Output | Interpretation |
| --- | --- |
| `without_partner`, `with_partner` | Two [contact comparisons](#compare-contact-changes-and-local-perturbations). Each holds both graphs, the reference and variant matrices and an edge table. |
| `reference_effect`, `variant_effect` | Signed $D$ for the two preparations on the reference reporter axis. |
| `delta` | Variant $D$ minus reference $D$. This also equals `with_partner.delta - without_partner.delta`. A positive value can mean a smaller reduction. |
| `rows()`, `paired_counts` | One record per unordered, distinct reporter pair with all four measurements, and the number of other sites comparable to each site. |

### Match nodes and choose a rigid-motion reference

Specify disjoint receptor and partner selections on each **full
model**. Strings use MolSysMT selection syntax and integers are model
positions. The same selectors run on each model unless you set
`variant_receptor` or `variant_partner`. The one-to-one `atom_map`
uses **original atom indices** across the entire complex. Map within
each role separately. Omit the argument only if both atom sets and
their indexing are identical.

Unmatched nodes remain in their own networks. Unmatched contacts
stay unassigned. A missing reporter gives −1 in `variant_atoms`,
NaN in unavailable matrix entries and `None` in the corresponding
pair record. The reference measurements remain available. To limit
quadratic output size, select at least two mapped reporters with
`nodes`. Use reference model positions within the receptor or a
selection expression, which is intersected with the receptor.

ANM removes infinitesimal translation and rotation by least squares
on **all mapped receptor nodes** in each structure. The fit needs
at least three noncollinear sites and stays fixed when you change
reporters. This prevents a change in the rigid-motion reference
when adding a mobile partner. GNM relative displacements already
cancel common translations. The default uses all positive modes.
An integer `n_modes` requests the same count separately on each graph.
Check sensitivity to this truncation before interpreting small effects.
The contrast measures a mechanical change at the supplied geometries.
Binding energies and functional outcomes require independent evidence.

## Measure a double substitution cycle

Use `compare_partner_mutation_cycle` when you have the reference,
two single substitutions and the double substitution with the same
partner. The [1ATP recipe](../cookbook/partner_mutation_cycle.ipynb)
tests whether adding the effects of F18G and F26G predicts their
combined effect on the relative motion of a pair of sites.

```python
import elastnetmt as enm

maps = {"single_a": ref_to_a, "single_b": ref_to_b, "double": ref_to_ab}
with enm.attribution():
    cycle = enm.compare_partner_mutation_cycle(
        original, variant_a, variant_b, variant_ab,
        receptor='chain_id=="E" and group_type=="amino acid"',
        partner='chain_id=="I"', atom_maps=maps,
    )
pair = next(cycle.rows())
print(pair["pairs"], pair["effects"], pair["effect_cycle"])
print(cycle.double.with_partner.summary())
cycle.save("mutation_cycle.npz")
restored = enm.load_result("mutation_cycle.npz")
```

Use four prepared complexes of the same model family and spring law.
Verify the chemical identities, pose, contact convention and coordinate
preparation. The operation uses the supplied networks. Prepare variants
separately, for example with MolSysMT's `build.mutate`, and review each
preparation report before computing a cycle.

Each preparation supplies an intact graph C and a graph B obtained by
removing only the partner, as in the [pair comparison](#compare-partner-effects-on-pair-fluctuations).
Write the partner effect as $D = R_C - R_B$. For any measurement $X$ the
signed departure from additivity is

$$
\Delta^2 X = X_{\mathrm{double}} - X_{\mathrm{single\ a}}
             - X_{\mathrm{single\ b}} + X_{\mathrm{reference}} .
$$

| Result | What to inspect |
| --- | --- |
| `without_partner`, `with_partner`, `effects` | Dictionaries of pair matrices for `reference`, `single_a`, `single_b` and `double`, in inverse model spring units. |
| `without_partner_cycle`, `with_partner_cycle` | The signed cycles in the four B graphs and the four C graphs. Large terms can cancel. |
| `effect_cycle` | The cycle in D. It equals `with_partner_cycle - without_partner_cycle` up to numerical precision. A positive value puts the double above the additive prediction on this scale. |
| `rows()`, `paired_counts` | Original atom pairs in each structure, measured terms and cycles for each unordered pair, and the number of other sites comparable to each reporter. |
| `single_a`, `single_b`, `double` | Each preparation compared directly with the same reference. Inspect both contact tables and the native graph settings. |

Map **original atom indices** directly from the reference complex to
each variant, including partners and background when available. Each
map can be partial. A value of `None` asserts identical indexing for
that variant. Omitting `atom_maps` makes that assertion for all three.
If model positions or chain labels differ, supply `receptor` or
`partner` as a dictionary of four selectors keyed by preparation.
`nodes` selects reporters on the reference model.

At least two reporters must be shared. A gap in one variant leaves
that measurement and the corresponding cycle unavailable (NaN in
matrices and `None` in rows). The other measurements remain visible.
Unmapped sites still participate in their native networks. In ANM
the rigid-motion fit uses every receptor site shared across all four
complexes, including sites outside `nodes`. Check `alignment_atoms`
before comparing these results with a standalone two-model fit.

### Check additivity of the spring weights

Use `spring_rows()` to inspect the union of contacts with identifiable
reference endpoints. Each record contains `pairs`, the four `weights`,
their `weight_cycle` and a `retained` flag for pairs outside the deleted
partner. The `additive_weight` is the sum of the two single weights minus
the reference weight, even if the double is missing. An absent spring
between mapped sites has weight zero. A missing endpoint gives `None`
for quantities that depend on it. Check each contact table's
`unmapped_variant` count for contacts with no reference pair.

Spring weights can add exactly while pair responses depart from
additivity because the response depends on the inverse operator.
In ANM, directions can change even at fixed weights. Relaxing a mobile
partner can also change the effective receptor stiffness. To assess
that mechanism compare the [reduced operators](#match-effective-stiffness-after-relaxation)
on shared nodes. A fluctuation cycle alone cannot establish an
interaction energy or a functional effect.

## Separate the sources of a mutation cycle

The [five-node example](../cookbook/mutation_cycle_decomposition.ipynb)
isolates three ways that additivity can fail. Apply the same test to a
`PartnerMutationCycle` with **all positive modes**. You can
pass its archive path directly. The operation uses the recorded graphs
and atom maps. Each of the eight reduced networks must reproduce the
original pair fluctuations.

```python
with enm.attribution():
    parts = enm.decompose_mutation_cycle(restored)

for context in (parts.without_partner, parts.with_partner):
    print(context.spring_status, context.operator_status)
    print(context.retained_atoms["reference"], context.eliminated_atoms["reference"])
    print(abs(context.operator_cycle).max())

print(next(parts.rows()))
parts.save("cycle_parts.npz")
reopened = enm.load_result("cycle_parts.npz")
```

For a Cartesian ANM, supply
`enm.decompose_mutation_cycle(restored, reference_model=complex_anm)`.
Each state's node map must be complete. All mapped coordinates must
match the reference exactly, including the partner before deletion. This
makes addition of directional stiffness matrices meaningful in one frame.
The saved result contains the verified coordinates. If the structure
changes across variants, inspect the original pair measurements.

Use `enm.summarize_mutation_sensitivity(parts)` to inspect each edit on
both backgrounds. Check the counts of unmapped edges, changed weights,
operator changes and missing reporter pairs. The same `cancelled_pairs`
count appears in both rows for an edit. It counts nonzero responses
that agree across the two backgrounds within the absolute tolerance.
The function also accepts an undecomposed cycle, a partner fluctuation
comparison or a contact change. Operator changes require a decomposition.

To check a specific response, pass `reporter_atoms=[i, j]` with the
original reference atoms of a measured pair. Each row retains the signed
`reporter_change` from its start to its end. An unmapped pair returns
`None` and an unavailable direction. A measured change within the
absolute tolerance retains its value and an unresolved direction.

### Compare two predictions of the double

For each context B and C, retain **every receptor site matched in all
four preparations** in reference order. The reporter selection controls
which pairs you measure. It leaves the retained receptor unchanged.
Relax the remaining sites, including the mobile partner in C and any
unmatched or background sites in each network. The resulting
`operators` describe the effective stiffness on this common receptor.
The `measurements` and all pair contributions follow the original
reporter order.

Write $A(X)=X_1+X_2-X_{ref}$ for an additive prediction using the two
singles. Let $L$ be the raw Kirchhoff matrix or Hessian, $K=S(L)$ the stiffness
after static relaxation and $R=F(K)$ the relative fluctuation from the
positive modes. Compare the measured double $R_{12}$ with
$P=F(S(A(L)))$ (`spring_prediction`) and
$Q=F(A(K))$ (`operator_prediction`).

| Term | Signed difference | What changes |
| --- | --- | --- |
| `raw_contribution` | $R_{12}-P$ | Replace the predicted springs with the double's actual springs. |
| `relaxation_contribution` | $P-Q$ | Add changes before or after relaxing the environment. |
| `inversion_contribution` | $Q-A(R)$ | Add changes before or after converting stiffness to fluctuations. |

The sum gives `observed_cycle` in each context. On `parts`, each term
is the difference C minus B. The three terms sum to `effect_cycle`.
Use `stiffness_contribution` **in place of the first two terms** for a
coarser split into $R_{12}-Q$ and $Q-A(R)$. All four quantities use
inverse model spring units. In contrast, `operator_cycle` is the
matrix $K_{12}-A(K)$ in stiffness units.

For the terminal pair of chain E in the [1ATP example](../cookbook/partner_mutation_cycle.ipynb),
the maximum absolute entry of each operator cycle is zero. Inversion
accounts for the observed partner cycle of about $+4.05$ × $10^{-6}$
within numerical precision. This split describes a particular sequence
of model operations. It does not establish a unique biological mechanism.

### Check which terms are supported

Inspect `spring_status` and `operator_status` in both contexts before
interpreting a missing term.

| Status | Interpretation |
| --- | --- |
| `available` | The prediction passed its checks. |
| `incomplete_map` | Adding raw springs needs a bijection of all nodes in this context, including any background. The effective prediction can still work. |
| `negative_spring` | The predicted raw network has a negative weight. Inspect `parts.cycle.spring_rows()`. The operation leaves these weights unclipped and withholds P. |
| `extra_zero_modes` | The predicted network has additional null modes. Check for disconnected components. |
| `invalid_spectrum` | The prediction failed a stability or numerical check. |

The effective prediction allows signed couplings provided the operator
is positive on the subspace orthogonal to the constant GNM mode or
the six rigid ANM motions. When a
prediction fails, only terms requiring it become `None`. A missing
individual reporter pair appears as NaN in a matrix and `None` in a
row. Reopening a decomposition restores the original cycle and credits
without recalculating any modes.

The dense workspace estimate defaults to 256 MiB. Allow additional
memory for the input archive and cycle. Use the original cycle to examine
truncated spectra.

## Check mutation cycles across model settings

Does changing the contact rule reverse the sign of a partner effect,
reduce it to zero or make one prediction unavailable? Use
`summarize_mutation_cycle_robustness` to compare the same pairs across
preparations, cutoffs or spring laws. The [worked example](../cookbook/mutation_cycle_robustness.ipynb)
shows how excluding a configuration can hide a reversal.

Supply a labeled mapping of [measured cycles](#measure-a-double-substitution-cycle)
or [decompositions](#separate-the-sources-of-a-mutation-cycle). Either
can be a result or its NPZ path. A measured cycle contributes the
eight measurements even without predictions. Use `None` for an
unavailable calculation so its label stays in the denominator.

```python
import elastnetmt as enm

study = enm.summarize_mutation_cycle_robustness(
    {"narrow": narrow_result, "wide": "wide.npz", "unavailable": None},
    pairs=[(0, 1)], atom_maps={"wide": {0: 3, 1: 0}}, zero_tolerance=1e-12,
)
print(next(study.rows()))
print(study.inputs["wide"]["with_partner"]["spring_status"])
study.save("cycle_grid.npz")
reopened = enm.load_result("cycle_grid.npz")
```

### Match the reporter pairs

The first available result defines the reference reporter axis. Here
reporters 0 and 1 in the narrow reference correspond to 3 and 0 in the
wide reference. Use **original atom indices**, including in `pairs`.
The maps between settings connect the **reference** preparations.
The maps within each source cycle then locate the three variants.

Omitting a map asserts identical atom indexing and requires the same
reporter set, even if ordered differently. An explicit partial map
leaves unpaired positions at −1 in `mapped_atoms`. Missing observations
are NaN in arrays and `None` in exported rows. Other pairs and any
available individual measurements survive. By default all distinct
pairs on the first axis are retained. Selecting pairs reduces storage
for large grids. The default dense budget is 256 MiB, excluding sources.

Check that each label refers to the same two substitutions and partner.
Use one model family. For ANM, review `alignment_atoms` in each input.
Keep spring scales comparable when interpreting numerical ranges.
If the scale changes, inspect signs separately and compare magnitudes
within each convention. A change across settings measures sensitivity
to those settings. The settings are not independent replicates.

### Compare terms on the same observations

```python
observed = study.statistics()
counts = study.statistics(configurations=["narrow", "wide"])
print(counts.observed, counts.minimum, counts.median, counts.maximum)
print(counts.changes_sign, counts.has_zero_and_nonzero)

common = study.statistics(support="stiffness")
stiffness = study.statistics("stiffness_contribution", support="stiffness")
inversion = study.statistics("inversion_contribution", support="stiffness")

import numpy as np
np.testing.assert_allclose(
    common.values, stiffness.values + inversion.values,
    atol=1e-12, equal_nan=True,
)
```

Each column of `values` represents a pair. Each row represents a
configuration. The default term is `observed_cycle` and the default
context is `effect` (C minus B). Use `context="without_partner"`
or `context="with_partner"` to inspect B or C. For example,
`study.with_partner.measurements["single_b"]` retains the intact
complex response for the second single in each configuration.

| Support | Values used for each pair |
| --- | --- |
| `available` | All finite observations of the requested term. Check coverage separately for each term. |
| `stiffness` | Require valid `operator_prediction` in both B and C. Compare the combined stiffness and inversion terms. |
| `complete` | Also require valid `spring_prediction` in both contexts. Compare raw, relaxation and inversion terms separately. |

These restrictions apply in B, C and the partner effect alike. Compare
sums **within each configuration**. Medians of contributions need not
sum to the median cycle. Inspect the [prediction statuses](#check-which-terms-are-supported)
when coverage drops. A status of `not_supplied` means the input was a
cycle without a decomposition.

`changes_sign` requires observations on both sides of the absolute
zero tolerance. `has_zero_and_nonzero` flags a measured value within
the tolerance alongside one outside it. The two flags can coexist.
Inspect `observed` before drawing conclusions. In `statistics().rows()`
both flags are `None` with fewer than two observations. The tolerance
does not change numerical extrema or medians. All values and the
tolerance use inverse model spring units.

The summary stores source settings, graph identities, mapped indices,
numbers and original method credits. Keep the source archives for the
full graphs and operators. Reading or comparing these results requires
no new eigensolve.

## Compare contact changes and local perturbations

Which springs changed between two preparations? How much of the measured
motion can you reproduce by changing those springs on the original
structure? Start with two prepared nonperiodic GNMs or two central-spring
ANMs. The [villin recipe](../cookbook/contact_changes.ipynb) prepares a
substitution with MolSysMT and compares three spring laws in separate runs.

```python
import elastnetmt as enm

with enm.attribution():
    result = enm.compare_contact_changes(reference, variant, atom_map=atom_map)
    fixed = enm.perturb_contacts(reference, result.changes)

print(result.summary())
for row in result.rows():
    if row["status"] != "unchanged":
        print(row["reference_pair"], row["variant_pair"], row["status"], row["delta_weight"])
print(result.reference_atoms, result.variant_atoms)
print(result.delta, fixed.delta)
result.save("contact_changes.npz")
restored = enm.load_result("contact_changes.npz")
```

The two graphs keep their original nodes, geometry and weights. Use
`atom_map` for a one-to-one correspondence between **original atom
indices** in the reference and variant. It may be partial. Omitting
it asserts common indexing and requires identical atom sets. Check the
correspondence even when both systems have the same number of atoms.

| Status in `rows()` | Interpretation |
| --- | --- |
| `gained`, `lost` | Both endpoints map. The spring is present in only one graph. Its weight in the other graph is zero. |
| `strengthened`, `weakened`, `unchanged` | The spring exists in both graphs. Compare the prepared dimensionless weights directly. |
| `unmapped_reference`, `unmapped_variant` | At least one endpoint lacks a match. The other pair and its weight are unknown. The change is `None`. |

Each edge appears once. `summary()` reports increases and decreases
as positive amounts on mapped pairs, including gains and losses.
`net_weight_change` subtracts the decreases from the increases. Keep
the two amounts, since their difference can be near zero. Check weight
scales before interpreting a comparison between different spring laws.

### Read a mechanical change

For any two reporters, $R(i,j)$ is the mean-square relative displacement
in inverse model spring units. It is $C_{ii}+C_{jj}-2C_{ij}$ in GNM
and the corresponding sum of Cartesian block traces in ANM. Inspect
`reference_relative_fluctuations`, `variant_relative_fluctuations` and
`delta` (variant minus reference). A positive change indicates more
relative motion. Reporter pairs need no direct spring.

Use `nodes` to restrict both matrices to a MolSysMT selection or an
ordered list of **reference model positions**. This choice leaves the
full edge comparison intact. At least two reporters must map. An
unmatched reporter has `-1` in `variant_atoms` and NaN in the variant
and difference matrices. By default the solver uses all positive modes.
With `n_modes` set to an integer, both networks use that many positive
modes. Output storage grows with the square of the reporter count.

For ANM, `compare_contact_changes` and `perturb_contacts` also accept
`alignment_nodes`. Use a MolSysMT selection or reference model positions
for at least three mapped, noncollinear nodes. The calculation removes
the best fitting infinitesimal rigid motion on that set in each
structure before measuring the reporter pairs. The default keeps each
whole network's rigid-motion reference.

### Replay individual changes

Pass a dictionary of original reference atom pairs to
`perturb_contacts`. The values are **absolute weights**. A zero removes
an existing edge. A positive value sets or adds a spring, even beyond
the original cutoff. An empty dictionary gives an unchanged control.
The original model remains available. An edit that disconnects the
network or leaves extra unconstrained motions fails.

```python
lost = {pair: w for pair, w in result.changes.items() if w == 0}
loss_only = enm.perturb_contacts(reference, lost)
```

`result.changes` contains only mapped pairs with different weights.
When replaying it, unmatched reference nodes and their contacts stay
in place. Variant-only nodes are absent. ANM also keeps the original
spring directions. Report these distinctions when interpreting the
difference between the full variant and the replay. This mechanical
control alone cannot establish a change in binding affinity or stability.

## Compare partner representations

Use `compare_partner_representations` to test how much detail a ligand,
peptide or binder needs for a particular receptor response. Prepare a
nonperiodic GNM or central-spring ANM containing the most detailed
partner and all other components you want to keep. For a receptor A
and peptide B, include the peptide heavy atoms in the model selection.

```python
import elastnetmt as enm

with enm.attribution():
    comparison = enm.compare_partner_representations(
        model,
        receptor='chain_id=="A" and group_type=="amino acid"',
        partner='chain_id=="B" and group_type=="amino acid"',
        reduced_partner='atom_name=="CA"',
        footprint="interface",
        match_interface_weight=True,
    )

for row in comparison.rows():
    print(row["representation"], row["interface_edges"],
          row["interface_weight"], row["reinforced_edges"])
print(comparison.receiver_atoms, comparison.paired_counts)
print(comparison.delta_sensitivity["reduced"])
comparison.save("representations.npz")
restored = enm.load_result("representations.npz")
```

Open `representations.npz` in Studio **Results** and choose **Show result**.
The summary reports direct interface weight, receptor coverage and whether
weight or relaxed stiffness was matched. Each receiver row shows the change
in PRS sensitivity from the deletion control and the number of non-self
sources shared by all saved graphs. Use `source_atoms` and `receiver_atoms`
on the reopened Python result for the complete original atom axes.

| Graph | Change to the original prepared network |
| --- | --- |
| `control` | Remove the full partner and every incident spring. Retain the other components and all surviving weights. |
| `explicit` | Keep the complete complex. |
| `reduced` | Keep the specified partner subset mobile. Remove all other partner nodes and their incident springs. |
| `footprint` | Start from the control and distribute the added weight uniformly across existing edges within a receptor site. By default the amount is the full receptor–partner weight. |

Omit either optional selection to skip its graph. A `reduced_partner`
expression intersects the full partner and must give a nonempty proper
subset. A `footprint` expression intersects the receptor. The special
value `"interface"` selects receptor nodes with a direct spring to the
explicit partner. The site needs an internal edge. For either selection,
integer positions index the starting model. As in the [single partner
comparison](#remove-one-partner-at-fixed-geometry), integer `sources` and
`receivers` index the ordered receptor. Degenerate networks raise an
error identifying the affected calculation.

The default preserves surviving spring weights. With
`match_interface_weight=True`, each direct receptor–partner spring in
the reduced graph is multiplied by the ratio of detailed to retained
interface weight. This requires a surviving direct contact. Springs
within either component and those to other mobile components retain their
weights. Equal total weight can leave different coverage and effective
stiffness. Use the [1ATP example](../cookbook/partner_representations.ipynb)
to see the effect on individual sites.

### Match effective stiffness after relaxation

Run a separate comparison with `match_effective_stiffness=True`. For
each graph, retain the entire receptor and let all other nodes relax,
including any background components. This gives a receptor operator
$H_{\mathrm{eff}}$ by the static reduction of
[Woodcock et al.](https://doi.org/10.1063/1.3013558). Use the same
reduction on the deletion control to obtain $H_B$. The dimensionless
stiffness added by the detailed partner is
$T = \operatorname{tr}(H_{\mathrm{eff}} - H_B)/2$.

```python
relaxed = enm.compare_partner_representations(
    model,
    receptor='chain_id=="A" and group_type=="amino acid"',
    partner='chain_id=="B" and group_type=="amino acid"',
    reduced_partner='atom_name=="CA"',
    footprint="interface",
    match_effective_stiffness=True,
)
print(relaxed.effective_stiffness)
for row in relaxed.rows():
    print(row["representation"], row["interface_scale"], row["added_weight"])
```

The reduced partner keeps its internal springs. One positive factor
rescales its direct receptor contacts. A footprint adds $T$ in total,
since a receptor edge of weight $w$ contributes $2w$ to the trace in
both GNM and central-spring ANM. The implementation checks each final
graph by full reduction to absolute tolerance $10^{-8}$. The fit is
independent of PRS sources, receivers, normalization and mode count.
The PRS calculation still uses the mobile nodes of each graph. Equal
traces can give different responses at individual sites.

Choose at least one approximation and leave `match_interface_weight`
off. A numerically unresolved or zero target raises an error. A reduced
partner needs a direct receptor contact and a reachable target with a
factor of at most 64. Static matching requires dense workspace even for
a partial spectrum. The estimate is six square float64 arrays of side
$N$ for GNM or $3N$ for ANM, with $N$ nodes in the complete model.
`effective_stiffness` is `None` when this option is off.

### Inspect the comparison

Use `contacts("reduced")` to obtain the original atom pairs and their
dimensionless weights. Each edge occurs once. In `rows()`, background
edges have at least one endpoint outside the two selections. Coverage is
the fraction of receptor nodes in direct contact with the mobile partner.
For the local model inspect `reinforced_atoms` and `added_weight`.

`responses` maps each requested representation to a PRS result.
`delta_sensitivity` subtracts the common control and averages changes
over finite non-self pairs shared by **all** selected graphs. A receiver
with no shared source has a zero count and a NaN mean. The `explicit` and
`reduced` entries on the comparison object are each a `PartnerResponse`
usable with [mapped variants](#compare-partner-effects-across-receptor-variants).
The `footprint` entry is a `PerturbationResponse` on the control's nodes.
The archive stores the control once and retains the original graph and
the weight changes needed to inspect each representation.

## Find robust receiver changes across configurations

Pass two dictionaries of saved or in-memory PRS responses to
`summarize_prs_robustness`. Give each pair the same configuration label.

```python
from elastnetmt import PRSRobustness, summarize_prs_robustness

reference = {"8 Å": "full-8A.npz", "10 Å": "full-10A.npz"}
member = {"8 Å": "relaxed-8A.npz", "10 Å": "relaxed-10A.npz"}
summary = summarize_prs_robustness(reference, member, top_k=10)
summary.save("paired-prs.npz")
reopened = PRSRobustness.load("paired-prs.npz")
rows = list(reopened.rows())
```

Each receiver gets the member-minus-reference range and median, sign counts,
rank bounds and the frequency with which a nonzero change ranks in the top k.
The rankings use absolute changes and give equal magnitudes equal ranks.
Frequencies are over that receiver's finite observations. Mark an unavailable
response with `None` in its dictionary to report the missing pair independently
of undefined values in complete comparisons.

The paired mean uses a common set of finite, off-diagonal source responses.
Pass `source_atoms` to restrict the calculation to a pocket or interface.
For independently indexed structures use the correspondence from MolSysMT or
`family_perturbation_response` to supply `atom_map` from reference to member
atom indices. The first complete reference determines output order and viewer
geometry. Use `measure="raw"` when the responses share the same force and spring
convention. The default uses self-normalized PRS.

```python
from molsysviewer_elastnetmt.adapters import render_prs_robustness

render_prs_robustness(view, summary, metric="top_k_fraction")
```

Load the first reference structure into `view` before rendering. Frequency uses
the interval from zero to one. For signed median changes, pass the same
`value_range=[-bound, bound]` across views to compare them on a common scale.

## Interpret the response

The full positive spectrum is the default for covariances and forces.
An integer `n_modes` explicitly uses the lowest positive modes. PRS records the
number used and the available count. Isolated GNM and ANM require one and six
null modes respectively. A fixed periodic cell can remove rotation symmetries.
Periodic ANM excludes its numerical kernel and records its size.

Rows in a PRS result are sources, and columns are receivers. The raw ANM matrix
contains mean squared displacements from an isotropic unit force, calculated
from squared covariance blocks. Rust evaluates the blocks in tiles and keeps
the output on the selected source and receiver axes. GNM uses one scalar
component. The display matrix divides each row by its source's self-response
by default, even when that source is outside the receiver selection.
Effectiveness and sensitivity omit same-node contributions and average over
the opposite axis in the result. Undefined averages and zero denominators
yield NaN. DFI and DCI use RMS response amplitudes, including the diagonal, with the selected
sources and receivers defining the normalization universe. Use
`project_displacement` to compare mapped, aligned displacements against the soft
modes. It accepts a single geometry difference or a series with length units.
`result.raw_sensitivity` gives the same off-diagonal receiver average on the
unnormalized response, including for an original NPZ saved with normalized
profiles.

`model.get_cross_correlations()` normalizes Cartesian covariance block traces.
`model.get_relative_fluctuations()` reports variances of relative displacements.
`model.get_distance_fluctuations(pairs)` projects displacements onto the ANM
reference pair direction. `model.get_pair_stiffness(pairs)` gives the inverse
linear compliance in normalized spring units. These outputs are separate from
the fitted experimental B-factor scale. Call
`model.thermal_covariance("300 K", "2 kJ/(mol*nm**2)")` to scale a central-spring
network by the thermodynamic temperature and declared physical stiffness.

Read a saved result with `PerturbationResponse.load("response.npz")`. Ackredit
capture contributes to the current application session when enabled. Each
archive carries the originating method bibliography and producer version.
The add-on can color the original scene from the saved arrays.

```python
from elastnetmt import PerturbationResponse
from molsysviewer import View
from molsysviewer_elastnetmt.adapters import render_response

response = PerturbationResponse.load("response.npz")
view = View()
view.load("structure.pdb")
render_response(view, response, source_atom=int(response.source_atoms[0]))
view
```

## Choose a network or perturbation

| Need | Public operation |
| --- | --- |
| Uniform, weighted or distance-dependent central springs | `GaussianNetworkModel`, `AnisotropicNetworkModel`, `InversePowerSpring`, `SequenceSpring`, or a callable receiving quantity distances and source atom pairs |
| Secondary-structure-dependent Cα springs | `SecondaryStructureSpring()` as the `spring` in GNM or ANM |
| All-pair inverse-square springs | `GaussianNetworkModel.parameter_free(...)`, `AnisotropicNetworkModel.parameter_free(...)` |
| Fixed subset of a global response | `model.get_covariance(nodes, receivers=...)` |
| Subsystem with relaxed environment | `model.get_relaxed_modes(nodes, k)` for a partial spectrum, or `model.reduce(nodes)` with optional per-node masses for VSA |
| Rigid-body ANM blocks | `rigid_blocks(model, {"domain 1": ..., "domain 2": ...})` |
| Harmonic internal coordinates | `GeneralizedAnisotropicNetworkModel(..., terms=[HarmonicTerm("angle", (0, 1, 2), weight=...)])` |
| Contact bending and backbone twist | `TensorialNetworkModel(..., bending_ratio=..., twist_ratio=...)` |
| Oriented implicit slab or prepared explicit environment | `ImplicitMembraneANM(..., slab="[-13, 13] angstrom")`, `explicit_environment(model, environment)` |
| APOP-style scoring on fixed pockets | `scan_pockets(gnm, pockets)` takes labeled node selections or an attached TopoMT Topography |
| Residue and pocket essentiality | `scan_residues(model)` scores residues, and `result.aggregate_essa(pockets)` summarizes scores by source group indices |
| ESSA2 tryptophan perturbations | `scan_essa2(gnm, nodes)` prepares and scores proposals, and `scan_rotamers(model, variants)` accepts prepared reduced networks |
| Compare modes or inspect hinge candidates | `compare_modes(model, other)`, `hinge_candidates(gnm)` |
| Compare homologous proteins | `family_signatures(members, n_modes=10)` |
| Explore selected modes | `traverse_modes(model, [0, 2], weights=[1, -0.5])`, `sample_modes(model, [0, 2], coefficients=...)` |
| Explore conformations | `adaptive_anm(model, target, target_selection=...)`, `sample_conformations(model, seed=...)` |

For generalized ANM, give ordered node tuples. Mark a sequence-dependent
term with `HarmonicTerm(..., backbone=True)` to require consecutive
MolSysMT-assigned peptide links in N-to-C order. The check rejects terms
that span a break within a chain or cross into another chain.
Local angle, torsion and curvature terms require unwrapped
coordinates. Linear angle terms restrain bends in both transverse directions.
Torsion terms require two defined bond planes. Implicit slab directions follow
the declared normal. Explicit environment models accept caller-prepared nodes
in the model’s Cartesian coordinates.

### Weight contacts by secondary structure

`SecondaryStructureSpring` combines Cα contact distances with the peptide
topology and full DSSP codes of the chosen structure. Use it in either GNM or ANM.

```python
import molsysmt as msm
from elastnetmt import AnisotropicNetworkModel, SecondaryStructureSpring

source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
model = AnisotropicNetworkModel(
    source, cutoff="8 angstrom", pbc=False, spring=SecondaryStructureSpring()
)
modes = model.get_low_modes(10)
print(model.spring_parameters["assignment_source"])
```

Each contact receives one dimensionless factor times `base_scale` (1 by
default). The rules apply in this order.

| Pair of selected protein Cα sites | Default factor |
| --- | --- |
| Directly linked by an assigned peptide bond within one chain | 10 anywhere inside the model cutoff |
| In one continuous H, G or I segment | 6 within `helix_distance` (7 Å) and at most 4, 3 or 5 peptide bonds, respectively |
| In distinct E strands | 6 within `sheet_distance` (6 Å) |
| Any other contact, including a non-Cα endpoint | 1 |

Distance limits are inclusive. The model cutoff still defines which pairs
interact. MolSysMT supplies peptide links on the complete topology, so a
segment can span a residue omitted from the node selection. A break in
peptide connectivity ends the segment. Interstrand weighting uses geometric
proximity and can apply between chains.

Automatic assignment calls MolSysMT's full DSSP operation through its optional
MDTraj provider. Supply a structure with assignable backbone atoms and use
whole molecules when preparing a periodic structure. To use existing assignments,
pass `assignments={group_index: code, ...}` or a one-dimensional sequence in
full MolSysMT group-index order. The accepted codes are H, G, I, E, B, T, S,
a space for coil, and NA. Omitted mapping keys receive NA, which leaves the
peptide-neighbor rule active. Explicit assignments use the existing group and
bond topology without running DSSP.

`model.spring_parameters` and saved responses retain the effective factors,
distances, assignments, original group indices and assignment source. The
`attribution()` context adds Ackredit records to completed analyses. The law
uses the same Rust solvers and response APIs as other central springs.
[ProDy spring rule](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/gamma.py#L182)

`adaptive_anm`, `sample_conformations` and `explicit_environment` support both
`SequenceSpring` and `SecondaryStructureSpring`. The source structure supplies
peptide paths and any DSSP assignments for the entire operation. Each
reconstructed network evaluates the contact geometry for the current structure, so
distances can cross the network cutoff or the helical and interstrand limits.
`explicit_environment` uses `base_scale` for contacts with any added node,
including contacts between two added nodes.

Conformational results expose the original structure and spring parameters in
`result.parameters`. The explicit-environment reduction records the prepared
spring in `result.spring_parameters`. For these two laws, its `source_topology`
entry records the original structure and maps each reconstructed network atom to
its original atom and spring group indices. Appended environment atoms have
`None` in that source map.

### Build a tensorial network

Supply a protein with one selected Cα per residue. The model adds angular
restraints for contacts sharing a Cα and twist restraints for consecutive
quartets connected by assigned MolSysMT peptide bonds. Chain breaks and gaps
in the selection delimit twist paths. B/γ and K/γ have squared-length units.
For this example, `1 angstrom**2` and `2 angstrom**2` set the two ratios.

```python
from elastnetmt import TensorialNetworkModel, attribution

with attribution():
    model = TensorialNetworkModel(
        "protein.pdb",
        cutoff="8 angstrom",
        bending_ratio="1 angstrom**2",
        twist_ratio="2 angstrom**2",
    )
    response = model.perturbation_response(sources=[0, 3], n_modes=10)

print(model.n_bending_terms, model.twist_quartets)
```

`twist_quartets` uses model node positions. `node_map()` gives their source
atom indices. A positive twist ratio requires assigned peptide bonds in the
source. Set `twist_ratio="0 angstrom**2"` for contact bending on a Cα-only
input. Setting both ratios to zero recovers ANM on the same nodes. The model
uses unwrapped isolated coordinates and the dense spectral route.
[Tensorial model](https://doi.org/10.1002/prot.24153)

### Compare pocket perturbations

APOP-style scans return individual shifts, mode correspondence and the two
standardized contributions. Set `sparse=True` to calculate only the requested
mode windows. `reference_modes=5, candidate_modes=9, matching="independent"`
uses the mode windows and matching rule of the APOP reference implementation.
Independent matching can select a candidate more than once. TopoMT's fpocket
descriptor retains its field `local_hydrophobic_density_score`. Inspect match
overlaps when low modes are nearly degenerate.

For a densely connected GNM, `scan_pockets(model, pockets, sparse=True,
solver="lanczos")` applies Lanczos to the reference and every perturbation.
Each spectrum must satisfy the same residual and inertia checks. The sparse
default is shift-invert. Both routes report the solver, the number of
candidate symbolic reuses and the operator application counts in
`scan.parameters`.

### Prepare and score tryptophan perturbations with ESSA2

Use a nonperiodic Cα GNM with a constant spring. MolSysMT uses PDBFixer
to reconstruct the side chain when the target is another amino acid.
MolSysMT sets the χ1/χ2 angles and measures the distance from the proposed
side chain to heavy atoms in other groups of the original structure.

```python
import elastnetmt as enm
import molsysmt as msm

source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
gnm = enm.GaussianNetworkModel(source, cutoff="10 angstrom", pbc=False)
result = enm.scan_essa2(gnm, nodes=[52, 70, 125], n_modes=10)

print(result.targets, result.rotamer_counts, result.scores)
print(result.preparation["proposals"][52])
```

`nodes` accepts model node positions or a MolSysMT selection. The returned
`targets` are group indices on the source system. The default proposes six
χ1/χ2 pairs and accepts poses with a minimum intergroup distance of 2 Å.
Set `minimum_intergroup_distance` to choose the geometric threshold. Supply
`torsion_angles` as an angular quantity with one row per χ1/χ2 pair to use a
different proposal set. The result keeps the decision and minimum distance
for each proposal. Scoring requires at least one accepted proposal per
target and averages the fluctuations of the accepted proposals.

### Use sparse relaxation for large residue scans

Select `sparse=True` in `scan_residues` for finite-cutoff GNM and ANM,
or in `scan_essa2` for its constant-spring GNM. Rust uses the augmented
sparse operator to certify the relaxed Cα modes. Any environment zero
modes must be decoupled from the retained Cα nodes.

```python
essa = enm.scan_residues(gnm, nodes=[52, 70, 125], sparse=True)
essa2 = enm.scan_essa2(gnm, nodes=[52, 70, 125], n_modes=10, sparse=True)
```

Each sparse mode count must be smaller than the corresponding positive
spectrum. The solver and iteration controls appear in `essa.parameters`
and `essa2.preparation`.
The dense route is the default and is useful for smaller networks or the
complete ESSA2 spectrum. Both routes use the same MolSysMT preparation
and retain the original group and atom indices.

### Summarize ESSA by pocket

Pass each pocket's distinct MolSysMT `group_index` values on the original
scan source, including any groups you want to count toward coverage.
Use `group_index` to keep residues with identical PDB identifiers on
different chains distinct.

```python
pocket_groups = {"site-a": [52, 70], "site-b": [125, 151]}
pocket_essa = essa.aggregate_essa(pocket_groups)
```

Each scored group contributes equally. `mean_shift_percent` averages
the raw residue shifts. `mean_residue_z` averages the z scores from the
original residue scan. The result lists both scored and missing group
indices and reports `None` for both means when no group was scored.
Reopen an ESSA archive with `ModeShiftScan.load` to apply the same
aggregation without rebuilding the models.

Run `python -m examples.subsystem_prs_1tcd OUTPUT_DIRECTORY` from the
repository root to reuse one TopoMT pocket set for PRS, ESSA and APOP.
The rankings use the dimer and isolated chains on their original atom axes.
APOP keeps the hydrophobicity
measured on the dimer and standardizes the scores within each context's
mapped pocket cohort. Use raw shifts to compare across cohorts, and use
the recorded pocket memberships when assessing changes in rank.

### Compare prepared rotamers with ESSA2

Prepare the variant geometries with MolSysMT and build a GNM for each
variant, including the atoms of the perturbed residue. Use `reduce` to relax
those extra nodes and retain the same Cα atoms as the reference. When the
variant has different atom indices, pass the MolSysMT atom map from the
reference system to the variant system, alongside the reduced model.

```python
from elastnetmt import scan_rotamers

result = scan_rotamers(
    reference,
    {
        ("A", "126"): [(rotamer_a1, map_a1), (rotamer_a2, map_a2)],
        ("B", "126"): [(rotamer_b1, map_b1)],
    },
    n_modes=10,
)

for target, change, score in zip(
    result.targets, result.mean_changes, result.scores, strict=True
):
    print(target, change, score)
```

`mean_changes` is the mean of reference minus mean perturbed fluctuation
over the retained nodes. `scores` standardizes those values across the
supplied residues. A constant cohort has neutral scores, and the raw changes
remain available. `rotamer_counts` gives the number of variants averaged for
each residue. The same atom and mode conventions apply to every variant.

## Save and inspect a pocket scan and its response

Run `scan_pockets` on a labeled mapping or a TopoMT Topography attached to the
same molecular system and structure. The result retains the raw hydrophobic
descriptor, the effective network and solver settings, the mapped model atoms
and its attribution. `scan.perturbation_response()` uses the same reference
modes as the pocket scan. PRS evaluates the original network with the pocket
nodes as force sources. It defaults to the top-ranked pocket and accepts a
label and an optional receiver selection. Save the scores and the selected
pocket's PRS to reopen them in a later session. The example uses the saved
fpocket output bundled with TopoMT in `data/fpocket4/sample`.

```python
from elastnetmt import (
    GaussianNetworkModel,
    ModeShiftScan,
    PerturbationResponse,
    attribution,
    scan_pockets,
)
from molsysviewer import View
from molsysviewer_elastnetmt.adapters import render_response, render_scan_target
from topomt.third_party.fpocket.api import load_topography

source = "3LKF.pdb"
topography = load_topography(source, pdb_file=source, output_dir="3LKF_out")
model = GaussianNetworkModel(source, cutoff="8 angstrom", pbc=False)
with attribution():
    scan = scan_pockets(
        model,
        topography,
        sparse=True,
        reference_modes=5,
        candidate_modes=9,
        matching="independent",
    )
    prs = scan.perturbation_response()
    scan.save("pocket-scan.npz")
    prs.save("pocket-prs.npz")

scan = ModeShiftScan.load("pocket-scan.npz")
prs = PerturbationResponse.load("pocket-prs.npz")
target = prs.metadata["pocket_target"]
print(target, scan.atom_indices_for(target))
view = View()
view.load(source)
render_response(view, prs)
render_scan_target(view, scan, target=target, representation=None)
view
```

The viewer colors the receivers by their response to the selected pocket's
sources and highlights the source nodes in orange. The score archive preserves
the ranking, atom mappings and attribution. Save each PRS you intend to reopen
while the reference modes are still in memory. TopoMT keeps the original
pocket surface and geometry. The viewer checks the mapped geometry
before displaying the result. Use the `frame` argument to specify a nonzero
viewer structure index.

## Compare families and sample conformations

`family_signatures` takes a mapping from member labels to molecular systems.
Select one Cα per residue in one chain per member. MolSysMT aligns the sequences
and fits ANM structures on the common core. Each network includes the full
selected member, and the result gives per-site fluctuations and pairwise RMSIP
and covariance overlap. `correlations=True` adds the mean and dispersion of
the cross-correlation matrices on the common core. Fluctuations are the
inverse-eigenvalue-weighted squared amplitudes in normalized spring units.
Rust calculates correlations from the traces of the covariance blocks.

Use `sparse=True` with a finite cutoff and a positive `n_modes` to calculate
a certified window for each member. Set `solver="lanczos"` to use the
unshifted solver, and `eigen_tolerance` or `max_iterations` to adjust its
certification. The diagnostic for each label is available in
`result.parameters["member_spectra"]`.

```python
import molsysmt as msm
from elastnetmt import family_signatures

pdbs = msm.systems["T4 lysozyme L99A"]
family = family_signatures(
    {"181L": pdbs["181l.pdb"], "1L17": pdbs["1l17.pdb"]},
    selection='atom_name == "CA" and group_type == "amino acid"',
    cutoff="8 angstrom",
    n_modes=10,
    sparse=True,
    correlations=True,
)
family.rmsip
```

### Compare PRS across homologous structures

`family_perturbation_response` maps sources and receivers from one reference
structure onto the homologous Cα positions of the other members. Each member
keeps its full selected chain in the model. Use a MolSysMT selection or explicit
reference atom indices for either axis. Explicit indices preserve their order
and must belong to the common core.

`result.responses` contains a portable PRS result for each member on its
original molecular axis. `result.difference("1L17")` subtracts the reference
matrix from the corresponding matrix of 1L17. Isotropic PRS is invariant under
rigid rotations, so the member geometries remain available in their original
coordinates for standalone rendering.

The {download}`181L–1L17 example <../../../../examples/family_prs_181l.py>`
selects the Cα atoms of residues with a protein heavy atom within 4 Å of the
observed benzene in 181L. It uses ten certified modes from an isolated 8 Å ANM
per member and calculates the response at every common Cα receiver. The two
NPZ files retain the matrices and maps. The report gives the agreement and
largest changes in mean receiver sensitivity. In the optional viewer export,
blue marks lower sensitivity in 1L17 and red marks higher sensitivity.

```bash
python examples/family_prs_181l.py 181l-family --export-view
```

### Check the sensitivity of PRS comparisons to model settings

The {download}`PRS robustness workflow <../../../../examples/prs_robustness.py>`
uses cutoffs of 8, 10 and 12 Å and windows of 5, 10 and 20 certified positive
modes. It holds the sources and receivers fixed for the 181L–1L17 pocket and
for chain A of the 1BRS complex. The 1BRS comparison evaluates chains A and D
together, chain A with D statically relaxed, and chain A with its contact
network rebuilt in isolation at the same coordinates.

```bash
python -m examples.prs_robustness prs-robustness
```

Each report records the exact input files, atom maps and archives for all
configurations. Each NPZ includes the spectral certificate and attribution.
`receivers.csv` summarizes the raw and normalized changes separately. It gives
the range, sign counts and rank range per receiver. Rank one is the largest
absolute change for a configuration. Ties share rank and undefined changes
are counted separately.

### Traverse or sample selected modes

Choose one, two or three zero-based positive modes of an isolated ANM.
`traverse_modes` follows a signed combination with the requested terminal
nodal RMS displacement. It includes the reference geometry and the requested
number of steps per direction. For 181L, component-scoped reconstruction
uses protein anchors for protein atoms and holds the separate benzene fixed.

```python
import elastnetmt as enm
import molsysmt as msm

source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
model = enm.AnisotropicNetworkModel(source, cutoff="12 angstroms", pbc=False)
path = enm.traverse_modes(
    model,
    [0, 2, 5],
    weights=[1, -0.5, 0.25],
    amplitude="1 angstrom",
    steps_per_direction=4,
    interpolation_scope="component",
    sparse=True,
)
path.save("181l-mode-path.npz")
restored = enm.ModeSamples.load("181l-mode-path.npz")
restored.nodal_rms
```

If your LinDelInt installation exposes `PreparedMap`, share a
`ModeInterpolationCache` across sweeps on the same reference geometry.
The first call constructs one map per interpolated group. Later calls
reuse those maps across weights, modes or coefficient tables when the
ordered source and target atom indices, coordinates and unit match.

```python
cache = enm.ModeInterpolationCache()
settings = dict(interpolation_scope="component", interpolation_cache=cache)
opening = enm.traverse_modes(model, [0, 2], weights=[1, -0.5], **settings)
closing = enm.sample_modes(
    model, [0, 2], coefficients="[[-0.5, 0.25], [-0.25, 0.125]] angstroms",
    **settings,
)
```

The cache applies to LinDelInt reconstruction with the default
`interpolation_engine="vectorized"`. Use a separate cache for each
reference geometry you want to keep ready. The sampled structures and
attribution can be saved with `ModeSamples.save`, and reloaded without
the cache. The saved parameters record `prepared_map` when a map ran.

Use `sample_modes` for independently chosen coefficients or for seeded draws
within explicit bounds. A coefficient is a signed length multiplying a mode
direction of unit nodal RMS. Each row generates one structure.
The result records `coverage="geometric"` and the counts of proposed,
accepted and rejected structures in `parameters["proposal_counts"]`.
Acceptance at this stage means the sampler generated and mapped the
structure. A failed reconstruction raises an error for the call.

```python
from elastnetmt import sample_modes

requested = sample_modes(
    model,
    [0, 2],
    coefficients="[[0, 0], [0.5, -0.2], [-0.5, 0.2]] angstroms",
    interpolation_scope="component",
)
seeded = sample_modes(
    model,
    [0, 2],
    bounds="[[-0.6, 0.6], [-0.3, 0.3]] angstroms",
    n_samples=12,
    seed=67,
    interpolation_scope="component",
)
```

Use a regular grid when you want to cover every combination of points at
fixed intervals. The final mode varies fastest, so in this example the first
three structures share the same coefficient for mode 0.

```python
grid = sample_modes(
    model,
    [0, 2],
    bounds="[[-0.6, 0.6], [-0.3, 0.3]] angstrom",
    grid_shape=(5, 3),
    interpolation_scope="component",
)
```

This returns 15 structures. Give an integer grid size for one mode or one
axis size per mode. Each axis includes both bounds. An axis of size one
uses the midpoint, so a fixed coefficient can be represented by equal
bounds on that axis. The archive records the grid shape, bounds and
coefficient rows in structure order.

Use the Gaussian design to vary the coefficients with a relative standard
deviation proportional to the inverse square root of each selected
eigenvalue. The sampler applies one scale to the ensemble, so each structure
can have a different amplitude. The mean of their nodal RMS displacements
equals `mean_rms`, which defaults to 1 Å.

```python
gaussian = sample_modes(
    model,
    [0, 2, 5],
    distribution="gaussian",
    mean_rms="0.5 angstrom",
    n_samples=24,
    seed=1729,
    interpolation_scope="component",
    sparse=True,
)
```

Selected-mode sampling and traversal support isolated ordinary ANMs with
uniform or weighted springs, generalized ANMs with internal-coordinate
terms, tensorial networks with bending and twist, and implicit membrane
ANMs. Use the dense solve for those ANM variants. The certified sparse route
selects a low positive-mode window of the ordinary finite-cutoff ANM.

The result keeps the signed basis, requested and realized coefficients, nodal
RMS and the residual outside the selected subspace. Use `result.molecular_system`
with MolSysMT or MolSysViewer. `result.atom_indices` maps output atoms to the
reference, and `result.node_indices_on_output` locates the modeled nodes.
The portable archive contains the MolSysMT structures, their chemical state,
mappings and attribution. Choose a new archive path when saving.
For a Gaussian ensemble, the archive also records the selected eigenvalues,
relative standard deviations and random seed.

For modeled atoms only, use `output_selection=None`. Other selections must
include all modeled nodes. `reconstruction="residue"` copies the displacement
of each residue's modeled atom to the other atoms in that residue. LinDelInt
is the default geometric reconstruction. Both LinDelInt and radial
interpolation can use all anchors or fit each chain or component separately.
Each interpolated group needs at least four anchors spanning three
dimensions. The sampler projects the selected basis once and reuses it for
every coefficient row. `max_structures` bounds the requested design before
structures are allocated.

To use a linear radial basis with an affine tail and zero smoothing, set
`reconstruction="radial"`. For example, extend three signed modes to the
protein in 181L and keep components without anchors fixed.

```python
samples = enm.sample_modes(
    model,
    [0, 2, 5],
    "[[0, 0, 0], [0.5, -0.25, 0.1]] angstroms",
    reconstruction="radial",
    interpolation_scope="component",
    sparse=True,
)
samples.parameters["interpolation_settings"]
```

In Studio, open **Sampling → Advanced options**, select **Radial (SciPy)**,
and choose the interpolation scope. The archive records the executed SciPy
version and the ModeHunter references. Distinct anchor coordinates and a
stable fit are required in each interpolated group. The generated
structures describe the chosen geometric proposal.
[SciPy RBFInterpolator](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.RBFInterpolator.html) ·
[ModeHunter](https://doi.org/10.1021/acs.jpcb.4c05077)

### Fit a mode mixture to a mapped displacement

Use `fit_mode_samples` to fit the coefficients of one to three selected
modes jointly. For an experimental target, align it with MolSysMT and
subtract the reference coordinates on the corresponding nodes. Pass the
displacements as a length quantity in the reference Cartesian axes.
`nodes` sets the model-node order for the fit. Leaving it unset uses all
modeled nodes. The result contains one structure per input displacement.

`project_displacement` can rank the modes by signed overlap. The joint
fit accounts for the fact that mode directions restricted to a local
selection can overlap one another. The example sets a 0.2 Å nodal RMS
amplitude for the normalized response to two forces and fits three modes
using five observed nodes.

```python
import numpy as np

observed_nodes = [33, 9, 48, 25, 41]
response = model.respond_to_force([[1, 0, 0], [-1, 0, 0]], sources=[15, 99], n_modes=3)
rms = np.sqrt(np.mean(np.sum(response**2, axis=1)))
target = enm.pyunitwizard.quantity(0.02 * response[observed_nodes] / rms, "nm")
fitted = enm.fit_mode_samples(
    model, [2, 0, 1], target, nodes=observed_nodes, interpolation_scope="component",
)
fitted.fit_rms_error
fitted.save("181l-fitted-modes.npz")
```

The saved result keeps the observed displacement on `fit_atom_indices`,
the fitted length coefficients and the rank and singular values of the
local basis. Rank below the number of modes indicates multiple mixtures
with the same residual. The solver chooses the one with minimum
coefficient norm. `fit_rms_error` measures the linear residual only on
the observed nodes. For RTB, the fit uses tangent directions and the
generated structures use finite block rotations.

### Generate structures from a force response

`sample_force_response` superposes the applied forces and uses all positive
modes, or the lowest `n_modes`, to compute a single directional response.
Give one Cartesian force vector per selected model node, in normalized spring
units. Supply a signed length or an array of signed lengths to set the nodal
RMS amplitudes. Positive amplitudes follow the response, negative amplitudes
reverse it and a zero amplitude reproduces the reference structure.

```python
response = enm.sample_force_response(
    model,
    [[1, 0, 0], [-1, 0, 0]],
    sources=[99, 15],
    amplitudes="[-0.3, 0, 0.2] angstrom",
    n_modes=10,
    sparse=True,
)
response.save("181l-force-response.npz")
reopened = enm.ForceResponseSamples.load("181l-force-response.npz")
reopened.nodal_displacements
```

The example uses the certified sparse solver on an isolated finite-cutoff
ANM. By default, each residue with one modeled node follows its displacement.
Set `reconstruction="lindelint"` or `"radial"` for scoped interpolation, or use
`output_selection=None` for modeled atoms only. In the archive, `forces`
follows `source_atom_indices` and the raw `response` follows
`node_atom_indices`. The signed lengths specify the scale of these geometric
proposals. For a prescribed nonzero amplitude the force must have a resolved
response in the selected spectrum.

For a Cartesian VSA model, specify forces and amplitudes on the retained
nodes. A reduction with `retain_environment=True` reconstructs the other
modeled nodes by harmonic relaxation. The saved result reports their
displacements on `recovered_environment_atom_indices`, with corresponding
positions in the returned system on `environment_indices_on_output`.

```python
vsa = model.reduce([25, 2, 137, 16, 78, 45, 156, 12], retain_environment=True)
relaxed_response = enm.sample_force_response(
    vsa, [[1, 0, 0], [-1, 0, 0]], sources=[5, 2],
    amplitudes="[-0.2, 0, 0.2] angstrom", n_modes=10,
)
relaxed_response.environment_displacements
```

In this example the sources are positions within the eight retained nodes.
The requested RMS is measured on those eight nodes. The same procedure
works for an explicitly merged environment built with
`explicit_environment(..., retain_environment=True)`. A reduction that
discards the harmonic map returns the retained nodes by default.

### Sample rigid blocks and relaxed subsystems

RTB and VSA use the same sampling and traversal functions with a dense
eigensolve. For RTB, give each block a label and a disjoint set of model node
indices that together cover the network. The example splits the 181L ANM
above into two blocks to illustrate the API.

```python
import elastnetmt as enm

half = model.n_nodes // 2
rtb = enm.rigid_blocks(model, {
    "first": list(range(half)),
    "second": list(range(half, model.n_nodes)),
})
rigid_path = enm.traverse_modes(
    rtb, [0, 2, 5], amplitude="0.8 angstrom", steps_per_direction=2,
)
```

Each RTB block undergoes a finite rotation and translation that preserve its
internal distances. Unmodeled atoms in a group follow its modeled block
when all modeled atoms in the group belong to that block. Groups without
modeled atoms remain fixed. The requested amplitude refers to the mode
directions at the reference geometry. Use `rigid_path.nodal_rms` to read
the RMS displacement after the finite rotations.

Use the same RTB model with `sample_force_response` to combine forces
through the block spectrum and reconstruct finite block motions. The
signed amplitudes specify the tangent nodal RMS. Read `nodal_rms` for
the realized value and `nodal_displacements` for the finite Cartesian
changes used as geometric targets.

```python
block_response = enm.sample_force_response(
    rtb, [[1, 0, 0], [-1, 0, 0]], sources=[99, 15],
    amplitudes="[-0.3, 0, 0.2] angstrom",
)
block_response.nodal_rms
block_response.save("181l-rtb-response.npz")
```

The archive records the raw tangent response and block partitions on the
modeled and output atom axes.

For VSA, `nodes` are indices in the source model. With
`retain_environment=True`, the reduced model keeps the harmonic displacement
map for the other modeled nodes. Sampling can then reconstruct those nodes
and use them as additional anchors for LinDelInt.

```python
vsa = model.reduce([9, 0, 1, 5, 25, 33], retain_environment=True)
relaxed_samples = enm.sample_modes(
    vsa, [0, 2], distribution="gaussian", mean_rms="0.1 angstrom",
    n_samples=12, seed=1337, interpolation_scope="component",
)
```

When the map is retained, sampling defaults to the full structure. Otherwise
it defaults to the retained nodes. Use `output_selection=None` to request
only the retained nodes in either case. If you give `reduce` one mass per
source node, Gaussian proposals use the VSA mass-normalized eigenvectors.
The archive records the ordered source axis, the recovered atom indices,
and the effective mass metric on the selected directions when masses were
supplied.

For an explicit environment, pass `retain_environment=True` to
`enm.explicit_environment` and sample its result in the same way. The output
atom indices address the merged system, with the original model nodes first.
MolSysMT's merge currently requires one chemical state per input.

For an implicit membrane, pass an `enm.ImplicitMembraneANM` to either
sampling function. The archive records the slab bounds, normal and
in-plane scale factor alongside the selected directions.

### Refine a selected-mode path with positional restraints

`refine_mode_path` moves the harmonic restraint centers to the ANM targets
at each step and minimizes in a reused OpenMM context. Both signed branches
start at the same minimized reference. Use a prepared, isolated molecular
system with complete force-field parameters and unconstrained bonds.
The assigned chemical state of the starting structure must agree with the
prepared system's reference state used by OpenMM. This operation requires
OpenMM.

```python
import elastnetmt as enm
import molsysmt as msm

source = msm.systems["alanine dipeptide"]["alanine_dipeptide.h5msm"]
model = enm.AnisotropicNetworkModel(
    source, selection='atom_type != "H"', cutoff="all", pbc=False
)
path = enm.traverse_modes(model, [0, 2], amplitude="0.2 angstrom", steps_per_direction=1)
refined = enm.refine_mode_path(path, restraint_strength="5000 kJ/mol/nm**2")
refined.target_rms_error
refined.save("alanine-refined-path.npz")
restored = enm.RefinedModePath.load("alanine-refined-path.npz")
```

The default initialization starts from the preceding minimized structure.
Use `initialization="lindelint"` to project the difference between the preceding
node positions and the new centers. Use `initialization="residue"` to translate
each residue from its sole modeled atom. A zero restraint strength gives a
matched free-minimization control. Supply `force_tolerance` and
`max_iterations` to control the minimization. Read `converged` alongside the
force RMS to identify any structure that missed the tolerance.

If preparation changes the atom axis, give `prepared_system` with one
structure in the same Cartesian axes and an explicit `atom_map` from the
sampled atoms to the prepared atoms. Use a MolSysMT atom-map record or an
integer index vector with -1 for sampled atoms absent from the prepared
system. Include every modeled atom in the map. The archive retains both
the targets and the prepared refined structures along with the measured
modal coefficients, restraint energy, force-field energy and attribution.
The refined `molecular_system` is available for MolSysMT and MolSysViewer.

`refine_mode_path` also accepts an adaptive `ConformationalPath` loaded from
disk. Each saved structure supplies its Cartesian restraint centers, in path
order starting with structure 0. For a path computed on a node subset, supply
the complete prepared system and the map from path nodes to prepared atoms.
In this example, `prepared` retains the original atom order.

```python
adaptive = enm.ConformationalPath.load("adaptive-path.npz")
refined = enm.refine_mode_path(
    adaptive,
    prepared,
    atom_map=adaptive.source_atoms,
    initialization="lindelint",
    restraint_strength="5000 kJ/mol/nm**2",
)
refined.save("adaptive-refined.npz")
reopened = enm.RefinedModePath.load("adaptive-refined.npz")
```

If preparation changed the atom order, index the original-to-prepared map
with `adaptive.source_atoms` to obtain `atom_map`. For an adaptive path the
result retains Cartesian target errors, energies and force RMS. Modal
coefficients and off-subspace RMS are available for fixed-basis samples
and traversals. The adaptive refinement archive embeds the original path
and its attribution alongside the minimized structures.

For a separately parameterized complex, pass an existing
`openmm_system` with the particles in the order of `prepared_system` and the
declared chemical state. Use a nonperiodic system with one particle per atom.
The supplied model's distance constraints apply during refinement.
ElastNetMT creates the context through MolSysMT from a copy and records the
model's SHA-256 fingerprint with the result.
Keep the original mechanical model to reproduce the minimization.

### Minimize modal proposals independently

For an ANMD-style sweep, reconstruct each proposal by residue and give
every minimization the same prepared reference. Use zero positional
restraint strength for an unrestrained relaxation. The force-field energies,
convergence flags and Cartesian target errors are available for each structure.

```python
targets = enm.traverse_modes(
    model, [0, 2], weights=[1, -0.5], amplitude="0.2 angstrom",
    reconstruction="residue", steps_per_direction=2,
)
independent = enm.refine_mode_path(
    targets, initialization="residue", independent=True,
    forcefield="AMBER99SBILDN", implicit_solvent="OBC2", constraints="hbonds",
    restraint_strength="0 kJ/mol/nm**2",
)
independent.save("independent-refinement.npz")
```

Use `constraints="hbonds"` to constrain bonds involving hydrogen in the
model built by MolSysMT. For constrained runs, `converged` follows the
MolSysMT minimization report. The report records the objective gradient,
relative constraint errors and optimizer stop reason for each structure in
`parameters["minimization_reports"]`. The separate `force_rms` field
reports the physical force components. An absent engine measurement is
stored as `null` in the report and leaves the convergence flag false.

For a model with distance constraints, set `max_restarts=1` to allow one
continuation when MolSysMT reports an unconverged engine return after making
progress. The continuation starts from the returned structure with the same
restraint centers and force tolerance. All attempts for a structure share its
`max_iterations` budget. The final attempt stays in `minimization_reports`,
and earlier attempts appear in `parameters["preceding_minimization_reports"]`.
The default `max_restarts=0` runs one minimization per structure.

### Inspect optimizer progress

If MolSysMT supports `history_stride`, request sampled diagnostics with or
without distance constraints. The default stores no callback history.
This example reuses the residue-based `targets` from the previous section.

```python
tracked = enm.refine_mode_path(
    targets, initialization="residue", independent=True, constraints="hbonds",
    restraint_strength="0 kJ/mol/nm**2", history_stride=10,
)
report = tracked.parameters["minimization_reports"][0]
history = report["optimizer_history"]
for row in history["rows"]:
    print(row["callback"], row["penalty_phase"], row["objective_gradient_rms"])
```

Each attempt has its own callback count. A new constraint penalty phase
can reset the local optimizer iteration. Use `callback` to order the
sampled rows. MolSysMT limits the number of rows and keeps the last callback
when one exists. Check `omitted_callbacks` and `truncated_by_limit` before
interpreting gaps. The raw constraint error at a callback can differ from
the final error after projection. Use `tracked.converged` for the outcome.

### Refine a set of independent proposals

For separate sweeps, call `traverse_modes` once per mode. You can scale
each amplitude by the square root of the reference-to-selected eigenvalue
ratio. ElastNetMT measures the requested amplitude on the modeled nodes.
For an explicitly prepared system with a different atom order, provide the
same `prepared_system` and `atom_map` as in restrained refinement.

You can also independently refine proposals from `sample_modes` or
`fit_mode_samples`. The example combines two modes of 181L with a
different coefficient pair in each structure.

```python
data = msm.systems["T4 lysozyme L99A"]["t4_lysozyme_L99A.h5msm"]
prepared = msm.convert(data, selection='molecule_type == "protein"')
model = enm.AnisotropicNetworkModel(prepared, cutoff="8 angstrom", pbc=False)
targets = enm.sample_modes(
    model, [0, 2], coefficients="[[-0.12, 0.08], [0.18, -0.04]] angstrom",
    reconstruction="residue",
)
refined_samples = enm.refine_mode_path(
    targets, initialization="residue", independent=True,
    restraint_strength="5000 kJ/mol/nm**2",
)
refined_samples.save("refined-samples.npz")
reopened = enm.RefinedModePath.load("refined-samples.npz")
```

The refinement uses the saved reference coordinates as the common starting
geometry unless you supply a prepared system. Each output structure
corresponds to the same row in `reopened.targets.coefficients`.
`reopened.parameters["reference_structure_index"]` is `None` for these
proposals. To refine node-only proposals on the complete protein, pass
`prepared_system=prepared` and `atom_map=targets.atom_indices` for the
original atom order shown here. Moving-restraint dynamics and umbrella
sampling require an ordered traversal or adaptive path.

### Refine structures from a force response

Use a prepared, isolated system for the force response and its refinement.
Each proposal uses the same starting geometry for reconstruction. The
prescribed node positions set the Cartesian restraint centers.

```python
data = msm.systems["T4 lysozyme L99A"]["t4_lysozyme_L99A.h5msm"]
protein = msm.convert(data, selection='molecule_type == "protein"')
model = enm.AnisotropicNetworkModel(protein, cutoff="8 angstrom", pbc=False)
proposals = enm.sample_force_response(
    model, [[1, 0, 0], [-1, 0, 0]], sources=[99, 15],
    amplitudes="[-0.3, 0.2] angstrom", n_modes=10, sparse=True,
)
refined_force = enm.refine_mode_path(
    proposals, initialization="residue", independent=True,
    restraint_strength="5000 kJ/mol/nm**2",
)
refined_force.save("181l-refined-force-response.npz")
```

Repeat with `restraint_strength="0 kJ/mol/nm**2"` for the free-minimization
control. The result retains the original `ForceResponseSamples` in
`targets` and reports `target_rms_error`, both energy terms and the
measured force convergence in amplitude order. For node-only proposals
on a larger prepared topology, pass `prepared_system` and its
sample-to-prepared `atom_map`.

When a VSA response includes a recovered environment, refinement uses
its mapped coordinates to initialize those atoms. The restraints act
on the retained model nodes.

For RTB force responses use `initialization="rigid_blocks"` and
`independent=True`. The prepared topology must give the mapped model
nodes the same reference geometry as the RTB result. Even when the
geometric archive contains only modeled nodes, the mapped prepared
structure supplies the atoms of each block. MolSysMT applies finite
transforms to those blocks at initialization and uses the resulting
nodal positions as the restraint centers.

### Drive a mode path with moving restraint centers

Start from a `RefinedModePath` and advance the Cartesian restraint centers
with Langevin dynamics. Each interval connects adjacent targets on the
ordered path. With a prescribed traversal, interpolate the coefficients and
evaluate the corresponding centers. With an adaptive path, interpolate the
saved Cartesian node positions directly. OpenMM integrates at the updated
centers for the current block. Every saved structure has its own target,
time, coordinates and velocities.

Guided paths, umbrella windows and short representative dynamics use
`molsysmt.molecular_dynamics.run_steps` when available. Earlier MolSysMT
revisions use the OpenMM integrator directly. The dynamics settings record
the operation in `integration_route`. Refinement and guided paths also
record `restraint_energy_route` when a restraint group is present.

```python
guided = enm.drive_mode_path(
    refined,
    steps_per_interval=80,
    steps_per_update=20,
    time_step="1 femtosecond",
    temperature="300 kelvin",
    friction="1/ps",
    equilibration_steps=200,
    hold_steps=120,
    release_steps=120,
    seed=11,
)
guided.target_rms_error
guided.save("alanine-guided-path.npz")
reopened = enm.GuidedModePath.load("alanine-guided-path.npz")
```

The time axis begins after the initial equilibration interval. Use
`reverse=True` to start at the other minimized endpoint and traverse the
same targets in reverse. Repeat the same schedule with different seeds
to measure variability. The default restraint strength comes from the
refined path. If you supplied `openmm_system` to refinement, pass that same
model to dynamics. Its fingerprint must match the refinement metadata.

`stages` identifies the initial structure, pulling, holding and release.
During release, the terminal centers remain the reference for the reported
lag and the restraint energy is zero. Use `target_rms_error` for the full
Cartesian error on the anchored nodes. For a prescribed traversal, also
compare `realized_coefficients` with `coefficients`. These two fields are
`None` for adaptive paths.
Use `target_coordinates` and `node_indices_on_output` to compare prescribed
and realized positions on the same node axis.
The adaptive archive reconstructs the center schedule from its embedded
geometric path and integration settings. It also retains the attribution
from the refinement.
This is a driven protocol. Equilibrium populations and free-energy
profiles require a separate sampling protocol.

### Sample fixed umbrella windows

Start with a `RefinedModePath` from a prescribed traversal or an adaptive
path. Each window begins at a chosen converged structure and runs
equilibration and production at one fixed restraint center. The umbrella
coordinate uses the two geometric endpoints on the mapped ANM nodes. For an
observed structure, compute each endpoint RMSD after optimal superposition
and set

```{math}
s = \frac{\operatorname{RMSD}_{-}^2 - \operatorname{RMSD}_{+}^2}{2D},
```

where (D) is the least-RMSD between the endpoints. The coordinate has
length units and is invariant under a global translation or rotation.
The center of each window is the coordinate evaluated at its prescribed
target geometry.

```python
windows = enm.sample_umbrella(
    refined,
    equilibration_steps=100,
    production_steps=200,
    sample_stride=10,
    restraint_strength="5000 kJ/mol/nm**2",
    seed=1729,
)
windows.save("alanine-umbrella.npz")
restored_windows = enm.UmbrellaSamples.load("alanine-umbrella.npz")
restored_windows.reduced_potentials
```

Use `window_structure_indices` to select an increasing subset of the
refined path. The selected targets must have strictly increasing values of
the endpoint-distance coordinate. On a curved adaptive path, inspect the
selected centers for distinct coverage along the motion. Supply the same
`openmm_system` for a separately parameterized model. The saved structures
are grouped by `window_indices`, and their times and integration steps are
relative to production in each window.
`bias_energies[k, n]` evaluates every window's bias on every saved
structure. `reduced_potentials` adds the shared physical energy and
divides by the thermal energy. `sample_counts` gives the raw counts per
window. Evaluate overlap and autocorrelation by window before estimating
a free-energy profile.

### Sample conformations

The conformer sampler retains the generation and parent of each representative.
`sample_conformations(model, output_selection="all", refine="molsysmt")`
uses LinDelInt to extend node displacements to the other atoms and calls
MolSysMT for energy minimization. Supply a prepared atomistic system with
parameters for the configured force field. The result includes the original
structure and the selected conformers on the requested output atoms. Use
`result.atom_indices` to map each output atom to the source and
`result.parameters["node_indices_on_output"]` to locate the modeled nodes
within the output, including when the output contains all atoms.

#### Add short dynamics between generations

Set `dynamics_steps` to minimize each chosen representative through MolSysMT
and run a bounded OpenMM Langevin interval. The last structure of each
interval becomes the parent of the next generation. Supply a prepared model
whose molecular system contains all atoms needed for the force field.
Clustering selects representatives before the physical stage. The input
reference is stored as structure 0.

```python
ensemble = enm.sample_conformations(
    model, mode_indices=[0, 2], relative_coefficients=[[1, -0.5], [1, 0.5]],
    generations=2, max_parents=2, clustering="average",
    interpolation_scope="component", dynamics_steps=20, seed=31,
)
ensemble.save("generational-ensemble.npz")
```

Use `temperature`, `time_step`, `friction`, `forcefield`, `implicit_solvent`
and `constraints` to declare the physical model and simulation settings.
For example, `constraints="hbonds"` selects MolSysMT's constraints on bonds
to hydrogen. An explicit `openmm_system` supplies the mechanical recipe in
the full source atom order. Use an isolated system and omit the separate
force-field and constraint settings. ElastNetMT copies that system through
MolSysMT and records its SHA-256 fingerprint.

`parameters["dynamics"]` stores these settings and one record per
representative with its two seeds, minimization force RMS, convergence flag
and potential energy after the interval. A constrained record includes
`minimization_report` with the objective gradient, the raw and projected
constraint errors and the optimizer stop reason. If the engine reports no
gradient, the report records `converged=None` and the representative's
boolean flag is false. Unconstrained records store the final physical
force RMS and a compact `minimization_stop` with the iteration count and
stop reason.

By default, sampling continues from a finite minimization even when
convergence is unconfirmed. Set `require_convergence=True` with positive
`dynamics_steps` to require confirmation from MolSysMT for each selected
representative. The first failed or unmeasured attempt stops sampling
before assigning velocities to that structure. Earlier representatives
may already have completed their intervals. The exception retains their
records and the rejected minimization report. The call returns no partial
ensemble.

```python
try:
    strict = enm.sample_conformations(
        model, dynamics_steps=20, constraints="hbonds",
        minimization_iterations=2200, require_convergence=True, seed=31,
    )
except enm.MinimizationConvergenceError as error:
    print(error.extra["generation"], error.extra["parent_structure_index"])
    print(error.minimization_report["stop_reason"], error.minimization_report["converged"])
    print(len(error.completed_records))
```

A confirmed result at the iteration limit can proceed under either policy.
The policy leaves the force model, iteration limit and thermal seeds unchanged.

An `engine_returned` stop means the optimizer returned before the iteration
limit. Check the convergence flag and the last objective gradient even when
the projected constraint error is small. For example, on two HP35 proposals
with an explicit 1 nm cutoff model, the projected relative errors were below
`2e-7` while the last gradient RMS values exceeded 250 kJ/mol/nm. Increasing
the iteration limit alone cannot resolve an early return. Check how the
supplied system treats nonbonded interactions and implicit solvent.

Check `minimization_summary` before comparing endpoint energies. It excludes
the initial structure and counts confirmed convergence, failed convergence
and missing measurements separately. `budget_exhausted` counts stops at
the iteration cap across these groups. Each row of
`minimization_by_generation` also counts `early_returns`, the measured
failures before the cap. A return without a gradient on a constrained
system counts as unmeasured. Both stop counts are `None` for older
unconstrained archives without stop data. Geometric ensembles return
`None` for both summaries.

```python
saved = enm.SampledConformations.load("generational-ensemble.npz")
print(saved.minimization_summary)
for row in saved.minimization_by_generation:
    print(row["generation"], row["early_returns"], row["budget_exhausted"])
for step in saved.parameters["dynamics"]["records"]:
    if not step["minimization_converged"]:
        index = step["structure_index"]
        print(index, saved.parents[index], step["minimization_force_rms"])
```

If sampling used `retain_proposal_coordinates=True`, open the saved proposal
stage with `saved.get_proposal_system()`. This returns a separate MolSysMT
system on the same atom and structure axes as `saved.molecular_system`,
which holds the final stage. Use `saved.parents` to pair each child with
its final parent rather than comparing consecutive rows. These archives
can be transferred between environments that use nm and Å as their
standard length unit.

In Studio, open the NPZ in **Results** and choose **Convergence by generation**
to locate a generation with failed or missing measurements. Choose
**Back to results** and **Inspect representatives** to inspect individual stops.
The table shows each structure's generation and parent. Dynamics results add
the minimization status, RMS and potential energy after integration. With
constraints, the RMS describes the objective gradient at the last optimizer
observation. The table also shows the stopping reason, iterations and
relative constraint errors before and after projection. Choose **Back to
results** and **Show result** to open the structures.

Studio gives the class name when an archive has a Python reader and still
needs a Studio presentation. Open these archives with `enm.load_result(path)`.

(follow-retained-motion-through-refinement)=
#### Follow retained motion through refinement

Enable `retain_proposal_coordinates=True` in `sample_conformations` to
save the original interpolated coordinates of each retained proposal.
The archive then uses `sampled_conformations@2` with an extra coordinate
array and digest. The default writer still produces version 1. Both
versions can provide final measurements if the proposal history is
available. Missing proposal coordinates yield `None` for the original
measurements. This option also requires working memory for the original
proposals that pass the filter during each generation.

```python
motion = enm.inspect_sampled_motion(
    samples, projection_atoms=[donor_index, hydrogen_index],
    projection_fit_atoms=samples.node_atom_indices,
    projection_distance="3 angstrom", close_distance="1 angstrom"
)
for row in motion["rows"]:
    print(row["draw"]["proposal_index"], row["draw"]["parent_structure_index"])
    print(row["final"]["limiting_bond"], row["final"]["new_close_pairs"])
```

Use source atom indices for the ordered direction and optional alignment
anchors. Include these atoms in the output when sampling. Both stages
refer to the final saved parent, including in later generations. The
node RMS uses the original Cartesian axes. Only the projected point
uses the optional fit to structure zero. The limiting bond maximizes
the absolute change in heavy bond length and keeps the signed difference.
Each limiting bond reports lengths at both stages when available.
A missing heavy bond map gives `None`. New heavy pairs include bonded
pairs at or below the threshold that were outside it in the parent.
Use the [HP35 example](../cookbook/sampled_motion.ipynb) for a complete
replay with a short relaxation and its convergence flags.

To measure relaxation alone, start each control from the corresponding
saved parent and use the same force field, restraints and stopping
criteria as for the proposals. Keep the convergence record for each run.
Load the independently relaxed parents on the same ordered topology as
the ensemble output.

```python
motion = enm.inspect_sampled_motion(
    samples,
    projection_atoms=[donor_index, hydrogen_index],
    projection_fit_atoms=anchors,
    relaxed_parents="relaxed-parents.h5msm",
    relaxed_parent_structure_indices=[0, 4],
)
for row in motion["rows"]:
    adjusted = row["final_vs_relaxed_parent"]
    if adjusted is not None:
        print(row["draw"]["structure_index"], adjusted["projection"]["displacement_nm"])
```

In this example, the controls are for saved parents 0 and 4, in that
order. The `relaxed_parent` row measures the control relative to its
saved parent. The `final_vs_relaxed_parent` row measures the final
proposal relative to the control. A child with an unmeasured control
has `None` in both entries. For aligned projections, subtract the
vectors on the common axes before computing a norm or measuring
progress along a chosen direction.

Use `compare_refinement_access(samples, proposal_states, final_states)`
when a cavity provider has followed the same site in both coordinate
stages at a common probe and molecular view. Supply mappings from saved
structure index to `open`, `closed` or `unknown`. Missing or
unmatched observations contribute to the access bounds. Each row
also reports the final parent's access with the original draw and local
geometry. The final endpoint can include representative dynamics. The
labels and displacement measure how the retained sample changed
during processing.

For the independently relaxed parent control, use the same atom order,
site, view and probe for the relaxation-only measurement.

```python
contrast = enm.compare_refinement_access(
    samples,
    proposal_observations={0: "closed", 1: "open"},
    final_observations={0: "closed", 1: "open"},
    relaxed_parents="relaxed-parent.h5msm",
    relaxed_parent_structure_indices=[0],
    relaxed_parent_observations={0: "closed"},
)
print(contrast["access"]["final_vs_relaxed_parent"]["counts"])
```

Here the control label is keyed by saved parent index zero. A relaxed
control can serve siblings. The report lists each control once and
counts the comparisons per retained draw. Missing control labels
remain unknown in the paired bounds. Keep the original access evidence
and convergence record with the source structures.

#### Choose the atomistic reconstruction

Set `interpolation_scope="chain"` or `"component"` to use anchors from the
same MolSysMT group as each destination atom. A group without anchors stays
fixed during projection. Choose `"component"` to keep a separate ligand
without anchors fixed even when it shares a chain identifier with the
protein. An unrestrained refinement may move atoms after projection.
The default `"global"` uses all model anchors. Each interpolated group needs
at least four anchors with three-dimensional geometry. The sampler evaluates
the fields from one parent together and preserves the displacement at each
modeled atom. Its result records the scope and the executed interpolation
engine, with the LinDelInt software reference when that provider was used.

`sample_conformations` and `adaptive_anm` rebuild ordinary, generalized,
tensorial and implicit-membrane ANMs. A generalized ANM re-evaluates the
same ordered harmonic terms at the current geometry. A tensorial ANM keeps
the original C–N peptide links for twist and recomputes contact-angle bends
as its contact network changes. An implicit-membrane ANM keeps its slab,
normal and scale in the original Cartesian axes. For `adaptive_anm` with an
active slab, place the source and target in those same axes. Free rotational
alignment applies to rotationally invariant models.

Save an adaptive path to reuse its structures and mapped target in a separate
process. The archive retains both atom maps, the aligned target coordinates on
that axis, the RMSD of each structure, the termination reason and attribution.
The loader verifies the mapped structures and recalculates their RMSD from the
saved target. `target_structure_index` chooses the endpoint from a system with
multiple structures and defaults to 0.

```python
path = enm.adaptive_anm(
    model, endpoint, target_selection="atom_name == 'CA'", target_structure_index=1
)
path.save("adaptive-path.npz")
restored = enm.ConformationalPath.load("adaptive-path.npz")
last_structure = restored.structure_indices[-1]
```

Use `strategy="alternating"` to rebuild the network from both endpoints and
move the branch tips toward each other in turn. `strategy="both_ways"` gives
the source branch up to half the attempt budget, rounded up, then advances
the target branch toward the source tip. `max_steps` bounds the total
attempts in both strategies. Both branches use the source model and topology
on the mapped node axis.

```python
joined = enm.adaptive_anm(
    model, endpoint, target_selection="atom_name == 'CA'", target_structure_index=1,
    strategy="alternating", step_size="0.2 angstrom", tolerance="0.05 angstrom",
)
joined.join_structure_index
joined.join_rmsd
joined.save("adaptive-joined.npz")
```

The result orders the source branch followed by the reversed target branch.
`join_structure_index` is the first index on the reversed branch.
`rmsd_between_branches` starts at the initial gap and follows the gap after
each accepted step in calculation order. Use `converged` and `join_rmsd`
to assess the join, since the last saved structure is the aligned target in
both completed and unfinished bidirectional paths. The branches meet when
their gap is at most both `tolerance` and `step_size`. A converged result
can seed `refine_mode_path`. An unfinished result retains both branches
for inspection, with the open join recorded explicitly. If the two join
structures give the same umbrella center, select one of them with
`window_structure_indices`.

Partition one of these models with `rigid_blocks` to rebuild its RTB basis
on every retained parent in `sample_conformations`. The finite proposals
preserve the distances within each block. An optional atomistic refinement
can change those distances before clustering. The result keeps the source
chemical state and records the block membership on the output axis.

```python
ensemble = enm.sample_conformations(
    rtb,
    mode_indices=[0, 2, 5],
    relative_coefficients=[[1, 0, 0], [-1, 0.5, 0], [0.4, 0.7, 1]],
    generations=3,
    max_parents=4,
    amplitude="0.8 angstrom",
    cluster_radius="0.35 angstrom",
    clustering="average",
    output_selection="all",
)
```

`mode_indices` selects positive-spectrum ranks independently on each parent.
Omit `relative_coefficients` for seeded Gaussian directions weighted by the
inverse square roots of the chosen eigenvalues. Each requested mixture or
random draw is scaled to the same nodal RMS in the local linear mode space.
For RTB, the RMS of the finite proposals can differ from that value. Signed
mixtures orient each local eigenvector by its largest Cartesian component.
Individual eigenvectors can change when local eigenvalues cross.

Both clustering methods measure RMSD on the modeled nodes in their common
Cartesian axes. The default `"leader"` visits proposals in seeded random
order. `"average"` uses average linkage, selects the proposal with the lowest
sum of distances to other members of its cluster, and keeps the largest
clusters up to `max_parents`. Set `representative="prody"` with
`clustering="average"` to follow ProDy's representative rule. Each cluster
selects the proposal with the highest summed exponential similarity, using
its pairwise RMSD standard deviation as the scale. Two-member clusters,
ties and clusters with zero spread select the first proposal. Result archives
record the selected rule. Average linkage uses pairwise distances, so its
memory grows quadratically with the number of proposals in a generation.
Use `ensemble.generations` and `ensemble.parents` to trace a structure's
lineage. `ensemble.node_atom_indices` gives the modeled atoms in source order.

#### What happened to each proposal?

`ensemble.proposal_history` returns a detached list in evaluation order.
Each proposal has a global `proposal_index` and a `draw_index` starting at
zero for each parent. Cluster selection can reorder the retained structures.
Use `structure_index` to join a retained proposal to its coordinates and
any representative dynamics report.

```python
from collections import Counter

history = ensemble.proposal_history
if history is not None:
    print(Counter(row["status"] for row in history))
    for row in history:
        if row["status"] == "retained":
            child = row["structure_index"]
            assert ensemble.parents[child] == row["parent_structure_index"]
```

`undefined_density` and `below_threshold` identify failed density checks.
Only evaluated replacements appear. `proposals_per_generation` counts those
admitted to clustering, including `clustered_out` proposals. Use the retained
tree for site observations. Discarded proposals have no saved coordinates
and cannot be counted as closed sites.

The zero-based `cluster_index` restarts in each generation. Members of a
retained cluster share that index with their representative. Average linkage
also records the indices of clusters beyond the `max_parents` limit. Leader
clustering stops as soon as it reaches the limit, so proposals it never
visits have `cluster_index=None`. Density rejections omit this field.

`scaled_modal_coefficients` contains the weights applied to each parent's
local basis, in the requested mode order. `node_rms_nm` measures the actual
Cartesian RMS displacement from the parent after reconstruction. With
`refine`, `refined_node_rms_nm` measures it again after refinement. Both
precede any representative dynamics. These distances do not determine
optimizer convergence. Earlier archives can have only the density records
or return `None` for the history.

For explicit mixtures, version 2 of the history records `mode_signs`
relative to the local solver, `mode_rms` for the columns used in the
draw and `parent_mode_coefficients` on the signed unit-RMS directions.
To [replay a draw](../cookbook/mode_mixtures.ipynb), supply those last
weights to `traverse_modes` with the same parent, basis, reconstruction,
output selection and amplitude. Compare original atom indices before
comparing coordinates. The weights refer to the linear displacement
before any finite block rotations or refinement. A repeated eigenvalue
can change the entire basis of its subspace between solves.

#### Which sampling methods should I cite?

Use `ensemble.attribution["references"]` for the bibliography and
`ensemble.attribution["uses"]` for the role of each reference in a new
calculation. Earlier archives retain their original attribution.
[ClustENM](https://doi.org/10.1021/acs.jctc.6b00319) motivates the generational
sampler. Its published protocol minimizes selected representatives.
Here `refine="molsysmt"` minimizes individual proposals before clustering.

When average linkage reaches ProDy's representative rule without MD,
[ClustENMD](https://doi.org/10.1093/bioinformatics/btab496) appears as
background for selection. The `representative_dynamics` entry records an
adaptation when representatives actually undergo integration. ProDy is
the reference implementation. The software entries identify the programs
that performed each calculation. With attribution enabled, Ackredit
captures these same roles in the application's session.

#### Reopen the ensemble

Save the ensemble to a new NPZ file and reopen it for analysis in another session.

```python
ensemble.save("181l-ensemble.npz")
restored = enm.SampledConformations.load("181l-ensemble.npz")
last = msm.extract(
    restored.molecular_system, structure_indices=restored.structure_indices[-1],
)
```

The file embeds the H5MSM 1.0 molecular system, its structure-to-state
mapping and the sampling settings, atom maps, seed, generations, parents
and scientific attribution. A parent index addresses a structure in the
saved system. The reference structure has parent `-1`. The reader checks
the molecular payload and the recorded axes before returning the ensemble.

Both `adaptive_anm` and `sample_conformations` accept `sparse=True` to evaluate
only the requested soft modes with the certified Rust solver. Use an isolated
ANM with a finite cutoff and a positive integer `n_modes` smaller than the
full positive spectrum. The solver checks each structure independently for
six rigid modes, a gap after the requested eigenvalue window and the
requested Ritz residual accuracy. Choose a window
that includes the whole terminal cluster, and adjust `eigen_tolerance` or
`max_iterations` if needed. Generalized, tensorial, implicit-membrane and
RTB networks use the dense solver. A sampling seed
reproduces draws with the same solver. Eigenvector signs and choices of basis
within degenerate clusters can vary between solvers. Both results record the
solver used and the number of completed spectral solves in `parameters`.

### Rebuild a VSA subsystem at each generation

Pass a direct reduction of a supported isolated ANM to `sample_conformations`.
Each parent rebuilds the full contact network, recomputes the Schur complement,
and updates the environment from the local harmonic response. Every accepted
environment geometry is carried forward to the next generation. The same
procedure applies to prepared systems combined by `explicit_environment`.
The sampler carries the response map even with the default
`retain_environment=False` on the initial reduction.

```python
vsa = model.reduce([9, 0, 1, 5, 25, 33])
vsa_ensemble = enm.sample_conformations(
    vsa,
    mode_indices=[0, 2],
    relative_coefficients=[[1, -0.35]],
    amplitude="0.25 angstrom",
    generations=3,
    output_selection="all",
    interpolation_scope="component",
)
```

The default output contains only the retained nodes, in the requested order.
`output_selection="all"` returns the rebuilt environment and any other source
atoms. An explicit output selection must contain every retained node. The
restriction applies to the returned ensemble and clustering always uses the
retained nodes. Optional refinement receives the union of the requested atoms
and all modeled nodes. The next generation uses the refined coordinates on
that union.

When `reduce` is supplied with masses, each parent recomputes the effective
mass matrix. Seeded random proposals use the mass-normalized eigenvectors.
Fixed mixtures apply weights to directions of unit Cartesian nodal RMS.
`parameters["relaxation"]` records the source and environment atom axes. For
mass-aware runs, `modal_masses` stores the effective mass of each sampled mode
at unit Cartesian nodal RMS, with the parent structure indices and mass unit.
This workflow uses the dense VSA solver.

### Sample scalar GNM fields

`sample_scalar_modes` uses one reference structure and returns one scalar
field per row of `samples.fields`. Choose one to three zero-based positive
mode indices. Supply signed `modal_coefficients` to prescribe mixtures or
use `n_samples` and `seed` for Gaussian draws. The Gaussian coefficient for
each selected mode has variance equal to its inverse eigenvalue. The
result uses the original normalized GNM scale.

```python
import elastnetmt as enm
import molsysmt as msm

source = msm.systems["T4 lysozyme L99A"]["181l.pdb"]
gnm = enm.GaussianNetworkModel(source, cutoff="12 angstrom", pbc=False)

samples = enm.sample_scalar_modes(
    gnm, [0, 2, 5], n_samples=512, seed=1337,
    output_selection="all", interpolation_scope="component",
)
mixtures = enm.sample_scalar_modes(gnm, [0, 2], [[1, -0.4], [-1, 0.4]])
fluctuations = enm.project_scalar_fluctuations(
    gnm, output_selection="all", interpolation_scope="component",
)
```

The default output uses the model's node order. An `output_selection` can
select an arbitrary set of source atoms, including a group without modeled
nodes of its own. LinDelInt projects the selected directions to that atom
axis. In component or chain scope, `mapped=False` identifies an output atom
with no anchor in its scope. The stored value there is zero. A GNM reduction
created with `retain_environment=True` can recover omitted modeled nodes
by harmonic back-substitution before interpolation. For an ordinary
finite-cutoff GNM, use `sparse=True` to request a certified positive-mode
window through the largest selected index.

Read `samples.model_variance` for the analytic per-atom variance of the
selected modes or call `samples.model_covariance()` for their covariance
matrix. `project_scalar_fluctuations` projects the covariance factors
before computing their variance and uses every positive mode by default.
Use `interpolate_scalar_field(gnm, values, ...)` to map already computed
values directly, such as a node response profile. It preserves the unit
of a supplied quantity. Save samples with `samples.save("gnm-fields.npz")`
and reopen them with `enm.ScalarModeSamples.load("gnm-fields.npz")` to recover
the reference, atom map, coefficients, fields and scientific attribution.

## Follow a sampled protein–ligand interface

The {download}`181L ensemble example <../../../../examples/ensemble_interface_181l.py>`
samples the lysozyme with `SecondaryStructureSpring` and holds its observed
benzene pose fixed. MolSysMT prepares the isolated ligand on its original
coordinates. PharmacophoreMT writes the benzene feature model, and BindingMT
measures protein–ligand distances and contact membership at 4 Å on each
sampled structure.

From the ElastNetMT source checkout, use an environment with the corresponding
MolSysSuite APIs. Generation uses BindingMT, PharmacophoreMT, RDKit, LinDelInt
and MDTraj. The viewer uses MolSysMT and BindingMT to read the ensemble and
contacts and renders the saved ring geometry with MolSysViewer.
When Ackredit is available, generation captures the workflow references in
the report.

```bash
python examples/ensemble_interface_181l.py run 181l-ensemble
python examples/ensemble_interface_181l.py view 181l-ensemble --frame 1
```

Give `run` a new output directory. The default seed is 79 and the RMS
displacement on the Cα nodes is 0.15 Å. Set `--seed` or `--amplitude` to
generate another ensemble. Structure 0 is the reference. With the default seed,
`--amplitude "0.6 angstrom"` gives a first conformer with both gained and lost
contacts. Add `--sparse-modes` to calculate local modes with the Rust solver.

| Saved artifact | Contents |
| --- | --- |
| `ensemble.h5msm` | Reference and sampled structures on the original 181L atom axis |
| `benzene-prepared.h5msm` | Benzene with the declared bond chemistry and observed pose |
| `benzene-pharmacophore.json` | The native feature model and its recognition evidence |
| `contacts-*.json` | Native BindingMT interface records with atom pairs and distances |
| `report.json` | Atom maps, structure lineage, displacement magnitudes, contact changes, file hashes and attribution |
| `frame-001.html` | Standalone MolSysViewer export for the requested structure |

Use `report.json` to map the ligand-local feature atoms through
`ligand_atom_indices` and to find each structure's parent. The viewer shows
pocket displacement arrows at six times their measured length. Blue and red
links mark shorter and longer retained contacts. Gray links mark unchanged
contacts, and green and purple links mark gained and lost contacts. The
benzene aromatic ring is shown as a purple outline. The report and interface
records keep the measured distances and displacement magnitudes.

For a notebook in the source checkout, open the same saved structure with
`view_frame`.

```python
from examples.ensemble_interface_181l import view_frame

view_frame("181l-ensemble", frame=1)
```

### Replay a site and its exclusion volumes

```bash
python examples/ensemble_interface_181l.py site-pilot 181l-site-pilot
```

The pilot saves the 181L reference and three signed mode mixtures to
`181l-site-ensemble.npz`, then reopens it. The default nodal RMS displacement
is 0.40 Å. BindingMT declares the site from the residues with benzene
contacts at 4 Å in the reference and projects those same residues onto each
saved structure. Each projection carries its atom, structure and chemical
state correspondence. The contact records show gains and losses within
the mapped site.

PharmacophoreMT builds one query per structure. The positive control uses
the observed benzene aromatic feature with a 4 Å position tolerance. The
receptor contributes 1.2 Å exclusion spheres centered on the mapped heavy
atoms. The translated control places one benzene carbon at the nearest
mapped receptor atom while retaining the aromatic feature match in the
default pilot. Both poses are evaluated with the same query.

`report.json` indexes the archive, `site.json`, the native `region-*.json`
and `contacts-*.json` records, the saved `query-*.json` files and the
`controls-*.json` evaluations. It includes file checksums and attribution.
Each control record stores the translation with explicit units so the
placement can be replayed using `benzene-prepared.h5msm`.

### Compare static and ensemble queries on identical poses

```bash
python examples/ensemble_interface_181l.py site-screen 181l-site-pilot 181l-site-screen
```

The comparison checks the saved query and benzene files against the pilot
report before running. It translates the prepared benzene on a grid with 1 Å
spacing and eight positions per axis, from −3.5 to 3.5 Å relative to the observed
pose. Both arms evaluate the same 512 placements. Each group contains four
nearby placements. The static arm uses structure 0 for all four, and the
ensemble arm assigns one placement to each of the four receptor structures.
The assignment rotates across groups.

A pose must satisfy both the aromatic feature and the steric exclusions of
its assigned query. A group passes when at least one of its four poses passes.
`report.json` gives the evaluation counts, gains and losses for poses and
groups. `pose-evaluations.json` stores every translation, its assigned structure,
and the two decisions with their fit and clash counts. The panel measures
geometric acceptance of translated benzene. Screening enrichment requires a
separate set of experimentally labeled compounds.

### Calibrate sampled openings against crystal structures

Save the three RCSB mmCIF deposits as `4W52.cif`, `4W57.cif` and `4W59.cif`
in `l99a-controls`. The calibration uses their respective closed, intermediate
and open chain A conformations. [4W52](https://www.rcsb.org/structure/4W52) ·
[4W57](https://www.rcsb.org/structure/4W57) · [4W59](https://www.rcsb.org/structure/4W59).

The choice of alternate location A follows the published structural controls.
[Zhang, Osato and Mobley (2024)](https://doi.org/10.1021/acs.jcim.4c01364).

With TopoMT available in the source environment, replay the saved site pilot.

```bash
python -m examples.cavity_calibration_181l 181l-site-pilot l99a-controls 181l-calibration
```

MolSysMT resolves alternate locations and aligns the controls and sampled
structures to structure 0 of 181L using the common Cα atoms outside residues
107–115. The F-helix RMSDs use those nine residues after this alignment. The
report retains each source structure and the three experimental comparisons.

TopoMT follows the DFND component containing the same 181L benzene center at
probe radii of 1.4 and 1.0 Å. The inputs use chain A protein heavy atoms with
the same van der Waals radius model. `report.json` retains the exterior links
in the DFND graph, physical boundary availability, and the estimated empty
volume over each component's resident cells. When the cavity joins a larger
region, that volume includes the full connected component. The report retains
the probe radius, volume interval, input checksums and attribution.

### Fit mixtures of modes and test them on held-out structures

Add `7LOF.cif` and `7LX7.cif` to the same `l99a-controls` directory. These
deposits supply independent intermediate and open structures for evaluation.
[7LOF](https://www.rcsb.org/structure/7LOF) · [7LX7](https://www.rcsb.org/structure/7LX7) ·
[Kamenik et al. (2021)](https://doi.org/10.1073/pnas.2106195118).

```bash
python -m examples.cavity_mixtures_181l \
    181l-site-pilot 181l-calibration/report.json l99a-controls 181l-mixtures
```

For each target, the example fits the signed weights of all three pairs and
the three-mode mixture to the nine F-helix Cα atoms in the calibration
structure. LinDelInt reconstructs each path at 0.40, 0.80 and 1.20 Å Cα RMS
displacement. The script selects the smallest training F-helix RMSD at 0.40 Å
and across the sweep for each mode count before loading the held-out crystal
structures. `geometry.json` reports the training and held-out RMSDs and the
displacement of the aligned core. `topography.json` records the 1.4 Å DFND
result for every proposal and both held-out controls. Each checksummed NPZ
preserves the four structures on that path, including the reference.

## Follow ionic contacts across a sampled ensemble

The {download}`ionic interface example <../../../../examples/ensemble_ionic_interface.py>`
uses a synthetic AKAAAA peptide and acetate to demonstrate a contact crossing
a geometric cutoff. MolSysMT prepares the peptide with neutral termini and
a positively charged lysine, and places negatively charged acetate 3.90 Å from
the lysine nitrogen. An ANM samples the 35 peptide heavy atoms while the four
acetate atoms stay fixed.

Run this example from the ElastNetMT source checkout with the MolSysMT native
ionic detector, the BindingMT experimental ionic interface, PharmacophoreMT
and RDKit available.

```bash
python examples/ensemble_ionic_interface.py ionic-ensemble
```

The control uses both signs of the second positive ANM mode at 0.65 Å.
The nearest acetate oxygen is 3.90 Å from the charged lysine nitrogen
in the reference, with sampled distances of about 3.74 and 4.13 Å.
The 4 Å criterion yields one ionic contact in the reference and one
of the sampled structures. The other structure yields an empty
hypothesis that records the completed evaluation. The sign of the
numerical mode can change which proposal is evaluated first.

| Saved artifact | Contents |
| --- | --- |
| `ensemble.h5msm` | All structures, prepared chemistry and native ionic analyses on the common atom and structure axes |
| `observation-*.json` | BindingMT's scoped observations with charges, distances and native atom and occurrence references |
| `pharmacophore-*.json` | The observed ligand hypothesis for each evaluated structure, including zero-site results |
| `interface-*.json` | BindingMT records linking each hypothesis to the original observation and its file hash |
| `report.json` | Participants, structure lineage, sampling settings, attribution and artifact hashes |

The current ionic interface consumes one MolSysMT analysis per evaluated
structure. For your own chemically prepared, nonperiodic ensemble, use
`msm.interactions.ionic.get_ionic_interactions` with
`structure_indices=[structure_index]`. Keep the full ensemble as input so each named
result retains the common axes. Pass its label and your receptor and ligand
selections to `bindingmt.characterize_interface_interactions`, then call
`bindingmt.build_interface_pharmacophore` for the participant of interest.
