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

## Compute a few low modes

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

## Find robust receiver changes across configurations

Pass two dictionaries of saved or in-memory PRS responses to
`summarize_prs_robustness`. Give each pair the same configuration label.

```python
from elastnetmt import summarize_prs_robustness

reference = {"8 Å": "full-8A.npz", "10 Å": "full-10A.npz"}
member = {"8 Å": "relaxed-8A.npz", "10 Å": "relaxed-10A.npz"}
summary = summarize_prs_robustness(reference, member, top_k=10)
rows = list(summary.rows())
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
from molsysviewer import MolSysView
from molsysviewer_elastnetmt.adapters import render_response

response = PerturbationResponse.load("response.npz")
view = MolSysView()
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
| Residue essentiality | `scan_residues(model)` adds observed heavy atoms and relaxes back onto the Cα axis |
| ESSA2 tryptophan perturbations | `scan_essa2(gnm, nodes)` prepares and scores proposals, and `scan_rotamers(model, variants)` accepts prepared reduced networks |
| Compare modes or inspect hinge candidates | `compare_modes(model, other)`, `hinge_candidates(gnm)` |
| Compare homologous proteins | `family_signatures(members, n_modes=10)` |
| Explore conformations | `adaptive_anm(model, target, target_selection=...)`, `sample_conformations(model, seed=...)` |

For generalized ANM, provide ordered node tuples and use consecutive nodes for
backbone terms. Local angle, torsion and curvature terms require unwrapped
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
from molsysviewer import MolSysView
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
view = MolSysView()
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

### Sample conformations

The conformer sampler retains the generation and parent of each representative.
`sample_conformations(model, output_selection="all", refine="molsysmt")`
uses LinDelINT to extend node displacements to the other atoms and calls
MolSysMT for energy minimization. Supply a prepared atomistic system with
parameters for the configured force field. The result includes the original
structure and the selected conformers on the requested output atoms. Use
`result.atom_indices` to map each output atom to the source and
`result.parameters["node_indices_on_output"]` to locate the modeled nodes
within the output, including when the output contains all atoms.

Both `adaptive_anm` and `sample_conformations` accept `sparse=True` to evaluate
only the requested soft modes with the certified Rust solver. Use an isolated
ANM with a finite cutoff and a positive integer `n_modes` smaller than the
full positive spectrum. The solver checks each structure independently for
six rigid modes, a gap after the requested eigenvalue window and the
requested Ritz residual accuracy. Choose a window
that includes the whole terminal cluster, and adjust `eigen_tolerance` or
`max_iterations` if needed. The default is the dense solver. A sampling seed
reproduces draws with the same solver. Eigenvector signs and choices of basis
within degenerate clusters can vary between solvers. Both results record the
solver used and the number of completed spectral solves in `parameters`.

## Follow a sampled protein–ligand interface

The {download}`181L ensemble example <../../../../examples/ensemble_interface_181l.py>`
samples the lysozyme with `SecondaryStructureSpring` and holds its observed
benzene pose fixed. MolSysMT prepares the isolated ligand on its original
coordinates. PharmacophoreMT writes the benzene feature model, and BindingMT
measures protein–ligand distances and contact membership at 4 Å on each
sampled structure.

From the ElastNetMT source checkout, use an environment with the corresponding
MolSysSuite APIs. Generation uses BindingMT, PharmacophoreMT, RDKit, LinDelINT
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

With the default seed and 0.65 Å amplitude, the nearest acetate oxygen is
3.90, 3.71 and 4.14 Å from the charged lysine nitrogen in structures 0, 1 and 2.
The 4 Å criterion yields one ionic contact in structures 0 and 1 and zero in
structure 2. The empty hypothesis records that this structure
was evaluated. These counts describe formal-charge proximity in a fixed-pose
synthetic control.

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
