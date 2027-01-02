# Elastic-network sampling and atomistic reconstruction plan

Opened 2026-11-26. The first milestone is geometric atomistic sampling and
export along one ANM mode or a user-selected combination of two or three.
Develop and validate it in the local Linux/Python 3.14 checkout on analytic
cases and 181L. Qualify the pilot with the existing vectorized interpolation
route. The companion plan for reusable interpolation and Rust lives in
`lindelint/devguide/interpolation_plan.md`. The local pilot now integrates
the provider's prepared maps for repeated fixed-geometry calls.
[LinDelInt #3](https://git.uibcdf.org/MolI/lindelint/issues/3)

The active milestone delivers reusable sampling, reconstruction and analysis
interfaces. The 181L cavity-opening and ensemble-screening research remains
deferred, with its measurements and experimental inputs recorded below.
Use small analytic controls and existing molecular examples to qualify the
implementation. [Modernization priorities](modernization_plan.md#current-implementation-priority).

## Sampling interface and ownership

For draws specified by `relative_coefficients`, version 2 of the proposal
history stores `mode_signs`, `mode_rms` and `parent_mode_coefficients`.
Use the latter on the unit-RMS modes of the saved parent, before local
reconstruction and structural refinement. A positive input coefficient
can correspond to the negative endpoint of a traversal. The
[187L replay](validation/2026-12-31-development-cycle.md#5-parent-modes-and-dynamics)
checks the projections and all-atom outputs against the saved ensemble.
Preserve older histories without inventing the missing signs.

The [local motion API](../docs/contents/user/models/analysis_workflows.md#follow-retained-motion-through-refinement)
can now retain pre-refinement coordinates. Archive version 2 is optional
and independent of the history version. Compare both stages to the
saved parent on the original atom map. The [HP35 check](validation/2026-12-31-transfer.md#9-follow-local-motion-through-refinement)
preserves the first limiting bond after the identity changes. Both short
relaxations missed convergence. The [longer HP35 control](validation/2027-01-01-assembly-and-refinement.md#78-measure-motion-before-and-after-refinement)
converged for one original draw and changed its projection direction.
Supply a consumer-defined projection and independently measured access
states to compare the stages on a mapped pocket.

Give users a sampling module for following a signed path, exploring an
explicit mode subspace and reconstructing a mapped path between structures.
Share reconstruction and refinement across them. Build on `trajectory_along_mode`,
`adaptive_anm` and `sample_conformations`, retaining their public behavior and
amplitude conventions. Label an oscillation, an ordered path, a set of
proposals and a thermal ensemble according to how the structures were generated.
The existing fixed-RMS seeded draws are proposals.

ElastNetMT chooses the modes, nodal target positions, schedule and analysis.
LinDelInt prepares and applies geometric maps and returns their support and
exterior classifications. MolSysMT handles selection, alignment, coordinate
updates, topology, chemical preparation and assembly. Use its public OpenMM
bridge for mechanics. Extend MolSysMT when a generally useful operation such
as updating a mapped set of restraint centers or preparing a reusable context
needs a supported interface.

Return molecular structures as MolSysMT objects with stable result identifiers
and explicit node, atom and structure correspondence. Record the source model,
reference structure and chemical state, basis and coefficients, requested and
realized displacements, reconstruction and relaxation, and per-structure
diagnostics. Keep the identity and reason of any rejected proposal. MolSysViewer
can overlay target and realized nodes or color the restraint residual. Carry the
actual parameters and references into the analysis handoffs.

Specify a versioned handoff using supported MolSysMT representations. Record
the correspondence from reference to realized receptor atoms, including any
new or removed atoms after preparation. Preserve length units and the alignment
selection. Reopen an export in a fresh process and recover the same structures,
selections, coefficients and attribution. Detect a mismatched topology or
chemical state before applying a saved site or atom mapping.

## Delivery sequence

### 1. Selected modes and geometric reconstruction

Start with a validated Cartesian ANM for an isolated molecular system. Let the
user select one, two or three distinct non-rigid modes by zero-based index,
including nonconsecutive modes. Normalize each direction `u_j` to unit RMS on
the same declared node axis. With signed length coefficients `q_j`, the target
for node `i` is `R_i(q) = R_i(0) + sum_j(q_j*u_j[i])`. Support a line along a
fixed signed mixture, a user-supplied table of coefficient vectors, and a
bounded grid or seeded design for independent variation in two or three
dimensions. For a line specified by relative weights and an RMS amplitude,
normalize the combined direction once on the declared nodes. Preserve explicit
length coefficients and report their resulting RMS. Check requested indices,
the solved mode window, finite coefficients and the proposal budget before
allocating structures. A zero coefficient vector gives the reference geometry.
An all-zero relative mixture has no direction for a requested nonzero RMS.

A user could choose modes 0, 2 and 5, sweep both signs along the mixture
`(1, -0.5, 0.25)` at a requested RMS amplitude, or vary the three coefficients
independently with specified length bounds. Return the coefficient vector and
realized geometry for each proposal in either workflow.

Record the signed basis with each result or retain an immutable reference to
it for reproducible replay. Individual vectors from a degenerate eigenspace
can rotate between solves. Compare the corresponding subspaces for solver or
model comparisons. Include axis-only points and mixed signs in the analytic
controls. Align realized structures to the reference with a declared selection
before measuring the motion. Use a least-squares fit in the same nodal RMS
metric to recover realized coefficients. A restricted measurement selection
can make the selected directions nonorthogonal. If that selection makes the
basis rank deficient, report the ambiguity with the residual and coverage.

When geometry and ordering are fixed, map the mode directions once and
combine the mapped fields in batches. Compare with direct interpolation of
each linear combination. Rebuild the numerical map when the source or target
geometry changes. Accept the explicitly mapped node structures from
`adaptive_anm` as another source of targets, with steps ordered as returned by
the model. Keep the prescribed targets independent of accumulated relaxation
drift. Measure exactness on modeled atoms before refinement. Compare residue
translation with global, chain-scoped and component-scoped LinDelInt on
identical nodal targets.

### 2. Restrained minimization along the path

Keep the existing LinDelInt followed by `refine="molsysmt"` route as an
unrestrained-minimization baseline. For the first new protocol, advance in
small nodal steps. Start each step from the last relaxed structure. Use
LinDelInt to transfer the difference between its actual anchor positions and
the next scheduled centers. Keep the predicted coordinates as the starting
guess and minimize the energy below with harmonic positional restraints on
the selected anchors, normally Cα atoms. Let the rest of the system relax
under the declared chemical model and record any extra restraints.

$$
U(x;q) = U_{\mathrm{FF}}(x) + \frac{1}{2}\sum_{i\in A} k_i
\left\|x_i - R_i(q)\right\|^2.
$$

Use one prepared topology, atom-to-particle map and OpenMM context per
compatible run. Validate the mapping after adding missing atoms, hydrogens or
solvent. Use an isolated system first. A periodic protocol needs consistent
images for both the molecule and the centers. Expose the restraint stiffness
in energy per squared length, with PyUnitWizard conversion, and use the same
force-field recipe across comparisons. Track the force-field and restraint
energy independently. Record target lag at anchors, maximum step, minimizer
settings and any retries or early termination. Compare one shared spring
constant first and qualify a step-size and stiffness range before setting
defaults. At the last target, retain the restraints for a static target
structure, or reduce their strength and relax if the experiment asks whether
the displacement persists after release.
[OpenMM external forces](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.CustomExternalForce.html) ·
[OpenMM local minimizer](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.LocalEnergyMinimizer.html)

The local feasibility check used MolSysMT `be9aadc06` and OpenMM 8.6.1 on
the Reference platform. A one-particle well with stiffness 1000 kJ/mol/nm²
and an equal restraint from `pin_atoms` produced minima of 0, 0.05 and 0.10 nm
as its center moved to 0, 0.10 and 0.20 nm. The minimum returned to zero after
the restraint was released. The same context was reused with
`setParticleParameters`, `updateParametersInContext` and MolSysMT in-place
minimization. Use this control to test the units and center updates before the
first atomistic protein run. For independent coefficient vectors, use an
initialization rule shared across candidates or record an explicit parent for
every continuation. This makes dependence on the reconstruction path testable.

### 3. Dynamics with moving centers

Drive a short OpenMM simulation with the same centers and a documented pulling
schedule, continuous or in small increments. Minimize the prepared starting
structure when appropriate, equilibrate it and retain the temperature, time
step, seed and duration. Starting positions can come from the restrained path.
During dynamics advance the centers without replacing the simulated coordinates.
Track lag and compare pulling rates, restraint strengths and forward/reverse
replicates. The schedule controls the progress and elapsed time of this guided
protocol. At the end use restrained minimization for a static structure, or
hold or release the bias and equilibrate at finite temperature for an ensemble.
Keep the thermal structures when analyzing fluctuations or populations.
[ANM-restrained MD in rhodopsin](https://doi.org/10.1529/biophysj.107.120691) ·
[Collective MD](https://doi.org/10.1016/j.bpj.2013.07.058)

### 4. Umbrella sampling for a free-energy profile

Use restrained path structures to seed windows whose bias centers are fixed
during production. For a first implementation, choose a single reaction
coordinate such as signed projection onto a mode or fixed mixture. Make the
treatment of rigid-body motion, alignment and any orthogonal restraints
explicit in the bias and its force calculation. Equilibrate each window,
verify overlap and effective sample sizes, and estimate the potential of
mean force and its uncertainty with a qualified landscape-analysis workflow.
Use consistent boundary conditions across windows. ElastNetMT supplies the
modal coordinate, targets and window settings. The future integration with
LandscapeMT should consume samples and bias energies for reweighting with
MBAR or WHAM. Validate the equilibrium protocol separately from the moving
restraints used to generate starting structures.
[Torrie and Valleau 1977](https://doi.org/10.1016/0021-9991(77)90121-8) ·
[Shirts and Chodera 2008](https://doi.org/10.1063/1.2978177)

## Other reconstruction and path strategies

- Fit a rigid motion to each mapped domain or group, apply it at the actual
  target atom locations and interpolate only the residual with LinDelInt. Test
  rotations beyond the anchor hull and continuity at covalent domain boundaries.
- Use harmonic back-substitution of omitted coordinates when an atomistic
  Hessian explicitly models them. Test the reconstruction with a declared
  null-space treatment and compare both methods at small displacements.
  [Vibrational subsystem analysis](https://doi.org/10.1063/1.3013558)
- Compare restrained minimization starting directly from the preceding relaxed
  structure with the LinDelInt initialization. With two experimental endpoints,
  compare adaptive ANM with elastic-network interpolation of contact distances
  before atomistic reconstruction.
  [Kim, Jernigan and Chirikjian 2002](https://doi.org/10.1016/S0006-3495(02)73931-3)
- For a motion described by a few domain distances, restrain those distances
  to allow each domain to move and rotate. Compare this protocol with Cartesian
  position restraints at the same measured progress in the motion.

## Reference workflows to include

Use the checked ProDy v2.6.1 source revision `cfbbacc6` as a comparison for
the routes below. Deliver them in the same sampling module with explicit
choices for proposal generation, spatial reconstruction and optional physical
refinement. Compare each stage on the same input before comparing full
workflows. [ProDy sampling](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/sampling.py) ·
[ProDy editing](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/editing.py) ·
[ElastNetMT #10](https://git.uibcdf.org/MolI/elastnetmt/issues/10)

| ProDy reference | ElastNetMT delivery and verification |
| --- | --- |
| `deformAtoms` and `traverseMode` | Expose one-command deformation and an ordered signed traversal of one mode or a fixed mixture. Check the signed endpoints, reference and displacement units at the requested RMS. The existing sinusoidal `trajectory_along_mode` keeps its sampled maximum-displacement convention. |
| `sampleModes` | Add seeded Gaussian coefficient sampling on an explicitly selected subspace. Include eigenvalue-weighted draws with one RMS scale for the ensemble so that individual amplitudes can differ. Verify a shared coefficient table and statistics across seeds. The existing `sample_conformations` keeps its per-proposal RMS convention. |
| `extendModel` and `extendMode` | Include per-residue translation as a reconstruction choice and a control. Reuse the residue and atom correspondence from MolSysMT. Compare it with scope-aware Delaunay and radial interpolation under identical Cα targets. |
| `interpolateModel` | Provide `reconstruction="radial"` in ElastNetMT's fixed-geometry sampling using SciPy. Use a linear radial kernel, an affine tail and zero smoothing. Compare raw Cartesian displacements with ProDy using `norm=False`. Retain the coarse basis and its weights in the result. [ElastNetMT #14](https://git.uibcdf.org/MolI/elastnetmt/issues/14) · [LinDelInt #5](https://git.uibcdf.org/MolI/lindelint/issues/5) · [ModeHunter](https://pmc.ncbi.nlm.nih.gov/articles/PMC12285575/) · [Stember and Wriggers 2009](https://doi.org/10.1063/1.3167410) |
| `calcAdaptiveANM` and `AdaptiveANM` | Keep the current one-way `adaptive_anm` as the baseline. Add alternating and two-direction paths between mapped structures. Evaluate adaptive step acceptance and mode selection with MolSysMT connectivity and alignment. Verify progress, bond distortion, termination states and the joined path. [Yang, Májek and Bahar 2009](https://doi.org/10.1371/journal.pcbi.1000360) |
| `runANMD` | Sweep one or more selected mode directions, reconstruct the atomistic structures and minimize each through MolSysMT and OpenMM. Verify residue extension and independent minimization on a matched comparison. Apply the restrained workflow when the goal is to retain the target displacement. [ProDy ANMD](https://www.bahargroup.org/prody/anmd/) · [Cheng et al. 2022](https://doi.org/10.1016/j.isci.2022.103939) |
| ClustENM and ClustENMD | Extend the existing generational sampler with bounded coefficient enumeration or stochastic proposals, explicit clustering and repeatable representative selection. Compare hierarchical clustering with the existing RMSD leader policy at matched proposal and solve budgets. Add short MD in the later physical refinement milestone. [ClustENM](https://doi.org/10.1021/acs.jctc.6b00319) · [ClustENMD](https://doi.org/10.1093/bioinformatics/btab496) |

ProDy's targeted ClustENM branch uses fixed all-atom Cartesian centers,
followed by release and minimization. Its call to `_prep_sim([force])` binds
the force list to the coordinate argument in the inspected revision. Use
independent controls for a fixed target and for moving Cα centers through
MolSysMT. The separate `prody/coMD` implementation is a published comparator
for iterative ENM steps and targeted dynamics. [ProDy coMD](https://github.com/prody/coMD) ·
[Gur, Madura and Bahar 2013](https://doi.org/10.1016/j.bpj.2013.07.058)

APOP revision `2e57ce3` contributes a pocket selection and perturbation
workflow. ElastNetMT already implements the fixed-pocket GNM scan in
`scan_pockets`. Use it to prioritize sites and perturbations for the sampler.
Use stable mapped pocket identities across structures and a comparable
pocket cohort when comparing standardized scores. Benchmark pocket ranking
and conformational coverage separately. [Kumar et al. 2023](https://doi.org/10.1093/bioinformatics/btad275)

## Sampling beyond ANM

Share the proposal schedule, diagnostics and portable result. A Cartesian
model supplies a mapped displacement and the metric for its amplitudes.
For adaptive or generational sampling the model also supplies a way to
rebuild its physics on an accepted structure. Qualify fixed-basis sampling
before local rebuilding. Start with the weighted, generalized and tensorial
variants, then exercise blocks and relaxed or membrane environments with
their own reconstruction controls. Qualify the scalar GNM branch on the
shared result interface.
[Model catalog](modernization_plan.md#5-complete-the-model-family-and-conformational-tools)

ProDy labels its clustered RTB and membrane variants experimental. Use
their source behavior and the corresponding physical controls for comparison.
[Clustered RTB and membrane ANM](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/clustenm.py#L1591)

| Model or representation | Planned support and acceptance |
| --- | --- |
| Weighted, generalized and tensorial ANM | Use their Cartesian directions in prescribed paths and selected-mode sampling. Qualify local rebuilding with the same spring law, bond, angle and twist definitions. Compare with independent model reconstruction on each accepted structure. |
| RTB | Use `rigid_blocks` and `BlockNetwork`, which lift infinitesimal block modes to the modeled atoms. For finite amplitudes reconstruct block translations and rotations that preserve within-block distances. Compare to the common small-displacement limit and exercise generational sampling against ProDy `ClustRTB`. |
| VSA and other reduced models | Sample on the retained Cartesian axis. For explicitly modeled omitted degrees of freedom, qualify recovery by harmonic back-substitution and test against full-network static relaxation. Preserve the retained and environment axes and the metric when inertia is included. |
| Implicit and explicit environments | Compare against ProDy `ClustImANM` and `ClustExANM` with equivalent membrane orientation, node mapping and environment construction. Rebuild and embed through the corresponding ElastNetMT models and MolSysMT. Label whether omitted environment coordinates are recovered or the result contains only the retained system. |
| GNM and reduced GNM | Expose scalar modal sampling and interpolation of scalar fluctuation or response fields. Check variance and mappings in the model's declared units. Cartesian proposals use a model with directional coordinates and an atom mapping. |
| Additional generalized-coordinate models | Qualify conversion from generalized coordinates to Cartesian structures, using the linear limit as a control and comparing finite motion against the model's constraints. Admit each reconstruction when that model can supply it. |

The same reconstruction is useful with directional outputs from
`respond_to_force` and with ANM displacements chosen using
`project_displacement` on aligned experimental pairs. Preserve the force or
target settings and test the resulting mapped displacement first on the
modeled nodes. Use the same handoff for pocket perturbations, interface
motions and pharmacophore ensembles. Scalar response fields and continuous
off-node comparison can use interpolation directly. Derive variances or
cross-covariances from the mapped covariance operator when those are the
quantities to estimate. Keep interpolation of an already computed scalar
field as its own operation.

## Attribution

Record methods, reference implementations and the software versions actually
executed through Ackredit, including LinDelInt, MolSysMT and OpenMM when their
stages run. For radial interpolation credit the source method and reference
implementation and record the executed numerical backend. Add the relevant
references for positional guidance and equilibrium analysis when those stages
ship. Keep units, selection digestion, optional engines and diagnostics on
the PyUnitWizard, ArgDigest, DepDigest and SMonitor boundaries already used
by ElastNetMT.

## Scientific acceptance

1. Qualify the geometric export with zero, single-mode and mixed-sign two-
   and three-mode controls. Check exact anchor transfer, coefficient replay,
   direct versus batched projection, invalid inputs and proposal budgets. On
   181L compare LinDelInt with residue translation using identical targets.
   Compare an axis-only sweep with a two- or three-mode design at matched
   nodal RMS and proposal budget. Save and reopen the resulting export.
2. Qualify restrained refinement with the analytic restraint forces, energies
   and released minimum. Check node mapping and units after preparing the
   bundled alanine dipeptide. On 181L use the same nodal targets to compare
   restrained LinDelInt, residue-based initialization and direct continuation
   from the previous minimized structure. Include the free-minimization
   control. Treat protein-only relaxation and relaxation of the benzene
   complex as separate chemical models. Use a parameterized benzene in the
   complex.
3. On the 1TCD dimer, measure interchain contacts and pocket geometry over the
   path. Use an open/closed experimental pair with equivalent mapped sequence
   and a documented chemical state for endpoint and domain-motion comparisons.
   Adenylate kinase is a reference case. Use independent experimental
   structures or observables when available to assess intermediate conformers.
   [coMD adenylate kinase case](https://doi.org/10.1016/j.bpj.2013.07.058)
4. For each comparison report progress and off-axis displacement, Cα target
   error, clashes, bonded geometry, force-field and restraint energy, mapped
   contacts, and wall time. Fix the comparison settings, geometry criteria
   and structural holdouts before tuning defaults. Resolve differences in
   step size and stiffness before selecting the first protocol. Advance to
   guided MD after the restrained path is repeatable on the initial cases.
   Advance to equilibrium estimates when window overlap and replicate checks
   support them.

Freeze one set of nodal targets when comparing reconstructions. Compare
sampling strategies separately at a common amplitude range and proposal
budget. Count proposed, accepted, rejected and unmapped structures so a gain
in valid coverage can be distinguished from a larger sample. Establish
geometry tolerances and pass criteria from analytic controls and reference
structures before the held-out comparison. Preserve an inconclusive or null
result with the same run evidence as a positive result.

The LinDelInt research record holds the hypothesis that scoped reconstruction
or rigid-motion separation improve geometry, path fidelity or pocket
measurements at a given cost with identical nodal targets and force-field
settings. Record positive and negative comparisons there with inputs, source
revisions and settings before making a scientific claim.

### Matched motion and matched load

The [integrated comparison](integrated_research_plan.md#p0-common-controls)
asks two questions. Use the same receptor map, fit, rigid-motion
projection, metric and compatible mode windows in both experiments.

| Experiment | What stays fixed | Report |
| --- | --- | --- |
| Accessible geometry | Realized RMS displacement on mapped receptor nodes before refinement, amplitude tolerance and sampling budget | Signed directions, overlap, gate access, interface contacts and retention after refinement. Keep missed amplitudes and rejections. |
| Mechanical response | The same balanced Cartesian force in a common frame on the same mapped receptor groups, with the same stiffness scale | Unscaled displacement, projected response at the reporter and work convention. Keep the achieved RMS as an outcome. |

Apply equal and opposite forces along the line joining the two group
centres, with the same total force per group and distribution rule.
Check net force and torque. Restrict loads to supported directions. For
physical comparisons keep the calibration and units fixed. Otherwise
label the comparison in reduced units and avoid comparing absolute
magnitudes across incompatible spring laws.

**Scale control.** Replace a harmonic operator H with 2H on the same
positive subspace. A fixed force gives half the displacement. Rescaling
both displacements to the same RMS gives the same direction and magnitude.
At a common temperature the harmonic variance halves and its standard
deviation scales by `1/sqrt(2)`. An equal-amplitude experiment alone
cannot reveal this stiffening.

**Directions and independent ensembles.** Compare complete mode groups
on the mapped receptor with [principal angles, RMSIP and projected
variance](scientific_development_plan.md#3-empirical-comparison-and-modal-convergence).
Reorthogonalize after projection and report effective ranks. Test a sign
flip, permutation and rotation inside a degenerate group. They must leave
the subspace comparison unchanged. Keep a shared reference within each
mapped system. Measure captured variance on independent structures or
replicas and compare with a baseline of equal rank. A target displacement
used to fit a mixture belongs to calibration.

### Local implementation of the geometric pilot

`traverse_modes` generates a signed line for selected modes. `sample_modes`
accepts a signed coefficient table, a grid or seeded draws.
Both return `ModeSamples` with mapped MolSysMT structures. Saving records the
H5MSM 1.0 molecular system, associated chemical states, original basis and
coefficients, observed nodal displacements and Ackredit attribution. A fresh
Python process reopened the saved 181L result and checked its nine structures,
1,441 atom positions per structure and chemical-state association. Reopening
with ångströms as the standard length unit preserved the physical coordinates.

For a deterministic grid, pair `grid_shape` with length `bounds`. Each size
belongs to one selected mode. Axes of size one use the interval midpoint.
Other axes include both endpoints and the last mode varies fastest. The
product is checked against `max_structures` before the eigensolve and grid
allocation. The archive carries the shape and bounds beside the coefficient
rows. A six-structure, three-mode grid with a singleton axis reproduced the
coordinates from the corresponding explicit table and reopened under an
angstrom unit policy.

The benchmark used the bundled 181L PDB, 162 Cα anchors, a 12 Å isolated
ANM, modes 0, 2 and 5, signed weights `(1, -0.5, 0.25)` and a 1 Å
terminal nodal RMS amplitude. The component-scoped route kept the separate
benzene fixed. Times were medians of five warm runs on one CPU in the Linux
Python 3.14 development environment. Independent vectorized interpolation
for the eight displaced structures took 1,651.4 ms. Projecting the nine
Cartesian basis fields once took 209.2 ms. The public traversal, including
MolSysMT assembly and diagnostics and with a cached eigensystem, took
268.4 ms. The largest difference between separate and batched interpolation
was `8.88e-16 nm`. The largest realized coefficient error was `8.33e-17 nm`.
This qualifies the geometric pilot with the current vectorized provider.

Across the 1,322 stored bonds, RMS changes in bond length over the nine
structures were 0.0382 Å for the component-scoped mixture, 0.0445 Å for
residue translation on the same modal targets and 0.0333 Å for the component
route along mode 0 at the same RMS schedule. For the same mixed nodal targets,
the global and chain scopes gave 0.0383 Å and 0.0382 Å, respectively. The
largest change was 0.7245 Å for each LinDelInt scope. Global interpolation
moved the separate benzene by 0.4955 Å RMS at the terminal target. Chain
and component interpolation kept it fixed. These structural proposals provide
inputs for the restrained refinement comparison. Prepared interpolation maps
and Rust work in the provider remain independently tracked. [Geometric sampler](https://git.uibcdf.org/MolI/elastnetmt/issues/12) ·
[Prepared maps](https://git.uibcdf.org/MolI/lindelint/issues/3)

#### Fixed-geometry map reuse

`traverse_modes` and `sample_modes` accept a shared `ModeInterpolationCache`.
Each interpolated group uses one LinDelInt map. Reuse requires matching
ordered atom axes and an exact `matches_geometry` check in nanometers.
The regressions change source and target coordinates, both orders and the
declared unit independently. Adaptive parents retain one vectorized batch
per rebuilt geometry. Archives retain the executed engine, the original
Ackredit attribution and geometric proposal counts.

The local Linux/Python 3.14 run used the pinned LinDelInt source, a dense
NumPy eigensystem computed before timing and a single CPU core. Both cases
used a 12 Å cutoff, modes 0, 2 and 5, signed weights `[1, -0.5, 0.25]`,
and five warm repetitions of a full nine-structure traversal at 1 Å
terminal nodal RMS. The 181L case used all Cα atoms and component scope.
The 1TCD case used chain B Cα atoms and chain scope with all atoms returned.
[LinDelInt source](https://git.uibcdf.org/MolI/lindelint/commit/6986a2967c698fdfeffa74796a2cfdb19b096f5a)

| System | Batched vectorized | Newly prepared map | Map reused with geometry check |
| --- | ---: | ---: | ---: |
| 181L, 162 nodes | 89.09 ms | 89.72 ms | 60.35 ms |
| 1TCD, 249 nodes | 118.55 ms | 119.37 ms | 81.21 ms |

Prepared maps and vectorized batches produced identical coordinates,
atom correspondence, chemical states and coefficients. Interpolating
each proposal independently differed by at most `8.88e-16 nm` in either
system. The benzene in 181L and chain A in 1TCD stayed fixed. RMS changes
in stored bond lengths were 0.0375 Å and 0.0633 Å, respectively, with
largest changes of 0.672 Å and 2.833 Å at the tested amplitude. A fresh
process recovered all coordinates and nine geometrically accepted proposals
per archive, with zero rejected proposals.

On 181L the one-, two- and three-mode controls shared a signed basis with
ProDy 2.6.1 at `cfbbacc6`. The differences against the independent sum,
`deformAtoms`, `traverseMode` and `extendVector` were bounded by
`2.14e-14 Å`. The `traverseMode` control compensated for ProDy's internal
`0.000004 Å` offset to match the requested terminal amplitude.

### Optional radial reconstruction

`sample_modes`, `traverse_modes`, `fit_mode_samples` and
`sample_force_response` accept `reconstruction="radial"`. Studio exposes
it in Sampling alongside the existing reconstruction choices. SciPy fits
the linear radial kernel with an affine tail and zero smoothing to the
selected displacement columns in a single solve per group. The existing
MolSysMT correspondence determines the groups and the copied anchors. The
radial fit checks three-dimensional rank, duplicate or near-coincident
anchors, and each field's numerical residual at the anchors before the
projection copies their prescribed values.

The local Linux/Python 3.14 test used SciPy 1.18.1 and ProDy 2.6.1 at
`cfbbacc6`, with one numerical thread. It used a 12 Å ANM, modes 0, 2 and
5, and nine structures with terminal coefficients `[0.6, -0.3, 0.15] Å`
and their negatives. The two methods received the same signed basis and
ordered atoms. Times are medians of five warm calls using a precomputed
spectrum and include reconstruction and MolSysMT assembly. Bond RMS
measures changes from the central structure across stored bonds within
the interpolated group and all nine structures.

| System and scope | Cα anchors | Max displacement difference vs ProDy (`norm=False`) | Radial / LinDelInt time | Radial / LinDelInt bond RMS |
| --- | ---: | ---: | ---: | ---: |
| 181L, component | 162 | `1.62e-15 nm` | 59.47 / 71.75 ms | 0.0168 / 0.0238 Å |
| 1TCD chain B, chain | 249 | `3.84e-15 nm` | 85.05 / 96.76 ms | 0.0224 / 0.0466 Å |

The benzene component in 181L and the atoms outside chain B in 1TCD
remained fixed. Fresh Python processes reopened both archives and
recovered the executed SciPy method, original ModeHunter attribution and
nine structures without recording another calculation.
[ElastNetMT #14](https://git.uibcdf.org/MolI/elastnetmt/issues/14) ·
[SciPy RBFInterpolator](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.RBFInterpolator.html)

### Gaussian proposals and Cartesian ANM variants

`sample_modes(distribution="gaussian")` uses seeded normal draws weighted
by the inverse square roots of the selected positive eigenvalues. It
uses the Cartesian nodal metric and applies one scale to reach the
requested mean of the per-structure RMS displacements. The portable
result stores the resulting coefficients, signed basis directions, selected
eigenvalues, relative standard deviations, PCG64 seed and attribution.

On 181L, the bundled coordinates gave 162 Cα nodes with a 12 Å cutoff.
ElastNetMT and ProDy 2.6.1 source `cfbbacc607` used the same signed
eigenvectors, eigenvalues and 128 standard-normal draws for modes 0, 2
and 5. The target mean was 0.5 Å. The measured amplitudes ranged from
0.0338 to 1.3852 Å and the largest difference in Cartesian coordinates
between implementations was `1.42e-14 Å`.
[ProDy sampleModes](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/sampling.py#L18)

The weighted, generalized and tensorial routes use their own eigenpairs
with the same sampling contract. Lambda times the coefficient variance,
divided by its mean across selected modes, was 0.950, 1.097 and 0.953 on
the inverse-power ANM after pooling four 128-structure ensembles. The
all-atom 181L controls used 16 proposals per model with component-scoped
reconstruction and retained the six observed benzene carbons at their
reference positions. The generalized example used six angle terms.
The tensorial example used 60,066 bends and 159 peptide twist quartets.
Both model-specific term configurations are carried into the result
metadata. The ordinary weighted network also exercised the certified
sparse solve. Generalized and tensorial sampling use their dense
augmented Hessians.

### Joint fits from mapped displacements

`fit_mode_samples` fits one to three selected signed mode directions to an
aligned displacement or a batch of displacements. Fit node positions can
follow an explicit correspondence in any order. Restrict the unit-nodal-RMS
directions to that axis and solve the joint least-squares problem with one
decomposition for all displacements. The recorded rank and singular values
characterize the local basis. A rank-deficient fit uses the minimum-norm
coefficient vector.

The sampler reconstructs the resulting coefficients through the same
model-specific path as `sample_modes`. The fitted archive stores the
observed length array on the mapped nodes, the signed basis, the coefficients
and the reconstructed structures. `fit_rms_error` evaluates the residual
on the observed nodes. It measures the tangent prediction for RTB, whose
structures use finite rotations. Regression controls recover known
coefficients from a nonorthogonal subspace with a prescribed residual,
and recover the minimum-norm solution for locally proportional directions.

The 181L software control used the prepared protein with 2,612 atoms, 162
Cα nodes and an 8 Å cutoff. Two opposed normalized forces at model
positions 15 and 99 generated a response in the first three positive modes.
The response and its negative were scaled to 0.2 Å nodal RMS and fitted
using the ordered subset [33, 9, 48, 25, 41] and modes [2, 0, 1].
The fit had rank three and local RMS residuals of `4.16e-18 nm`.
The component-scoped reconstruction reproduced both prescribed responses
at all 162 nodes within `4.45e-16 nm` per Cartesian component. Both the
geometric fit and its independent AMBER14 refinement reopened with the
original displacement measurements and maps.

### Structures driven by a directional force response

`sample_force_response` uses the Rust spectral inverse from
`respond_to_force` on isolated Cartesian ANMs. It applies the forces in
the supplied source order, evaluates the response on the full modeled axis
and generates one geometric structure per signed RMS amplitude. The default
uses the complete positive spectrum and per-residue displacement transfer.
A finite-cutoff ordinary ANM can use a certified sparse window with an
explicit mode count. The alternative LinDelInt reconstruction uses the
same scoped projection as modal sampling.

The archive records the normalized forces and raw response, source and
output atom maps, the spectrum used, reference coordinates, signed lengths,
MolSysMT structures and Ackredit attribution. Reading verifies that the
stored geometry follows the reconstructed displacement on the model nodes.
The numerical control compares the complete nine-node response with a
direct Hessian pseudoinverse and verifies that a rigid translation cannot
be amplified to a positive RMS amplitude.

The 181L control uses the prepared 2,612-atom protein with 162 Cα anchors,
an 8 Å cutoff and ten sparse positive modes. Opposed forces on model
positions 99 and 15 generate structures at signed amplitudes of -0.3, 0
and +0.2 Å. The raw sparse response and the same dense window agree
within `1e-9` in normalized spring units. The reopened structures preserve
the prescribed node displacements and their transfer to anchored residues
within `1e-14 nm` under an angstrom unit policy. On the bundled PDB, the
component-scoped LinDelInt route kept the six benzene atoms fixed and
recorded the executed interpolation in Ackredit.

`sample_force_response` also supports a Cartesian VSA reduction, with or
without environment inertia. It applies the forces and measures the
amplitude on the retained axis. The same harmonic map used by modal
sampling recovers the selected environment displacements. The archive
retains their signed direction and atom correspondence, and reopening
checks the environment coordinates against that direction and the
amplitude table.

The nine-node control independently assembles the reduced stiffness and
effective mass, solves for the directional response and checks zero
elastic gradient on the omitted nodes. Uniformly scaling all masses by
`1e18` preserves the force response and its geometric reconstruction.
A coordinate-only explicit environment control recovered the appended node
with elastic gradient below `1e-13` and captured the VSA attribution.

The prepared 181L control used eight retained Cα nodes and ten positive
VSA modes. Its 0.2 Å proposal reconstructed the other 154 Cα nodes with
environment gradients below `1e-13` in normalized spring units at
nanometer coordinates. The 2,612-atom structure provided the atomic
starting geometry for MolSysMT refinement. All recovered mapped nodes
participated in initialization and the eight retained nodes set the
Cartesian restraint centers. The refined archive preserves the
environment direction and both atom axes.

### Finite RTB, harmonic VSA and membrane sampling

Fixed-basis RTB sampling turns each block tangent into a rotation vector and
a translation about the reference centroid. MolSysMT applies the resulting
finite rigid transforms. The saved path records the block memberships and
reproduces the same finite nodal targets in refinement, guided dynamics and
umbrella sampling. The regression control includes a general block, pairs
and a singleton and checks the infinitesimal limit by central differences.

`sample_force_response` also accepts RTB. The Rust spectral inverse uses
the positive block spectrum to calculate the Cartesian tangent response.
The amplitude scales its nodal RMS in the tangent space and the sampled
structures use the same finite transforms as modal sampling. The archive
stores both atom partitions and reconstructs the whole output geometry to
validate its contents. `nodal_rms` measures the realized motion and
`nodal_displacements` gives the finite Cartesian targets.

The nine-node force control compares the raw response with the projected
Hessian pseudoinverse. Central differences at `±1e-6 nm` recover the
tangent direction within `1e-9`, and the finite structures preserve
within-block distances within `1e-13 nm`. The prepared 181L control uses two
81-node blocks and signed amplitudes of -0.3 and +0.2 Å. The 2,612-atom
geometries preserve distances within the two blocks to `1e-14 nm`.
For independent refinement, the node-only archive is reopened and mapped
to the complete prepared protein. Its block-wise initialization reproduces
the atomistic geometric proposals and the same finite nodal restraint
targets before MolSysMT minimization. The refined archive reopens with
the original RTB mapping and target errors.

For VSA, `reduce(retain_environment=True)` keeps the harmonic response map
computed by the Rust Schur reduction. Sampling lifts the selected retained
directions to the omitted nodes. The regression control independently solves
the environment displacements and checks the effective mass metric and
Gaussian draws in the mass-normalized eigenbasis.

The 181L control used the 162-node, 12 Å network. The two-block RTB path
used modes 0, 2 and 5 with a terminal tangent RMS of 0.8 Å over five
structures. The largest internal distance change was `1.78e-14 Å` and the
six benzene atoms stayed fixed. Terminal realized RMS was `0.7998 Å`. The
VSA control used six retained nodes, 156 recovered environment nodes, and
12 proposals in modes 0 and 2 with a mean retained RMS of 0.1 Å. The
largest absolute environment gradient was `5.90e-15` in the normalized
spring scale with coordinates in nm. The VSA test assigned a numerical
mass ramp from 90 to 150 Da to exercise the effective mass rather than
using physical residue masses. Both archives were reopened with MolSysMT.

Fixed-basis implicit membrane sampling preserves the slab, unit normal and
in-plane scale in the archive. On the 162-node 181L network with 64 nodes
in the slab, the rotated Cartesian Hessian agreed with ProDy `imANM` before
block projection to `7.82e-14` in normalized spring units. The full spectra
agreed to `1.49e-13`. The regression control independently assembles the
operator for an oblique membrane normal.
[ProDy imANM](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/imanm.py#L88)

Explicit environments made of prepared systems use the same Rust response
map, with a regression check for zero environment gradient after lifting.
Composing a molecular system with coordinate-only virtual nodes remains a
MolSysMT dependency. The requested route must preserve the atom axis and
the absence of chemical annotations where appropriate.
[MolSysMT #677](https://git.uibcdf.org/MolI/molsysmt/issues/677)

### Generational RTB and hierarchical clustering

`sample_conformations` rebuilds the parent contact network and Rust RTB
operator for every retained representative of a partitioned ordinary ANM.
It samples one to three explicit
positive-mode ranks or a low-mode window. Each parent accepts seeded random
directions or an explicit table of signed mixtures. The RTB path uses finite
block transformations, and the returned MolSysMT system keeps the selected
source structure's chemical state and atom mapping. The result reports proposals per
generation, the solve count, the cluster policy and the parent of every
representative.

Average linkage uses RMSD in the common node axes, as in ProDy. It selects
RMSD medoids by default and ranks clusters by size when the parent budget
is reached. `representative="prody"` selects the member with the largest
sum of exponential similarities. The scale is the standard deviation of
the condensed pairwise RMSDs in that cluster. Degenerate clusters select
their first proposal. The selected rule is stored in the ensemble archive.
The seeded leader policy remains available. In the 181L control, both
methods used the 162-node, 12 Å network split into three 54-node blocks.
Both evaluated 6, 18 and 18 proposals over three generations, retained three
representatives each generation, and used seven local eigensolves. Average
linkage identified 6, 14 and 15 clusters before the budget cap on those
proposals. The partition at every generation agreed with ProDy's `_hc` on
the same proposal coordinates. The maximum parent-to-child change in an
internal block distance was `1.78e-14 Å`, and the benzene atoms stayed fixed.

ProDy `ClustRTB._buildANM` was run with the `rtbtools` extension compiled in
temporary storage from the pinned source. Across the seven parent geometries,
the first six positive eigenvalues differed by at most `5.71e-8` in normalized
spring units and the smallest principal cosine was `0.99999999999998`.
The comparison covers the per-parent projection and clustering partition.
[ProDy ClustRTB](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/clustenm.py#L1591)

For the representative-stage check, use the prepared 181L protein and
the 162-node 8 Å ANM. Generate 13 signed mixtures of modes 0 and 2 per
parent with 0.25 Å nodal RMS. Record the proposals before clustering and
give the same coordinates to ProDy `ClustENM._hc` and `_centers`. Use a
0.31 Å cluster radius and retain the two largest clusters per generation.

| Generation | Proposals | Cluster populations in ProDy label order | Retained proposal indices |
|---:|---:|---|---|
| 1 | 13 | 3, 4, 3, 3 | 1, 5 |
| 2 | 26 | 3, 3, 6, 3, 11 | 14, 8 |

The selected coordinates agreed exactly in both generations, with
ElastNetMT lineage `[-1, 0, 0, 2, 1]`. This comparison supplies the same
proposal pool and applies the same parent cap to both workflows. The
relaxation and integration stages have their own controls.
[Reference check](../devtools/clustenm_reference.py) ·
[Pinned ProDy clustering](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/clustenm.py#L795)

```bash
PYTHONPATH=/path/to/ProDy python devtools/clustenm_reference.py
```

#### Short dynamics of cluster representatives

`sample_conformations(dynamics_steps=...)` selects medoids or leaders from
the proposals, independently minimizes the selected structures, and applies
a bounded seeded Langevin interval. Its endpoints feed the next generation's
local modes. The reference keeps its input geometry. The stage uses a single
MolSysMT parameterized topology, with positions, velocities and RNG reset
for each representative. Displacement reconstruction and cluster policy
remain explicit. The archive records the assigned seeds, integration settings,
last potential energy and minimization force RMS on the structure axis.

ProDy ClustENMD similarly applies dynamics to selected structures before
they become parents. ElastNetMT specifies the thermal seed and the integration
budget. MolSysMT constructs the context, assigns coordinates and minimizes it.
With `molecular_dynamics.run_steps`, MolSysMT initializes velocities on the
first positive block and returns the endpoint and completed step count.
Older providers use the same prepared context through OpenMM.
[MolSysMT #685](https://git.uibcdf.org/MolI/molsysmt/issues/685).

The pinned ProDy dynamics stage heats the representative until its measured
kinetic temperature crosses the requested value, then applies the configured
step count. The ElastNetMT stage initializes thermal velocities at the
requested temperature. The matched integration control below supplies that
same velocity distribution and random seeds to both contexts. Comparing the
default initialization protocols requires repeated seeds and matched
observation intervals.
[Pinned ProDy relaxation](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/clustenm.py#L441)

The 181L control used the prepared 2,612-atom protein with 162 Cα nodes and
an 8 Å cutoff. It proposed two signed mixtures of modes 0 and 2 per parent,
kept one average-linkage representative per generation and ran 20 Langevin
steps of 1 fs at 300 K. The AMBER14 vacuum calculations used OpenMM 8.6.1
CPU with one thread. The two minimizations reached 11.36 and 11.46 kJ/mol/nm
against a tolerance of 20 kJ/mol/nm. The second generation rebuilt its ENM
on the first dynamics endpoint. The saved lineage was `[-1, 0, 1]` and the
two velocity seeds were 33 and 35.

The bounded minimization comparison uses the same prepared 181L fixture
with 2612 atoms. ProDy `_prep_sim` at `cfbbacc6` builds the shared system
with AMBER99SB-ILDN, legacy OBC, `CutoffNonPeriodic` at 1 nm and 1318
constraints on bonds to hydrogen. Pass that system to `sample_conformations`
and record the selected representative before minimization. Start the
reference context at those exact coordinates and use MolSysMT on both
contexts with four iterations and a tolerance of 10 kJ/mol/nm.

Both contexts returned identical minimized coordinates, potential energy
of −21130.92512 kJ/mol, and objective-gradient RMS of 759.74985 kJ/mol/nm.
The maximum relative constraint error after projection was `7.50e-6`.
Both reports recorded budget exhaustion. Archive tests cover the constrained
recipe and supplied mechanical system, the stored reports, and existing
unconstrained archives.

The matched integration check then initializes both minimized contexts at
300 K with velocity seed 13 and integrator seed 12. It uses OpenMM 8.6.1
CPU with one thread, `LangevinIntegrator`, a friction of 1/ps and four
steps of 2 fs. The reference advances the simulation prepared by ProDy
through OpenMM's `Simulation.step`. Both contexts reached 0.008 ps and
the coordinates of all 2612 atoms agreed exactly. The final potential
energy was identical at −22796.00006 kJ/mol. This verifies the bounded
integration stage at a shared initialization. Ackredit records the
executed ProDy, MolSysMT and OpenMM versions.
[Reference check](../devtools/clustenm_reference.py) ·
[Pinned ProDy model preparation](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/clustenm.py#L364)

```bash
PYTHONPATH=/path/to/ProDy python devtools/clustenm_reference.py --minimization
OPENMM_CPU_THREADS=1 PYTHONPATH=/path/to/ProDy python devtools/clustenm_reference.py --integration
```

#### Two generations with dynamics on the selected representatives

The `--lineage` control combines the 13 signed proposals per parent with
the four-iteration minimization and four-step integration above. It records
the proposals before clustering and reopens the final ensemble. For each
generation it checks the 0.25 Å nodal RMS from the recorded parent and
runs ProDy clustering on the same Cα coordinates. It independently starts
the ProDy-prepared simulation from each selected all-atom proposal, uses
MolSysMT for bounded minimization and advances the reference with
`Simulation.step` using the recorded seed schedule.

On 181L with MolSysMT `a840cc5b5` and ProDy `cfbbacc6`, the chosen proposal
indices were 1 and 5 from the first 13, then 14 and 8 from the next 26.
The archived parents were `[-1, 0, 0, 2, 1]`. The maximum absolute deviation
from the requested nodal RMS across the 39 proposals was below `3.2e-17 nm`.
The second generation from the integrated parents gave six clusters with
populations 3, 4, 3, 7, 3 and 6. The geometric control above gave five.
The same selected indices refer to different proposals in these two runs.
Within the matched dynamics comparison, all four reports, final
potential energies and endpoint coordinates matched. All four minimizations
exhausted their budgets above tolerance. The control verifies selection,
lineage and bounded dynamics under the shared thermal initialization.
ProDy's temperature-triggered heating schedule and an equilibrium ensemble
remain outside this comparison.

```bash
OPENMM_CPU_THREADS=1 PYTHONPATH=/path/to/ProDy python devtools/clustenm_reference.py --lineage
```

### HP35 convergence and seed sensitivity

The [26 December measurements](validation/2026-12-26-clustenmd.json)
use the same two generations, 39 proposals, force tolerance of 10 kJ/mol/nm,
four integration steps and thermal seed schedule as the 181L replay.
HP35 includes the caps, giving 605 atoms, 36 Cα nodes and 306 constraints.
For each comparison, the two paths use the same selected coordinates,
OpenMM system and seeds. The independent path checks the archived reports,
parent indices, endpoint coordinates and potential energies. All matched.

Under the ProDy implicit-solvent treatment with a 1 nm nonperiodic cutoff,
seed 11 gave four early engine returns after 83, 160, 100 and 90 iterations.
The last objective-gradient RMS ranged from 47.14 to 787.98 kJ/mol/nm.
All projected relative constraint errors were below `2.1e-7`. An accurate
projection alone leaves the gradient criterion unresolved.

The separate `--no-cutoff` control changes the nonbonded and OBC forces
to the all-pairs treatment used in the ANMD control. Both replay paths use
this changed system. The archived system fingerprints identify the two
models. Compare potential energies within a single model.

| Seed | Iterations by structure at a limit of 2200 | Second-generation proposal indices | Parents of structures 3 and 4 |
| --- | --- | --- | --- |
| 11 | 1037, 1191, 413, 434 | 21, 14 | 2, 2 |
| 29 | 1037, 1191, 529, 411 | 14, 1 | 2, 1 |
| 47 | 1037, 1191, 468, 612 | 14, 5 | 2, 1 |

All twelve all-pairs minimizations reached the requested tolerance. With
the same model and seed 11, reducing the cap to four iterations produced
four budget stops and zero convergences. The three long runs share the
two first-generation proposals at indices 1 and 5. For these matched
starts, the six pairwise endpoint comparisons across seeds yielded Cα RMS
differences of 0.00505–0.00641 nm in the common axes and absolute potential
energy differences of 3.18–41.48 kJ/mol. The fixed coefficient table removes
random proposal draws. Changing the thermal and integrator seeds changes
the structures used to construct the second generation. Its proposal indices
refer to the candidates of each run.

For structure 1 at seed 11, `--compare-heating` also ran ProDy's native
minimization and temperature loop on the all-pairs system. The starting
proposal, integrator seed and minimized coordinates matched. ProDy needed
1306 heating steps to reach 300 K before the four production steps.
ElastNetMT initialized thermal velocities and advanced four steps directly.
The Cα endpoint RMS difference in the common Cartesian axes was 0.09636 nm.
The respective endpoint energies were −2862.03 and −3628.57 kJ/mol.
This comparison changes the elapsed time as well as the initialization.
One such pair cannot establish equilibration or either protocol's accuracy.

The [first-structure replicas](validation/2026-12-31-mobility-followup.md#9-hp35-initialization)
reproduced seed 11 and added seeds 12 and 13. The all-pairs minimized
starts matched exactly. Endpoint Cα RMS differences ranged from 0.07906
to 0.13086 nm. [Continuing the direct arm](validation/2026-12-31-representation.md#9-match-hp35-elapsed-time)
from the same live context yielded differences of 0.05874, 0.04764
and 0.08318 nm at equal elapsed times. Keep both measurements. The
1 nm failure and calibration of the heating schedule remain separate.

Use the [pinned ProDy source](validation/README.md#reference-calculations-on-14-december-2026)
and one thread per numerical library. The following controls use fresh
archive paths. Omitting `--archive` still checks a temporary NPZ round trip.

```bash
python devtools/clustenm_reference.py --lineage
python devtools/clustenm_reference.py --lineage --case villin --max-iterations 2200
python devtools/clustenm_reference.py --lineage --case villin --no-cutoff \
    --max-iterations 2200 --require-convergence --compare-heating
for seed in 11 29 47; do
    python devtools/clustenm_reference.py --lineage --case villin --no-cutoff \
        --max-iterations 2200 --seed "$seed" --require-convergence \
        --archive "hp35-$seed.npz"
done
```

`--require-convergence` prints the JSON evidence and exits unsuccessfully
if even one representative lacks confirmed convergence. The default
acceptance criterion checks matched replay. The two criteria answer
different questions.

### Require convergence before integration

The Python argument `sample_conformations(..., require_convergence=True)`
checks the MolSysMT report immediately after each representative's
minimization. It requires a positive `dynamics_steps`. The reference CLI
flag above assesses a finished replay, so it can still collect endpoint
measurements from negative controls. The library defaults to continuation.

| MolSysMT convergence | Stop | Strict sampling | Generation counts |
| --- | --- | --- | --- |
| True | Either | Integrate | Converged, also budget exhausted if at the cap |
| False | `iteration_budget` | Stop | Unconverged and budget exhausted |
| False | `engine_returned` | Stop | Unconverged and early return |
| None | Zero constrained observations | Stop | Unmeasured |

On a strict stop, `MinimizationConvergenceError` (`ENM-E032`) carries
`minimization_report`, `completed_records` and the attempted structure,
generation and parent indices in `extra`. The failing representative
receives no velocities or integration steps and never becomes a parent.
The function returns no partial result. It makes no retry or substitution
of the mechanical model.

Both policies store `require_convergence` in the dynamics settings.
Constrained records keep the full report. Unconstrained records add
`minimization_stop` with `iterations` and `stop_reason` alongside the existing
physical force measurement. A strict archive requires confirmed convergence
for every integrated record. A missing policy in an earlier archive means
continuation. Keep unavailable stop counts as `None` in force-only records.

`minimization_by_generation` groups retained records by the generation of
their structure index. It excludes structure zero and generations with no
representatives. The counts describe completed ensembles. Use the
[policy tests](../tests/physical/test_representative_convergence.py) for
the failed call and its preceding records. The [HP35 replay](validation/README.md#representative-convergence-on-26-december-2026)
checks the same mechanical fingerprints and starts as the cutoff study.

### HP35 cutoff diagnostics

Use the two first-generation representatives from seed 11 to study early
optimizer returns. The control regenerates all 13 signed mode mixtures and
verifies selection of proposals 1 and 5 on the complete 605-atom axis.
It stops before velocity initialization, heating and second-generation
sampling. Each proposal starts from identical coordinates across treatments.
Keep the 306 constraints on bonds to hydrogen, 10 kJ/mol/nm tolerance and
2200-observation limit fixed.

Run with the [pinned ProDy checkout](validation/README.md#reference-calculations-on-14-december-2026)
and one numerical thread. Choose a new path for the optional full trace.

```bash
OPENMM_CPU_THREADS=1 PYTHONPATH=/path/to/ProDy python devtools/clustenm_reference.py \
    --cutoff-study --traces hp35-traces.json > hp35-cutoffs.json
```

The [cutoff control](../devtools/clustenm_cutoff.py) changes both the
nonbonded and implicit-solvent cutoffs together, then varies them separately
at 1 nm. Treat the two mixed systems as diagnostic controls. Changing the
treatment changes the energy function. Compare convergence at matched
starts and evaluate energy changes within each treatment.

The [native reporter](../devtools/optimizer_reference.py) records every
OpenMM callback, including restarts of the local L-BFGS counter as the
constraint penalty increases. MolSysMT retains at most 256 observations
per minimization at stride 1. Match them by global callback index, including
the local iteration, phase, energies, penalty strength, objective gradient
and raw constraint error. Independently measure constrained distances at
the last raw observation and on the returned structure. Compare returned
coordinates and energy directly when the native engine returns on its own.
A native callback budget interrupt precedes MolSysMT's final projection.

#### Results on the two matched proposals

The [cutoff measurements](validation/2026-12-26-hp35-cutoffs.json) are
specific to this prepared system, force field and OpenMM CPU implementation.
Each cell lists the results for proposals 1 and 5, in that order.

| NonbondedForce cutoff | GBSAOBCForce cutoff | Observations | Final objective-gradient RMS (kJ/mol/nm) | Converged |
| --- | --- | --- | --- | --- |
| 1 nm | 1 nm | 83, 160 | 254.07, 267.66 | 0/2 |
| 1.2 nm | 1.2 nm | 159, 139 | 108.11, 366.38 | 0/2 |
| 1.5 nm | 1.5 nm | 425, 377 | 25.97, 12.22 | 0/2 |
| None | None | 1037, 1191 | 4.54, 5.33 | 2/2 |
| 1 nm | None | 2200, 1893 | 17.07, 5.82 | 1/2 |
| None | 1 nm | 103, 169 | 130.57, 94.88 | 0/2 |

Only the first proposal with a cutoff on NonbondedForce alone exhausted
the budget. At the original 1 nm cutoff, the final constraint penalty
phase began at callbacks 78 and 153. Within that phase the potential
energy decreased by 0.154 and 0.141 kJ/mol. The gradient RMS fell from
434.97 and 468.50 kJ/mol/nm but remained over 25 times the tolerance.
The raw relative errors were
`2.90e-5` and `3.59e-5`. The projected errors fell to `1.65e-7` and
`1.89e-7` despite the large objective gradients. Increasing the common
cutoff to 1.2 nm raised the final gradient on proposal 5. Neither proposal
reached the tolerance at 1.5 nm.

#### Local energy check

At each last raw observation from the original 1 nm treatment, locate
the atom pair closest to the boundary on the complete prepared atom axis.
Both pairs approached the cutoff from above. On proposal 1 the last two
reported distances were 1.000000299 and 1.000000109 nm, followed by
1.000000016 nm after projection. On proposal 5 they were 1.000002665,
1.000000041 and 1.000000010 nm. Neither sequence establishes a crossing
during the line search.

Displace the first atom along the pair vector to distances of 1 nm plus
and minus the same offset. Check that exactly one pair crosses the cutoff.
Keep these structures unprojected and evaluate the force groups without
minimization, once with the cutoff and once with all pairs. Repeat on the
CPU and Reference platforms. The difference below is the GBSA energy on
the inner side minus that on the outer side.

| Proposal | Zero-based atom indices | Offset (nm) | Cutoff, CPU (kJ/mol) | Cutoff, Reference (kJ/mol) | All pairs, Reference (kJ/mol) |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | 92, 560 | 0.000002 | 3.23096 | 3.23081 | 0.000267 |
| 1 | 92, 560 | 0.00000025 | 3.23047 | 3.23063 | 0.000033 |
| 5 | 10, 69 | 0.000002 | 0.94238 | 0.94239 | 0.000839 |
| 5 | 10, 69 | 0.00000025 | 0.94141 | 0.94180 | 0.000105 |

The GBSA energy step persisted when the displacement shrank eightfold.
The all-pairs Reference difference shrank by the same factor as the
displacement. With the narrower offset the magnitude of the NonbondedForce
difference at the cutoff stayed below 0.004 kJ/mol for both pairs.
The single-term controls and local energy steps implicate the GBSA cutoff
in these early returns. OpenMM's callback history does not expose the
internal line-search termination code. The mixed control with GBSA evaluated
over all pairs also shows that removing this one cutoff cannot guarantee
convergence.

Keep the original ProDy system for recipe comparisons and the full
all-pairs treatment for this HP35 convergence control. The default
MolSysMT construction in `sample_conformations` already requests no cutoff.
The ProDy comparison supplies a separate explicit OpenMM system.

The [bounded restart](validation/2026-12-31-hp35-bounded-restarts.json)
uses the remaining part of one budget per proposal. Neither 1 nm
proposal reaches tolerance. The [all-pairs comparison](validation/2026-12-31-hp35-heating.json)
starts from identical minimized coordinates for the first representative.
It separates native heating from the current thermal initialization.
Repeat with several matched seeds before changing the default.

### Rebuild generalized, tensorial and implicit-membrane ANM

`sample_conformations` and `adaptive_anm` now rebuild these models at each
parent or step. Generalized models keep their ordered terms and weights.
Tensorial models retain the original MolSysMT covalent topology for C–N
links and re-evaluate contact bends at each geometry. Implicit-membrane
models keep the slab in the original Cartesian axes and recompute which
nodes it contains. Adaptive paths for an active slab use target coordinates
in those axes. The generational RTB route also uses these operators before
the block projection.

In the 181L control, four 162-node networks used an 8 Å cutoff and three
generations of the same signed mixture of modes 0, 2 and 4 at 0.2 Å nodal
RMS. The inverse-power, generalized, tensorial and implicit-membrane
displacements agreed with independent reconstruction on each parent to
`4.45e-15 Å` or better. The tensorial network retained all 159 twist
quartets while its bend count changed from 6,612 to 6,630 and 6,595. The
oblique membrane slab contained 64, then 65 and 65 nodes. Its Cartesian
Hessians agreed with ProDy `imANM` before block projection to `2.49e-14`
in normalized spring units. Component-scoped interpolation kept the six
benzene atoms at their source positions in all four routes.
[ProDy imANM](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/imanm.py#L88)

### Generational VSA with a changing environment

The generational sampler accepts a direct Cartesian VSA reduction of a supported
isolated ANM. Each parent assembles the full operator on the current internal
node coordinates. The Rust Schur reduction supplies the local relaxation map
and optional effective mass matrix. Every proposal lifts its retained-node
displacement through that map, and the accepted environment is carried to the
next generation. The retained output axis stays in its declared order. The
result stores the source masses and the effective mass of each selected mode
at unit retained Cartesian RMS on the parent axis. The regression control
assembles the Schur complement and mass metric independently and solves the
generalized eigenproblem with LAPACK. It also compares the retained-only and
full output axes and exercises a prepared explicit environment.
[Woodcock et al. 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2676147/)

The 181L control used 162 Cα nodes, a 12 Å cutoff, and six retained nodes
in nonascending order. Over three generations, modes 0, 2 and 4 were combined
at 0.25 Å retained RMS with a numerical mass ramp from 90 to 150 Da. The
largest coordinate difference from independent reconstruction was `2.68e-14 Å`
over all 162 nodes. The largest absolute harmonic gradient on the 156
environment nodes was `5.00e-15` in the normalized spring scale with coordinates
in nm. Effective modal masses agreed to `1.52e-10 Da`. The lowest mode's
mass at unit nodal RMS changed from 5,388.1 to 5,648.8 Da between the first and
last parent. The retained-only and full runs gave identical retained
coordinates, and the six benzene atoms stayed fixed in the full run.

Without mass weighting, the original dense Schur calculation produced a
`-2.50e-12` numerical eigenvalue for a rigid mode during the same workflow.
The Rust kernel now evaluates the quadratic energy after lifting the
environment and includes the environment solve residual, which cancels
its first-order effect on the effective stiffness. The 181L regression
checks the six rigid null modes at every parent of the unweighted run.
On the same 181L operator, median single-core dense relaxation times for
the previous and updated native binaries were about 53 and 54 ms with six
retained nodes, and 24 and 26 ms with 60. The timings include calculation
of the environment map and exclude network assembly and eigensampling.

### Scalar sampling and covariance projection for GNM

`sample_scalar_modes` draws one to three selected positive modes of a GNM
or scalar reduction on a single mapped reference. A Gaussian draw uses
inverse-eigenvalue variance in each mode's original normalization. Explicit
mixtures share the same signed basis and atom mapping. A retained scalar
environment map extends the selected fields by harmonic back-substitution.
The result archives the coefficients, directions, fields and attribution
with an H5MSM 1.0 copy of the reference structure.
The scalar reduction restores the zero row sums of the Kirchhoff matrix.
In 181L, this removes a spurious `7.11e-14` eigenvalue when one node is
retained and keeps its positive spectrum empty.

`project_scalar_fluctuations` passes the spectral covariance factors through
the same linear map before taking their squared norms. On a four-node
complete GNM with a tetrahedral interior target, the analytic projected
variance was `0.01625` in normalized units. Direct interpolation of the
four nodal variances gave `0.1875` at that target. The regression checks the
entire analytic covariance and the empirical covariance of 4,096 samples.
The reduced control independently solves the scalar environment equations
and tests the covariance on a nonascending retained axis with unequal masses.
[LinDelInt research record](https://git.uibcdf.org/MolI/lindelint/src/branch/main/devguide/elastic_network_research.md#perturbation-response-on-atoms-and-pocket-surfaces)

On 181L, 4,096 Gaussian samples in modes 0, 2 and 5 used the 162-node, 12 Å
GNM. At the Cα nodes, the analytic covariance agreed with ProDy to `2.09e-16`
in normalized units, and the maximum empirical covariance error divided by
the product of the two nodal standard deviations was 0.030. The certified
sparse window reproduced the ProDy covariance to `2.15e-13`. The ProDy
control used direct Kirchhoff assembly. On the full
1,441-atom reference, component interpolation mapped 1,127 off-node atoms
and left all six benzene atoms unassigned. The scalar archive reopened with
exact field values and mapping.
[ProDy GNM](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/gnm.py)

### Portable generational ensembles

`SampledConformations.save` writes the accepted structures to an H5MSM 1.0
snapshot and embeds it in a versioned NPZ. The archive contains the seed,
source structure and chemical state, cutoff and amplitude with units,
source atom map, modeled node positions, generations, parent indices,
diagnostics and detached attribution. The loader checks the molecular
checksum, one-reference lineage and the atom maps, including RTB block
memberships and the VSA source and environment axes. Existing result
archives share the snapshot reader and writer through their original schemas.

`sample.proposal_history` returns detached records in evaluation order.
History version 1 records parent, generation, draw, applied modal weights,
node RMS in nm before and after optional proposal refinement, filter outcome
and cluster membership. Cluster numbers restart in each generation. Average
linkage preserves clusters beyond the representative limit. The leader
method marks unvisited proposals with a null cluster index. Only selected
proposals have a `structure_index`. Use this key to join representative
dynamics and convergence records. The reader checks the per-parent
replacement budget, filter decisions, count totals and the retained mapping.
Earlier density histories retain their original fields. Earlier ensembles
without a history return `None`. The [3PGF replay](validation/2026-12-26-mbp.md)
uses separate H5MSM files for relaxation after selection. General ensemble
archives omit discarded and intermediate coordinates.

A fresh process reopened a 1,441-atom 181L ensemble with 10 structures from
the reference and three generations of three representatives. The source
structure and assigned chemical state both had index 1. Reopening under an
angstrom unit policy preserved the lineage, atom maps and state assignments.
The largest coordinate difference after explicit conversion to nm was
`4.45e-16 nm`. MolSysMT extracted the initial and final structures directly
from the reopened system. The reader also recovered the detached references
with Ackredit disabled. The archive occupied 263,406 bytes in this local
run. Tests reopen RTB and mass-aware VSA results and reject a wrong parent,
a duplicated atom index, an incompatible amplitude unit and a modified
H5MSM payload.

### Portable adaptive paths

`adaptive_anm` selects the endpoint with `target_structure_index` and records
the original source and target structure indices. `ConformationalPath.save`
stores the ordered structures in a checksummed H5MSM 1.0 snapshot inside the
NPZ archive. Both atom maps retain their input index spaces. The aligned
target coordinates and per-structure RMSDs use sealed PyUnitWizard length
records. The reader checks the axes, chemical state, observed step lengths,
RMSDs against the saved target and consistency of the termination status.
It reopens the result with its detached Ackredit bibliography.

The local analytic controls cover both a converged path and one stopped by
the step limit. The source and target each use structure 1 and different
atom subsets. A fresh reader recovered the converged path and extracted its
last structure under an angstrom policy with Ackredit unavailable. Tampering
with the RMSD or replacing its length record with a time record is rejected.

#### Bidirectional adaptive ANM

`adaptive_anm` also supports `alternating` and `both_ways` strategies. The
alternating strategy switches tips after each attempt and can retry a stalled
tip after the other advances. The sequential strategy spends up to the
first half of the total budget on the source branch before advancing the
target branch. Each step projects onto the selected positive mode window,
caps the Cartesian RMS displacement and requires the gap to decrease. Both
branches are rebuilt under the source model on the MolSysMT-aligned atom axis.
The join gap must satisfy both the requested tolerance and the step cap.
An unfinished path retains both branches for inspection. Restrained refinement
requires a converged join for bidirectional inputs.

The version 2 archive stores the mapped endpoints, the first index of the
reversed target branch, each attempted branch and its outcome, and the gap
history as a PyUnitWizard length record. Branch numbers in `branch_attempts`
are 0 for the source and 1 for the target. The loader replays the ordering,
checks the computed gaps and step bounds, and validates the termination
state. Version 1 archives remain readable. Ackredit records the paper and
the ProDy scheduling reference. The fixed mode window and bounded Cartesian
step define ElastNetMT's projection protocol.

The comparison used the ten heavy atoms of alanine dipeptide, a 20 Å cutoff,
a signed mixture of modes 0 and 2 at 0.2 Å nodal RMS, four positive modes,
and a 0.025 Å gap tolerance. ElastNetMT used a 0.06 Å step cap and a shared
40-attempt budget. ProDy 2.6.1 at `cfbbacc6` used its mode-overlap selection,
a step fraction of 0.2 and up to 40 total solves. Replacing the ElastNetMT
eigensolves with ProDy's ANM on the same geometries and applying the same
ElastNetMT projection reproduced all structures within `1.25e-14 Å`.

| Strategy | ElastNetMT gap (Å) | ElastNetMT solves | Largest heavy-atom bond change (Å) | ProDy gap (Å) | ProDy solves | Largest heavy-atom bond change (Å) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| One way | 0.03794 | 12 | 0.00864 | 0.04878 | 40 | 0.01051 |
| Alternating | 0.04603 | 40 | 0.04644 | 0.05235 | 40 | 0.04241 |
| Sequential | 0.03794 | 20 | 0.04157 | 0.04879 | 40 | 0.04159 |

All six gaps exceeded the requested tolerance at this mode window. Bond
changes are relative to the source and include the aligned target where the
strategy stores it. A separate full-window peptide control converged at
0.01 Å tolerance, reopened its joined archive, and refined its structures
with LinDelInt and OpenMM using an independently reordered atom axis. All
five refinements met their force tolerance, with target errors of 0.186 to
0.196 Å. A fresh process read the one-way, unfinished bidirectional and
converged bidirectional archives and the refined result with the optional
engines and Ackredit unavailable.

On 181L, the alternating dense and Rust sparse paths used the same five
positive modes on 162 Cα nodes. Their largest coordinate difference was
`8.28e-11 Å`. Both reached the six-attempt limit with a 0.107 Å join gap
against the requested 0.008 Å tolerance.

### Local implementation of restrained refinement

`refine_mode_path` accepts an ordered `traverse_modes` result and an optional
prepared MolSysMT system with its explicit atom map. It prepares one OpenMM
context per run, minimizes the common reference and advances both branches
from that starting structure. It reports separate force-field and restraint
energy, optimizer convergence, nodal target error, realized
coefficients, the off-subspace residual and the initialization parent.
Its NPZ archive embeds the mapped geometric targets, an H5MSM 1.0 snapshot
of the refined path, units, settings and Ackredit attribution. Reloading
uses MolSysMT without executing OpenMM.

With `independent=True` each target starts from the same prepared reference
using the chosen reconstruction. The zero-restraint, residue-extension
route credits the ANMD paper and ProDy reference through Ackredit. The
archive records the initialization policy and uses -1 for every parent
index in this route. Modal amplitude is defined on the modeled nodes.

`refine_mode_path(constraints="hbonds")` delegates constraints on bonds to
hydrogen to MolSysMT. A supplied nonperiodic OpenMM system retains its own
constraints. The archive preserves the ordered MolSysMT optimizer reports,
including the reported gradient with constraint penalties, the relative
distance errors and the stop reason. The separate `force_rms` continues to
describe the physical force components on mobile atoms. `converged` uses
the provider's combined predicate for constrained runs. Guided dynamics
and fixed umbrella windows rebuild the same constraints when using the
native recipe and require the same model for a supplied one.

The matched ANMD stage check used the prepared 181L protein from
`t4_lysozyme_L99A.h5msm` (SHA-256
`aa27b48aaa3a7e8e9db797232db574193473e461765ad24a573fbaf2c4553c2a`).
ProDy `cfbbacc60722074c9e91f802f04dba0caee2f1f9` and ElastNetMT used the same
162 Cα nodes, 8 Å cutoff, sign-aligned modes 0 and 2, and the same prepared
coordinate axes. ProDy's `extendModel` covers 2600 atoms. Its two terminal
caps, ACE and NME, remain at their prepared coordinates in both inputs. Match
the endpoint RMS per sweep on the extended atom axis, including ProDy's
`4e-6 Å` offset. The resulting nodal RMS values are 0.203517 and 0.091902 Å.

Each side used the same AMBER99SB-ILDN and legacy OBC force-field resources
as `runANMD`, 1318 bond constraints, and a four-iteration MolSysMT budget
at 10 kJ/mol/nm on OpenMM 8.6.1 CPU with one thread. The check compares the
in-memory proposal and minimization stages on the same complete topology.
The upper bounds on coordinate-component differences were `2.23e-14 nm`
before and `2.40e-14 nm` after minimization. The largest energy difference
was `3.22e-10 kJ/mol` and the maximum relative distance-constraint error
was `9.06e-6`. The six minimizations exhausted the budget. A full runANMD
comparison would additionally include its preparatory minimization, PDB
rounding and a convergence budget. [Reference check](../devtools/anmd_reference.py) ·
[Pinned ProDy ANMD](https://github.com/prody/ProDy/blob/cfbbacc60722074c9e91f802f04dba0caee2f1f9/prody/dynamics/anmd.py)

```bash
PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py
```

On only the positive endpoint of mode 0, the same constrained model gave
the following optimizer-budget comparison. The objective gradient includes
the constraint penalties and uses the same 10 kJ/mol/nm tolerance each run.

| Iteration cap | Reference objective gradient (kJ/mol/nm) | Max. component difference (nm) | Max. relative constraint error after projection |
|---:|---:|---:|---:|
| 18 | 168.03 | 2.84e-14 | 7.84e-7 |
| 60 | 55.65 | 1.79e-12 | 1.25e-7 |

The 180-iteration comparison exceeded the `2e-6 nm` agreement tolerance.
The original run retained a maximum component difference of `0.006118 nm`
from its failed assertion. The revised reference command writes numerical
diagnostics and a concordance flag before exiting. `--shared-start` gives
both minimizations the exact stored proposal to test the mechanical stage
independently of displacement reconstruction.

With exactly the same stored positive endpoint on both sides, both longer
runs gave identical coordinates, potential energy and objective gradients.
Both sides reported iteration-budget stops at each cap. At 240 iterations
the objective-gradient RMS was 12.51933 kJ/mol/nm with a maximum relative
distance-constraint error of `1.33e-7`. At 360 iterations it was 381.71277
kJ/mol/nm with a maximum relative distance-constraint error of `2.36e-6`.
The last reported constrained objective gradient was nonmonotonic across
these budgets. The shared-start control establishes agreement through the
observed optimizer stops. Qualification at the 10 kJ/mol/nm threshold
requires an explicitly converged report.

```bash
PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --mode 0 --positive-endpoint --max-iterations 60
PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --mode 0 --positive-endpoint --shared-start --max-iterations 360
```

The 520-observation native OpenMM trace explains the change in the reported
gradient. It starts from the exact stored endpoint used by the bounded
MolSysMT replay and reproduces the reported gradients at 240 and 360
exactly. The first penalty phase reached 5.025 kJ/mol/nm at observation 332,
with a maximum relative constraint error of 0.015397. At observation 333
OpenMM increased the penalty strength from `1e6` to `1e7 kJ/mol/nm²` and
reset its L-BFGS counter. The objective-gradient RMS rose to 2915.94 kJ/mol/nm
and the physical potential moved from −28087.70 to 547.45 kJ/mol between
those observations. The last reported gradient describes the objective
under the active penalty strength.

| Global observation | Local L-BFGS index | Objective-gradient RMS (kJ/mol/nm) | Raw maximum relative constraint error |
|---:|---:|---:|---:|
| 240 | 239 | 12.51933 | 0.014936 |
| 332 | 331 | 5.02495 | 0.015397 |
| 333 | 0 | 2915.94338 | 0.042882 |
| 360 | 27 | 381.71277 | 0.005391 |
| 520 | 187 | 70.73810 | 0.001493 |

The maximum relative error at observation 240 is measured on the raw
optimizer iterate. The MolSysMT budget stop projects its published
structure and reports a separate final error of `1.33e-7`. Across the raw
trace, no observation satisfied both the gradient tolerance of 10 kJ/mol/nm
and the callback constraint criterion of `1e-4`. The diagnostic ended at
its observation budget. This resolves the origin of the gradient jump.
The public `refine_mode_path(history_stride=...)` now requests MolSysMT's
bounded history per attempt. Archive controls check the callback sequence
and last observation within each attempt, including constrained restarts.
Unconstrained runs still use the measured RMS force on mobile particles.
[MolSysMT #708](https://git.uibcdf.org/MolI/molsysmt/issues/708) ·
[OpenMM reporter contract](https://docs.openmm.org/latest/api-python/generated/openmm.openmm.MinimizationReporter.html)

```bash
PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --trace-optimizer --max-iterations 520
```

For the restart control, keep the same positive mode-0 endpoint, AMBER99SB-ILDN
and legacy OBC model, 1318 constraints and 10 kJ/mol/nm threshold. Run three
bounded calls to MolSysMT on the same context with budgets of 240, 140 and
140 observations. Each later call starts from the structure projected at
the preceding stop. End the schedule if MolSysMT reports convergence.

| Total observations | Objective-gradient RMS (kJ/mol/nm) | Relative constraint error before projection | Relative constraint error after projection | Projected potential energy (kJ/mol) | Nodal RMS from the proposal (nm) |
|---:|---:|---:|---:|---:|---:|
| 240 | 12.51933 | 0.0149361 | 1.33e-7 | −27985.65 | 0.02589 |
| 380 | 38.58920 | 0.0008874 | 4.18e-6 | −27987.19 | 0.02589 |
| 520 | 33.95748 | 0.0014235 | 3.01e-6 | −28009.38 | 0.02644 |

All three calls exhausted their iteration budgets. The objective gradient
and raw constraint error describe the last optimizer observation. Projected
energy and nodal RMS describe the returned structure.

The matched continuous control used one MolSysMT call of 520 observations.
It reproduced the native OpenMM trace's last gradient and raw constraint
error exactly. The projected outcomes were as follows.

| Schedule | Objective-gradient RMS (kJ/mol/nm) | Projected relative constraint error | Projected potential energy (kJ/mol) | Nodal RMS from the proposal (nm) |
|---|---:|---:|---:|---:|
| 520 | 70.73810 | 5.42e-6 | −26807.22 | 0.01466 |
| 240 + 140 + 140 | 33.95748 | 3.01e-6 | −28009.38 | 0.02644 |

The restarted schedule returned a potential energy lower by 1202.16 kJ/mol
and a larger deviation from the prescribed nodal geometry in the common
Cartesian axes. Both runs exhausted their 520-observation budgets. Retain
these results as controls on the geometry–energy trade-off at the same
optimizer-observation budget. The convergence target remains 10 kJ/mol/nm.

```bash
PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --stage-iterations 240 140 140
PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --stage-iterations 520
```

The independent HP35 control uses the complete prepared vacuum fixture
`chicken_villin_HP35.h5msm` (SHA-256
`3f0c9fef2aa572a4189ac07733fb7106f8b497b5bb457e016e8e1c4508710ad0`).
The retained 605 atoms include the ACE and NME caps. The isolated 8 Å
ANM has 36 Cα nodes and six rigid zero modes. Mode-0 residue extension
matches ProDy on 593 mapped atoms and leaves the two caps in place at
proposal generation. The positive endpoint has 0.199269 Å nodal RMS.
Keep the AMBER99SB-ILDN and legacy OBC recipe, 306 distance constraints,
OpenMM 8.6.1 CPU with one thread, and the 10 kJ/mol/nm tolerance.

With the exact stored positive endpoint given to both minimizations,
MolSysMT reported convergence at the natural engine stop after 1418
observations, inside the 2200-observation cap. The two results had
identical coordinates and potential energy of −4689.69721 kJ/mol.
The final objective-gradient RMS was 4.32829 kJ/mol/nm. The relative
distance error was `1.48e-5` at the last optimizer observation and
`3.33e-8` on the returned structure. This qualifies the mechanical
comparison at force convergence on the HP35 fixture.

The `--verify-history` control requires a MolSysMT revision supporting
`history_stride`. It reopens the stored refinement and compares
each retained row to a separate native OpenMM reporter starting at the
same positive endpoint. It checks the callback and local iteration numbers,
penalty phases, retention limit and stop reason. The potential energy,
penalty energy, penalty strength, objective-gradient RMS and raw relative
constraint error agreed exactly on every retained row with MolSysMT
`a840cc5b5`, ProDy `cfbbacc6` and OpenMM 8.6.1 on one CPU thread.

| Budget | Stride | Observations | Rows saved | Phase starts | Limit applied | Converged |
|---:|---:|---:|---:|---|---|---|
| 360 | 1 | 360 | 256 | 1, 265 | Yes | No |
| 2200 | 10 | 1418 | 145 | 1, 265, 1411, 1415 | No | Yes |

The first run's raw relative constraint error was `1.70e-3`. The projected
structure had a relative error of `5.46e-6`. A small error after projection
alone does not establish optimizer convergence.

```bash
OPENMM_CPU_THREADS=1 PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --case villin --verify-history 1 --max-iterations 360
OPENMM_CPU_THREADS=1 PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --case villin --verify-history 10 --max-iterations 2200
```

The independently reconstructed positive endpoints agreed to `1.11e-15 nm`
per component before refinement. The two optimizations had different final
outcomes under the same limits. MolSysMT confirmed convergence on the
ElastNetMT route at 7.66090 kJ/mol/nm. The replay from the ProDy proposal
returned naturally after 1241 observations with an objective-gradient RMS of
26.02123 kJ/mol/nm and a projected constraint error of `4.75e-8`. MolSysMT
reported `converged=False` on that replay. Differences between the returned
structures were 0.02268 nm per component at most, 0.00308 nm nodal RMS,
and 2.51 kJ/mol in potential energy. The comparison command records both
statuses and exits with code 1 when its agreement checks fail.

Replaying the same ProDy endpoint reproduced the first stop, including
its gradient and potential energy. One additional MolSysMT call from that
projected structure, with a 600-observation cap, converged naturally in
16 more observations. Its objective-gradient RMS was 4.48583 kJ/mol/nm,
the returned potential energy was −4686.07791 kJ/mol, and the projected
distance error was `3.70e-8`. The restart reduced the potential energy by
0.00338 kJ/mol. These two independently reconstructed endpoints each reach
the stated force criterion under their recorded schedules. The common-start
control supplies the coordinate and energy agreement check.

```bash
PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --case villin --mode 0 --positive-endpoint --shared-start --max-iterations 2200
PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --case villin --mode 0 --positive-endpoint --max-iterations 2200
PYTHONPATH=/path/to/ProDy python devtools/anmd_reference.py \
  --case villin --mode 0 --reference-proposal --stage-iterations 2200 600
```

The public receiving control loads the same independently reconstructed
ProDy endpoint as the stored proposal through MolSysMT and calls
`refine_mode_path` with `initialization="proposal"`, `independent=True`,
`max_iterations=2200` and `max_restarts=1`. The first attempt used 1241
iterations and returned without confirming convergence. The restart began
with the same tolerance and the remaining 959 iterations available.
It converged in 16 iterations, for a total of 1257 on that structure.
The coordinates follow the MolSysMT continuation, and the reported final
energy and objective gradient match the standalone restart control above.
Saving and reopening the result retains both reports and their attribution.
The default `max_restarts=0` gives the original single-call schedule.

Proposals from `sample_modes` and `fit_mode_samples` also support independent
refinement. Each coefficient row defines one target and one
result in the same order. The saved reference coordinates supply the
initial geometry when no prepared system is passed. The archive schema
`elastnetmt.refined_mode_samples@1` preserves the coefficient table and
its attribution, records a null reference index and verifies the nodal
target errors against the saved molecular coordinates. Guided dynamics
and umbrella sampling take ordered traversals or adaptive paths.

The 181L regression refines three explicit mixtures of modes 0 and 2 on
the complete protein with AMBER14 and a positional spring of
5000 kJ/mol/nm². Every minimization starts from the independently
reconstructed proposal. The measured nodal errors and restraint energies
agree with direct calculations, and the archive restores the three rows
under an angstrom unit policy. A separate zero-restraint control on 181L
reopened two uniform proposals with a node-to-protein atom map and one
Gaussian proposal with the full protein supplied by the sampler. Both
designs mixed three modes.
The same restrained regression also covers a two-by-two grid of modes 0
and 2 on 181L, reproducing the independently reconstructed starts and the
restraint energies for all four structures in grid order.

Force-response proposals use the same independent schedule and Cartesian
diagnostics. Their archive embeds the directional response, source force
vectors and signed amplitudes with the refined structures. The restrained
targets are computed from the saved reference coordinates and exact nodal
displacements. The 181L regression compares both proposals from the ten-mode
window at -0.3 and +0.2 Å with a 30-iteration budget, using springs of
0 and 5000 kJ/mol/nm². It verifies identical initial structures for the
two protocols, lower nodal errors with restraints for both proposals
and the measured restraint energies against the Cartesian spring expression.
Both archives reopen with their original forces, coordinates and attribution.
The node-only replay used the complete prepared protein and an explicit atom
map. The two final target RMS errors were 0.142 and 0.135 Å with free
minimization and 0.131 and 0.125 Å with restraints. All four structures
remained above the 10 kJ/mol/nm force tolerance after the allotted iterations.

The ordered 181L comparison used the prepared 2,612-atom protein, 162 Cα nodes,
an 8 Å cutoff and a signed mixture of modes 0 and 2 at 0.2 Å nodal RMS.
ProDy 2.6.1 `extendModel(norm=False)` assigned the same displacements to
all 2,600 atoms in anchored residues. The other 12 atoms were held at
their reference positions during reconstruction and included in the
minimization. The two displaced structures reproduced the coordinates
and final energies of separate, unrestrained OpenMM minimizations from the
same exact starts with the same AMBER14 model. All three structures reached
the 20 kJ/mol/nm tolerance, with final force RMS from 9.17 to 11.19 kJ/mol/nm.

The same entry point accepts an adaptive `ConformationalPath`. Its saved
node coordinates define the Cartesian restraint centers in structure order.
For paths on a node subset, pass the complete prepared system and the map
from the adaptive path's node order to the prepared atom indices. Use the
existing LinDelInt, residue and continuation initializations for that
schedule. Bidirectional paths must have a converged join. The refined
archive embeds the adaptive path and its original
attribution. It retains the coordinate errors and mechanics diagnostics.
The fixed-basis diagnostics belong to `ModeSamples` proposals and traversals.

An adaptive tetrahedron control with equal physical and restraint springs
reproduced the analytic midpoint and energy at each saved structure. The
alanine dipeptide replay reopened the adaptive archive, mapped its heavy
atoms to a reordered prepared topology and initialized five structures with
LinDelInt. OpenMM Reference reached the force tolerance for all five, with
Cartesian target RMS errors of 0.186 to 0.192 Å. A fresh process recovered the
structures, atom maps and citations with OpenMM, LinDelInt and Ackredit
unavailable. Structure assembly explicitly requests in-place append from
MolSysMT. Atom-map composition uses `molsysmt.element.atom` when available
and also supports the earlier top-level operation.

The local analytic control used two particles in quadratic wells and an
explicitly reversed atom map. Equal 1,000 kJ/mol/nm² physical and restraint
springs gave positions halfway between the two sets of centers and equal
physical and restraint energies of 6.25 kJ/mol. Releasing the restraint
returned the particles to the well minima in the same context. The bundled
alanine dipeptide control used an explicitly permuted prepared topology
with additional hydrogens relative to the heavy-atom sampling axis. It
checked mapping, branch order, units, restraint energies, a deliberately
capped result and a saved-path round trip under a different unit policy.

The 181L benchmark reused the nine geometric targets and matched all
1,289 original protein atoms, including the 162 Cα nodes, in MolSysMT's
2,612-atom prepared protein. The unique chain, residue and atom labels
identify these bundled inputs. AMBER14 vacuum mechanics ran on OpenMM 8.6.1
CPU with one thread, a force tolerance of 10 kJ/mol/nm and a cap of 1,200
iterations per structure. Each run reached the stated tolerance at all nine
structures. Times are elapsed times for one run per row. Angstrom errors
use the prescribed Cartesian Cα targets.

| Initialization | Strength (kJ/mol/nm²) | Mean / largest Cα RMS error (Å) | Largest modal coefficient vector error (Å) | Time (s) |
| --- | ---: | ---: | ---: | ---: |
| LinDelInt | 5,000 | 0.185 / 0.197 | 0.052 | 30.93 |
| Residue translation | 5,000 | 0.182 / 0.198 | 0.048 | 29.55 |
| Previous minimized structure | 5,000 | 0.187 / 0.202 | 0.057 | 30.80 |
| LinDelInt, free minimization | 0 | 0.511 / 0.612 | 0.161 | 47.53 |
| Previous minimized structure | 20,000 | 0.105 / 0.113 | 0.018 | 30.34 |

The geometric protein had one heavy-atom pair at or below 2 Å after
excluding bonds and shared bonded neighbors. The five minimized paths had
zero such pairs. The geometric and refined paths had maximum heavy-atom
bond-length changes of 0.725 Å and 0.093 Å, respectively, with changes
measured against each matched input. The similar results at 5,000 kJ/mol/nm²
support direct continuation as the initial default for small steps.
LinDelInt and residue initialization remain selectable for comparisons
across larger steps and other models.

TopoMT source `a67834f` reopened the strongest-restraint protein path through
H5MSM and computed DFND features on structures 0, 4 and 8. The snapshots
had 5, 11 and 8 detected mouths, respectively. A mapped analysis of the
same pocket across the path needs feature correspondence across structures.
[TopoMT #154](https://git.uibcdf.org/MolI/topomt/issues/154) ·
[TopoMT #155](https://git.uibcdf.org/MolI/topomt/issues/155)

The optional execution route loads `openmm` through DepDigest only when
requested. OpenMM is available through the registered Conda and PyPI
routes. The local tests used Linux/Python 3.14 and the CPU and Reference
platforms. The provider owns preparation, model construction, coordinate IO
and general mechanics. ElastNetMT uses MolSysMT's `pin_atoms`,
`set_pinned_atom_centers` and bounded in-place minimization on the live
context. It reads coordinates, atomic forces and total energy through
MolSysMT. The dedicated restraint energy uses
`get_potential_energy(force_groups=[group])` where available. Earlier
revisions use the direct OpenMM group query. The result records this
choice in `restraint_energy_route`.

- [MolSysMT #668](https://git.uibcdf.org/MolI/molsysmt/issues/668) delivered changing restraint centers on a live context.
- [MolSysMT #669](https://git.uibcdf.org/MolI/molsysmt/issues/669) delivered bounded minimization on the existing context.
- [MolSysMT #692](https://git.uibcdf.org/MolI/molsysmt/issues/692) delivered selected group energies on a live context.
- [MolSysMT #670](https://git.uibcdf.org/MolI/molsysmt/issues/670) covers composable atom maps from protein hydrogen addition.
- [MolSysMT #671](https://git.uibcdf.org/MolI/molsysmt/issues/671) covers mapped mixed protein–ligand parameters. The bundled prepared 181L benzene has six heavy atoms. Adding it to the AMBER14 context gives an unmatched BNZ template, while the protein alone has finite energy. A physically refined complex requires a complete ligand model with explicit parameters.
- [MolSysMT #672](https://git.uibcdf.org/MolI/molsysmt/issues/672) covers selecting the chemical state used to build the OpenMM model. The current conversion uses the reference bond graph. Refinement guards against a different assigned state and records the state used for mechanics.

### Step-size and stiffness comparison on 181L

[The 181L comparison](../examples/refinement_181l.py) changes step size
and restraint strength independently. It uses the same signed mixture of
modes 0, 2 and 5 and a terminal nodal RMS of 1 Å. The six runs share the
prepared protein, AMBER14 vacuum mechanics, continuation initialization,
OpenMM 8.6.1 CPU on one thread and the tolerance and iteration cap above.
Statistics compare the same five modal targets, including both ends and
the zero target. RMS differences from the coarse path use the heavy atoms
in the common Cartesian axes at the same strength.

| Step nodal RMS (Å) | Strength (kJ/mol/nm²) | Converged / generated | Mean / max Cα RMS error (Å) | Max heavy-atom RMS from coarse (Å) | Time (s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.500 | 5,000 | 5 / 5 | 0.191 / 0.205 | 0.000 | 24.8 |
| 0.250 | 5,000 | 9 / 9 | 0.188 / 0.202 | 0.170 | 32.1 |
| 0.125 | 5,000 | 17 / 17 | 0.199 / 0.260 | 0.242 | 34.7 |
| 0.500 | 20,000 | 5 / 5 | 0.105 / 0.112 | 0.000 | 25.3 |
| 0.250 | 20,000 | 9 / 9 | 0.106 / 0.113 | 0.107 | 32.6 |
| 0.125 | 20,000 | 17 / 17 | 0.106 / 0.115 | 0.111 | 39.4 |

At the common targets, the six paths had zero nonlocal heavy pairs at or
below 2 Å, using the same exclusion rule as above. The largest heavy-bond
length change at those targets was below 0.093 Å in every path. Smaller steps
provide finer sampling along the schedule and can land in different local
structures. Raising the stiffness from 5,000 to 20,000 kJ/mol/nm² reduced
the target error at every tested step size. The 0.25 Å and 20,000 kJ/mol/nm²
setting provides nine structures for this 181L comparison. A choice for
other systems needs its own target-error and relaxation measurements.

### Parameterized 181L complex pilot

[The paired complex example](../examples/refinement_181l_complex.py) takes the
protein path archive for 0.25 Å steps and 20,000 kJ/mol/nm². MolSysMT applies
the declared benzene graph and uses RDKit for fixed-state hydrogen placement.
It retains all six observed carbons and their positions exactly. Native
assembly gives 2,624 atoms. The standalone AMBER14 construction still needs
a BNZ template after hydrogen placement.

For the local mechanics control, ParmEd source `d014a44806` supplied the
benzene residue `ZFH` from its
[`benzene_cyclohexane_10_500.prmtop` test fixture](https://github.com/ParmEd/ParmEd/blob/d014a4480635312f533af7f4dff02f3da97cbe96/test/files/benzene_cyclohexane_10_500.prmtop).
Its SHA-256 was `37f30a6772b99adaccd83cd0d6cb0c9c96df540c3aa87d9dcad1e363ee0b4fc0`.
The example matches the aromatic ring and each attached hydrogen to the
parameterized bond graph. The imported protein model reproduced the native
force-field energy within `1e-5 kJ/mol` at the starting geometry. The 12
ligand particles and 2,612 protein particles were then assembled in one
nonperiodic OpenMM System. MolSysMT builds the context from a copy of this
explicit model, with particle order declared by the caller. The example
retains the exact XML model, fixture fingerprint and Ackredit provenance.

The nine-structure restrained complex converged in the same environment
with a maximum Cα target RMS error of 0.1134 Å. The benzene carbon RMS
relative to the observed pose in the reference Cartesian axes was
0.799 Å at the minimized zero target and ranged from 0.676 to 1.094 Å
over the path. The fixture establishes local interoperability and yields
one explicitly parameterized vacuum control. A production chemistry
workflow needs an independently qualified ligand recipe and the general
MolSysMT integration. [MolSysMT #671](https://git.uibcdf.org/MolI/molsysmt/issues/671)

For a matched TopoMT handoff, define the site once as the nine observed
protein heavy atoms within 4 Å of any observed benzene carbon. Map those
indices onto both refined paths and evaluate DFND on the receptor heavy
atoms with the 1.4 Å probe. In structures 0, 4 and 8, the sole feature
intersecting this anchor set was a void with the same eight mapped anchors
in both paths. Its solvent-accessible volumes at the negative endpoint,
reference and positive endpoint were 306.0, 305.8 and 308.5 Å³ for the
protein-only refinement and 302.5, 304.8 and 308.5 Å³ for the receptor
extracted from the refined complex. This is a matched local control for
receptor geometry. General feature trajectories must also resolve
splits, merges and ambiguous correspondences. [TopoMT #154](https://git.uibcdf.org/MolI/topomt/issues/154)

### Local implementation of dynamics with moving centers

`drive_mode_path` starts from a converged endpoint of a `RefinedModePath`.
It interpolates the signed coefficients between the prescribed knots and
holds the updated centers during each block of Langevin steps. It supports
the forward and reverse schedules, independent seeds, an initial interval
at fixed centers and terminal hold and release intervals. MolSysMT
constructs the OpenMM context and assembles the saved molecular structures.
Guided paths, fixed umbrella windows and representative dynamics record
`integration_route` for positive step blocks. A zero-step initial observation
sets velocities without advancing the context. Later blocks continue from
the live state. Failure or an incomplete step count stops the operation
because retrying could duplicate steps.
The elapsed time starts after initial equilibration. The archive includes
positions, velocities, exact target coefficients, mapped atoms, realized
coefficients, Cartesian target error and separate restraint, force-field and
kinetic energies. Repeating a separately parameterized run requires the
OpenMM model whose fingerprint matches the source refinement.

For a refined adaptive path, the same integrator follows piecewise linear
Cartesian centers between the saved geometric knots. It retains the mapped
error and the force-field, restraint and kinetic energies. The archive
reconstructs the center schedule from the embedded path and validates it
against the recorded integration steps, stages, errors and restraint
energies. It also keeps the detached attribution of the source refinement.
The mixed-mode alanine dipeptide control reopened a five-knot refined path
with reordered prepared atoms. Both directions recovered all five knots
exactly, with the expected interpolation between them. The recorded lag and
harmonic energy matched the mapped coordinates, and release gave zero bias.
The Reference and CPU results reopened in a fresh process without OpenMM,
LinDelInt or Ackredit.

The alanine dipeptide control checked an update stride that does not divide
the pulling interval, both directions, a changed velocity seed and a
repeat of the same seed on Reference. It observed one position assignment
before any integration, changing velocities during release and zero
restraint energy after release. The saved path reopened with velocities
and mappings intact under a different length-unit policy.

The local adapter builds MolSysMT's named Langevin context and initializes
its seeded integrator during the initial restraint attachment. It assigns
positions and velocities before integration starts. The general provider
contract for a preconfigured integrator is tracked in
[MolSysMT #673](https://git.uibcdf.org/MolI/molsysmt/issues/673). MolSysMT
updates the live restraint centers through the operation delivered in
[MolSysMT #668](https://git.uibcdf.org/MolI/molsysmt/issues/668).

The [181L guided dynamics example](../examples/guided_dynamics_181l.py)
reuses the nine refined targets and the explicit vacuum protein–benzene
mechanical model. It runs OpenMM 8.6.1 CPU with one thread. Each path uses
300 K, 1/ps friction, a 1 fs integration step, a 0.20 ps initial interval at
fixed centers, and four equal center increments between successive knots.
A 0.12 ps hold and a 0.12 ps release follow the pull. Seeds 11 and 23
are used for each condition. The pull occupies 0.64 ps for the fast schedule
and 1.92 ps for the slow schedule. The table reports ranges across the two
seeds in each condition. A 400 s job completed nine cases before its wall
limit. The final seed at 5,000 kJ/mol/nm² completed in its own bounded
one-thread run with the same settings.

| Pull time (ps) | Direction | Strength (kJ/mol/nm²) | Mean Cα target error during pulling (Å) | Final Cα error after release (Å) |
| ---: | --- | ---: | ---: | ---: |
| 0.64 | Forward | 20,000 | 0.178–0.179 | 0.372–0.373 |
| 0.64 | Reverse | 20,000 | 0.177–0.178 | 0.399–0.403 |
| 1.92 | Forward | 20,000 | 0.160–0.161 | 0.288–0.309 |
| 1.92 | Reverse | 20,000 | 0.161–0.162 | 0.298–0.302 |
| 1.92 | Forward | 5,000 | 0.259–0.267 | 0.384–0.409 |

The ten runs stayed finite and released the restraint energy to exactly
zero. At 20,000 kJ/mol/nm² the slower schedule reduced the mean Cartesian
lag for every direction and seed tested. The two slow forward runs with
lower stiffness increased that lag. Final signed modal-vector errors at
the end of the pull spanned 0.012–0.045 Å across the ten runs. The
end-to-end result retains both the modal and the full Cartesian errors
because motion away from the selected basis contributes to the latter.
This is a short, driven comparison for the declared vacuum model. The
fixed-center equilibrium assessment is a separate milestone.

### Local implementation of fixed umbrella windows

`sample_umbrella` starts independently seeded windows from selected
converged structures of a refined path. Each window uses the same
mechanical model and temperature, with its center fixed through the
initial interval and production. The collective coordinate is the
difference of squared least-RMSDs to the two prescribed endpoint
geometries, divided by twice the least-RMSD between those endpoints.
The least-RMSDs use the same mapped ANM nodes and independent optimal
superpositions. This defines a rigid-motion-invariant length coordinate
and uses OpenMM's analytic RMSD forces. The archive records the starting
structure index and production integration steps for each window.

Adaptive paths use the same coordinate, calibrated from the saved geometric
knots. A selected subset must give distinct centers in increasing order.
The adaptive archive embeds those geometries and the source refinement
attribution. Its reader rechecks the calibration with MolSysMT's least-RMSD
calculation and verifies cross-window bias energies from the recorded
reaction coordinate. The curved peptide control used structures 0, 2 and 4
and recovered three samples per window. An independent MolSysMT calculation
reproduced the stored reaction coordinate. A folded analytic sequence
verified rejection of repeated and decreasing selected centers.

The archive carries the observed coordinate, physical energy, all
cross-window bias energies and original atom mapping. The
`reduced_potentials` matrix and production window membership supply the
numerical input for reweighting after correlation and support checks.
LandscapeMT owns the general free-energy and reweighting workflow. Its
local checkout at `b6657bd` describes MBAR and WHAM without an executable
provider. The standalone validation example uses PyMBAR directly.
[LandscapeMT #1](https://git.uibcdf.org/MolI/landscapemt/issues/1) ·
[MBAR paper](https://doi.org/10.1063/1.2978177)

The two-particle control checked the analytic value of the coordinate,
the energy at a fixed center and the rotated force vectors. The alanine
dipeptide control verified that positions are assigned once per window,
before integration, and that archive reopening preserves the matrix and
times under another unit policy. The RMSD force builder is tracked in
[MolSysMT #675](https://git.uibcdf.org/MolI/molsysmt/issues/675).

The [validation example](../examples/umbrella_validation.py) used PyMBAR
4.0.3 and 4,000 independent Gaussian samples from each of five analytic
harmonic windows at 300 K. Its reweighted 14-bin profile had a
0.0893 kJ/mol RMS error relative to the exact canonical bin probabilities.
The largest analytical bin uncertainty was 0.1284 kJ/mol and the MBAR
overlap scalar was 0.2019. The analytic control qualifies the reweighting
handoff under its stated sampling assumptions.

The initial 181L complex run used all nine refined structures, centers
from -1 to +1 Å at 0.25 Å spacing, 5,000 kJ/mol/nm², 300 K, 1/ps
friction and a 1 fs step. It used seed 1729, 200 equilibration steps and
250 production steps, saving every 10 steps. In the local OpenMM 8.6.1
CPU environment this took 111 s on one thread. All 225 structures were
saved. An offline check of three structures reproduced the OpenMM
coordinate using MolSysMT least-RMSD within `1.1e-14 nm`.

All eight adjacent pairs in the short 181L run had disjoint observed
coordinate ranges. Estimates of effective counts from the slower of the
coordinate and physical energy autocorrelations were 2.9–5.3 per window.
A focused rerun selected the pair at -0.50 and -0.25 Å and used seed
1731, 1,500 kJ/mol/nm² and 500 equilibration and 1,000 production steps,
saving every 20 steps. Those windows overlapped from -0.447 to -0.340 Å.
Both had provisional effective counts near 2.8 out of 50. The bounded
pilot produced a sample and energy handoff and exposed where convergence
and support need further work for an 181L profile. Longer independent
replicates and connected support across the full schedule are required
for that estimate.

## Applications with MolSysSuite

The [integrated research plan](integrated_research_plan.md#2-sampling-and-reconstruction)
connects the sampling controls to mutation, binding and interface studies.
Its first joint example uses MBP. The 181L records below preserve the
earlier site and pharmacophore work.

Use the [pocket tracking plan](cryptic_pocket_tracking_plan.md) for the
synthetic parent graph, fixed-probe TopoMT observations, blind evaluation
and LandscapeMT handoff. Follow its [method naming and credit criteria](cryptic_pocket_tracking_plan.md#method-names-and-scientific-credit)
when comparing sampling protocols. The [binding partner study](binding_partner_effects_plan.md)
separates changes in geometry, mechanical coupling and direct occlusion.

Qualify the common sampling and atom mapping first. Use the existing
181L example for site and pharmacophore handoffs and independent
controls for any claimed scientific gain. Component owners can
also develop on matched experimental structures or other accepted inputs.
For each analysis retain accepted-structure coverage, reproducible settings
and the method citations. Coverage tells how often a feature appears under
the supplied proposal design. Population or kinetic inference requires
sampling and evidence appropriate to that question.

Use the existing reference site selection for the first 181L export.
ElastNetMT #13 delivers mapped structures and their source provenance.
BindingMT #103 takes those structures and delivers replayable occurrences of
the same site. PharmacophoreMT #194 owns the query, aggregation and screening
benchmark. A geometric handoff can pass even when the chosen motions show no
useful opening. Record that outcome and use independent open and closed
controls when evaluating the tracker or screening method.

TopoMT #154 and BindingMT #101 can first qualify their measurements on mapped
experimental or analytic inputs. TopoMT #155 consumes the tracked series from
#154. BindingMT #102 uses a declared interface observable from #101 and the
mapped perturbation operations in ElastNetMT. PeptideMT #20 evaluates one
declared placement objective with a geometry-only comparison. Each consumer
can establish its controls before the ElastNetMT pilot is available and add
the demonstrated handoff once that input exists.

| Application | Scientific decision and owning proposals |
| --- | --- |
| Selected modes and structural handoff | Supply replayable structures for a fixed mixture or a two- or three-dimensional coefficient sweep. [ElastNetMT #12](https://git.uibcdf.org/MolI/elastnetmt/issues/12) |
| Negative pharmacophores | Generate an excluded-volume model for each prepared receptor structure. Evaluate sterics and complementary features together for a single structure before aggregating. Compare the static query and an alternative ensemble under a controlled query budget. Check early enrichment, new active chemotypes and false positives on held-out compounds. [ElastNetMT #13](https://git.uibcdf.org/MolI/elastnetmt/issues/13) · [BindingMT #103](https://git.uibcdf.org/MolI/bindingmt/issues/103) · [PharmacophoreMT #194](https://git.uibcdf.org/MolI/pharmacophoremt/issues/194) |
| Topography | Map openings, closures, cryptic pockets, mouths and channel bottlenecks across structures and evaluate co-variation with matched probe and amplitude settings. Compare a pocket's response to motion as well as its reference geometry. Use it to prioritize selectivity tests or reduce redundant screening structures. [TopoMT #154](https://git.uibcdf.org/MolI/topomt/issues/154) · [TopoMT #155](https://git.uibcdf.org/MolI/topomt/issues/155) |
| Interfaces | Track interpartner contacts and burial. Test which localized ENM perturbations favor opening or closing a declared interface. Compare mechanical rankings with geometry baselines and independent perturbation experiments. [BindingMT #101](https://git.uibcdf.org/MolI/bindingmt/issues/101) · [BindingMT #102](https://git.uibcdf.org/MolI/bindingmt/issues/102) |
| Peptide placement | Evaluate where a peptide could favor a chosen allosteric motion, occlude an interface or block an active site. Compare placement rankings with geometry-only controls and retain separate molecular or experimental evidence. [PeptideMT #20](https://git.uibcdf.org/MolI/peptidemt/issues/20) |

### 181L archive, site projection and exclusion pilot

The `site-pilot` command of `examples/ensemble_interface_181l.py` saves and
reopens a four-structure ensemble. Three signed mixtures of ANM modes 0, 2
and 5 use 0.40 Å Cα RMS. The 18 reference benzene contacts at 4 Å identify
Leu84, Val87, Ala99, Val111 and Leu118. `BindingSite.resolve_region` expands
the five source groups to 35 heavy atoms with complete coverage in each
structure. The three proposals retain 17, 17 and 18 reference contacts,
respectively. The first gains one contact, and the first two each lose one.

Each mapped occurrence generates 35 exclusion spheres of radius 1.2 Å at
its own receptor coordinates. The same prepared benzene aromatic feature
provides a positive control with a 4 Å positional tolerance. The observed
pose passes all four queries. In each structure, translating the nearest
benzene carbon onto its receptor partner retains full positive fit and
produces one steric clash. PharmacophoreMT's exclusion veto rejects all
four translated controls. The fixed radius and positive tolerance are
declared controls for this geometric pilot. The saved queries, native
regions, contact records, explicit translations and checksums permit
independent replay. The integration test also compares the contact pairs
and exclusion centers with the reopened atom coordinates. Running the pilot
under an angstrom unit policy produced the same contact counts and pose
decisions.

### Matched-budget geometric screen on 181L

The `site-screen` command reuses the four checksummed queries and the prepared
benzene from `site-pilot`. A fixed 8 × 8 × 8 translation grid defines 512
distinct poses independently of the pose decisions. The static and ensemble
arms each make 512 PharmacophoreMT evaluations. Groups of four adjacent
placements receive all four receptor structures in a rotating order in the
ensemble arm. Both arms apply an OR over the four complete pose decisions per
group. All input hashes, assigned structures and pose decisions are retained.

| Outcome | Poses (512) | Pose groups (128) |
| --- | ---: | ---: |
| Matched by both arms | 200 | 80 |
| Matched only by the ensemble | 3 | 1 |
| Matched only by the static query | 4 | 1 |
| Matched by neither | 305 | 46 |

The default 0.40 Å ANM ensemble changes which groups pass and leaves the total
at 81 in each arm. Pose 242 loses its only clash on structure 2 and makes group
60 pass. Pose 39 gains a clash on structure 1 and removes the only match from
group 9. Both poses retain full aromatic fit. In the integration test, a direct
calculation from the archived receptor and benzene coordinates checks both the
aromatic distance criterion and every exclusion clash under an angstrom unit
policy. Ackredit captures the executed matching software and assignment reference
in the report.

The experimental comparison needs fixed compound identities, receptor-independent
pose generation with the same budget per compound, and independent binding labels.
Keep crystal-pose recovery separate from compound ranking. Include experimental
closed, intermediate and open receptor structures as comparators and keep
temperature-shift and crystallographic evidence explicit for each compound.
Use separate labels for confirmed binders, experimentally supported
nonbinders and inconclusive measurements. The selected 33 candidates in
Kamenik et al. include 18 confirmed ligands and 13 deposited ligand complexes.
The selection started from a prior docking screen, so any enrichment measured
on this panel applies to that selected cohort.
[Kamenik et al. (2021)](https://doi.org/10.1073/pnas.2106195118).

### Experimental calibration of the 181L cavity

[`cavity_calibration_181l.py`](../examples/cavity_calibration_181l.py) reopens
the four-structure pilot and reads three local RCSB mmCIF deposits. MolSysMT
resolves chain A protein alternate locations to A, fits the same 151 common
Cα atoms outside the F helix and compares the nine held-out F-helix Cα atoms
(residues 107–115). The structural controls follow the published assignments
for the benzene, butylbenzene and hexylbenzene complexes.
[Merski et al. (2015)](https://doi.org/10.1073/pnas.1500806112) ·
[Zhang, Osato and Mobley (2024)](https://doi.org/10.1021/acs.jcim.4c01364).

The fixed centroid of the observed 181L benzene identifies a resident
tetrahedron in every structure at both probes. TopoMT uses the receptor heavy
atoms and van der Waals radii to identify its DFND component. The reported
volume estimates bare empty space in the component's resident support using
16,000 samples with seed 81. The combined report credits the crystal controls,
the Kabsch alignment and the executed providers through Ackredit.

| Structure | F-helix RMSD to 181L (Å) | DFND exterior links at 1.4 Å | Resident component volume at 1.4 Å (Å³) | DFND exterior links at 1.0 Å |
| --- | ---: | ---: | ---: | ---: |
| 181L reference | 0.00 | 0 | 276.2 | 0 |
| ANM structure 1 | 0.47 | 0 | 275.8 | 0 |
| ANM structure 2 | 0.39 | 0 | 278.2 | 1 |
| ANM structure 3 | 0.36 | 0 | 276.6 | 0 |
| 4W52 closed | 0.56 | 0 | 255.6 | 0 |
| 4W57 intermediate | 1.56 | 0 | 339.6 | 1 |
| 4W59 open | 2.41 | 1 | 9601.8 | 1 |

All three ANM structures are closest to 4W52 by the aligned F-helix RMSD.
At 1.4 Å the ANM structures retain a void with 32–33 resident tetrahedra.
The exterior-connected component of 4W59 includes 1,167 resident tetrahedra
at that probe. Its volume includes the larger connected region. The native
links capture a graph transition. Physical hull contacts have separate
availability. All 14 probes report `unresolved` for physical contacts because
the 512-atom default budget is smaller than the receptors (1,283–1,295 heavy
atoms). A follow-up at 1.4 Å raises only the atom budget to 1,400 for the
closed and open controls. The graph counts stay at zero and one, respectively.
Physical contact analysis remains unresolved at a critical-section ordering
margin for 4W52 and at the arrangement work limit for 4W59. A local volume
measured on matched support through splits and mergers belongs to the topology
workflow. [TopoMT #154](https://git.uibcdf.org/MolI/topomt/issues/154)

The source run used Linux Python 3.14.10 with MolSysMT `be9aadc06` and TopoMT
`a67834f`. A separate process with an angstrom/radian unit policy reproduced
all F-helix RMSDs within 10⁻¹² Å, all exterior-link counts and all reported
component volumes to 0.01 Å³. The output retains the original provider versions
and SHA-256 receipts for the mmCIF inputs and site archive. A separate
singular-value decomposition of the core fit verifies all 28 F-helix RMSDs.

The fixed mixture of modes 0, 2 and 5 at 0.40 Å gives limited geometric
breathing near the closed state. Use the mapped displacement of the F-helix
controls to score candidate modes and mixtures before increasing amplitude.
Track both local displacement and motion outside the cavity, and reserve
independent crystal structures to assess the resulting sampling protocol.

An exploratory projection uses the same 162-node, 12 Å ANM and the first
20 positive modes. After the same core alignment, subtract the structure-0
coordinates from the matched crystal Cα coordinates. Use
`model.project_displacement` on the 160 common Cα nodes and, separately,
on the nine F-helix nodes. For 4W57, modes 1, 3 and 2 have the largest absolute
F-helix cosines (0.546, 0.507, 0.397). For 4W59, modes 13, 3 and 11 lead
on the F helix (0.609, 0.553, 0.489). The largest absolute cosine across the
common Cα axis is 0.196 for 4W57 and 0.158 for 4W59. These individual overlaps
prioritize candidates for a joint fit. Calculate the combined displacement
explicitly because the vectors restricted to the F helix are generally
nonorthogonal. Compare mode mixtures on held-out structures and remeasure the
cavity using the same probe protocol.

### Fitted mixtures and held-out crystal structures

[`cavity_mixtures_181l.py`](../examples/cavity_mixtures_181l.py) reuses the
exact site archive and calibration inputs. It jointly fits the signed
coefficients to the F-helix displacement on the unit-nodal-RMS ANM basis.
Test every pair and the triple in pools (1, 2, 3) for 4W57 and (3, 11, 13)
for 4W59. Normalize the combined direction to a Cα RMS of 0.40, 0.80 or
1.20 Å. Each of the eight LinDelInt paths keeps the 181L reference. The
same 151 core Cα positions fit all structures, and the same nine F-helix
positions define each RMSD against the calibration and held-out structures.

Choose each pair and triple by training RMSD at 0.40 Å and across the sweep.
The 7LOF and 7LX7 structures are loaded after this selection. They measure
transfer to independently deposited intermediate and open geometries.
[Kamenik et al. (2021), Table 1 and Figure 4](https://doi.org/10.1073/pnas.2106195118).

| Target | Modes selected at 0.40 Å | Training F-helix RMSD (Å) | Held-out F-helix RMSD (Å) | Aligned core RMSD to 181L (Å) |
| --- | --- | ---: | ---: | ---: |
| Intermediate | 1, 3 | 1.351 | 1.238 | 0.396 |
| Intermediate | 1, 2, 3 | 1.456 | 1.298 | 0.407 |
| Open | 3, 13 | 2.207 | 2.216 | 0.405 |
| Open | 3, 11, 13 | 2.243 | 2.239 | 0.408 |

The 181L reference has held-out F-helix RMSDs of 1.386 Å against 7LOF and
2.392 Å against 7LX7. Across the sweep, the training rule selects 0.80 Å
for the intermediate pair (held-out RMSD 1.259 Å) and 1.20 Å for its triple
(1.182 Å). The open pair and triple both select 1.20 Å, with held-out RMSDs
of 1.971 and 1.998 Å. The aligned core moves by roughly 1.2 Å in those
largest proposals. Use local fit and core motion together when comparing
amplitudes. The reported structures remain geometric proposals for subsequent
refinement.

At the fixed 1.4 Å probe, all 24 proposals have zero DFND exterior links and
28–33 resident tetrahedra. Their resident-component estimates span
269.3–287.8 Å³, compared with 276.2 Å³ for the 181L reference, 340.7 Å³ for
7LOF and 445.4 Å³ for 7LX7. Both held-out structures have zero graph links at
this probe, including the crystallographically open 7LX7. The graph and the
crystallographic F-helix assignment measure distinct observables. The
physical boundary calculation reports `unresolved` at its selected-atom
budget. [Kamenik et al. (2021)](https://doi.org/10.1073/pnas.2106195118).

Reopening the eight paths verifies the four amplitudes and fixed benzene in
every archive. The (3, 13) path reproduces all atomic coordinates within
2 × 10⁻¹² nm under an angstrom/radian unit policy. At its 1.20 Å endpoint,
that repeat recovers the same resident-cell count, exterior-link count and
volume to 0.1 Å³. Ackredit captures the executed LinDelInt and DFND references,
the original ANM paper and the crystal studies.

A separate probe-size check covers all three crystallographically open
complexes from Kamenik et al. and the same intermediate holdout. At 1.4 Å,
one of the three open complexes has an exterior link. At 1.0 Å, all three
open complexes and 7LOF have one. The (3, 13) proposals at 0.40 and 1.20 Å
also each have one link at 1.0 Å and zero at 1.4 Å. The earlier 181L pilot
already includes one proposal with a 1.0 Å link. This check leaves the
primary 1.4 Å comparison and its independently selected mode mixtures intact.

When the deferred 181L study resumes, carry forward the (3, 13) proposal at
0.40 Å and use its 1.20 Å endpoint as an amplitude control. Track F-helix
geometry and connectivity at both probe sizes before and after restrained
relaxation. Include local side-chain geometry around Val111 and the shape
change around Gly107, Thr109 and Ala112 described for the open structures.
[Kamenik et al. (2021), Figure 4](https://doi.org/10.1073/pnas.2106195118).
