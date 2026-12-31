# ElastNetMT in MolSysViewer Studio

This is the implementation plan following the November 2026 visual review. The
workspace should let a user build an elastic network from the visible molecular
system, inspect its spectrum, study a perturbation or generate structures,
and reopen the resulting analysis with its molecular mapping and provenance.

## Implementation status

The add-on uses `molsysviewer.View` directly. See the [demo](elastnetmt_addon_demo.md)
and [tested provider pairs](validation/README.md#view-integration-on-25-december-2026)
before updating the viewer or MolSysMT.

Studio now opens at **Model**. The workspace has **Model**, **Modes**,
**Response**, **Sampling**, **Results**, **Compare** and **Figures** panels.
ElastNetMT keeps calculated runs under `view.addons.elastnetmt.results`
with their source bindings. MolSysViewer owns rendering, independent result
views, the Studio card title and image capture. The add-on delivers portable
HTML and native scientific archives through separate actions.

The subpanels share Studio-style cards, compact controls and disclosure
sections. Mode controls and result actions open under the selected row.
Studio uses the workspace tabs as the add-on's main navigation.
Response has independent source and receiver navigation. Its native plot
focuses the selected receiver in the canvas and in the receiver table.
Sampling reveals the inputs required by the chosen task, and Compare
lets the user select the reference and member explicitly.

Models include GNM and ANM, spring laws, VSA, RTB, generalized and tensorial
ANM, and implicit membranes. A VSA request can select environment atoms from
the same molecular system and then retain a specified subsystem. Merging a
separate environment uses the native Python workflow with its own atom axis.
Studio responses use the calculated window, and signed sampling can reuse
that exact basis. Sampling distinguishes Cartesian structures from GNM
scalar fields and saves the respective native results.

In Results, **Inspect representatives** pages through the generation and
parent of each sampled structure. A reopened dynamics ensemble also exposes
the minimization outcomes and endpoint potential energies. The summary
excludes the initial structure and counts stops at the iteration limit
independently of convergence. **Convergence by generation** groups the
same records by the archived generation axis. A measured failure before
the cap is an early return. Legacy force-only archives show missing stop
counts as **Not recorded**. This table and the representative table page
independently of the molecular view available through **Show result**.

Fixed-geometry mode previews, traversals and coefficient draws in Sampling
share one interpolation cache per view. The cache is cleared on molecular
input changes and validates ordered geometry before reusing each map. The
panel and saved results identify the executed interpolation engine.
Installations of LinDelInt that lack PreparedMap use vectorized interpolation.
Sampling also offers radial reconstruction with SciPy and a choice of
interpolation scope. Its archives identify the executed method and version.
[Radial controls](anm_sampling_plan.md#optional-radial-reconstruction)

Sampling downloads preserve the molecular input binding in the native
archive. Results reports when the source structure and chemical-state
association match the current view. A detached archive can still open
its embedded structures in an independent view, with their shared declared
chemical state when present. Native archives without a Studio binding are
marked as unbound. Results shows the saved modes, structure count,
reconstruction, geometric coverage and attribution.

Compare accepts attached TopoMT pockets and named molecular selections.
A BindingMT interface or binding site can be supplied as a saved Studio
selection and reused by name. The native `molecular_system` and atom map on
a saved ensemble form the handoff to TopoMT, BindingMT and PharmacophoreMT.
Mode overlaps and paired PRS robustness enter Results as independent NPZ
archives. Both retain the atom correspondence, model metadata, modal windows
and original attribution. Studio includes the two model recipes with a mode
comparison. Results shows signed overlaps without a loaded model and colors
paired PRS changes after checking the original atom labels and geometry.
The advanced OpenMM controls call the native ElastNetMT and MolSysMT
workflows. Each prepared system still needs a qualified topology and
case-specific convergence and sampling diagnostics.

Results exposes a force RMS tolerance and a per-structure iteration budget
for restrained minimization. It reports force-field and restraint energies,
target RMS error, force RMS and convergence in their recorded units. On the
prepared 181L protein the Studio regression ran two structures along modes
0 and 2 at 0.2 Å terminal nodal RMS. Both converged at the declared
60 kJ/mol/nm tolerance within 40 iterations using AMBER14. The reopened
refinement retained its atom map, input binding, coordinates and attribution.
It drove a two-step guided segment and two fixed windows with two
equilibration and two production steps each. This is an integration control
for the panels and the native results.

The regression selector `tests/integration/test_addon_studio.py` checks the
Python host's 181L model, response archive, signed basis, independent view,
site mapping and stale worker completion. The add-on integration suite
checks the HTML bytes delivered by Figures.

A local Linux/Python 3.14 JupyterLab session with Chromium and bundled 181L
verified the **ElastNetMT** registration card, spectrum calculation,
Cartesian mode drawing, one PRS source, the saved PRS archive reopened from
the browser, and an HTML download. The signed two-mode path opened both
below the notebook and in an independent Chromium window. The observed
request to visible spectrum was 5.295 seconds in the full notebook run
and 5.960 seconds in the focused window run. These software-rendered
observations include browser and notebook transport. The panel separately
reports calculation time.

## December 2026 local Compare and Figures check

The 181L Studio check used two Cα ANMs with 12 Å and 11 Å cutoffs and
12 and 8 solved modes, respectively. **Compare** matched five modes across
all 162 nodes. For PRS with Ala99 as the source, it showed the two modal
windows, paged through all 162 receivers, and checked both response measures.
A PRS result sourced at Met102 was rejected with an explanation of the
incompatible atom axes. The Python regression checks a different source with
coincident numeric indices and accepts native PRS metadata by checking its
ordered geometry and atom labels.

**Figures** downloaded the contact preset from a scene containing contacts,
arrows and residue colors. The self-contained HTML opened in Chrome and
showed the contact links and the protein cartoon. The preset disables
excluded add-on regions in the copied scene, preserving the underlying
atoms. The regression checks the source view and the serialized replay.
All 26 tests in the Studio and add-on integration files passed.

The local check used Linux and Python 3.14.10 with the ElastNetMT worktree
based on `435161f` and the MolSysViewer worktree based on `d3e7e144`. Both
working trees contain the local add-on changes under review. The native
ElastNetMT extension has SHA-256
`64fd8de8420baf39822e9ff9e114b4ab3c72f0ffa12d88697c5b6cca038d84d7` at the
time of the browser and integration checks. The editable installation still
reported `0.1.0` during those checks.

On 2026-12-01, the approved Ixtlilton turn ran
`python -m pip install --no-deps --editable .` in `MolI_dev@3.14` and installed
`0.2.0`. A fresh Python 3.14.10 process outside the checkout confirmed the
editable metadata and loaded both the Python module and the native extension
from the development source tree. A new 181L Studio model recipe recorded
`producer_version=0.2.0` and 162 Cα nodes. `pip check` passed. The rebuilt
native extension has SHA-256
`4fe5ba7719da0d0e22586df6ccbaccb1c0fe969572c573cb1be5be09239e6d51`.
The unit exited successfully after 2 min 6 s and reached a peak of 1.2 GiB
without swap. [Ixtlilton turn record](https://git.uibcdf.org/MolI/MolI-Infraestructura/issues/1)

With that extension, the two Studio and add-on integration modules passed
all 26 tests in 71.48 s in `MolI_dev@3.14`, with one worker and one thread
per numerical backend. Inside the agent sandbox the worker completed, but
the stale-result test did not receive its owner-loop callback within five
seconds. The focused regression and the complete two-module run passed
outside the sandbox with the original timeout.

The matching MolSysViewer presentation tests passed all nine cases. The
provider fixes for arrow geometry and pending Swing presentation closure
are in Forgejo main at
[`3d817eae`](https://git.uibcdf.org/MolI/molsysviewer/commit/3d817eae0ef1da7cba31e593c9805c97de0793b8).
The paired local integration run used MolSysViewer `acf2edd2`, which
merges that fix into the local development history. This checkpoint records
local integration evidence. The interactive review and complete weekly suite
retain their own validation scope.

With radial sampling and portable comparisons in place, the final selection
passed all 29 Studio, add-on and comparison tests in 75.87 s in the same
environment. The 181L Studio test reopened a five-by-five signed overlap
table in an empty View and drew a saved mean-square PRS comparison on the
matching structure with the original atom map. An independent Python
process reopened both comparison archives outside the checkout and retained
the input and result Ackredit records without tracking a new calculation.
Strict Sphinx HTML generation passed with notebook execution disabled.

## November 2026 review baseline

| Area | Studio at the visual review | Available in ElastNetMT |
| --- | --- | --- |
| Model | GNM or ANM, a cutoff field, and a node count after construction. The panel uses the default Cα selection and the first structure. | Custom selections and reference structures, spring laws, periodicity, certified sparse low modes for supported operators, VSA reduction, RTB, generalized and tensorial ANM, and explicit or implicit environments. |
| Modes | An index selector and an action to display one ANM eigenvector as arrows. Contact links and anisotropy ellipsoids are available through context actions. | Eigenvalues, scalar fluctuations, anisotropy, correlations, partial spectra, mode comparisons and Cartesian or scalar mode sampling. |
| Response | No Studio workflow. Python adapters already color mapped PRS receivers, show robustness scores and highlight a ranked scan target. | Residue and pocket scans, perturbation response scanning (PRS), force responses and comparisons across mechanical contexts. |
| Structures | No panel generates or plays back an ensemble. | Single modes and mixtures, fitted modes, force-driven structures, adaptive and generational sampling, and optional atomistic refinement and dynamics. |
| Export | The Figures action builds a recipe and reports success. It discards the recipe and creates no file. | MolSysViewer can export the scene and save its state. ElastNetMT can persist supported scientific results with atom and structure maps. |

The original add-on established discovery, cache reuse, scene primitives and
recipes. At the visual review **Compute** only built the network. The Modes
panel could request a full ANM spectrum while assembling its display state.
Its vector action used ANM for all models. The runtime held one configuration
and its overlays, so a result had no durable identity in Studio after a
parameter or source change.
[Model panel](../molsysviewer_elastnetmt/panels/model.py) ·
[Modes panel](../molsysviewer_elastnetmt/panels/modes.py) ·
[Figures panel](../molsysviewer_elastnetmt/panels/figures.py) ·
[Response adapters](../molsysviewer_elastnetmt/adapters/response.py) ·
[Scientific workflows](../docs/contents/user/models/analysis_workflows.md)

A local Python-host check on bundled 181L drew a GNM network with 162 nodes and
2,171 links at a 12 Å cutoff, 162 ANM mode vectors and 162 anisotropy ellipsoids
using 20 modes. Native HTML export wrote a file and a scene-state round trip
restored the three layers. The Figures callback reported `done` without writing
a file. These checks cover backend integration and scene replay. Live panel
actions and scientific-result recovery need their own end-to-end evidence.

## Proposed Studio workflow

- **Model** opens with the current molecular system and a visible reference
  structure, node selection and node count. Offer Cα and the current Studio
  selection as quick choices. Preview membership and show the effective
  cutoff with units, periodicity and connectivity. Put spring laws, constraints,
  block definitions and reductions under model-specific advanced controls.
- **Modes** shows a spectrum and a selectable mode table. List the solved range,
  eigenvalues and available diagnostics. Selecting a row updates the scene.
  Offer scalar colors and fluctuation profiles for GNM. For Cartesian modes,
  show signed displacements at a chosen nodal RMS amplitude and ellipsoids
  with the contributing mode range visible.
- **Response** uses a scene selection or a saved group as the perturbation
  source. Show the selected sources, receiver map, normalization and scale.
  Synchronize residue selection across plots, rows and the 3D scene.
- **Sampling** lets the user choose one to three solved Cartesian modes and
  change their signed coefficients before generating structures. Offer a
  low-cost preview, then a path or an ensemble with an explicit sample budget,
  amplitude, seed where applicable and reconstruction method. Open the result
  in an independent View and use the host's structure controls for playback.
- **Results** lists model calculations, analyses and ensembles for comparison,
  reopening and export. Each result shows its source, method, parameters,
  diagnostics and citations. Offer figure export and scientific save as
  distinct actions with distinct receipt and recovery behavior.

Use Studio's panel navigation, theme, shortcuts and selection conventions.
Each panel should offer one primary action for the task at hand. Keep
advanced options collapsed, support keyboard activation, and show empty,
running, completed, unavailable and failed states at the relevant control.
Make colors interpretable with legends and units, including a shared range
when comparing results. Keep existing add-on and workspace IDs, public
Python callbacks and existing recipe fields compatible.

## Implementation sequence

### 1. Make the existing workflow dependable

- Set the workspace title to **ElastNetMT** and keep `elastnetmt` as its
  registration ID. The registered-add-ons card in the reviewed MolSysViewer
  source falls back to the raw ID when given full registration records.
  Ask MolSysViewer to use the registered primary workspace title on the card.
  The registration already includes workspace titles for disabled add-ons.
  Check the label when enabling, disabling and reopening Studio.
  [MolSysViewer controller](https://github.com/uibcdf/molsysviewer/blob/aae90dd3e7440e6c4ae47970b8c139ea1a1db74f/molsysviewer/js/src/managers/viewer-controller.ts#L4082)
- Give each view an add-on runtime through `AddonSpec.state_factory`.
  Bind cached models and computed results to the reference structure, the
  resolved node map, geometry and effective settings. Read molecular input
  through `view.molsys` and existing public MolSysMT operations. Replace the
  Modes panel's direct cache read with inspection of the already computed
  spectrum, and use the same validated path for every model action.
- Use MolSysViewer's molecular-change and derived-shape facilities to retire
  invalid layers and mark old results as detached. Keep a result inspectable
  after source edits and validate its atom map and geometry before rebinding.
  A failed computation preserves previous valid results.
- Replace the Figures success stub with a real host export or use Studio's
  native export action where it already does the job. Report success after
  delivery. Verify the selected overlay preset in the output. Save and reopen
  the model recipe with its source identity and effective settings. Add
  native scientific outputs as each analysis becomes available.

**Acceptance.** In a live 181L Studio session the user can identify ElastNetMT,
build an ANM, display a result, write and open a nonempty PNG or HTML file,
and recover the model recipe. Switching the molecular
system retires incompatible overlays. Opening a panel never starts a solve.

### 2. Connect models, spectra and perturbation response

- Build the first complete scientific path with GNM and ANM. Expose a
  deliberate calculation of a requested spectrum, retain the chosen solver,
  solved range, nullity and available residual diagnostics, and reuse the
  result as modes are selected. Prefer a qualified partial-spectrum route
  when the operator and request support it. Display partial-spectrum
  quantities as such. Explain an unresolved eigenvalue cluster or a
  disconnected network when it affects the result.
- Expose PRS for user-selected sources and receivers. Reuse the current
  response adapter and native portable result. Start with a residue profile
  and a selected-source map. Add rectangular or full response matrices as
  an explicit request with a size estimate. Use existing host plots for
  their supported interactions. Keep scientific metrics, node keys and
  plotting data in ElastNetMT. Add stable source and receiver keys before
  coupling picks, table rows, colors and matrices.
- Extend validated model controls in small increments. Start with supported
  spring laws, then VSA and RTB, then environments, generalized or tensorial
  models. Make the capabilities of the selected model visible. For a reduced
  or block model, show which atoms define retained nodes, environment or blocks.

**Acceptance.** With 181L the user can preview the selected nodes, request a
small spectrum, inspect one mode and select a residue to produce a receiver
profile and mapped colors. Reopen the saved PRS result without recomputation.
Compare its values, units, mapping and citations with the public Python API.

### 3. Generate and explore structures

- Use `ModeSamples` for signed mode mixtures and `ForceResponseSamples` for
  directional force response. Show the requested nodal amplitude, model,
  selected modes or forces, achieved displacement and structure count.
  Make the control for a display scale independent of the scientific
  sampling amplitude. Add fitting to a mapped target as a subsequent task.
- Reuse MolSysMT for molecular copies, assembly and structure access, and
  MolSysViewer for independent result Views and playback. Keep scalar GNM
  sampling as a field visualization with its own units. Add finite RTB,
  relaxed VSA and adaptive or generational ensembles when their individual
  mapping and playback tests pass. Describe geometric structures,
  minimized structures and dynamical samples by the operation used.

**Acceptance.** A two-mode signed mixture produces the same nodal targets as
the Python API. The independent View plays the saved structure order, keeps
the source View available, and can reopen the ensemble and its parameters in
a fresh session.

### 4. Compare results and integrate other MolSysSuite tools

- Add comparable model variants, subnetwork contexts and PRS robustness
  with a common atom map, mode range when applicable and display scale.
  Add ranked pocket and residue scans using existing numerical results and
  render adapters. Keep the perturbation, metric and normalization visible.
- Accept pocket membership from TopoMT and interfaces from BindingMT.
  Provide mapped ensembles to TopoMT, BindingMT and PharmacophoreMT through
  supported result and molecular-system APIs. Let each toolkit calculate
  its domain descriptors. Use 181L to test interfaces and usability.
- Add restrained minimization, guided dynamics and umbrella workflows as
  optional advanced operations once their provider routes are ready. Show
  the prepared topology, restraint parameters, energy definition,
  convergence and sampling diagnostics. Follow the scientific and provider
  dependencies in the [sampling plan](anm_sampling_plan.md).

**Acceptance.** The same mapped result can be inspected with consistent
units and source identities by the notebook and Studio. A representative
ensemble can reach a downstream toolkit through public APIs.

## Execution, provenance and evaluation

Reuse ElastNetMT's numerical APIs and Rust kernels. Keep long jobs off the
owner loop on detached input, with bounded concurrency and memory. Publish
completions through the supported host service and confirm that the initiating
view, model and molecular input are still current. Retire obsolete jobs and
discard late UI updates. Expose cancellation when the operation supports it.
Use lightweight summaries in widgets and compute once per validated scientific
request. Keep result ownership in the add-on and use MolSysViewer for
presentations and rendering. Route missing general operations to their
owning component with a concrete reproduction.
[MolSysViewer add-on services](https://github.com/uibcdf/molsysviewer/blob/aae90dd3e7440e6c4ae47970b8c139ea1a1db74f/docs/content/developer/addons.md#delivering-worker-completions)

Persist the scientific input identity, resolved atom and structure
correspondence, method, effective parameters, relevant units, backend and
producer versions, numerical diagnostics and detached attribution. Reuse
native NPZ results and MolSysMT H5MSM for structures where supported. A
figure records a visual snapshot and can link to its portable scientific
result. Use Ackredit for the methods actually executed, PyUnitWizard for
units, ArgDigest at public input boundaries, DepDigest for optional providers
and SMonitor for diagnostics. A fresh reader should recover the original
method metadata and any recorded bibliography.

Run the evaluation on the local Linux/Python 3.14 development environment.
Use an analytic network for numerical and mapping edge cases and bundled
181L for a realistic Studio session. Exercise a live notebook and Studio
popup with the actual add-on. Check discovery, keyboard navigation, selection,
visible layers, exports, recovery after failure, and a source change during an
outstanding job. Measure time to initial feedback, cold and warm computation,
and rendering separately on the same settings. Record how many steps the
user needs for each workflow. Include the advanced sampling controls in the
next visual review.

The local checkpoint above records the evidence for Studio and prepared-map
reuse. The visual retest remains scheduled separately. Track bounded context
integration and optional radial interpolation in their existing issues.
[ElastNetMT #12](https://git.uibcdf.org/MolI/elastnetmt/issues/12) ·
[MolSysMT #685](https://git.uibcdf.org/MolI/molsysmt/issues/685) ·
[ElastNetMT #14](https://git.uibcdf.org/MolI/elastnetmt/issues/14)
