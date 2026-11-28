# Anisotropic Network Model

```python
from elastnetmt import AnisotropicNetworkModel

anm = AnisotropicNetworkModel("system.pdb", cutoff="12 angstroms", engine="vectorized")
trajectory = anm.trajectory_along_mode(
    mode=0, selection="all", amplitude="0.2 nm", oscillation_steps=20,
    interpolation_engine="vectorized",
)
```

`mode=0` selects the first non-rigid mode. The trajectory contains the requested
number of structures and selected atoms. Amplitude is a length specifying maximum
target atom displacement at the sine extrema; mode vectors themselves are
dimensionless. Equivalent length units produce equivalent trajectories.

The core engine accepts `vectorized`, `parallel` (Numba), `gpu` (CuPy), or
`auto`, which uses the bundled serial Rust constructor with NumPy eigh.
`rust` requests the same backend explicitly; `vectorized` uses NumPy. Explicit
engines require their dependencies. Interpolation has its own engine argument
and defaults to `vectorized`. Physical spring stiffness calibration is not
implemented; keep `stiffness=None`.

Use `interpolation_scope="chain"` or `"component"` to choose anchors from the
destination atom's MolSysMT group. Groups without anchors stay fixed in those
scopes. The default `"global"` uses all anchors. A selection consisting of
modeled atoms uses their mode vectors directly.

Use `traverse_modes` for a signed path along one mode or a chosen mixture
of two or three modes. Use `sample_modes` for prescribed coefficients,
seeded uniform bounds or eigenvalue-weighted Gaussian proposals with a
requested mean nodal RMS. These functions return mapped MolSysMT structures and their
nodal RMS displacements. See [selected-mode sampling](../analysis_workflows.md#traverse-or-sample-selected-modes).
The same functions support [finite RTB and harmonic VSA sampling](../analysis_workflows.md#sample-rigid-blocks-and-relaxed-subsystems).
To minimize an ordered path toward its nodal targets, use
[restrained refinement](../analysis_workflows.md#refine-a-selected-mode-path-with-positional-restraints).
Use [moving restraint centers](../analysis_workflows.md#drive-a-mode-path-with-moving-restraint-centers)
to integrate a timed guided path from a minimized endpoint.
Use [fixed umbrella windows](../analysis_workflows.md#sample-fixed-umbrella-windows)
to collect and export cross-window energies for equilibrium analysis.

Select at least three distinct nodes with finite coordinates. Vibrational
modes require a network with exactly six rigid zero modes; connectivity alone
does not guarantee sufficient geometric constraints. Collinear and other
underconstrained networks raise `DegenerateNetworkError` before caching a
result. Revise the selection or cutoff. A noncollinear three-node triangle is
supported. Invalid backend spectra raise `InvalidSpectrumError`.

For several independent models of the same structure, convert the file once
and reuse the public MolSys input. This avoids repeated file parsing; each
model still selects and validates its nodes and constructs its own contacts.

```python
import molsysmt as msm

system = msm.convert("system.pdb", to_form="molsysmt.MolSys", structure_indices=0)
models = [AnisotropicNetworkModel(system, cutoff=f"{cutoff} angstroms")
          for cutoff in (10, 12, 14)]
```

To change one model's cutoff, use `anm.calculate_contacts(cutoff="14 angstroms")`.
This reuses the converted system and invalidates cached spectra. A subsequent
query solves the new network and checks its rigid-mode contract. Provider
initialization remains a first-use cost in a new process.

```{eval-rst}
.. toctree::
   :maxdepth: 2

   Test_ANM.ipynb
```
