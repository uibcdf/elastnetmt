# Architecture

This document describes the structural and data-flow design of **ElastNetMT**.

## Class Hierarchy

To ensure consistency and reduce code duplication, the library follows a hierarchical model:

1.  **`ElasticNetworkModel` (Base Class):**
    -   Handles general inputs via `molsysmt`.
    -   Calculates the **Contact Map** (adjacency matrix).
    -   Manages common selection logic (e.g., `atom_name=="CA"`).
    
2.  **`GaussianNetworkModel` (GNM):**
    -   Specializes in **isotropic** fluctuations.
    -   Builds the **Kirchhoff Matrix**.
    -   Focuses on B-factor prediction and cross-correlations.

3.  **`AnisotropicNetworkModel` (ANM):**
    -   Specializes in **directional** motions.
    -   Builds the **Hessian Matrix**.
    -   Calculates normal mode vectors for trajectory generation.

## Data Flow

```mermaid
graph LR
    A[molsysmt object] --> B[ElasticNetworkModel]
    B --> C[Contact Map]
    C --> D[GNM / ANM]
    D --> E[Spectral Analysis]
    E --> F[B-factors / Correlation]
    E --> G[Normal Modes / Trajectories]
```

## Lazy Evaluation Pattern

Construction selects a structure and prepares active contact pairs and weights
through MolSysMT. The dense Boolean adjacency is materialized when requested.
Dense spectral queries reuse the solved operator and basis until a change of
selection, cutoff, or spring rebuilds the model. A low-mode window retains
its own positive modes. A relaxed window stores original physical contacts
in retained-node order and gets its eigenvectors from the Schur operator.

## Private Modules Strategy

Following the MolSysSuite standard, internal logic is moved to `_private/`:
- `_private/contacts.py`: Vectorized contact calculations.
- `_private/variables.py`: Shared utilities.
- `_private/smonitor/`: Diagnostic signals and exceptions.
