//! Partial spectra of relaxed central-spring networks on their retained axis.

use super::{
    invalid, solve_factored, spectrum_output, workspace, IterationWork, Request, ScaledOperator,
    SparseInertia, SERIAL,
};
use crate::analysis::spring_snapshot;
use dyn_stack::{MemBuffer, MemStack, StackReq};
use faer::sparse::linalg::cholesky::{
    factorize_symbolic_cholesky, LltRef, SymbolicCholesky, SymmetricOrdering,
};
use faer::sparse::{SparseColMat, Triplet};
use faer::{Conj, Mat, Side};
use numpy::{PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyMemoryError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

pub(super) struct SchurReduction {
    retained_columns: Vec<usize>,
    couplings: Vec<(usize, usize, f64)>,
    environment: Environment,
}

enum Environment {
    Cholesky {
        symbolic: Box<SymbolicCholesky<usize>>,
        factor: Vec<f64>,
    },
    PositiveEigenspace {
        rank: usize,
        nullity: usize,
    },
}

impl SchurReduction {
    fn from_environment(
        operator: &ScaledOperator,
        retained: usize,
        environment: Environment,
    ) -> Self {
        let lower = operator.lower.as_ref();
        let mut retained_columns = Vec::with_capacity(retained);
        let mut couplings = Vec::new();
        for j in 0..retained {
            let mut length = 0;
            for (i, &value) in lower.row_idx_of_col(j).zip(lower.val_of_col(j)) {
                if i < retained {
                    length += 1;
                } else {
                    couplings.push((j, i - retained, value));
                }
            }
            retained_columns.push(length);
        }
        Self {
            retained_columns,
            couplings,
            environment,
        }
    }

    fn prepare(operator: ScaledOperator, retained: usize) -> PyResult<(ScaledOperator, Self)> {
        let lower = operator.lower.as_ref();
        let n = lower.nrows();
        let size = n - retained;
        let mut entries = Vec::new();
        for j in retained..n {
            let indices = lower.row_idx_of_col(j);
            let values = lower.val_of_col(j);
            entries.extend(
                indices
                    .zip(values)
                    .map(|(i, &value)| Triplet::new(i - retained, j - retained, value)),
            );
        }
        let lower = SparseColMat::try_new_from_triplets(size, size, &entries)
            .map_err(|_| invalid("sparse environment assembly failed"))?;
        let ground = ScaledOperator {
            diagonal: lower.symbolic().col_ptr()[..size].to_vec(),
            lower,
            scale: operator.scale,
        };
        let environment = factorize_symbolic_cholesky(
            ground.lower.symbolic(),
            Side::Lower,
            SymmetricOrdering::Amd,
            Default::default(),
        )
        .map_err(|_| invalid("sparse environment ordering failed"))?;
        let zero = 32.0 * f64::EPSILON * n as f64;
        if SparseInertia::new(&ground, &environment, size)?.count(zero) != Some(0) {
            let (operator, environment) = positive_environment(operator, &ground, retained)?;
            let reduction = Self::from_environment(&operator, retained, environment);
            return Ok((operator, reduction));
        }
        let mut factor = vec![0.0; environment.len_val()];
        let mut scratch = workspace(
            environment.factorize_numeric_llt_scratch::<f64>(SERIAL, Default::default()),
        )?;
        environment
            .factorize_numeric_llt(
                &mut factor,
                ground.lower.as_ref(),
                Side::Lower,
                Default::default(),
                SERIAL,
                MemStack::new(&mut scratch),
                Default::default(),
            )
            .map_err(|_| invalid("sparse environment factorization failed"))?;
        let environment = Environment::Cholesky {
            symbolic: Box::new(environment),
            factor,
        };
        let reduction = Self::from_environment(&operator, retained, environment);
        Ok((operator, reduction))
    }

    pub(super) fn retained(&self) -> usize {
        self.retained_columns.len()
    }

    pub(super) fn uses_positive_eigenspace(&self) -> bool {
        matches!(self.environment, Environment::PositiveEigenspace { .. })
    }

    pub(super) fn workspace(&self, width: usize) -> PyResult<MemBuffer> {
        workspace(match &self.environment {
            Environment::Cholesky { symbolic, .. } => {
                symbolic.solve_in_place_scratch::<f64>(width, SERIAL)
            }
            Environment::PositiveEigenspace { .. } => StackReq::EMPTY,
        })
    }

    pub(super) fn multiply(
        &self,
        operator: &ScaledOperator,
        basis: &Mat<f64>,
        scratch: &mut MemBuffer,
    ) -> Mat<f64> {
        let mut result = operator.multiply_leading(basis, Some(&self.retained_columns));
        if self.couplings.is_empty() {
            return result;
        }
        let size = match &self.environment {
            Environment::Cholesky { symbolic, .. } => symbolic.nrows(),
            Environment::PositiveEigenspace { rank, .. } => *rank,
        };
        let mut rhs = Mat::zeros(size, basis.ncols());
        for col in 0..basis.ncols() {
            for &(r, e, value) in &self.couplings {
                rhs[(e, col)] += value * basis[(r, col)];
            }
        }
        if let Environment::Cholesky { symbolic, factor } = &self.environment {
            LltRef::new(symbolic, factor).solve_in_place_with_conj(
                Conj::No,
                rhs.as_mut(),
                SERIAL,
                MemStack::new(scratch),
            );
        }
        for col in 0..basis.ncols() {
            for &(r, e, value) in &self.couplings {
                result[(r, col)] -= value * rhs[(e, col)];
            }
        }
        result
    }
}

fn positive_environment(
    operator: ScaledOperator,
    ground: &ScaledOperator,
    retained: usize,
) -> PyResult<(ScaledOperator, Environment)> {
    let size = ground.lower.nrows();
    let mut matrix = Mat::<f64>::new();
    matrix
        .try_reserve(size, size)
        .map_err(|_| PyMemoryError::new_err("environment eigensolver matrix allocation failed"))?;
    matrix.resize_with(size, size, |_, _| 0.0);
    let lower = ground.lower.as_ref();
    for j in 0..size {
        for (i, &value) in lower.row_idx_of_col(j).zip(lower.val_of_col(j)) {
            matrix[(i, j)] = value;
        }
    }
    let eig = matrix
        .as_ref()
        .self_adjoint_eigen(Side::Lower)
        .map_err(|_| invalid("sparse Schur environment eigensolver did not converge"))?;
    let values = eig.S().column_vector();
    let vectors = eig.U();
    let max_entry = operator
        .lower
        .val()
        .iter()
        .map(|v| v.abs())
        .fold(0.0, f64::max);
    // Use the same cutoff and coupling test as dense static relaxation.
    let tolerance = 32.0 * f64::EPSILON * operator.lower.nrows() as f64 * max_entry;
    let mut nullity = 0;
    for i in 0..size {
        let value = values[i];
        if !value.is_finite() || value < -tolerance {
            return Err(invalid("environment block is not positive semidefinite"));
        }
        nullity += usize::from(value <= tolerance);
    }
    let rank = size - nullity;
    let inverse_sqrt: Vec<_> = (nullity..size).map(|i| values[i].sqrt().recip()).collect();
    let lower = operator.lower.as_ref();
    let mut entries = Vec::new();
    let allocate = |_| PyMemoryError::new_err("projected sparse environment allocation failed");
    entries
        .try_reserve_exact(operator.lower.val().len())
        .map_err(allocate)?;
    let mut links = Vec::new();
    for j in 0..retained {
        links.clear();
        entries
            .try_reserve(lower.val_of_col(j).len())
            .map_err(allocate)?;
        for (i, &value) in lower.row_idx_of_col(j).zip(lower.val_of_col(j)) {
            if i < retained {
                entries.push(Triplet::new(i, j, value));
            } else {
                links.push((i - retained, value));
            }
        }
        if links.is_empty() {
            continue;
        }
        entries.try_reserve(rank).map_err(allocate)?;
        for k in 0..size {
            let projection = links
                .iter()
                .map(|&(i, value)| value * vectors[(i, k)])
                .sum::<f64>();
            if !projection.is_finite() || (k < nullity && projection.abs() > tolerance) {
                return Err(invalid(
                    "retained nodes couple to an unresolved environment null mode",
                ));
            }
            if k >= nullity {
                let positive = k - nullity;
                let coupling = projection * inverse_sqrt[positive];
                if !coupling.is_finite() {
                    return Err(invalid(
                        "projected sparse environment coupling exceeds the numerical range",
                    ));
                }
                if coupling != 0.0 {
                    entries.push(Triplet::new(retained + positive, j, coupling));
                }
            }
        }
    }
    let dim = retained + rank;
    entries.try_reserve(rank).map_err(allocate)?;
    // Whitening on the positive subspace gives an identity environment block.
    entries.extend((retained..dim).map(|i| Triplet::new(i, i, 1.0)));
    let lower = SparseColMat::try_new_from_triplets(dim, dim, &entries)
        .map_err(|_| invalid("projected sparse environment assembly failed"))?;
    let projected = ScaledOperator {
        diagonal: lower.symbolic().col_ptr()[..dim].to_vec(),
        lower,
        scale: operator.scale,
    };
    Ok((projected, Environment::PositiveEigenspace { rank, nullity }))
}

#[pyfunction(signature = (node_count, edges, weights, retained, modes, tolerance, max_iterations, vectors=None, periodic=false))]
#[allow(clippy::too_many_arguments)]
fn sparse_schur_modes<'py>(
    py: Python<'py>,
    node_count: usize,
    edges: PyReadonlyArray2<'_, i64>,
    weights: PyReadonlyArray1<'_, f64>,
    retained: PyReadonlyArray1<'_, i64>,
    modes: usize,
    tolerance: f64,
    max_iterations: usize,
    vectors: Option<PyReadonlyArray2<'_, f64>>,
    periodic: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let components = if vectors.is_some() { 3 } else { 1 };
    let expected_nullity = match (components, periodic) {
        (1, _) => 1,
        (_, true) => 3,
        (_, false) => 6,
    };
    let dim = node_count
        .checked_mul(components)
        .ok_or_else(|| invalid("sparse Schur operator size overflow"))?;
    let retained = retained.as_array();
    let size = retained.len();
    let retained_dim = size.saturating_mul(components);
    if size >= node_count
        || modes == 0
        || modes >= retained_dim.saturating_sub(expected_nullity)
        || !(0.0 < tolerance && tolerance < 1.0)
        || max_iterations == 0
    {
        return Err(invalid("invalid sparse Schur spectrum request"));
    }
    let mut order = vec![usize::MAX; node_count];
    for (position, &index) in retained.iter().enumerate() {
        let entry = usize::try_from(index).ok().and_then(|i| order.get_mut(i));
        match entry {
            Some(entry) if *entry == usize::MAX => *entry = position,
            _ => return Err(invalid("retained nodes must be distinct and in bounds")),
        }
    }
    let mut next = size;
    for entry in &mut order {
        if *entry == usize::MAX {
            *entry = next;
            next += 1;
        }
    }
    let mut springs = spring_snapshot(node_count, edges, vectors, weights, components)?;
    let (result, environment_solver, environment_nullity) = py.detach(move || {
        for spring in &mut springs {
            let i = order[spring.source];
            let j = order[spring.target];
            spring.source = i.min(j);
            spring.target = i.max(j);
        }
        let operator = ScaledOperator::new(dim, components, &springs)?;
        let (operator, reduction) = SchurReduction::prepare(operator, retained_dim)?;
        let symbolic = factorize_symbolic_cholesky(
            operator.lower.symbolic(),
            Side::Lower,
            SymmetricOrdering::Amd,
            Default::default(),
        )
        .map_err(|_| invalid("sparse Schur ordering failed"))?;
        let request = Request {
            modes,
            expected_nullity,
            allow_extra_nullity: components == 3,
            tolerance,
            max_iterations,
            direct: false,
        };
        let result = solve_factored(
            &operator,
            &request,
            &symbolic,
            &mut IterationWork::default(),
            "amd",
            None,
            Some(&reduction),
        )?;
        let (solver, nullity) = match reduction.environment {
            Environment::Cholesky { .. } => ("cholesky", 0),
            Environment::PositiveEigenspace { nullity, .. } => ("positive-eigenspace", nullity),
        };
        Ok::<_, PyErr>((result, solver, nullity))
    })?;
    let output = spectrum_output(py, result)?;
    output.set_item("environment_solver", environment_solver)?;
    output.set_item("environment_nullity", environment_nullity)?;
    Ok(output)
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(sparse_schur_modes, module)?)
}
