//! Prepared GNM clique perturbations for one pocket scan.

use super::{
    invalid, lanczos, solve_factored, spectrum_output, IterationWork, Request, ScaledOperator,
};
use crate::analysis::spring_snapshot;
use faer::sparse::linalg::cholesky::{
    factorize_symbolic_cholesky, SymbolicCholesky, SymmetricOrdering,
};
use faer::sparse::{SparseColMat, SymbolicSparseColMat};
use faer::{Mat, Side};
use numpy::{PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyMemoryError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

type Pattern = SymbolicSparseColMat<usize>;

struct FactorPattern {
    layout: Pattern,
    factor: SymbolicCholesky<usize>,
}

#[pyclass(module = "elastnetmt._rust")]
pub(super) struct SparsePocketSolver {
    reference: SparseColMat<usize, f64>,
    weight: f64,
    request: Request,
    rigid: Option<Mat<f64>>,
    // Reuse one symbolic factor only for a matching compressed pattern.
    last: Option<FactorPattern>,
}

#[pymethods]
impl SparsePocketSolver {
    #[new]
    #[allow(clippy::too_many_arguments)]
    fn new(
        py: Python<'_>,
        nodes: usize,
        edges: PyReadonlyArray2<'_, i64>,
        weights: PyReadonlyArray1<'_, f64>,
        weight: f64,
        modes: usize,
        tolerance: f64,
        max_iterations: usize,
        direct: bool,
    ) -> PyResult<Self> {
        if modes == 0
            || modes >= nodes.saturating_sub(1)
            || !(0.0 < tolerance && tolerance < 1.0)
            || max_iterations == 0
            || weight <= 0.0
            || !weight.is_finite()
        {
            return Err(invalid("invalid sparse pocket spectrum request"));
        }
        let springs = spring_snapshot(nodes, edges, None, weights, 1)?;
        py.detach(move || {
            let rigid = if direct {
                lanczos::rigid_basis(nodes, 1, 1, None)
            } else {
                None
            };
            Ok(Self {
                reference: ScaledOperator::assemble_lower(nodes, 1, &springs)?,
                weight,
                request: Request {
                    modes,
                    expected_nullity: 1,
                    allow_extra_nullity: false,
                    tolerance,
                    max_iterations,
                    direct,
                },
                rigid,
                last: None,
            })
        })
    }

    fn solve<'py>(
        &mut self,
        py: Python<'py>,
        axis: PyReadonlyArray1<'_, i64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let mut sites = axis
            .as_array()
            .iter()
            .copied()
            .map(|i| {
                usize::try_from(i)
                    .ok()
                    .filter(|&i| i < self.reference.nrows())
                    .ok_or_else(|| invalid("sparse pocket node outside the model axis"))
            })
            .collect::<PyResult<Vec<_>>>()?;
        sites.sort_unstable();
        if sites.is_empty() || sites.windows(2).any(|pair| pair[0] == pair[1]) {
            return Err(invalid("sparse pocket needs distinct model nodes"));
        }
        let (result, reused) = py.detach(move || {
            let operator = self.operator(&sites)?;
            let layout = operator.lower.symbolic();
            let reused = self.last.as_ref().is_some_and(|last| {
                last.layout.col_ptr() == layout.col_ptr()
                    && last.layout.row_idx() == layout.row_idx()
            });
            if !reused {
                self.last = None;
                let factor = factorize_symbolic_cholesky(
                    layout,
                    Side::Lower,
                    SymmetricOrdering::Amd,
                    Default::default(),
                )
                .map_err(|_| invalid("sparse symbolic ordering failed"))?;
                self.last = Some(FactorPattern {
                    layout: layout.to_owned().map_err(|_| {
                        PyMemoryError::new_err("sparse pocket pattern allocation failed")
                    })?,
                    factor,
                });
            }
            let result = solve_factored(
                &operator,
                &self.request,
                &self.last.as_ref().unwrap().factor,
                &mut IterationWork::default(),
                "amd",
                self.rigid.as_ref(),
                None,
            )?;
            Ok::<_, PyErr>((result, reused))
        })?;
        let output = spectrum_output(py, result)?;
        output.set_item("reused_symbolic", reused)?;
        Ok(output)
    }
}

impl SparsePocketSolver {
    fn operator(&self, mut sites: &[usize]) -> PyResult<ScaledOperator> {
        let n = self.reference.nrows();
        let lower = self.reference.as_ref();
        let reserve = sites
            .len()
            .checked_mul(sites.len() - 1)
            .and_then(|count| (count / 2).checked_add(self.reference.val().len()))
            .ok_or_else(|| PyMemoryError::new_err("sparse pocket size overflow"))?;
        let mut rows = Vec::new();
        let mut values = Vec::new();
        let allocation = |_| PyMemoryError::new_err("sparse pocket allocation failed");
        rows.try_reserve_exact(reserve).map_err(allocation)?;
        values.try_reserve_exact(reserve).map_err(allocation)?;
        let mut pointers = Vec::with_capacity(n + 1);
        let mut degree = vec![0.0; n];
        for j in 0..n {
            let start = rows.len();
            pointers.push(start);
            rows.push(j);
            values.push(0.0);
            let mut existing = lower
                .row_idx_of_col(j)
                .zip(lower.val_of_col(j).iter().copied())
                .skip(1)
                .peekable();
            if sites.first() == Some(&j) {
                sites = &sites[1..];
                for &i in sites {
                    while let Some((row, value)) = existing.next_if(|&(row, _)| row < i) {
                        rows.push(row);
                        values.push(value);
                    }
                    existing.next_if(|&(row, _)| row == i);
                    rows.push(i);
                    values.push(-self.weight);
                }
            }
            for (row, value) in existing {
                rows.push(row);
                values.push(value);
            }
            // Sum the actual candidate weights to avoid cancellation when
            // a strong reference spring is replaced with a weak one.
            for (&i, &value) in rows[start + 1..].iter().zip(&values[start + 1..]) {
                degree[j] -= value;
                degree[i] -= value;
            }
        }
        pointers.push(rows.len());
        for (&position, value) in pointers.iter().zip(degree) {
            values[position] = value;
        }
        let layout = Pattern::new_checked(n, n, pointers, None, rows);
        ScaledOperator::from_lower(SparseColMat::new(layout, values))
    }
}
