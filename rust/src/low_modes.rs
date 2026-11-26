//! Restarted shift-invert block Krylov and sparse inertia for central-spring networks.
#[path = "lanczos.rs"]
mod lanczos;
#[path = "pocket_modes.rs"]
mod pocket_modes;
#[path = "schur_modes.rs"]
mod schur_modes;

use dyn_stack::{MemBuffer, MemStack, StackReq};
use faer::linalg::matmul::dot::inner_prod;
use faer::perm::PermRef;
use faer::sparse::linalg::cholesky::{
    factorize_symbolic_cholesky, supernodal::SupernodalLdltRef, SymbolicCholesky,
    SymbolicCholeskyRaw, SymmetricOrdering,
};
use faer::sparse::{SparseColMat, SparseColMatRef, Triplet};
use faer::{ColRef, Conj, Mat, Par, Side};
use numpy::{IntoPyArray, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::{PyMemoryError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::analysis::{array, spring_snapshot, Spring};
use crate::sparse_ordering;

pyo3::create_exception!(_rust, SparseNullityError, PyValueError);

const SERIAL: Par = Par::Seq;
const SHIFT: f64 = 1e-6;

fn invalid(reason: &'static str) -> PyErr {
    PyValueError::new_err(reason)
}

fn workspace(size: StackReq) -> PyResult<MemBuffer> {
    MemBuffer::try_new(size)
        .map_err(|_| PyMemoryError::new_err("sparse solver workspace allocation failed"))
}

struct ScaledOperator {
    lower: SparseColMat<usize, f64>,
    diagonal: Vec<usize>,
    scale: f64,
}

impl ScaledOperator {
    fn new(dim: usize, components: usize, springs: &[Spring]) -> PyResult<Self> {
        Self::from_lower(Self::assemble_lower(dim, components, springs)?)
    }

    fn assemble_lower(
        dim: usize,
        components: usize,
        springs: &[Spring],
    ) -> PyResult<SparseColMat<usize, f64>> {
        let triplet_count = springs
            .len()
            .checked_mul(components * (2 * components + 1))
            .and_then(|count| count.checked_add(dim))
            .ok_or_else(|| PyMemoryError::new_err("sparse matrix size overflow"))?;
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(triplet_count)
            .map_err(|_| PyMemoryError::new_err("sparse assembly allocation failed"))?;
        for index in 0..dim {
            entries.push(Triplet::new(index, index, 0.0));
        }
        for spring in springs {
            let (i, j) = (spring.source * components, spring.target * components);
            for a in 0..components {
                for b in 0..components {
                    let value = spring.weight * spring.direction[a] * spring.direction[b];
                    if a >= b && value != 0.0 {
                        entries.push(Triplet::new(i + a, i + b, value));
                        entries.push(Triplet::new(j + a, j + b, value));
                    }
                    if value != 0.0 {
                        entries.push(Triplet::new(j + a, i + b, -value));
                    }
                }
            }
        }
        SparseColMat::try_new_from_triplets(dim, dim, &entries)
            .map_err(|_| invalid("sparse operator assembly failed"))
    }

    fn from_lower(mut lower: SparseColMat<usize, f64>) -> PyResult<Self> {
        let dim = lower.nrows();
        let diagonal = lower.symbolic().col_ptr()[..dim].to_vec();
        let mut row_sums = vec![0.0; dim];
        for j in 0..dim {
            let column_matrix = lower.as_ref();
            let indices = column_matrix.row_idx_of_col(j);
            let values = column_matrix.val_of_col(j);
            for (i, value) in indices.zip(values) {
                row_sums[j] += value.abs();
                if i != j {
                    row_sums[i] += value.abs();
                }
            }
        }
        let scale = row_sums.into_iter().fold(0.0, f64::max);
        if !scale.is_finite() {
            return Err(invalid("sparse operator exceeds the numerical range"));
        }
        if scale > 0.0 {
            for value in lower.val_mut() {
                *value /= scale;
            }
        }
        Ok(Self {
            lower,
            diagonal,
            scale,
        })
    }

    fn shifted<'a>(
        &'a self,
        values: &'a mut [f64],
        shift: f64,
        shifted_rows: usize,
    ) -> SparseColMatRef<'a, usize, f64> {
        // A Schur shift acts only on the retained diagonal.
        let base = self.lower.val();
        for &index in &self.diagonal[..shifted_rows] {
            values[index] = base[index] + shift;
        }
        SparseColMatRef::new(self.lower.symbolic(), values)
    }

    fn multiply(&self, vectors: &Mat<f64>) -> Mat<f64> {
        self.multiply_leading(vectors, None)
    }

    fn multiply_leading(&self, vectors: &Mat<f64>, column_lengths: Option<&[usize]>) -> Mat<f64> {
        let width = vectors.ncols();
        let dim = vectors.nrows();
        // Store the block transposed so each sparse entry acts on a contiguous row.
        let input = vectors.transpose().to_owned();
        let mut output = Mat::<f64>::zeros(width, dim);
        let mut column_sum = vec![0.0; width];
        let lower = self.lower.as_ref();
        for j in 0..dim {
            let xj = input.col_as_slice(j);
            let column = lower.val_of_col(j);
            let values = &column[..column_lengths.map_or(column.len(), |lengths| lengths[j])];
            // Assembly places the diagonal first in each lower column.
            for (sum, &value) in column_sum.iter_mut().zip(xj) {
                *sum = values[0] * value;
            }
            for (i, &value) in lower.row_idx_of_col(j).skip(1).zip(&values[1..]) {
                let yi = output.col_as_slice_mut(i);
                let xi = input.col_as_slice(i);
                for ((y, &x_j), (sum, &x_i)) in
                    yi.iter_mut().zip(xj).zip(column_sum.iter_mut().zip(xi))
                {
                    *y += value * x_j;
                    *sum += value * x_i;
                }
            }
            for (y, &contribution) in output.col_as_slice_mut(j).iter_mut().zip(&column_sum) {
                *y += contribution;
            }
        }
        output.transpose().to_owned()
    }
}

struct SparseInertia<'a> {
    operator: &'a ScaledOperator,
    symbolic: &'a SymbolicCholesky<usize>,
    shifted_values: Vec<f64>,
    numeric: Vec<f64>,
    scratch: MemBuffer,
    shifted_rows: usize,
}

impl<'a> SparseInertia<'a> {
    fn new(
        operator: &'a ScaledOperator,
        symbolic: &'a SymbolicCholesky<usize>,
        shifted_rows: usize,
    ) -> PyResult<Self> {
        Ok(Self {
            operator,
            symbolic,
            shifted_values: operator.lower.val().to_vec(),
            numeric: vec![0.0; symbolic.len_val()],
            scratch: workspace(
                symbolic.factorize_numeric_ldlt_scratch::<f64>(SERIAL, Default::default()),
            )?,
            shifted_rows,
        })
    }

    fn count(&mut self, separator: f64) -> Option<usize> {
        let shifted =
            self.operator
                .shifted(&mut self.shifted_values, -separator, self.shifted_rows);
        self.symbolic
            .factorize_numeric_ldlt(
                &mut self.numeric,
                shifted,
                Side::Lower,
                Default::default(),
                SERIAL,
                MemStack::new(&mut self.scratch),
                Default::default(),
            )
            .ok()?;
        let mut negative = 0;
        let mut count = |pivot: f64| {
            if !pivot.is_finite()
                || pivot.abs() <= 4.0 * f64::EPSILON
                || pivot.abs() >= 1.0 / (32.0 * f64::EPSILON)
            {
                return None;
            }
            negative += usize::from(pivot < 0.0);
            Some(())
        };
        match self.symbolic.raw() {
            SymbolicCholeskyRaw::Simplicial(pattern) => {
                for &position in &pattern.col_ptr()[..self.symbolic.nrows()] {
                    count(self.numeric[position])?;
                }
            }
            SymbolicCholeskyRaw::Supernodal(pattern) => {
                let factor = SupernodalLdltRef::new(pattern, &self.numeric);
                for index in 0..pattern.n_supernodes() {
                    let block = factor.supernode(index).val();
                    for i in 0..block.ncols() {
                        count(block[(i, i)])?;
                    }
                }
            }
        }
        Some(negative)
    }

    fn separation(&mut self, tail: f64, following: f64, target: usize, margin: f64) -> Option<f64> {
        if following - tail <= margin {
            return None;
        }
        let mut matched = false;
        for fraction in [0.375, 0.625, 0.25, 0.75, 0.5] {
            let separator = tail + fraction * (following - tail);
            // Check two separations inside the residual gap.
            match self.count(separator) {
                Some(count) if count == target => {
                    if matched {
                        return Some(separator);
                    }
                    matched = true;
                }
                Some(_) => return None,
                None => {}
            }
        }
        None
    }
}

fn residual_floor(dim: usize) -> f64 {
    32.0 * f64::EPSILON * (dim as f64).sqrt()
}

fn separation_margin(residuals: &[f64], roundoff: f64) -> f64 {
    4.0 * residuals
        .iter()
        .map(|r| r * r)
        .sum::<f64>()
        .sqrt()
        .max(roundoff)
}

fn initial_basis(dim: usize, width: usize) -> Mat<f64> {
    // SplitMix64 counter-based initialization makes runs reproducible across threads.
    let mut state: u64 = 0;
    Mat::from_fn(dim, width, |_, _| {
        state = state.wrapping_add(0x9e3779b97f4a7c15);
        let mut bits = state;
        bits = (bits ^ (bits >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        bits = (bits ^ (bits >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((bits ^ (bits >> 31)) >> 11) as f64 * (1.0 / (1u64 << 53) as f64) - 0.5
    })
}

fn append_orthogonal(basis: &mut Mat<f64>, start: usize, candidates: &Mat<f64>) -> usize {
    let mut width = start;
    let n = basis.nrows();
    let mut vector = vec![0.0; n];
    let tolerance = 64.0 * f64::EPSILON * (n as f64).sqrt();
    for col in 0..candidates.ncols() {
        if width == basis.ncols() {
            break;
        }
        let initial = candidates.col(col).norm_l2();
        vector.copy_from_slice(candidates.col_as_slice(col));
        // Two passes preserve orthogonality when shift-invert strongly amplifies an existing direction.
        for _ in 0..2 {
            for j in 0..width {
                let dot = inner_prod(
                    basis.col(j).transpose(),
                    Conj::No,
                    ColRef::from_slice(&vector),
                    Conj::No,
                );
                for (value, &axis) in vector.iter_mut().zip(basis.col_as_slice(j)) {
                    *value -= dot * axis;
                }
            }
        }
        let norm = ColRef::from_slice(&vector).norm_l2();
        if norm.is_finite() && norm > tolerance * initial {
            let reciprocal = norm.recip();
            for (entry, &value) in basis.col_as_slice_mut(width).iter_mut().zip(&vector) {
                *entry = value * reciprocal;
            }
            width += 1;
        }
    }
    width - start
}

struct Spectrum {
    eigenvalues: Vec<f64>,
    vectors: Mat<f64>,
    residuals: Vec<f64>,
    nullity: usize,
    iterations: usize,
    inverse_applications: usize,
    operator_applications: usize,
    nnz_factor: usize,
    ordering: &'static str,
    solver: &'static str,
    scale: f64,
    null_tolerance: f64,
    separator: f64,
}

struct Request {
    modes: usize,
    expected_nullity: usize,
    allow_extra_nullity: bool,
    tolerance: f64,
    max_iterations: usize,
    direct: bool,
}

#[derive(Default)]
struct IterationWork {
    passes: usize,
    inverse_applications: usize,
    operator_applications: usize,
}

fn solve(
    operator: ScaledOperator,
    request: Request,
    coordinates: Option<&[[f64; 3]]>,
    springs: &[Spring],
    components: usize,
) -> PyResult<Spectrum> {
    let dim = operator.lower.nrows();
    if operator.scale == 0.0 {
        return Err(SparseNullityError::new_err((
            dim,
            request.expected_nullity,
            0.0,
        )));
    }
    let rigid = if request.direct {
        Some(
            lanczos::rigid_basis(dim, components, request.expected_nullity, coordinates)
                .ok_or_else(|| {
                    invalid("direct Lanczos needs an independent analytic rigid space")
                })?,
        )
    } else {
        None
    };
    let analyze = |ordering| {
        factorize_symbolic_cholesky(
            operator.lower.symbolic(),
            Side::Lower,
            ordering,
            Default::default(),
        )
    };
    let amd =
        analyze(SymmetricOrdering::Amd).map_err(|_| invalid("sparse symbolic ordering failed"))?;
    let mut work = IterationWork::default();
    let amd_entries = amd.len_val();
    if let Some(coordinates) = coordinates.filter(|points| {
        points.len() >= 512
            && springs.len() / points.len() >= 4
            && amd_entries >= 100_000
            && amd_entries / operator.lower.val().len() >= 5
    }) {
        let (_, rank) = amd.perm().unwrap().arrays();
        let (forward, inverse) =
            sparse_ordering::permutation(coordinates, springs, rank, components);
        if let Ok(symbolic) = analyze(SymmetricOrdering::Custom(PermRef::new_checked(
            &forward, &inverse, dim,
        ))) {
            // A material storage reduction repays the extra symbolic analysis.
            if symbolic.len_val() < amd_entries - amd_entries / 20 {
                let attempted = solve_factored(
                    &operator,
                    &request,
                    &symbolic,
                    &mut work,
                    "geometric_nested_dissection",
                    rigid.as_ref(),
                    None,
                );
                if attempted.is_ok() || work.passes == request.max_iterations {
                    return attempted;
                }
            }
        }
    }
    solve_factored(
        &operator,
        &request,
        &amd,
        &mut work,
        "amd",
        rigid.as_ref(),
        None,
    )
}

fn solve_factored(
    operator: &ScaledOperator,
    request: &Request,
    symbolic: &SymbolicCholesky<usize>,
    work: &mut IterationWork,
    ordering: &'static str,
    rigid: Option<&Mat<f64>>,
    reduction: Option<&schur_modes::SchurReduction>,
) -> PyResult<Spectrum> {
    let augmented_dim = operator.lower.nrows();
    let dim = reduction.map_or(augmented_dim, |reduction| reduction.retained());
    let zero = 32.0 * f64::EPSILON * dim as f64;
    let mut inertia = SparseInertia::new(operator, symbolic, dim)?;
    if reduction.is_some_and(schur_modes::SchurReduction::uses_positive_eigenspace)
        && inertia.count(-zero) != Some(0)
    {
        return Err(invalid(
            "positive semidefiniteness of the projected Schur spectrum could not be certified",
        ));
    }
    let nullity = inertia
        .count(zero)
        .ok_or_else(|| invalid("nullity could not be resolved by sparse inertia"))?;
    let upper_nullity = inertia.count(2.0 * zero);
    if upper_nullity != Some(nullity) {
        return Err(invalid(
            "a mode lies unresolvably close to the numerical null threshold",
        ));
    }
    if nullity < request.expected_nullity
        || (nullity > request.expected_nullity && !request.allow_extra_nullity)
    {
        return Err(SparseNullityError::new_err((
            nullity,
            request.expected_nullity,
            zero * operator.scale,
        )));
    }
    if request.modes >= dim - nullity {
        return Err(invalid(
            "partial analysis requires fewer modes than the positive spectrum",
        ));
    }
    if let Some(rigid) = rigid {
        if rigid.ncols() != nullity {
            return Err(invalid(
                "direct Lanczos needs the complete analytic null space",
            ));
        }
        return solve_direct(&mut inertia, request, work, ordering, rigid, zero);
    }
    let nnz_factor = symbolic.len_val();
    let target = nullity + request.modes;
    // A wider restart space reduces repeated triangular solves. Bound the
    // extra storage and grow it with the requested window for small requests.
    let extra = request.modes.saturating_mul(4).min(32);
    let width = dim.min(
        target
            .saturating_mul(2)
            .saturating_add(16)
            .max(28)
            .saturating_add(extra),
    );
    let initial_width = width.min((nullity + 2).max(4));
    let mut llt_values = vec![0.0; nnz_factor];
    let shifted = operator.shifted(&mut inertia.shifted_values, SHIFT, dim);
    let mut factor_work =
        workspace(symbolic.factorize_numeric_llt_scratch::<f64>(SERIAL, Default::default()))?;
    let llt = symbolic
        .factorize_numeric_llt(
            &mut llt_values,
            shifted,
            Side::Lower,
            Default::default(),
            SERIAL,
            MemStack::new(&mut factor_work),
            Default::default(),
        )
        .map_err(|_| invalid("positive shift factorization failed"))?;
    drop(factor_work);
    let mut solve_work = workspace(symbolic.solve_in_place_scratch::<f64>(width, SERIAL))?;
    let mut storage = Mat::zeros(dim, width);
    let mut environment_work = reduction
        .map(|reduction| reduction.workspace(width))
        .transpose()?;
    let initial = initial_basis(dim, initial_width);
    let mut kept = append_orthogonal(&mut storage, 0, &initial);
    let mut frontier = kept;
    let mut unresolved_boundary = false;
    let roundoff = residual_floor(dim);
    for iterations in 1..=request.max_iterations {
        // Expand a block Krylov space with the shifted inverse, then retain
        // the lowest Ritz vectors at restart. Count each block application
        // against max_iterations so the user controls the numerical work.
        while kept < width && frontier > 0 && work.passes < request.max_iterations {
            let mut solved = Mat::from_fn(augmented_dim, frontier, |i, j| {
                if i < dim {
                    storage[(i, kept - frontier + j)]
                } else {
                    0.0
                }
            });
            llt.solve_in_place_with_conj(
                Conj::No,
                solved.as_mut(),
                SERIAL,
                MemStack::new(&mut solve_work),
            );
            work.inverse_applications += frontier;
            work.passes += 1;
            if dim < augmented_dim {
                solved = solved.subrows(0, dim).to_owned();
            }
            frontier = append_orthogonal(&mut storage, kept, &solved);
            kept += frontier;
        }
        if kept <= target {
            break;
        }
        let basis = Mat::from_fn(dim, kept, |i, j| storage[(i, j)]);
        let applied = match (reduction, &mut environment_work) {
            (Some(reduction), Some(scratch)) => reduction.multiply(operator, &basis, scratch),
            _ => operator.multiply(&basis),
        };
        work.operator_applications += basis.ncols();
        let rayleigh = basis.transpose() * &applied;
        let ritz = rayleigh
            .as_ref()
            .self_adjoint_eigen(Side::Lower)
            .map_err(|_| invalid("projected eigenproblem did not converge"))?;
        let values = ritz.S().column_vector();
        let vectors = &basis * ritz.U().subcols(0, kept.min(target + 4));
        let directions = &applied * ritz.U().subcols(0, target + 1);
        let residuals: Vec<f64> = (0..=target)
            .map(|j| {
                (0..dim)
                    .map(|i| (directions[(i, j)] - values[j] * vectors[(i, j)]).powi(2))
                    .sum::<f64>()
                    .sqrt()
            })
            .collect();
        let converged = (0..target).all(|j| {
            residuals[j]
                <= if j < nullity {
                    zero
                } else {
                    (request.tolerance * values[j]).max(roundoff)
                }
        });
        if converged && values[nullity] > zero {
            let tail = values[target - 1];
            let following = values[target];
            let margin = separation_margin(&residuals[..target], roundoff);
            let boundary = inertia.separation(tail, following, target, margin);
            if let Some(separator) = boundary {
                return Ok(Spectrum {
                    eigenvalues: (nullity..target)
                        .map(|j| values[j] * operator.scale)
                        .collect(),
                    vectors: Mat::from_fn(dim, request.modes, |i, j| vectors[(i, j + nullity)]),
                    residuals: residuals[nullity..target]
                        .iter()
                        .map(|r| r * operator.scale)
                        .collect(),
                    nullity,
                    iterations: work.passes,
                    inverse_applications: work.inverse_applications,
                    operator_applications: work.operator_applications,
                    nnz_factor,
                    ordering,
                    solver: if reduction.is_some() {
                        "schur-shift-invert"
                    } else {
                        "shift-invert"
                    },
                    scale: operator.scale,
                    null_tolerance: zero * operator.scale,
                    separator: separator * operator.scale,
                });
            }
            if following - tail <= margin
                && residuals[target] <= (request.tolerance * following).max(roundoff)
            {
                unresolved_boundary = true;
                break;
            }
        }
        if work.passes == request.max_iterations {
            break;
        }
        kept = kept.min(target + 4);
        for j in 0..kept {
            for i in 0..dim {
                storage[(i, j)] = vectors[(i, j)];
            }
        }
        frontier = kept;
        if frontier == width || iterations == request.max_iterations {
            break;
        }
    }
    Err(invalid(if unresolved_boundary {
        "requested mode boundary crosses an unresolved eigenvalue cluster; request the full cluster"
    } else {
        "sparse iteration could not establish the requested low spectral subspace within max_iterations"
    }))
}

fn solve_direct(
    inertia: &mut SparseInertia<'_>,
    request: &Request,
    work: &mut IterationWork,
    ordering: &'static str,
    rigid: &Mat<f64>,
    zero: f64,
) -> PyResult<Spectrum> {
    let operator = inertia.operator;
    let dim = operator.lower.nrows();
    let nullity = rigid.ncols();
    let k = request.modes;
    let roundoff = residual_floor(dim);

    let removed = operator.multiply(rigid);
    work.operator_applications += nullity;
    if (0..nullity).any(|j| removed.col(j).norm_l2() > zero) {
        return Err(invalid(
            "direct Lanczos rigid space failed residual validation",
        ));
    }
    let pairs = lanczos::propose(operator, request, rigid, work, roundoff)?;
    let applied = operator.multiply(&pairs.vectors);
    work.operator_applications += k + 1;
    let residuals: Vec<_> = (0..k)
        .map(|j| {
            (0..dim)
                .map(|i| (applied[(i, j)] - pairs.values[j] * pairs.vectors[(i, j)]).powi(2))
                .sum::<f64>()
                .sqrt()
        })
        .collect();
    let gram = pairs.vectors.transpose() * &pairs.vectors;
    let orthogonal =
        (0..=k).all(|i| (0..=k).all(|j| (gram[(i, j)] - f64::from(i == j)).abs() <= 1e-9));
    if !orthogonal
        || pairs.values[0] <= zero
        || !(0..k).all(|j| residuals[j] <= (request.tolerance * pairs.values[j]).max(roundoff))
    {
        return Err(invalid(
            "direct Lanczos failed original-operator residual or orthogonality checks",
        ));
    }
    let separator = inertia
        .separation(
            pairs.values[k - 1],
            pairs.values[k],
            nullity + k,
            separation_margin(&residuals, roundoff),
        )
        .ok_or_else(|| invalid("direct Lanczos could not certify the terminal mode boundary"))?;
    let scale = operator.scale;
    Ok(Spectrum {
        eigenvalues: pairs.values[..k]
            .iter()
            .map(|value| value * scale)
            .collect(),
        vectors: pairs.vectors.subcols(0, k).to_owned(),
        residuals: residuals.iter().map(|value| value * scale).collect(),
        nullity,
        iterations: work.passes,
        inverse_applications: work.inverse_applications,
        operator_applications: work.operator_applications,
        nnz_factor: inertia.symbolic.len_val(),
        ordering,
        solver: "lanczos",
        scale,
        null_tolerance: zero * scale,
        separator: separator * scale,
    })
}

#[pyfunction(signature = (
    node_count, edges, vectors, weights, components, modes,
    expected_nullity, allow_extra_nullity, tolerance, max_iterations, coordinates=None, direct=false
))]
#[allow(clippy::too_many_arguments)]
fn sparse_low_modes<'py>(
    py: Python<'py>,
    node_count: usize,
    edges: PyReadonlyArray2<'py, i64>,
    vectors: Option<PyReadonlyArray2<'py, f64>>,
    weights: PyReadonlyArray1<'py, f64>,
    components: usize,
    modes: usize,
    expected_nullity: usize,
    allow_extra_nullity: bool,
    tolerance: f64,
    max_iterations: usize,
    coordinates: Option<PyReadonlyArray2<'py, f64>>,
    direct: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let dim = node_count
        .checked_mul(components)
        .ok_or_else(|| invalid("operator size overflow"))?;
    if modes == 0 || modes >= dim || !(0.0 < tolerance && tolerance < 1.0) || max_iterations == 0 {
        return Err(invalid("invalid partial spectrum request"));
    }
    let springs = spring_snapshot(node_count, edges, vectors, weights, components)?;
    let coordinates = if direct || (node_count >= 512 && springs.len() / node_count >= 4) {
        coordinates
            .map(|coordinates| {
                let coordinates = coordinates.as_array();
                if coordinates.shape() != [node_count, 3] {
                    return Err(invalid("invalid coordinates for the sparse ordering"));
                }
                let snapshot: Vec<_> = coordinates
                    .outer_iter()
                    .map(|row| [row[0], row[1], row[2]])
                    .collect();
                if !snapshot.iter().flatten().all(|x| x.is_finite()) {
                    return Err(invalid("nonfinite coordinates for the sparse ordering"));
                }
                Ok(snapshot)
            })
            .transpose()?
    } else {
        None
    };
    let request = Request {
        modes,
        expected_nullity,
        allow_extra_nullity,
        tolerance,
        max_iterations,
        direct,
    };
    let result = py.detach(move || {
        solve(
            ScaledOperator::new(dim, components, &springs)?,
            request,
            coordinates.as_deref(),
            &springs,
            components,
        )
    })?;
    spectrum_output(py, result)
}

fn spectrum_output(py: Python<'_>, result: Spectrum) -> PyResult<Bound<'_, PyDict>> {
    let output = PyDict::new(py);
    output.set_item("eigenvalues", result.eigenvalues.into_pyarray(py))?;
    output.set_item("vectors", array(py, result.vectors))?;
    output.set_item("residuals", result.residuals.into_pyarray(py))?;
    output.set_item("nullity", result.nullity)?;
    output.set_item("iterations", result.iterations)?;
    output.set_item("inverse_applications", result.inverse_applications)?;
    output.set_item("operator_applications", result.operator_applications)?;
    output.set_item("factor_entries", result.nnz_factor)?;
    output.set_item("ordering", result.ordering)?;
    output.set_item("solver", result.solver)?;
    output.set_item("operator_bound", result.scale)?;
    output.set_item("null_tolerance", result.null_tolerance)?;
    output.set_item("separator", result.separator)?;
    let shift = if result.solver == "lanczos" {
        0.0
    } else {
        SHIFT * result.scale
    };
    output.set_item("shift", shift)?;
    Ok(output)
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add(
        "SparseNullityError",
        module.py().get_type::<SparseNullityError>(),
    )?;
    module.add_function(wrap_pyfunction!(sparse_low_modes, module)?)?;
    module.add_class::<pocket_modes::SparsePocketSolver>()?;
    schur_modes::register(module)?;
    Ok(())
}
