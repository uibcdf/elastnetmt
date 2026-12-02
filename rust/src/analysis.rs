//! Dense spectral operations and edge-based assembly.
use faer::linalg::matmul::matmul;
use faer::{Accum, Mat, MatMut, Par, Side};
use numpy::ndarray::{Array2, ShapeBuilder};
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::{output, snapshot_values, zeros};

type MatrixOutput<'py> = Bound<'py, PyArray2<f64>>;
type VectorOutput<'py, T> = Bound<'py, PyArray1<T>>;

fn error(message: &'static str) -> PyErr {
    PyValueError::new_err(message)
}

pub(super) fn snapshot(input: PyReadonlyArray2<'_, f64>) -> PyResult<Mat<f64>> {
    let view = input.as_array();
    if view.iter().any(|value| !value.is_finite()) {
        return Err(error("matrix contains nonfinite values"));
    }
    Ok(Mat::from_fn(view.nrows(), view.ncols(), |i, j| {
        view[[i, j]]
    }))
}

#[pyfunction]
fn pocket_statistics(py: Python<'_>, mut pockets: Vec<Vec<f64>>) -> Vec<(f64, f64)> {
    py.detach(move || {
        pockets
            .iter_mut()
            .map(|values| {
                if values.is_empty() {
                    return (f64::NAN, f64::NAN);
                }
                values.sort_unstable_by(f64::total_cmp);
                let mid = values.len() / 2;
                let median = if values.len() % 2 == 0 {
                    values[mid - 1].midpoint(values[mid])
                } else {
                    values[mid]
                };
                (*values.last().unwrap(), median)
            })
            .collect()
    })
}

pub(super) fn array<'py>(py: Python<'py>, matrix: Mat<f64>) -> Bound<'py, PyArray2<f64>> {
    numpy::ndarray::Array2::from_shape_fn((matrix.nrows(), matrix.ncols()), |(i, j)| matrix[(i, j)])
        .into_pyarray(py)
}

pub(super) struct Spring {
    pub(super) source: usize,
    pub(super) target: usize,
    pub(super) direction: [f64; 3],
    pub(super) weight: f64,
}

pub(super) fn spring_snapshot(
    n: usize,
    edges: PyReadonlyArray2<'_, i64>,
    vectors: Option<PyReadonlyArray2<'_, f64>>,
    weights: PyReadonlyArray1<'_, f64>,
    components: usize,
) -> PyResult<Vec<Spring>> {
    let edges = edges.as_array();
    let vectors = vectors.as_ref().map(|values| values.as_array());
    let weights = weights.as_array();
    if !matches!(components, 1 | 3)
        || edges.shape() != [weights.len(), 2]
        || (components == 3
            && !vectors
                .as_ref()
                .is_some_and(|view| view.shape() == [weights.len(), 3]))
    {
        return Err(error("invalid edge operator axes"));
    }
    let mut springs = Vec::new();
    springs.try_reserve_exact(weights.len()).map_err(|_| {
        pyo3::exceptions::PyMemoryError::new_err("spring snapshot allocation failed")
    })?;
    for (row, &weight) in weights.iter().enumerate() {
        let (i, j) = (edges[[row, 0]], edges[[row, 1]]);
        if i < 0 || j <= i || j as usize >= n || !weight.is_finite() || weight < 0.0 {
            return Err(error("invalid edge or spring weight"));
        }
        if weight == 0.0 {
            continue;
        }
        let direction = if components == 1 {
            [1.0, 0.0, 0.0]
        } else {
            let v = vectors.as_ref().unwrap();
            let direction = [v[[row, 0]], v[[row, 1]], v[[row, 2]]];
            let norm = direction[0].hypot(direction[1]).hypot(direction[2]);
            if norm <= 0.0 || !norm.is_finite() {
                return Err(error("spring direction must be finite and nonzero"));
            }
            direction.map(|value| value / norm)
        };
        springs.push(Spring {
            source: i as usize,
            target: j as usize,
            direction,
            weight,
        });
    }
    Ok(springs)
}

#[pyfunction]
fn edge_operator<'py>(
    py: Python<'py>,
    n: usize,
    edges: PyReadonlyArray2<'py, i64>,
    vectors: PyReadonlyArray2<'py, f64>,
    weights: PyReadonlyArray1<'py, f64>,
    components: usize,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let springs = spring_snapshot(n, edges, Some(vectors), weights, components)?;
    let dim = n
        .checked_mul(components)
        .ok_or_else(|| error("operator shape overflow"))?;
    let data = py.detach(move || {
        let mut matrix = zeros(dim, dim)?;
        for Spring {
            source,
            target,
            direction,
            weight,
        } in springs
        {
            let (i, j) = (source * components, target * components);
            for a in 0..components {
                for b in 0..components {
                    let value = weight * direction[a] * direction[b];
                    matrix[(i + a) * dim + i + b] += value;
                    matrix[(j + a) * dim + j + b] += value;
                    matrix[(i + a) * dim + j + b] -= value;
                    matrix[(j + a) * dim + i + b] -= value;
                }
            }
        }
        Ok::<_, PyErr>(matrix)
    })?;
    output(py, dim, data)
}

#[pyfunction]
fn eigh<'py>(
    py: Python<'py>,
    operator: PyReadonlyArray2<'py, f64>,
) -> PyResult<(VectorOutput<'py, f64>, MatrixOutput<'py>)> {
    let operator = snapshot(operator)?;
    if operator.nrows() == 0 || operator.nrows() != operator.ncols() {
        return Err(error("eigensolver requires a nonempty square matrix"));
    }
    let (values, vectors) = py.detach(move || {
        let decomposition = operator
            .as_ref()
            .self_adjoint_eigen(Side::Lower)
            .map_err(|_| error("symmetric eigensolver did not converge"))?;
        Ok::<_, PyErr>((
            decomposition
                .S()
                .column_vector()
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            decomposition.U().to_owned(),
        ))
    })?;
    Ok((values.into_pyarray(py), array(py, vectors)))
}

#[pyfunction]
fn covariance<'py>(
    py: Python<'py>,
    left: PyReadonlyArray2<'py, f64>,
    right: PyReadonlyArray2<'py, f64>,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let (left, right) = (snapshot(left)?, snapshot(right)?);
    if left.ncols() != right.ncols() {
        return Err(error("spectral factors use different mode axes"));
    }
    let result = py.detach(move || &left * right.transpose());
    Ok(array(py, result))
}

/// Contract each self-covariance block over matching Cartesian components.
#[pyfunction]
fn covariance_traces<'py>(
    py: Python<'py>,
    factors: PyReadonlyArray2<'py, f64>,
    components: usize,
) -> PyResult<MatrixOutput<'py>> {
    let view = factors.as_array();
    if !matches!(components, 1 | 3) || view.nrows().checked_rem(components) != Some(0) {
        return Err(error("invalid covariance block axes"));
    }
    if view.iter().any(|value| !value.is_finite()) {
        return Err(error("matrix contains nonfinite values"));
    }
    let width = view
        .ncols()
        .checked_mul(components)
        .ok_or_else(|| error("spectral factor shape overflow"))?;
    let features = Mat::from_fn(view.nrows() / components, width, |node, col| {
        view[[node * components + col % components, col / components]]
    });
    let nodes = features.nrows();
    let traces = py.detach(move || {
        let mut values = zeros(nodes, nodes)?;
        matmul(
            MatMut::from_column_major_slice_mut(&mut values, nodes, nodes),
            Accum::Replace,
            &features,
            features.transpose(),
            1.0,
            Par::Seq,
        );
        if values.iter().any(|value| !value.is_finite()) {
            return Err(error("matrix contains nonfinite values"));
        }
        Ok(values)
    })?;
    let array = Array2::from_shape_vec((nodes, nodes).f(), traces)
        .map_err(|_| error("covariance trace shape mismatch"))?;
    Ok(array.into_pyarray(py))
}

#[pyfunction]
fn force_response<'py>(
    py: Python<'py>,
    factors: PyReadonlyArray2<'py, f64>,
    forces: PyReadonlyArray2<'py, f64>,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let (factors, forces) = (snapshot(factors)?, snapshot(forces)?);
    if factors.nrows() != forces.nrows() {
        return Err(error("forces do not match the operator axis"));
    }
    let result = py.detach(move || {
        let projections = factors.transpose() * &forces;
        &factors * &projections
    });
    Ok(array(py, result))
}

#[pyfunction]
fn block_scores<'py>(
    py: Python<'py>,
    covariance: PyReadonlyArray2<'py, f64>,
    components: usize,
    squared: bool,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let covariance = snapshot(covariance)?;
    if !matches!(components, 1 | 3)
        || covariance.nrows() % components != 0
        || covariance.ncols() % components != 0
    {
        return Err(error("invalid covariance block axes"));
    }
    let scores = py.detach(move || {
        Mat::from_fn(
            covariance.nrows() / components,
            covariance.ncols() / components,
            |i, j| {
                let mut score = 0.0;
                for a in 0..components {
                    if squared {
                        for b in 0..components {
                            score += covariance[(i * components + a, j * components + b)].powi(2);
                        }
                    } else {
                        score += covariance[(i * components + a, j * components + a)];
                    }
                }
                if squared {
                    score / components as f64
                } else {
                    score
                }
            },
        )
    });
    Ok(array(py, scores))
}

fn mean_square_block(components: usize, entry: impl Fn(usize, usize) -> f64) -> f64 {
    let mut sum = 0.0;
    for a in 0..components {
        for b in 0..components {
            sum += entry(a, b).powi(2);
        }
    }
    sum / components as f64
}

/// Evaluate isotropic PRS and source self-responses from spectral factors.
///
/// Contract each covariance tile before computing the next one, so the
/// Cartesian scratch space stays bounded for complete and partial spectra.
#[pyfunction]
fn prs_blocks<'py>(
    py: Python<'py>,
    left: PyReadonlyArray2<'py, f64>,
    right: PyReadonlyArray2<'py, f64>,
    components: usize,
) -> PyResult<(MatrixOutput<'py>, VectorOutput<'py, f64>)> {
    let (left, right) = (snapshot(left)?, snapshot(right)?);
    if !matches!(components, 1 | 3)
        || left.nrows() % components != 0
        || right.nrows() % components != 0
        || left.ncols() != right.ncols()
    {
        return Err(error("invalid PRS factor axes"));
    }
    let sources = left.nrows() / components;
    let receivers = right.nrows() / components;
    let (raw, self_response) = py.detach(move || {
        const TILE: usize = 96;
        let mut raw = zeros(sources, receivers)?;
        let mut scratch = Mat::zeros(
            components * sources.min(TILE),
            components * receivers.min(TILE),
        );
        for i in (0..sources).step_by(TILE) {
            let ni = (sources - i).min(TILE);
            let source_factors = left.as_ref().subrows(i * components, ni * components);
            for j in (0..receivers).step_by(TILE) {
                let nj = (receivers - j).min(TILE);
                let receiver_factors = right.as_ref().subrows(j * components, nj * components);
                let mut block =
                    scratch
                        .as_mut()
                        .submatrix_mut(0, 0, ni * components, nj * components);
                matmul(
                    &mut block,
                    Accum::Replace,
                    source_factors,
                    receiver_factors.transpose(),
                    1.0,
                    Par::Seq,
                );
                for u in 0..ni {
                    for v in 0..nj {
                        raw[(i + u) * receivers + j + v] = mean_square_block(components, |a, b| {
                            block[(u * components + a, v * components + b)]
                        });
                    }
                }
            }
        }
        let self_response = snapshot_values((0..sources).map(|node| {
            let row = node * components;
            mean_square_block(components, |a, b| {
                (0..left.ncols())
                    .map(|mode| left[(row + a, mode)] * left[(row + b, mode)])
                    .sum()
            })
        }))?;
        if raw
            .iter()
            .chain(&self_response)
            .any(|value| !value.is_finite())
        {
            return Err(error("perturbation response contains nonfinite values"));
        }
        Ok((raw, self_response))
    })?;
    let raw = Array2::from_shape_vec((sources, receivers), raw)
        .map_err(|_| error("PRS shape mismatch"))?;
    Ok((raw.into_pyarray(py), self_response.into_pyarray(py)))
}

#[pyfunction(signature = (operator, retained, return_transform=false))]
fn relax<'py>(
    py: Python<'py>,
    operator: PyReadonlyArray2<'py, f64>,
    retained: PyReadonlyArray1<'py, i64>,
    return_transform: bool,
) -> PyResult<(MatrixOutput<'py>, Option<MatrixOutput<'py>>)> {
    let operator = snapshot(operator)?;
    let axis = snapshot_values(retained.as_array().iter().copied())?;
    let n = operator.nrows();
    let mut keep = vec![false; n];
    if operator.ncols() != n || axis.is_empty() {
        return Err(error(
            "relaxation requires a square operator and retained degrees of freedom",
        ));
    }
    for &index in &axis {
        if index < 0 || index as usize >= n || keep[index as usize] {
            return Err(error(
                "retained degrees of freedom must be unique and in bounds",
            ));
        }
        keep[index as usize] = true;
    }
    let (result, transform) = py.detach(move || {
        let environment: Vec<_> = (0..n).filter(|i| !keep[*i]).collect();
        let (r, m) = (axis.len(), environment.len());
        let retained = Mat::from_fn(r, r, |i, j| operator[(axis[i] as usize, axis[j] as usize)]);
        if m == 0 {
            return Ok((retained, return_transform.then(|| Mat::zeros(0, r))));
        }
        let env = Mat::from_fn(m, m, |i, j| operator[(environment[i], environment[j])]);
        let cross = Mat::from_fn(r, m, |i, j| operator[(axis[i] as usize, environment[j])]);
        let eig = env
            .as_ref()
            .self_adjoint_eigen(Side::Lower)
            .map_err(|_| error("environment eigensolver did not converge"))?;
        let values = eig.S().column_vector();
        let projections = &cross * eig.U();
        let scale = operator.as_ref().norm_max();
        let tolerance = 32.0 * f64::EPSILON * n as f64 * scale;
        for j in 0..m {
            if values[j] < -tolerance {
                return Err(error("environment block is indefinite"));
            }
            if values[j] <= tolerance && (0..r).any(|i| projections[(i, j)].abs() > tolerance) {
                return Err(error(
                    "retained nodes couple to an unresolved environment null mode",
                ));
            }
        }
        let scaled = Mat::from_fn(m, r, |i, j| {
            if values[i] > tolerance {
                -projections[(j, i)] / values[i]
            } else {
                0.0
            }
        });
        let transform = eig.U() * &scaled;
        // Evaluate [I; T]^T H [I; T]. The residual term cancels the
        // first-order error from the approximate environment solve.
        let env_action = &env * &transform;
        let residual = Mat::from_fn(m, r, |i, j| env_action[(i, j)] + cross[(j, i)]);
        let cross_energy = &cross * &transform;
        let residual_energy = transform.transpose() * &residual;
        let matrix = Mat::from_fn(r, r, |i, j| {
            let forward = cross_energy[(i, j)] + residual_energy[(i, j)];
            let reverse = cross_energy[(j, i)] + residual_energy[(j, i)];
            retained[(i, j)] + 0.5 * (forward + reverse)
        });
        Ok((matrix, return_transform.then_some(transform)))
    })?;
    Ok((array(py, result), transform.map(|matrix| array(py, matrix))))
}

#[pyfunction]
fn project<'py>(
    py: Python<'py>,
    operator: PyReadonlyArray2<'py, f64>,
    basis: PyReadonlyArray2<'py, f64>,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let (operator, basis) = (snapshot(operator)?, snapshot(basis)?);
    if operator.nrows() != operator.ncols() || operator.nrows() != basis.nrows() {
        return Err(error("projection axes do not match"));
    }
    let result = py.detach(move || {
        let matrix = basis.transpose() * (&operator * &basis);
        Mat::from_fn(matrix.nrows(), matrix.ncols(), |i, j| {
            0.5 * (matrix[(i, j)] + matrix[(j, i)])
        })
    });
    Ok(array(py, result))
}

// Rectangular shortest-augmenting-path assignment. Rows must not outnumber columns.
fn minimum_assignment(cost: &Mat<f64>) -> Vec<i64> {
    let (n, m) = (cost.nrows(), cost.ncols());
    let mut row_potential = vec![0.0; n + 1];
    let mut col_potential = vec![0.0; m + 1];
    let mut matched = vec![0; m + 1];
    let mut previous = vec![0; m + 1];
    for row in 1..=n {
        matched[0] = row;
        let mut column = 0;
        let mut visited = vec![false; m + 1];
        let mut slack = vec![f64::INFINITY; m + 1];
        loop {
            visited[column] = true;
            let source = matched[column];
            let (mut step, mut next) = (f64::INFINITY, 0);
            for j in 1..=m {
                if visited[j] {
                    continue;
                }
                let distance = cost[(source - 1, j - 1)] - row_potential[source] - col_potential[j];
                if distance < slack[j] {
                    slack[j] = distance;
                    previous[j] = column;
                }
                if slack[j] < step {
                    step = slack[j];
                    next = j;
                }
            }
            for j in 0..=m {
                if visited[j] {
                    row_potential[matched[j]] += step;
                    col_potential[j] -= step;
                } else {
                    slack[j] -= step;
                }
            }
            column = next;
            if matched[column] == 0 {
                break;
            }
        }
        loop {
            let prior = previous[column];
            matched[column] = matched[prior];
            column = prior;
            if column == 0 {
                break;
            }
        }
    }
    let mut result = vec![0; n];
    for (column, &row) in matched.iter().enumerate().skip(1) {
        if row > 0 {
            result[row - 1] = (column - 1) as i64;
        }
    }
    result
}

#[pyfunction]
fn match_modes<'py>(
    py: Python<'py>,
    reference: PyReadonlyArray2<'py, f64>,
    candidate: PyReadonlyArray2<'py, f64>,
) -> PyResult<(VectorOutput<'py, i64>, VectorOutput<'py, f64>)> {
    let (reference, candidate) = (snapshot(reference)?, snapshot(candidate)?);
    if reference.nrows() != candidate.nrows() || reference.ncols() > candidate.ncols() {
        return Err(error("incompatible mode matching axes"));
    }
    let (indices, scores) = py.detach(move || {
        let mut cost = reference.transpose() * candidate;
        for j in 0..cost.ncols() {
            for i in 0..cost.nrows() {
                cost[(i, j)] = -cost[(i, j)].abs();
            }
        }
        let indices = minimum_assignment(&cost);
        let scores = indices
            .iter()
            .enumerate()
            .map(|(i, &j)| -cost[(i, j as usize)])
            .collect::<Vec<_>>();
        (indices, scores)
    });
    Ok((indices.into_pyarray(py), scores.into_pyarray(py)))
}

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(pocket_statistics, m)?)?;
    m.add_function(wrap_pyfunction!(edge_operator, m)?)?;
    m.add_function(wrap_pyfunction!(eigh, m)?)?;
    m.add_function(wrap_pyfunction!(covariance, m)?)?;
    m.add_function(wrap_pyfunction!(covariance_traces, m)?)?;
    m.add_function(wrap_pyfunction!(force_response, m)?)?;
    m.add_function(wrap_pyfunction!(block_scores, m)?)?;
    m.add_function(wrap_pyfunction!(prs_blocks, m)?)?;
    m.add_function(wrap_pyfunction!(relax, m)?)?;
    m.add_function(wrap_pyfunction!(project, m)?)?;
    m.add_function(wrap_pyfunction!(match_modes, m)?)?;
    Ok(())
}
