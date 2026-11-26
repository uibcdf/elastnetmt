//! Unshifted Lanczos with a retained Ritz basis and explicit rigid deflation.

use super::{append_orthogonal, initial_basis, invalid, IterationWork, Request, ScaledOperator};
use faer::linalg::matmul::dot::inner_prod;
use faer::{ColRef, Conj, Mat, Side};
use pyo3::PyResult;

pub(super) struct RitzPairs {
    pub(super) values: Vec<f64>,
    pub(super) vectors: Mat<f64>,
}

fn dot(left: &[f64], right: &[f64]) -> f64 {
    inner_prod(
        ColRef::from_slice(left).transpose(),
        Conj::No,
        ColRef::from_slice(right),
        Conj::No,
    )
}

fn subtract(vector: &mut [f64], direction: &[f64], coefficient: f64) {
    for (x, &u) in vector.iter_mut().zip(direction) {
        *x -= coefficient * u;
    }
}

fn project_out(vector: &mut [f64], directions: &Mat<f64>) {
    for column in 0..directions.ncols() {
        let direction = directions.col_as_slice(column);
        let coefficient = dot(direction, vector);
        subtract(vector, direction, coefficient);
    }
}

fn norm(vector: &[f64]) -> f64 {
    ColRef::from_slice(vector).norm_l2()
}

fn normalize(vector: &mut [f64], length: f64) {
    let reciprocal = length.recip();
    for value in vector {
        *value *= reciprocal;
    }
}

fn apply(operator: &ScaledOperator, vector: &[f64], output: &mut [f64]) {
    output.fill(0.0);
    let lower = operator.lower.as_ref();
    for (j, &xj) in vector.iter().enumerate() {
        let values = lower.val_of_col(j);
        let mut sum = values[0] * xj;
        for (i, &value) in lower.row_idx_of_col(j).skip(1).zip(&values[1..]) {
            output[i] += value * xj;
            sum += value * vector[i];
        }
        output[j] += sum;
    }
}

pub(super) fn rigid_basis(
    dim: usize,
    components: usize,
    nullity: usize,
    coordinates: Option<&[[f64; 3]]>,
) -> Option<Mat<f64>> {
    if (components, nullity) == (1, 1) {
        return Some(Mat::full(dim, 1, (dim as f64).sqrt().recip()));
    }
    if components != 3 || !matches!(nullity, 3 | 6) || (nullity == 6 && coordinates.is_none()) {
        return None;
    }
    let center = coordinates.map(|points| {
        let mut sum = [0.0; 3];
        for point in points {
            for a in 0..3 {
                sum[a] += point[a];
            }
        }
        sum.map(|x| x / points.len() as f64)
    });
    let candidates = Mat::from_fn(dim, nullity, |row, column| {
        let axis = row % 3;
        if column < 3 {
            return f64::from(axis == column);
        }
        let [x, y, z] =
            std::array::from_fn(|i| coordinates.unwrap()[row / 3][i] - center.unwrap()[i]);
        [[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]][column - 3][axis]
    });
    let mut basis = Mat::<f64>::zeros(dim, nullity);
    (append_orthogonal(&mut basis, 0, &candidates) == nullity).then_some(basis)
}

fn independent_direction(
    vector: &mut [f64],
    seed: &[f64],
    offset: usize,
    rigid: &Mat<f64>,
    basis: &Mat<f64>,
    used: usize,
    roundoff: f64,
) -> bool {
    vector.copy_from_slice(seed);
    vector.rotate_left(offset % vector.len());
    for _ in 0..2 {
        for column in 0..used {
            let direction = basis.col_as_slice(column);
            let coefficient = dot(direction, vector);
            subtract(vector, direction, coefficient);
        }
        project_out(vector, rigid);
    }
    let length = norm(vector);
    if !length.is_finite() || length <= roundoff {
        return false;
    }
    normalize(vector, length);
    true
}

pub(super) fn propose(
    operator: &ScaledOperator,
    request: &Request,
    rigid: &Mat<f64>,
    work: &mut IterationWork,
    roundoff: f64,
) -> PyResult<RitzPairs> {
    let n = operator.lower.nrows();
    let k = request.modes;
    let width = k
        .saturating_mul(2)
        .saturating_add(8)
        .max(32)
        .min(n - rigid.ncols());
    let retain = (k + 5).min(width - 1);
    let mut basis = Mat::<f64>::zeros(n, width);
    let mut projection = Mat::<f64>::zeros(width, width);
    let seed = initial_basis(n, 1).col_as_slice(0).to_vec();
    let mut next = vec![0.0; n];
    let mut residual = vec![0.0; n];
    if !independent_direction(&mut next, &seed, 0, rigid, &basis, 0, roundoff) {
        return Err(invalid(
            "direct Lanczos could not initialize its positive subspace",
        ));
    }
    let mut kept = 0;
    while work.passes < request.max_iterations {
        work.passes += 1;
        let mut tail = 0.0;
        for column in kept..width {
            basis.col_as_slice_mut(column).copy_from_slice(&next);
            apply(operator, &next, &mut residual);
            work.operator_applications += 1;
            project_out(&mut residual, rigid);
            let before = norm(&residual);
            for i in 0..=column {
                let direction = basis.col_as_slice(i);
                let coefficient = dot(direction, &residual);
                projection[(column, i)] = coefficient;
                subtract(&mut residual, direction, coefficient);
            }
            if norm(&residual) < 0.5 * before {
                for i in 0..=column {
                    let direction = basis.col_as_slice(i);
                    let correction = dot(direction, &residual);
                    projection[(column, i)] += correction;
                    subtract(&mut residual, direction, correction);
                }
            }
            // The Krylov subtraction can reintroduce roundoff along the
            // removed rigid directions before the next normalization.
            project_out(&mut residual, rigid);
            tail = norm(&residual);
            if !tail.is_finite() {
                return Err(invalid("direct Lanczos produced a nonfinite residual"));
            }
            if tail > roundoff {
                next.copy_from_slice(&residual);
                normalize(&mut next, tail);
            } else if column + 1 < width
                && !independent_direction(
                    &mut next,
                    &seed,
                    work.operator_applications,
                    rigid,
                    &basis,
                    column + 1,
                    roundoff,
                )
            {
                return Err(invalid(
                    "direct Lanczos could not extend its positive subspace",
                ));
            }
        }
        let ritz = projection
            .as_ref()
            .self_adjoint_eigen(Side::Lower)
            .map_err(|_| invalid("direct Lanczos projected eigensolve failed"))?;
        let values = ritz.S().column_vector();
        let transform = ritz.U();
        if (0..k).all(|i| {
            tail * transform[(width - 1, i)].abs()
                <= 0.75 * (request.tolerance * values[i]).max(roundoff)
        }) {
            return Ok(RitzPairs {
                values: (0..=k).map(|i| values[i]).collect(),
                vectors: &basis * transform.subcols(0, k + 1),
            });
        }
        if tail <= roundoff {
            return Err(invalid("direct Lanczos exhausted its positive subspace"));
        }
        let rotated = &basis * transform.subcols(0, retain);
        for j in 0..retain {
            basis
                .col_as_slice_mut(j)
                .copy_from_slice(rotated.col_as_slice(j));
            projection.col_as_slice_mut(j).fill(0.0);
            projection[(j, j)] = values[j];
        }
        kept = retain;
    }
    Err(invalid(
        "direct Lanczos exhausted max_iterations before convergence",
    ))
}
