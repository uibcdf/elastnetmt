//! Hessian contributions of harmonic internal coordinates at their reference values.
use numpy::PyReadonlyArray2;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::ops::{Add, Div, Mul, Sub};

const WIDTH: usize = 12;
const LINEAR_TOLERANCE: f64 = 32.0 * f64::EPSILON;

#[derive(Clone, Copy)]
struct Derivative {
    value: f64,
    gradient: [f64; WIDTH],
}

impl Derivative {
    fn variable(value: f64, component: usize) -> Self {
        let mut gradient = [0.0; WIDTH];
        gradient[component] = 1.0;
        Self { value, gradient }
    }

    fn constant(value: f64) -> Self {
        Self {
            value,
            gradient: [0.0; WIDTH],
        }
    }

    fn sqrt(self) -> Self {
        let value = self.value.sqrt();
        Self {
            value,
            gradient: self.gradient.map(|x| x / (2.0 * value)),
        }
    }

    fn sin(self) -> Self {
        Self {
            value: self.value.sin(),
            gradient: self.gradient.map(|x| x * self.value.cos()),
        }
    }

    fn atan2(self, rhs: Self) -> Self {
        let denom = self.value * self.value + rhs.value * rhs.value;
        Self {
            value: self.value.atan2(rhs.value),
            gradient: std::array::from_fn(|i| {
                (rhs.value * self.gradient[i] - self.value * rhs.gradient[i]) / denom
            }),
        }
    }
}

impl Add for Derivative {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self {
            value: self.value + rhs.value,
            gradient: std::array::from_fn(|i| self.gradient[i] + rhs.gradient[i]),
        }
    }
}

impl Sub for Derivative {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self {
            value: self.value - rhs.value,
            gradient: std::array::from_fn(|i| self.gradient[i] - rhs.gradient[i]),
        }
    }
}

impl Mul for Derivative {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self {
            value: self.value * rhs.value,
            gradient: std::array::from_fn(|i| {
                self.gradient[i].mul_add(rhs.value, self.value * rhs.gradient[i])
            }),
        }
    }
}

impl Div for Derivative {
    type Output = Self;
    #[expect(
        clippy::suspicious_arithmetic_impl,
        reason = "the gradient follows the quotient rule"
    )]
    fn div(self, rhs: Self) -> Self {
        let value = self.value / rhs.value;
        Self {
            value,
            gradient: std::array::from_fn(|i| {
                (self.gradient[i] - value * rhs.gradient[i]) / rhs.value
            }),
        }
    }
}

type Vector = [Derivative; 3];

fn difference(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[i] - b[i])
}

fn dot(a: Vector, b: Vector) -> Derivative {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: Vector, b: Vector) -> Vector {
    std::array::from_fn(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
}

fn norm(a: Vector) -> Derivative {
    dot(a, a).sqrt()
}

fn is_linear(normal_squared: Derivative, projection: Derivative) -> bool {
    normal_squared.value.sqrt() <= LINEAR_TOLERANCE * projection.value.abs()
}

fn coordinate_derivatives(points: &[Vector], kind: u8) -> PyResult<(Vector, usize)> {
    let first = difference(points[1], points[0]);
    if kind == 0 {
        return Ok(([norm(first); 3], 1));
    }
    let second = difference(points[2], points[1]);
    let n = cross(first, second);
    let value = match kind {
        1 => {
            let along = dot(first, second);
            let normal_squared = dot(n, n);
            if along.value != 0.0 && is_linear(normal_squared, along) {
                // At a linear angle the squared angular displacement is the
                // squared norm of the variation of the unit-bond cross product.
                let denominator = norm(first) * norm(second);
                return Ok((n.map(|component| component / denominator), 3));
            }
            normal_squared
                .sqrt()
                .atan2(Derivative::constant(0.0) - along)
        }
        2 => {
            let third = difference(points[3], points[2]);
            let next = cross(second, third);
            if is_linear(dot(n, n), dot(first, second))
                || is_linear(dot(next, next), dot(second, third))
            {
                return Err(PyValueError::new_err(
                    "torsion requires two defined bond planes",
                ));
            }
            (dot(cross(n, next), second) / norm(second)).atan2(dot(n, next))
        }
        // Discrete curvature: turn between forward bonds, divided by mean length.
        _ => {
            let turn = norm(n).atan2(dot(first, second));
            Derivative::constant(4.0) * (Derivative::constant(0.5) * turn).sin()
                / (norm(first) + norm(second))
        }
    };
    Ok(([value; 3], 1))
}

struct InternalHessian {
    coordinates: Vec<f64>,
    data: Vec<f64>,
    dim: usize,
}

impl InternalHessian {
    fn snapshot(
        matrix: PyReadonlyArray2<'_, f64>,
        coordinates: PyReadonlyArray2<'_, f64>,
    ) -> PyResult<Self> {
        let coords = coordinates.as_array();
        let dim = coords.nrows() * 3;
        let input = matrix.as_array();
        if coords.ncols() != 3 || input.shape() != [dim, dim] {
            return Err(PyValueError::new_err(
                "internal term coordinates do not match the Hessian",
            ));
        }
        Ok(Self {
            coordinates: crate::snapshot_values(coords.iter().copied())?,
            data: crate::snapshot_values(input.iter().copied())?,
            dim,
        })
    }

    fn add(&mut self, kind: u8, axis: &[usize], weight: f64) -> PyResult<()> {
        let mut points = [[Derivative::constant(0.0); 3]; 4];
        for (i, (&atom, point)) in axis.iter().zip(&mut points).enumerate() {
            *point = std::array::from_fn(|k| {
                Derivative::variable(self.coordinates[3 * atom + k], 3 * i + k)
            });
        }
        let (derivatives, count) = coordinate_derivatives(&points, kind)?;
        for term in &derivatives[..count] {
            let gradient = term.gradient;
            if !gradient.iter().all(|x| x.is_finite()) {
                return Err(PyValueError::new_err(
                    "harmonic internal coordinate has undefined derivative",
                ));
            }
            for (i, &a) in axis.iter().enumerate() {
                for (j, &b) in axis.iter().enumerate() {
                    for x in 0..3 {
                        for y in 0..3 {
                            self.data[(3 * a + x) * self.dim + 3 * b + y] +=
                                weight * gradient[3 * i + x] * gradient[3 * j + y];
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn finish(self) -> PyResult<Self> {
        if !self.data.iter().all(|value| value.is_finite()) {
            return Err(PyValueError::new_err(
                "internal terms exceed the numerical range",
            ));
        }
        Ok(self)
    }
}

#[pyfunction]
fn add_internal_terms<'py>(
    py: Python<'py>,
    matrix: PyReadonlyArray2<'py, f64>,
    coordinates: PyReadonlyArray2<'py, f64>,
    terms: Vec<(u8, Vec<usize>, f64)>,
) -> PyResult<Bound<'py, numpy::PyArray2<f64>>> {
    let mut hessian = InternalHessian::snapshot(matrix, coordinates)?;
    let n = hessian.dim / 3;
    let result = py.detach(move || {
        for (kind, axis, weight) in terms {
            let expected = match kind {
                0 => 2,
                1 | 3 => 3,
                2 => 4,
                _ => 0,
            };
            if expected == 0
                || axis.len() != expected
                || axis
                    .iter()
                    .enumerate()
                    .any(|(i, &a)| a >= n || axis[..i].contains(&a))
                || weight <= 0.0
                || !weight.is_finite()
            {
                return Err(PyValueError::new_err("invalid internal harmonic term"));
            }
            hessian.add(kind, &axis, weight)?;
        }
        hessian.finish()
    })?;
    crate::output(py, result.dim, result.data)
}

#[pyfunction]
fn add_tensorial_terms<'py>(
    py: Python<'py>,
    matrix: PyReadonlyArray2<'py, f64>,
    coordinates: PyReadonlyArray2<'py, f64>,
    edges: PyReadonlyArray2<'py, i64>,
    quartets: PyReadonlyArray2<'py, i64>,
    bending: f64,
    twist: f64,
) -> PyResult<Bound<'py, numpy::PyArray2<f64>>> {
    let mut hessian = InternalHessian::snapshot(matrix, coordinates)?;
    let n = hessian.dim / 3;
    let edges = edges.as_array();
    let quartets = quartets.as_array();
    if edges.ncols() != 2
        || quartets.ncols() != 4
        || [bending, twist]
            .iter()
            .any(|weight| !weight.is_finite() || *weight < 0.0)
    {
        return Err(PyValueError::new_err(
            "invalid tensorial model axes or weights",
        ));
    }
    let edges = if bending > 0.0 {
        crate::snapshot_values(edges.outer_iter().map(|row| [row[0], row[1]]))?
    } else {
        Vec::new()
    };
    let quartets = if twist > 0.0 {
        crate::snapshot_values(
            quartets
                .outer_iter()
                .map(|row| [row[0], row[1], row[2], row[3]]),
        )?
    } else {
        Vec::new()
    };
    let result = py.detach(move || {
        if bending > 0.0 {
            let mut neighbors = vec![Vec::new(); n];
            for [i, j] in edges {
                if i < 0 || i >= j || j >= n as i64 {
                    return Err(PyValueError::new_err("invalid tensorial contact"));
                }
                neighbors[i as usize].push(j as usize);
                neighbors[j as usize].push(i as usize);
            }
            for (center, row) in neighbors.iter_mut().enumerate() {
                row.sort_unstable();
                if row.windows(2).any(|pair| pair[0] == pair[1]) {
                    return Err(PyValueError::new_err("duplicate tensorial contact"));
                }
                for (i, &left) in row.iter().enumerate() {
                    for &right in &row[i + 1..] {
                        hessian.add(1, &[left, center, right], bending)?;
                    }
                }
            }
        }
        for quartet in quartets {
            if quartet
                .iter()
                .enumerate()
                .any(|(i, &node)| node < 0 || node >= n as i64 || quartet[..i].contains(&node))
            {
                return Err(PyValueError::new_err("invalid tensorial twist quartet"));
            }
            let axis = quartet.map(|node| node as usize);
            hessian.add(2, &axis, twist)?;
        }
        hessian.finish()
    })?;
    crate::output(py, result.dim, result.data)
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(add_internal_terms, module)?)?;
    module.add_function(wrap_pyfunction!(add_tensorial_terms, module)?)?;
    Ok(())
}
