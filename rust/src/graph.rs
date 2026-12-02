//! Random walks and mechanical bridging on undirected weighted graphs.
use faer::prelude::Solve;
use faer::sparse::{SparseColMat, Triplet};
use faer::{Mat, Side};
use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::analysis::{snapshot, spring_snapshot};
use crate::{snapshot_values, zeros};

struct Graph {
    adjacency: Vec<Vec<(usize, f64)>>,
    labels: Vec<usize>,
    components: Vec<Vec<usize>>,
}

impl Graph {
    fn new(n: usize, edges: &[crate::analysis::Spring]) -> Self {
        let mut adjacency = vec![Vec::new(); n];
        for edge in edges.iter().filter(|edge| edge.weight > 0.0) {
            adjacency[edge.source].push((edge.target, edge.weight));
            adjacency[edge.target].push((edge.source, edge.weight));
        }
        let mut components = Vec::new();
        let mut labels = vec![usize::MAX; n];
        for start in 0..n {
            if labels[start] != usize::MAX {
                continue;
            }
            let label = components.len();
            labels[start] = label;
            let mut nodes = vec![start];
            let mut next = 0;
            while next < nodes.len() {
                for &(other, _) in &adjacency[nodes[next]] {
                    if labels[other] == usize::MAX {
                        labels[other] = label;
                        nodes.push(other);
                    }
                }
                next += 1;
            }
            components.push(nodes);
        }
        Self {
            adjacency,
            labels,
            components,
        }
    }
}

type Times = (Vec<f64>, Vec<f64>, Vec<i64>);

fn walk_times(graph: Graph, sources: Vec<usize>, receivers: Vec<usize>) -> PyResult<Times> {
    let invalid = |message| PyValueError::new_err(message);
    let cols = receivers.len();
    let mut hit = zeros(sources.len(), cols)?;
    hit.fill(f64::INFINITY);
    let mut commute = hit.clone();
    let mut by_source = vec![Vec::new(); graph.components.len()];
    let mut by_receiver = by_source.clone();
    for (index, &node) in sources.iter().enumerate() {
        by_source[graph.labels[node]].push((index, node));
    }
    for (index, &node) in receivers.iter().enumerate() {
        by_receiver[graph.labels[node]].push((index, node));
    }
    let mut local = vec![0; graph.labels.len()];
    for (label, nodes) in graph.components.iter().enumerate() {
        let rows = &by_source[label];
        let columns = &by_receiver[label];
        if rows.is_empty() || columns.is_empty() {
            continue;
        }
        let size = nodes.len() - 1;
        if size == 0 {
            for &(i, _) in rows {
                for &(j, _) in columns {
                    hit[i * cols + j] = 0.0;
                    commute[i * cols + j] = 0.0;
                }
            }
            continue;
        }
        // Use the last node as a common ground. Its inverse row and column
        // are zero. The same factorization serves every queried node.
        for (i, &node) in nodes.iter().enumerate() {
            local[node] = i;
        }
        let scale = nodes
            .iter()
            .flat_map(|&node| &graph.adjacency[node])
            .map(|&(_, weight)| weight)
            .fold(0.0, f64::max);
        let mut degree = vec![0.0; nodes.len()];
        let mut entries = Vec::new();
        for (j, &node) in nodes.iter().enumerate() {
            for &(other, weight) in &graph.adjacency[node] {
                let weight = weight / scale;
                degree[j] += weight;
                let i = local[other];
                if j < i && i < size {
                    entries.push(Triplet::new(i, j, -weight));
                }
            }
            if j < size {
                entries.push(Triplet::new(j, j, degree[j]));
            }
        }
        let volume: f64 = degree.iter().sum();
        let grounded = SparseColMat::try_new_from_triplets(size, size, &entries)
            .map_err(|_| invalid("grounded graph assembly failed"))?;
        let factor = grounded
            .sp_cholesky(Side::Lower)
            .map_err(|_| invalid("grounded graph could not be factored"))?;
        let potential = factor.solve(Mat::from_fn(size, 1, |i, _| degree[i]));
        let mut diagonal = vec![f64::NAN; size + 1];
        diagonal[size] = 0.0;
        let mut rhs = Mat::<f64>::zeros(size, 1);
        for &(j, target) in columns {
            let b = local[target];
            rhs.fill(0.0);
            if b < size {
                rhs[(b, 0)] = 1.0;
                factor.solve_in_place(&mut rhs);
                diagonal[b] = rhs[(b, 0)];
            }
            for &(i, source) in rows {
                let a = local[source];
                let cross = if a < size { rhs[(a, 0)] } else { 0.0 };
                let ga = if a < size { potential[(a, 0)] } else { 0.0 };
                let gb = if b < size { potential[(b, 0)] } else { 0.0 };
                let index = i * cols + j;
                // First passage H(a,b) via a shared grounded inverse G.
                hit[index] = volume * (diagonal[b] - cross) + ga - gb;
                commute[index] = volume * (diagonal[b] - 2.0 * cross);
            }
        }
        for &(i, source) in rows {
            let a = local[source];
            if diagonal[a].is_nan() {
                rhs.fill(0.0);
                rhs[(a, 0)] = 1.0;
                factor.solve_in_place(&mut rhs);
                diagonal[a] = rhs[(a, 0)];
            }
            for &(j, target) in columns {
                let index = i * cols + j;
                commute[index] += volume * diagonal[a];
                if !hit[index].is_finite() || !commute[index].is_finite() {
                    return Err(invalid("passage time exceeds the numerical range"));
                }
                if source == target {
                    hit[index] = 0.0;
                    commute[index] = 0.0;
                } else if hit[index] < 1.0 - 1e-8 || commute[index] < 2.0 - 1e-8 {
                    return Err(invalid(
                        "grounded solve produced an inaccurate passage time",
                    ));
                } else {
                    hit[index] = hit[index].max(1.0);
                    commute[index] = commute[index].max(2.0);
                }
            }
        }
    }
    Ok((
        hit,
        commute,
        graph.labels.into_iter().map(|i| i as i64).collect(),
    ))
}

type WalkOutput<'py> = (
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray1<i64>>,
);

#[pyfunction]
fn passage_times<'py>(
    py: Python<'py>,
    n_nodes: usize,
    edges: PyReadonlyArray2<'py, i64>,
    weights: PyReadonlyArray1<'py, f64>,
    sources: PyReadonlyArray1<'py, i64>,
    receivers: PyReadonlyArray1<'py, i64>,
) -> PyResult<WalkOutput<'py>> {
    let edges = spring_snapshot(n_nodes, edges, None, weights, 1)?;
    let axis = |indices: PyReadonlyArray1<'py, i64>| {
        let values = indices.as_array();
        if values
            .iter()
            .any(|&node| node < 0 || node as usize >= n_nodes)
        {
            return Err(PyValueError::new_err("invalid walk node index"));
        }
        snapshot_values(values.iter().map(|&node| node as usize))
    };
    let sources = axis(sources)?;
    let receivers = axis(receivers)?;
    let shape = (sources.len(), receivers.len());
    let (hit, commute, labels) =
        py.detach(move || walk_times(Graph::new(n_nodes, &edges), sources, receivers))?;
    let matrix = |data| {
        Array2::from_shape_vec(shape, data)
            .map(|a| a.into_pyarray(py))
            .map_err(|_| PyValueError::new_err("invalid walk output shape"))
    };
    Ok((matrix(hit)?, matrix(commute)?, labels.into_pyarray(py)))
}

fn transfer(a: f64, b: f64, c: f64, delta_b: f64, delta_cross: f64) -> f64 {
    let receiver = -delta_b * (2.0 + delta_b / b);
    let source = a - c * (c / b);
    let cross = delta_cross - delta_b * (c / b);
    if receiver <= 0.0 || source <= 32.0 * f64::EPSILON * a {
        return f64::NAN;
    }
    let squared = (cross / source.sqrt() / receiver.sqrt()).powi(2);
    if squared >= 1.0 {
        return f64::NAN;
    }
    -0.5 * (-squared).ln_1p()
}

#[pyfunction]
fn entropy_transfer<'py>(
    py: Python<'py>,
    factors: PyReadonlyArray2<'py, f64>,
    eigenvalues: PyReadonlyArray1<'py, f64>,
    pairs: PyReadonlyArray2<'py, i64>,
    lags: PyReadonlyArray1<'py, f64>,
) -> PyResult<(Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<f64>>)> {
    let factors = snapshot(factors)?;
    let eigenvalues = snapshot_values(eigenvalues.as_array().iter().copied())?;
    let pairs = pairs.as_array();
    let lags = snapshot_values(lags.as_array().iter().copied())?;
    if pairs.ncols() != 2
        || eigenvalues.len() != factors.ncols()
        || eigenvalues.iter().any(|&v| !v.is_finite() || v <= 0.0)
        || lags.iter().any(|&v| !v.is_finite() || v < 0.0)
        || pairs
            .iter()
            .any(|&i| i < 0 || i as usize >= factors.nrows())
    {
        return Err(PyValueError::new_err("invalid entropy transfer axes"));
    }
    let pairs: Vec<_> = pairs
        .rows()
        .into_iter()
        .map(|row| (row[0] as usize, row[1] as usize))
        .collect();
    let shape = (pairs.len(), lags.len());
    let (forward, reverse) = py.detach(move || {
        let mut forward = zeros(shape.0, shape.1)?;
        let mut reverse = zeros(shape.0, shape.1)?;
        let variance: Vec<f64> = (0..factors.nrows())
            .map(|i| {
                (0..eigenvalues.len())
                    .map(|k| factors[(i, k)].powi(2))
                    .sum()
            })
            .collect();
        let covariance: Vec<f64> = pairs
            .iter()
            .map(|&(i, j)| {
                (0..eigenvalues.len())
                    .map(|k| factors[(i, k)] * factors[(j, k)])
                    .sum()
            })
            .collect();
        let mut delta = vec![0.0; eigenvalues.len()];
        let mut diagonal = vec![0.0; factors.nrows()];
        for (t, lag) in lags.into_iter().enumerate() {
            for (d, &value) in delta.iter_mut().zip(&eigenvalues) {
                *d = (-value * lag).exp_m1();
            }
            for (i, value) in diagonal.iter_mut().enumerate() {
                *value = delta
                    .iter()
                    .enumerate()
                    .map(|(k, d)| factors[(i, k)].powi(2) * d)
                    .sum();
            }
            for (p, &(i, j)) in pairs.iter().enumerate() {
                let (a, b, c) = (variance[i], variance[j], covariance[p]);
                let index = p * shape.1 + t;
                if a == 0.0 || b == 0.0 {
                    forward[index] = f64::NAN;
                    reverse[index] = f64::NAN;
                } else if i != j {
                    let cross: f64 = delta
                        .iter()
                        .enumerate()
                        .map(|(k, d)| factors[(i, k)] * factors[(j, k)] * d)
                        .sum();
                    if lag == 0.0 {
                        // The zero-lag limit is zero for nonsingular conditioning.
                        if a - c * (c / b) <= 32.0 * f64::EPSILON * a
                            || b - c * (c / a) <= 32.0 * f64::EPSILON * b
                        {
                            forward[index] = f64::NAN;
                            reverse[index] = f64::NAN;
                        }
                    } else {
                        forward[index] = transfer(a, b, c, diagonal[j], cross);
                        reverse[index] = transfer(b, a, c, diagonal[i], cross);
                    }
                }
            }
        }
        Ok::<_, PyErr>((forward, reverse))
    })?;
    let array = |data| {
        Array2::from_shape_vec(shape, data)
            .map(|a| a.into_pyarray(py))
            .map_err(|_| PyValueError::new_err("invalid entropy output shape"))
    };
    Ok((array(forward)?, array(reverse)?))
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(passage_times, module)?)?;
    module.add_function(wrap_pyfunction!(entropy_transfer, module)?)?;
    module.add_function(wrap_pyfunction!(bridging_traces, module)?)
}

fn inverse_spectral_trace(
    laplacian: &mut Mat<f64>,
    degree: &mut [f64],
    edges: &[(crate::analysis::Spring, bool)],
    site: Option<usize>,
    modes: Option<usize>,
) -> PyResult<(f64, usize)> {
    let active = |(edge, protected): &&(crate::analysis::Spring, bool)| {
        *protected || (site != Some(edge.source) && site != Some(edge.target))
    };
    degree.fill(0.0);
    for (edge, _) in edges.iter().filter(active) {
        degree[edge.source] += edge.weight;
        degree[edge.target] += edge.weight;
    }
    laplacian.fill(0.0);
    for (index, value) in degree.iter_mut().enumerate() {
        if *value > 0.0 {
            laplacian[(index, index)] = 1.0;
            *value = value.sqrt();
        }
    }
    for (edge, _) in edges.iter().filter(active) {
        laplacian[(edge.target, edge.source)] -=
            edge.weight / degree[edge.source] / degree[edge.target];
    }
    let values = laplacian
        .as_ref()
        .self_adjoint_eigenvalues(Side::Lower)
        .map_err(|_| PyValueError::new_err("normalized Laplacian eigensolver did not converge"))?;
    let max_value = values.last().copied().unwrap_or(0.0).max(1.0);
    let tolerance = 32.0 * f64::EPSILON * values.len() as f64 * max_value;
    let nullity = values.partition_point(|value| *value <= tolerance);
    let trace = values[nullity..]
        .iter()
        .take(modes.unwrap_or(values.len()))
        .map(|value| value.recip())
        .sum();
    Ok((trace, nullity))
}

type BridgingOutput<'py> = (
    f64,
    usize,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<i64>>,
);

#[pyfunction]
fn bridging_traces<'py>(
    py: Python<'py>,
    n_nodes: usize,
    pairs: PyReadonlyArray2<'py, i64>,
    weights: PyReadonlyArray1<'py, f64>,
    protected: PyReadonlyArray1<'py, u8>,
    sites: PyReadonlyArray1<'py, i64>,
    modes: Option<usize>,
) -> PyResult<BridgingOutput<'py>> {
    let weight_count = weights.as_array().len();
    let edges = spring_snapshot(n_nodes, pairs, None, weights, 1)?;
    let flags = protected.as_array();
    let sites = sites.as_array();
    if n_nodes == 0
        || edges.len() != weight_count
        || flags.len() != edges.len()
        || flags.iter().any(|&value| value > 1)
        || sites
            .iter()
            .any(|&site| site < 0 || site as usize >= n_nodes)
        || modes == Some(0)
    {
        return Err(PyValueError::new_err(
            "invalid bridging graph or trace window",
        ));
    }
    let max_weight = edges.iter().map(|edge| edge.weight).fold(0.0, f64::max);
    let edges: Vec<_> = edges
        .into_iter()
        .zip(flags.iter().copied())
        .filter_map(|(mut edge, flag)| {
            edge.weight /= max_weight;
            (edge.weight > 0.0).then_some((edge, flag == 1))
        })
        .collect();
    let sites = snapshot_values(sites.iter().map(|&site| site as usize))?;
    let (intact, zero_modes, traces, nullity) = py.detach(move || {
        let mut laplacian = Mat::zeros(n_nodes, n_nodes);
        let mut degree = vec![0.0; n_nodes];
        let mut mutable = vec![false; n_nodes];
        for (edge, protected) in &edges {
            if !protected {
                mutable[edge.source] = true;
                mutable[edge.target] = true;
            }
        }
        let (intact, zero_modes) =
            inverse_spectral_trace(&mut laplacian, &mut degree, &edges, None, modes)?;
        let mut traces = Vec::with_capacity(sites.len());
        let mut nullity = Vec::with_capacity(sites.len());
        for site in sites {
            let (trace, zeros) = if mutable[site] {
                inverse_spectral_trace(&mut laplacian, &mut degree, &edges, Some(site), modes)?
            } else {
                (intact, zero_modes)
            };
            traces.push(trace);
            nullity.push(zeros as i64);
        }
        Ok::<_, PyErr>((intact, zero_modes, traces, nullity))
    })?;
    Ok((
        intact,
        zero_modes,
        traces.into_pyarray(py),
        nullity.into_pyarray(py),
    ))
}
