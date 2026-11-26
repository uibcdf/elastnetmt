//! Per-receiver summaries across paired PRS configurations.
use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray2, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::snapshot_values;

fn summarize(
    deltas: &[f64],
    configurations: usize,
    receivers: usize,
    top_k: usize,
) -> (Array2<f64>, Array2<u64>) {
    let mut ranges = Array2::from_elem((receivers, 3), f64::NAN);
    let mut counts = Array2::zeros((receivers, 6));
    let mut order = Vec::with_capacity(receivers);
    for row in deltas.chunks_exact(receivers) {
        order.clear();
        order.extend((0..receivers).filter(|&i| row[i].is_finite()));
        order.sort_unstable_by(|&i, &j| row[j].abs().total_cmp(&row[i].abs()));
        let mut previous = f64::INFINITY;
        let mut rank = 0;
        for (position, &i) in order.iter().enumerate() {
            let delta = row[i];
            let magnitude = delta.abs();
            if magnitude != previous {
                rank = (position + 1) as u64;
                previous = magnitude;
            }
            let sign = if delta > 0.0 {
                0
            } else if delta < 0.0 {
                1
            } else {
                2
            };
            counts[[i, sign]] += 1;
            if counts[[i, 3]] == 0 || rank < counts[[i, 3]] {
                counts[[i, 3]] = rank;
            }
            counts[[i, 4]] = counts[[i, 4]].max(rank);
            counts[[i, 5]] += u64::from(magnitude > 0.0 && rank <= top_k as u64);
        }
    }
    let mut column = Vec::with_capacity(configurations);
    for i in 0..receivers {
        column.clear();
        column.extend(
            (0..configurations)
                .map(|j| deltas[j * receivers + i])
                .filter(|v| v.is_finite()),
        );
        if column.is_empty() {
            continue;
        }
        column.sort_unstable_by(f64::total_cmp);
        ranges[[i, 0]] = column[0];
        ranges[[i, 1]] = column[column.len() - 1];
        ranges[[i, 2]] = column[(column.len() - 1) / 2].midpoint(column[column.len() / 2]);
    }
    (ranges, counts)
}

type SummaryArrays<'py> = (Bound<'py, PyArray2<f64>>, Bound<'py, PyArray2<u64>>);

#[pyfunction]
fn summarize_response_deltas<'py>(
    py: Python<'py>,
    deltas: PyReadonlyArray2<'py, f64>,
    top_k: usize,
) -> PyResult<SummaryArrays<'py>> {
    let view = deltas.as_array();
    let (configurations, receivers) = view.dim();
    if configurations == 0 || receivers == 0 || top_k == 0 {
        return Err(PyValueError::new_err(
            "response deltas require nonempty configuration and receiver axes and positive top_k",
        ));
    }
    let input = snapshot_values(view.iter().copied())?;
    let (ranges, counts) = py.detach(move || summarize(&input, configurations, receivers, top_k));
    Ok((ranges.into_pyarray(py), counts.into_pyarray(py)))
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(summarize_response_deltas, module)?)?;
    Ok(())
}
