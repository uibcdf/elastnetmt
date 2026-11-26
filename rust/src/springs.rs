//! Secondary-structure weighting on molecular group and ENM edge axes.
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::snapshot_values;

const BASE: u8 = 0;
const PEPTIDE: u8 = 1;
const HELIX: u8 = 2;
const SHEET: u8 = 3;

struct PeptidePaths {
    previous: Vec<Option<usize>>,
    next: Vec<Option<usize>>,
}

impl PeptidePaths {
    fn new(n: usize, links: &[[i64; 2]]) -> PyResult<Self> {
        let mut paths = Self {
            previous: vec![None; n],
            next: vec![None; n],
        };
        for &[a, b] in links {
            if a < 0 || b < 0 || a as usize >= n || b as usize >= n || a == b {
                return Err(PyValueError::new_err("invalid peptide group indices"));
            }
            let (a, b) = (a as usize, b as usize);
            if paths.next[a].replace(b).is_some() || paths.previous[b].replace(a).is_some() {
                return Err(PyValueError::new_err(
                    "each peptide group needs at most one predecessor and one successor",
                ));
            }
        }
        Ok(paths)
    }

    fn strands(&self, labels: &[u8]) -> Vec<usize> {
        let mut strand = vec![usize::MAX; labels.len()];
        for (start, &label) in labels.iter().enumerate() {
            if label != b'E' || strand[start] != usize::MAX {
                continue;
            }
            strand[start] = start;
            for neighbors in [&self.previous, &self.next] {
                let mut current = start;
                while let Some(neighbor) = neighbors[current] {
                    if labels[neighbor] != b'E' || strand[neighbor] != usize::MAX {
                        break;
                    }
                    strand[neighbor] = start;
                    current = neighbor;
                }
            }
        }
        strand
    }

    fn helical_neighbors(&self, a: usize, b: usize, labels: &[u8]) -> bool {
        let span = match labels[a] {
            b'G' => 3,
            b'H' => 4,
            b'I' => 5,
            _ => return false,
        };
        if labels[b] != labels[a] {
            return false;
        }
        for neighbors in [&self.previous, &self.next] {
            let mut current = a;
            for _ in 0..span {
                match neighbors[current] {
                    Some(neighbor) if neighbor == b => return true,
                    Some(neighbor) if labels[neighbor] == labels[a] => current = neighbor,
                    _ => break,
                }
            }
        }
        false
    }
}

fn classify(
    labels: &[u8],
    links: &[[i64; 2]],
    edges: &[[i64; 2]],
    distances: &[f64],
    helix_distance: f64,
    sheet_distance: f64,
) -> PyResult<Vec<u8>> {
    let paths = PeptidePaths::new(labels.len(), links)?;
    let strands = paths.strands(labels);
    let mut classes = Vec::with_capacity(edges.len());
    for (&[a, b], &distance) in edges.iter().zip(distances) {
        if [a, b]
            .iter()
            .any(|&index| index < -1 || (index >= 0 && index as usize >= labels.len()))
            || !distance.is_finite()
            || distance <= 0.0
        {
            return Err(PyValueError::new_err(
                "invalid contact group indices or distance",
            ));
        }
        if a < 0 || b < 0 || a == b {
            classes.push(BASE);
            continue;
        }
        let (a, b) = (a as usize, b as usize);
        let class = if paths.next[a] == Some(b) || paths.previous[a] == Some(b) {
            PEPTIDE
        } else if distance <= helix_distance && paths.helical_neighbors(a, b, labels) {
            HELIX
        } else if distance <= sheet_distance
            && labels[a] == b'E'
            && labels[b] == b'E'
            && strands[a] != strands[b]
        {
            SHEET
        } else {
            BASE
        };
        classes.push(class);
    }
    Ok(classes)
}

#[pyfunction]
fn secondary_structure_contacts<'py>(
    py: Python<'py>,
    labels: PyReadonlyArray1<'py, u8>,
    links: PyReadonlyArray2<'py, i64>,
    edges: PyReadonlyArray2<'py, i64>,
    distances: PyReadonlyArray1<'py, f64>,
    helix_distance: f64,
    sheet_distance: f64,
) -> PyResult<Bound<'py, PyArray1<u8>>> {
    let links = links.as_array();
    let edges = edges.as_array();
    let distances = distances.as_array();
    if links.ncols() != 2
        || edges.ncols() != 2
        || edges.nrows() != distances.len()
        || [helix_distance, sheet_distance]
            .iter()
            .any(|distance| !distance.is_finite() || *distance <= 0.0)
    {
        return Err(PyValueError::new_err(
            "incompatible secondary structure contact arrays or cutoffs",
        ));
    }
    let labels = snapshot_values(labels.as_array().iter().copied())?;
    let links = snapshot_values((0..links.nrows()).map(|i| [links[[i, 0]], links[[i, 1]]]))?;
    let edges = snapshot_values((0..edges.nrows()).map(|i| [edges[[i, 0]], edges[[i, 1]]]))?;
    let distances = snapshot_values(distances.iter().copied())?;
    let classes = py.detach(move || {
        classify(
            &labels,
            &links,
            &edges,
            &distances,
            helix_distance,
            sheet_distance,
        )
    })?;
    Ok(classes.into_pyarray(py))
}

pub(crate) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_function(wrap_pyfunction!(secondary_structure_contacts, module)?)?;
    Ok(())
}
