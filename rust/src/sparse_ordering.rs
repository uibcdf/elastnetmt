//! Geometric nested dissection on the spring graph, with AMD inside each region.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use crate::analysis::Spring;

const LEAF_SIZE: usize = 128;

pub(super) fn permutation(
    coordinates: &[[f64; 3]],
    springs: &[Spring],
    amd_inverse: &[usize],
    components: usize,
) -> (Vec<usize>, Vec<usize>) {
    let n = coordinates.len();
    let mut neighbors = vec![Vec::new(); n];
    let edges: Vec<_> = springs
        .iter()
        .map(|spring| {
            let (i, j) = (spring.source, spring.target);
            neighbors[i].push(j);
            neighbors[j].push(i);
            [i, j]
        })
        .collect();
    let rank = amd_inverse
        .chunks_exact(components)
        .map(|block| *block.iter().min().unwrap())
        .collect();
    let mut dissection = Dissection {
        coordinates,
        neighbors,
        rank,
        side: vec![0; n],
        degree: vec![0; n],
    };
    let mut nodes = Vec::with_capacity(n);
    dissection.order((0..n).collect(), edges, &mut nodes);
    let mut inverse = vec![0; n * components];
    let forward: Vec<_> = nodes
        .into_iter()
        .flat_map(|node| node * components..(node + 1) * components)
        .enumerate()
        .map(|(index, dof)| {
            inverse[dof] = index;
            dof
        })
        .collect();
    (forward, inverse)
}

struct Dissection<'a> {
    coordinates: &'a [[f64; 3]],
    neighbors: Vec<Vec<usize>>,
    rank: Vec<usize>,
    side: Vec<u8>,
    degree: Vec<usize>,
}

impl Dissection<'_> {
    fn append(&self, mut nodes: Vec<usize>, output: &mut Vec<usize>) {
        nodes.sort_unstable_by_key(|&node| self.rank[node]);
        output.extend(nodes);
    }

    fn label_halves(&mut self, nodes: &[usize]) {
        let (left, right) = nodes.split_at(nodes.len() / 2);
        for &node in left {
            self.side[node] = 0;
        }
        for &node in right {
            self.side[node] = 1;
        }
    }

    fn separator(&mut self, nodes: &[usize], edges: &[[usize; 2]]) -> Vec<usize> {
        self.label_halves(nodes);
        self.degree.fill(0);
        for &[i, j] in edges {
            if self.side[i] != self.side[j] {
                self.degree[i] += 1;
                self.degree[j] += 1;
            }
        }
        let mut pending = BinaryHeap::from(
            nodes
                .iter()
                .filter_map(|&node| {
                    let degree = self.degree[node];
                    (degree != 0).then_some((degree, Reverse(node)))
                })
                .collect::<Vec<_>>(),
        );
        // Each crossing edge must touch a removed node. Cover the remaining
        // crossing edges greedily, preferring the largest current degree.
        let mut removed = Vec::new();
        while let Some((degree, Reverse(node))) = pending.pop() {
            if degree != self.degree[node] {
                continue;
            }
            self.degree[node] = 0;
            removed.push(node);
            for &neighbor in &self.neighbors[node] {
                if self.side[node] != self.side[neighbor] && self.degree[neighbor] > 0 {
                    self.degree[neighbor] -= 1;
                    if self.degree[neighbor] > 0 {
                        pending.push((self.degree[neighbor], Reverse(neighbor)));
                    }
                }
            }
        }
        removed
    }

    fn order(&mut self, nodes: Vec<usize>, edges: Vec<[usize; 2]>, output: &mut Vec<usize>) {
        if nodes.len() <= LEAF_SIZE || edges.is_empty() {
            self.append(nodes, output);
            return;
        }
        let span: [f64; 3] = std::array::from_fn(|axis| {
            let (lo, hi) = nodes
                .iter()
                .map(|&node| self.coordinates[node][axis])
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), coord| {
                    (lo.min(coord), hi.max(coord))
                });
            hi - lo
        });
        let mut axes = [0, 1, 2];
        axes.sort_by(|&i, &j| span[j].total_cmp(&span[i]));
        let (mut best, mut separator) = (Vec::new(), Vec::new());
        let mut ordered = nodes.clone();
        for axis in axes {
            ordered.sort_unstable_by(|&i, &j| {
                self.coordinates[i][axis]
                    .total_cmp(&self.coordinates[j][axis])
                    .then(i.cmp(&j))
            });
            let candidate = self.separator(&ordered, &edges);
            if best.is_empty() || candidate.len() < separator.len() {
                best.clone_from(&ordered);
                separator = candidate;
            }
        }
        self.label_halves(&best);
        for &node in &separator {
            self.side[node] = 2;
        }
        let (mut left, mut right) = (Vec::new(), Vec::new());
        for &node in &best {
            match self.side[node] {
                0 => left.push(node),
                1 => right.push(node),
                _ => {}
            }
        }
        if left.len().min(right.len()) < nodes.len().div_ceil(8) {
            self.append(nodes, output);
            return;
        }
        let (mut left_edges, mut right_edges) = (Vec::new(), Vec::new());
        for [i, j] in edges {
            match (self.side[i], self.side[j]) {
                (0, 0) => left_edges.push([i, j]),
                (1, 1) => right_edges.push([i, j]),
                (2, _) | (_, 2) => {}
                _ => unreachable!("the separator covers every edge crossing the cut"),
            }
        }
        self.order(left, left_edges, output);
        self.order(right, right_edges, output);
        self.append(separator, output);
    }
}
