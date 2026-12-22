//! Barnes-Hut octree gravity.
use crate::{Gravity, Vec3};
use std::ops::Range;
use std::thread;

/// Monopole gravity for non-negative masses. Zero-mu tracers feel gravity
/// but do not enter the tree. Exactly coincident pairs contribute zero,
/// including at zero softening where Newton's point force is undefined.
#[derive(Clone, Copy, Debug, Default)]
pub struct BarnesHut {
    /// Accept a cell if its side length divided by distance is below theta.
    pub theta: f64,
    pub softening: f64,
}

struct Node {
    sources: Range<usize>,
    size: f64,
    mu: f64,
    centre: Vec3,
    // Nodes are in preorder. Opening advances one slot, accepting skips the subtree.
    end: usize,
}

struct Tree<'a> {
    mu: &'a [f64],
    pos: &'a [Vec3],
    nodes: Vec<Node>,
    order: Vec<usize>,
}

impl Tree<'_> {
    fn build(&mut self, sources: Range<usize>, mid: Vec3, size: f64, depth: usize) {
        let mut mass = 0.0;
        let mut moment = Vec3::ZERO;
        for &j in &self.order[sources.clone()] {
            mass += self.mu[j];
            moment += (self.pos[j] - mid) * self.mu[j];
        }
        let index = self.nodes.len();
        self.nodes.push(Node {
            sources: sources.clone(),
            size,
            mu: mass,
            centre: mid + moment / mass,
            end: index + 1,
        });
        // Keep unresolved clusters in a bucket rather than subdividing forever.
        if sources.len() == 1 || size == 0.0 || depth == 52 {
            return;
        }
        let octant = |&j: &usize| {
            let p = self.pos[j];
            (p.x >= mid.x) as u8 | ((p.y >= mid.y) as u8) << 1 | ((p.z >= mid.z) as u8) << 2
        };
        self.order[sources.clone()].sort_unstable_by_key(octant);
        let mut first = sources.start;
        while first < sources.end {
            let oct = octant(&self.order[first]);
            let mut last = first + 1;
            while last < sources.end && octant(&self.order[last]) == oct {
                last += 1;
            }
            let offset = |bit: u8| if oct & bit == 0 { -size / 4.0 } else { size / 4.0 };
            let child = mid + Vec3::new(offset(1), offset(2), offset(4));
            self.build(first..last, child, size / 2.0, depth + 1);
            first = last;
        }
        self.nodes[index].end = self.nodes.len();
    }

    fn walk(&self, i: usize, rank: usize, theta: f64, eps_sq: f64) -> Vec3 {
        let mut acc = Vec3::ZERO;
        let mut k = 0;
        while k < self.nodes.len() {
            let node = &self.nodes[k];
            if node.end == k + 1 {
                for &j in &self.order[node.sources.clone()] {
                    if j != i {
                        acc += attraction(self.pos[j] - self.pos[i], self.mu[j], eps_sq);
                    }
                }
            } else {
                let d = node.centre - self.pos[i];
                // Membership by index is exact even on a shared face of two cubes.
                if node.sources.contains(&rank) || node.size >= theta * d.norm() {
                    k += 1;
                    continue;
                }
                acc += attraction(d, node.mu, eps_sq);
            }
            k = node.end;
        }
        acc
    }
}

fn attraction(d: Vec3, mu: f64, eps_sq: f64) -> Vec3 {
    let r_sq = d.norm_sq() + eps_sq;
    if r_sq == 0.0 {
        return Vec3::ZERO;
    }
    d * (mu * (1.0 / (r_sq * r_sq.sqrt())))
}

impl Gravity for BarnesHut {
    fn accelerations(&self, mu: &[f64], pos: &[Vec3], acc: &mut [Vec3]) {
        let order: Vec<_> = (0..pos.len()).filter(|&j| mu[j] != 0.0).collect();
        if order.is_empty() {
            acc.fill(Vec3::ZERO);
            return;
        }
        let mut min = pos[order[0]];
        let mut max = min;
        for &j in &order {
            let p = pos[j];
            min = Vec3::new(min.x.min(p.x), min.y.min(p.y), min.z.min(p.z));
            max = Vec3::new(max.x.max(p.x), max.y.max(p.y), max.z.max(p.z));
        }
        let span = max - min;
        let size = span.x.max(span.y).max(span.z);
        let mut tree = Tree { mu, pos, nodes: Vec::with_capacity(order.len() * 2), order };
        tree.build(0..tree.order.len(), min + span * 0.5, size, 0);
        let mut rank = vec![usize::MAX; pos.len()];
        for (k, &j) in tree.order.iter().enumerate() {
            rank[j] = k;
        }

        let eps_sq = self.softening * self.softening;
        let walk = |start: usize, out: &mut [Vec3]| {
            for (i, a) in (start..).zip(out) {
                *a = tree.walk(i, rank[i], self.theta, eps_sq);
            }
        };
        if pos.len() < 1024 {
            walk(0, acc);
            return;
        }
        let workers = thread::available_parallelism().map_or(1, usize::from);
        let chunk = pos.len().div_ceil(workers);
        thread::scope(|scope| {
            for (k, out) in acc.chunks_mut(chunk).enumerate() {
                scope.spawn(move || walk(k * chunk, out));
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Direct;

    #[test]
    fn empty_single_and_massless_systems_overwrite_output() {
        for mu in [&[][..], &[1.0], &[0.0, 0.0]] {
            let pos = vec![Vec3::new(1.0, 0.0, 0.0); mu.len()];
            let mut out = pos.clone();
            BarnesHut::default().accelerations(mu, &pos, &mut out);
            assert_eq!(out, vec![Vec3::ZERO; mu.len()]);
        }
    }

    #[test]
    fn containing_nodes_always_open_even_for_extreme_theta() {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let mut out = [Vec3::ZERO; 4];
        // The first two masses share a position and the last body is a tracer.
        let pos = [Vec3::ZERO, Vec3::ZERO, 2.0 * x, 2.0 * x];
        let mu = [1.0, 2.0, 8.0, 0.0];
        let mut tree = BarnesHut { theta: 1e6, softening: 0.0 };
        tree.accelerations(&mu, &pos, &mut out);
        assert_eq!(&out[..3], &[2.0 * x, 2.0 * x, -0.75 * x]);
        tree.theta = 0.0;
        tree.accelerations(&mu, &pos, &mut out);
        assert_eq!(out[3], -0.75 * x);
        tree.softening = 0.25;
        let mut reference = out;
        Direct { softening: tree.softening }.accelerations(&mu, &pos, &mut reference);
        tree.accelerations(&mu, &pos, &mut out);
        assert_eq!(out, reference);
    }

    #[test]
    fn threaded_walk_converges_to_direct() {
        let mut seed = 7_u64;
        let mut random = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as f64 / 4294967296.0
        };
        let pos: Vec<_> = (0..1200).map(|_| Vec3::new(random(), random(), random())).collect();
        let mu: Vec<_> = (0..pos.len()).map(|i| if i % 7 == 0 { 0.0 } else { random() }).collect();
        let softening = 0.02;
        let mut exact = vec![Vec3::ZERO; pos.len()];
        Direct { softening }.accelerations(&mu, &pos, &mut exact);
        let power: f64 = exact.iter().map(|a| a.norm_sq()).sum();
        let error = |theta| {
            let mut out = vec![Vec3::ZERO; pos.len()];
            BarnesHut { theta, softening }.accelerations(&mu, &pos, &mut out);
            let sum: f64 = out.iter().zip(&exact).map(|(&a, &b)| (a - b).norm_sq()).sum();
            (sum / power).sqrt()
        };
        let (coarse, fine, full) = (error(0.9), error(0.35), error(0.0));
        assert!(
            coarse > fine && fine > full && fine < 0.01 && full < 1e-13,
            "{coarse} {fine} {full}"
        );
    }
}
