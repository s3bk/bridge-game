//! The assembled model: degrees of freedom, residual, tangent and energy.
//!
//! With ball joints a node has three translational DOFs and no rotational one,
//! so the state is a flat vector of 3N positions. Members are bars with a
//! geometric stiffness term, which is where buckling comes from.

use crate::fem;
use crate::graph::Graph;
use nalgebra::{DMatrix, DVector, Vector3};

/// Global degree-of-freedom index of node `n`, component `c`.
pub fn dof(n: usize, c: usize) -> usize {
    3 * n + c
}

#[derive(Clone, Debug)]
pub struct NodeState {
    pub pos: Vector3<f64>,
    pub vel: Vector3<f64>,
    pub fixed: bool,
}

#[derive(Clone, Debug)]
pub struct Model {
    pub nodes: Vec<NodeState>,
    pub edges: Vec<EdgeData>,
    pub angles: Vec<AngleData>,
    pub gravity: Vector3<f64>,
    /// Point loads per node, in newtons. Positive y is up.
    pub external: Vec<Vector3<f64>>,
    /// Penalty stiffness for the minimum-angle constraint.
    pub angle_stiffness: f64,
    pub min_angle: f64,
}

#[derive(Clone, Debug)]
pub struct EdgeData {
    pub a: usize,
    pub b: usize,
    pub l0: f64,
    pub ea: f64,
    pub mass_per_len: f64,
}

#[derive(Clone, Debug)]
pub struct AngleData {
    pub node: usize,
    pub a: usize,
    pub b: usize,
}

impl Model {
    pub fn from_graph(g: &Graph, angle_stiffness: f64) -> Self {
        let nodes = g
            .nodes
            .iter()
            .map(|n| NodeState {
                pos: n.pos,
                vel: Vector3::zeros(),
                fixed: n.fixed,
            })
            .collect();
        let edges = g
            .edges
            .iter()
            .map(|e| EdgeData {
                a: e.a,
                b: e.b,
                l0: g.rest_length(e),
                ea: e.section.ea(),
                mass_per_len: e.section.mass_per_len(),
            })
            .collect();
        let angles = g
            .edge_pairs()
            .into_iter()
            .map(|(node, a, b)| AngleData { node, a, b })
            .collect();
        Self {
            nodes,
            edges,
            angles,
            gravity: Vector3::new(0.0, -9.81, 0.0),
            external: vec![Vector3::zeros(); g.nodes.len()],
            angle_stiffness,
            min_angle: g.min_angle,
        }
    }

    pub fn ndof(&self) -> usize {
        3 * self.nodes.len()
    }

    pub fn positions(&self) -> DVector<f64> {
        let mut x = DVector::zeros(self.ndof());
        for (i, n) in self.nodes.iter().enumerate() {
            for c in 0..3 {
                x[dof(i, c)] = n.pos[c];
            }
        }
        x
    }

    pub fn velocities(&self) -> DVector<f64> {
        let mut v = DVector::zeros(self.ndof());
        for (i, n) in self.nodes.iter().enumerate() {
            for c in 0..3 {
                v[dof(i, c)] = n.vel[c];
            }
        }
        v
    }

    pub fn set_positions(&mut self, x: &DVector<f64>) {
        for i in 0..self.nodes.len() {
            self.nodes[i].pos = Vector3::new(x[dof(i, 0)], x[dof(i, 1)], x[dof(i, 2)]);
        }
    }

    pub fn set_velocities(&mut self, v: &DVector<f64>) {
        for i in 0..self.nodes.len() {
            self.nodes[i].vel = Vector3::new(v[dof(i, 0)], v[dof(i, 1)], v[dof(i, 2)]);
        }
    }

    pub fn is_fixed(&self, n: usize) -> bool {
        self.nodes[n].fixed
    }

    /// Lumped mass at each node: half of every incident member.
    pub fn mass(&self) -> DVector<f64> {
        let mut m = DVector::zeros(self.ndof());
        for e in &self.edges {
            let half = 0.5 * e.mass_per_len * e.l0;
            for c in 0..3 {
                m[dof(e.a, c)] += half;
                m[dof(e.b, c)] += half;
            }
        }
        // A node with no member still needs a mass, or the solve divides by zero.
        for i in 0..self.nodes.len() {
            for c in 0..3 {
                if m[dof(i, c)] < 1e-9 {
                    m[dof(i, c)] = 1e-6;
                }
            }
        }
        m
    }

    /// Internal force vector and tangent stiffness at `x`.
    ///
    /// `residual = f_int - f_ext`, so a converged implicit step has residual 0.
    pub fn assemble(&self, x: &DVector<f64>) -> (DVector<f64>, DMatrix<f64>) {
        let n = self.ndof();
        let mut f = DVector::zeros(n);
        let mut k = DMatrix::zeros(n, n);

        for e in &self.edges {
            let pa = Vector3::new(x[dof(e.a, 0)], x[dof(e.a, 1)], x[dof(e.a, 2)]);
            let pb = Vector3::new(x[dof(e.b, 0)], x[dof(e.b, 1)], x[dof(e.b, 2)]);
            let Some(ev) = fem::bar(&pa, &pb, e.l0, e.ea) else {
                continue;
            };
            for c in 0..3 {
                f[dof(e.a, c)] += ev.fa[c];
                f[dof(e.b, c)] += ev.fb[c];
            }
            for i in 0..3 {
                for j in 0..3 {
                    k[(dof(e.a, i), dof(e.a, j))] += ev.kaa[(i, j)];
                    k[(dof(e.a, i), dof(e.b, j))] += ev.kab[(i, j)];
                    k[(dof(e.b, i), dof(e.a, j))] += ev.kab[(j, i)];
                    k[(dof(e.b, i), dof(e.b, j))] += ev.kaa[(i, j)];
                }
            }
        }

        for ang in &self.angles {
            let pn = Vector3::new(
                x[dof(ang.node, 0)],
                x[dof(ang.node, 1)],
                x[dof(ang.node, 2)],
            );
            let pa = Vector3::new(x[dof(ang.a, 0)], x[dof(ang.a, 1)], x[dof(ang.a, 2)]);
            let pb = Vector3::new(x[dof(ang.b, 0)], x[dof(ang.b, 1)], x[dof(ang.b, 2)]);
            let Some(ev) = fem::angle_penalty(
                &pn,
                &pa,
                &pb,
                self.min_angle,
                self.angle_stiffness,
            ) else {
                continue;
            };
            let idx = [ang.node, ang.a, ang.b];
            for i in 0..3 {
                for c in 0..3 {
                    f[dof(idx[i], c)] += ev.f[i][c];
                }
            }
            for i in 0..3 {
                for j in 0..3 {
                    for a in 0..3 {
                        for b in 0..3 {
                            k[(dof(idx[i], a), dof(idx[j], b))] += ev.k[i][j][(a, b)];
                        }
                    }
                }
            }
        }

        // External: gravity plus any point load.
        let m = self.mass();
        for i in 0..self.nodes.len() {
            for c in 0..3 {
                f[dof(i, c)] -= m[dof(i, c)] * self.gravity[c] + self.external[i][c];
            }
        }

        (f, k)
    }

    /// Elastic energy only (bar + angle springs). No gravity, no kinetic.
    pub fn elastic_energy(&self, x: &DVector<f64>) -> f64 {
        let mut e = 0.0;
        for ed in &self.edges {
            let pa = Vector3::new(x[dof(ed.a, 0)], x[dof(ed.a, 1)], x[dof(ed.a, 2)]);
            let pb = Vector3::new(x[dof(ed.b, 0)], x[dof(ed.b, 1)], x[dof(ed.b, 2)]);
            if let Some(ev) = fem::bar(&pa, &pb, ed.l0, ed.ea) {
                e += ev.energy;
            }
        }
        for ang in &self.angles {
            let pn = Vector3::new(
                x[dof(ang.node, 0)],
                x[dof(ang.node, 1)],
                x[dof(ang.node, 2)],
            );
            let pa = Vector3::new(x[dof(ang.a, 0)], x[dof(ang.a, 1)], x[dof(ang.a, 2)]);
            let pb = Vector3::new(x[dof(ang.b, 0)], x[dof(ang.b, 1)], x[dof(ang.b, 2)]);
            if let Some(ev) =
                fem::angle_penalty(&pn, &pa, &pb, self.min_angle, self.angle_stiffness)
            {
                e += ev.energy;
            }
        }
        e
    }

    /// Gravitational potential, measured from y = 0.
    pub fn gravity_energy(&self, x: &DVector<f64>) -> f64 {
        let m = self.mass();
        let mut e = 0.0;
        for i in 0..self.nodes.len() {
            let y = x[dof(i, 1)];
            e -= m[dof(i, 1)] * self.gravity[1] * y;
        }
        e
    }

    pub fn kinetic_energy(&self, v: &DVector<f64>) -> f64 {
        let m = self.mass();
        let mut e = 0.0;
        for i in 0..self.ndof() {
            e += 0.5 * m[i] * v[i] * v[i];
        }
        e
    }

    /// Total mechanical energy: KE + elastic + gravitational.
    pub fn total_energy(&self, x: &DVector<f64>, v: &DVector<f64>) -> f64 {
        self.kinetic_energy(v) + self.elastic_energy(x) + self.gravity_energy(x)
    }

    /// Angle at `node` between the two edges towards `a` and `b`, in degrees.
    pub fn angle_at_deg(&self, node: usize, a: usize, b: usize) -> Option<f64> {
        let pn = self.nodes[node].pos;
        let u = (self.nodes[a].pos - pn).try_normalize(1e-9)?;
        let w = (self.nodes[b].pos - pn).try_normalize(1e-9)?;
        Some(u.dot(&w).clamp(-1.0, 1.0).acos().to_degrees())
    }

    /// Total weight of the structure, used as the force scale for the
    /// convergence test. A residual of 1e-6 N against a 400 N bridge is zero;
    /// against a 1e-9 N problem it would not be. Applied point loads count too,
    /// or a weightless structure with a load on it never converges.
    pub fn weight_scale(&self) -> f64 {
        let m = self.mass();
        let gravity: f64 = m.iter().sum::<f64>() * self.gravity.norm();
        let loads: f64 = self.external.iter().map(|f| f.norm()).sum();
        gravity + loads
    }

    /// Free (non-fixed) DOF indices.
    pub fn free_dofs(&self) -> Vec<usize> {
        let mut out = Vec::new();
        for i in 0..self.nodes.len() {
            if self.nodes[i].fixed {
                continue;
            }
            for c in 0..3 {
                out.push(dof(i, c));
            }
        }
        out
    }
}
