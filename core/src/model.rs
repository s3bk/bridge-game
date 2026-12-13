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
    /// Acceleration from the last step, so a load can tell whether it is still
    /// in contact with the node it rests on.
    pub acc: Vector3<f64>,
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
    /// Penalty stiffness for the minimum-angle spring. Only used when
    /// `angle_spring` is on; the joint-break rule is the default instead.
    pub angle_stiffness: f64,
    /// Hold the minimum angle with a one-sided spring instead of breaking the
    /// joint. Off by default: a joint that folds past the minimum fails.
    pub angle_spring: bool,
    /// Minimum angle between two members at a joint, in radians. Below it the
    /// joint fails.
    pub min_angle: f64,
    /// Break joints below the minimum angle (the game rule). With this off and
    /// `angle_spring` on, the angle is held by a spring instead.
    pub joint_break: bool,
    /// Joints that have failed, oldest first.
    pub broken: Vec<Break>,
    /// Loads act only while the node they sit on is above this height. A load
    /// on a deck that has fallen away is a load on nothing: a truck does not
    /// follow the deck into the abyss. Without this a constant force on a
    /// falling node pumps in unbounded energy (force times distance, forever),
    /// which is what flung the pieces of a collapsed bridge across the scene.
    /// `f64::NEG_INFINITY` means the load always acts.
    pub load_floor: f64,
    /// Height over which a load fades out below `load_floor`, so the force
    /// stays continuous and Newton does not chatter across a step.
    pub load_taper: f64,
    /// Downward acceleration, in m/s^2, beyond gravity at which a load starts
    /// to lose contact with the node it sits on, and 9.81 more at which it has
    /// lost it entirely.
    ///
    /// A weight resting on a deck that is dropping away from it is no longer
    /// resting on it. A load that keeps pushing while the structure falls is
    /// not a load, it is a rocket: at 400 kN per node the deck accelerates at
    /// 292 m/s^2, so it is at 40 m/s before a member has given way, and the
    /// collapse that follows is a collision rather than a failure. Real
    /// traffic can only push while it is in contact, and contact ends when the
    /// deck accelerates downwards faster than gravity. `f64::INFINITY` means
    /// the load never loses contact.
    pub load_slip: f64,
    /// Extra mass per node, in kg, on top of what the members weigh. A deck
    /// slab is mass with no member to carry it, and it is most of what a road
    /// bridge weighs.
    pub extra_mass: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct EdgeData {
    pub a: usize,
    pub b: usize,
    pub l0: f64,
    pub ea: f64,
    pub mass_per_len: f64,
    /// Axial force the member can carry before it gives way. A member past it
    /// keeps carrying the capacity and no more, so a failure releases a
    /// bounded amount of energy instead of flinging the piece.
    pub caps: fem::Caps,
    /// Strain at which the member tears, as a fraction. Infinite for a section
    /// that never tears.
    pub fracture_strain: f64,
    /// The member has torn: it carries nothing and is drawn as gone.
    pub torn: bool,
}

#[derive(Clone, Debug)]
pub struct AngleData {
    pub node: usize,
    pub a: usize,
    pub b: usize,
    /// The two members that meet at `node`.
    pub e1: usize,
    pub e2: usize,
}

/// A joint that failed: two members at `node` folded closer than the minimum
/// angle, so their connection is broken and the node was split.
#[derive(Clone, Debug)]
pub struct Break {
    pub node: usize,
    /// The two members whose angle triggered it.
    pub edges: (usize, usize),
    pub angle_deg: f64,
    pub min_deg: f64,
    /// The nodes the joint became: the original plus one per further member.
    pub pieces: Vec<usize>,
}

/// One independent piece of the model: the nodes of a connected component and
/// the members inside it.
///
/// No member crosses between blocks, so the tangent stiffness is block
/// diagonal in this ordering and each block can be assembled and solved on its
/// own. That is what keeps the cost down once a bridge has broken into pieces:
/// dozens of tiny blocks instead of one dense system over every node.
#[derive(Clone, Debug)]
pub struct Block {
    /// Node indices, ascending.
    pub nodes: Vec<usize>,
    /// Member indices inside this block.
    pub edges: Vec<usize>,
}

/// Every pair of members meeting at a node, with the edge indices.
fn angles_from_edges(n_nodes: usize, edges: &[EdgeData]) -> Vec<AngleData> {
    let mut out = Vec::new();
    for n in 0..n_nodes {
        let inc: Vec<usize> = edges
            .iter()
            .enumerate()
            .filter(|(_, e)| e.a == n || e.b == n)
            .map(|(i, _)| i)
            .collect();
        for i in 0..inc.len() {
            for j in (i + 1)..inc.len() {
                let (e1, e2) = (inc[i], inc[j]);
                let a = if edges[e1].a == n {
                    edges[e1].b
                } else {
                    edges[e1].a
                };
                let b = if edges[e2].a == n {
                    edges[e2].b
                } else {
                    edges[e2].a
                };
                out.push(AngleData {
                    node: n,
                    a,
                    b,
                    e1,
                    e2,
                });
            }
        }
    }
    out
}

impl Model {
    pub fn from_graph(g: &Graph, angle_stiffness: f64) -> Self {
        let nodes: Vec<NodeState> = g
            .nodes
            .iter()
            .map(|n| NodeState {
                pos: n.pos,
                vel: Vector3::zeros(),
                acc: Vector3::zeros(),
                fixed: n.fixed,
            })
            .collect();
        let edges: Vec<EdgeData> = g
            .edges
            .iter()
            .map(|e| {
                let l0 = g.rest_length(e);
                EdgeData {
                    a: e.a,
                    b: e.b,
                    l0,
                    ea: e.section.ea(),
                    mass_per_len: e.section.mass_per_len(),
                    caps: fem::Caps {
                        tension: e.section.tension_capacity(),
                        compression: e.section.compression_capacity(l0),
                    },
                    fracture_strain: e.section.fracture_strain,
                    torn: false,
                }
            })
            .collect();
        let angles = angles_from_edges(nodes.len(), &edges);
        let extra_mass = vec![0.0; nodes.len()];
        Self {
            nodes,
            edges,
            angles,
            gravity: Vector3::new(0.0, -9.81, 0.0),
            external: vec![Vector3::zeros(); g.nodes.len()],
            angle_stiffness,
            angle_spring: false,
            min_angle: g.min_angle,
            broken: Vec::new(),
            joint_break: true,
            load_floor: f64::NEG_INFINITY,
            load_taper: 0.5,
            load_slip: 0.0,
            extra_mass,
        }
    }

    /// The point load actually acting on node `i` at position `y`, and its
    /// derivative with respect to `y`.
    ///
    /// Below `load_floor` the load fades out over `load_taper` metres, so a
    /// deck that has fallen away carries nothing and a truck does not follow
    /// it down. The taper keeps the force continuous, and the derivative goes
    /// into the tangent: a load that switches off in one step is a jump the
    /// Newton solve cannot follow, and a load that fades without its tangent
    /// term is a nonlinearity the solve keeps overshooting.
    pub fn load_at(&self, i: usize, y: f64) -> (Vector3<f64>, Vector3<f64>) {
        let f = self.external[i];
        if f == Vector3::zeros() {
            return (f, Vector3::zeros());
        }
        // A weight resting on a deck that is dropping away from it is no
        // longer resting on it. A load that keeps pushing while the structure
        // falls is not a load, it is a rocket: at 400 kN per node the deck
        // accelerates at 292 m/s^2, so it is at 40 m/s before a member has
        // given way, and the collapse that follows is a collision.
        //
        // Contact is decided by acceleration, not by speed. A weight can
        // follow a deck that sags at any speed; what it cannot do is follow a
        // deck that accelerates downwards faster than gravity, because then
        // the deck is falling away from it. So the load fades out between
        // `load_slip` and `load_slip + 9.81` m/s^2 of downward acceleration,
        // which is the range in which a resting weight loses contact.
        let slip = if !self.load_slip.is_finite() {
            1.0
        } else {
            let ay = self.nodes[i].acc.y;
            let over = -ay - 9.81;
            if over <= self.load_slip {
                1.0
            } else if over >= self.load_slip + 9.81 {
                0.0
            } else {
                let t = 1.0 - (over - self.load_slip) / 9.81;
                t * t * (3.0 - 2.0 * t)
            }
        };
        if slip <= 0.0 {
            return (Vector3::zeros(), Vector3::zeros());
        }
        let f = f * slip;
        if self.load_floor == f64::NEG_INFINITY {
            return (f, Vector3::zeros());
        }
        if y >= self.load_floor {
            return (f, Vector3::zeros());
        }
        let t = ((y - (self.load_floor - self.load_taper)) / self.load_taper).clamp(0.0, 1.0);
        // Smoothstep, so the derivative is continuous at both ends too.
        let s = t * t * (3.0 - 2.0 * t);
        let ds = 6.0 * t * (1.0 - t) / self.load_taper;
        (f * s, f * ds)
    }

    /// Break every joint whose angle has folded below the minimum.
    ///
    /// The rule: two members at one joint must keep at least `min_angle`
    /// between them. If they do not, their connection is broken, so each of
    /// the two is detached from the joint onto a node of its own at the same
    /// position and velocity. The rest of the joint stays welded. Breaking is
    /// permanent and costs no energy (with no angle spring there is none to
    /// lose), so the ledger stays exact.
    ///
    /// Returns what broke, oldest first. Loops, because detaching a member can
    /// leave another pair below the limit.
    pub fn break_joints(&mut self) -> Vec<Break> {
        let mut out = Vec::new();
        if !self.joint_break {
            return out;
        }
        let min_deg = self.min_angle.to_degrees();
        loop {
            let mut found = None;
            for ang in &self.angles {
                let Some(th) = self.angle_at_deg(ang.node, ang.a, ang.b) else {
                    continue;
                };
                if th < min_deg {
                    found = Some((ang.clone(), th));
                    break;
                }
            }
            let Some((ang, th)) = found else { break };

            // Split the joint: one node per member that was involved. With
            // exactly two members the original node keeps the first one, so no
            // empty node is left behind; with more, the other members stay
            // welded at the original node and only these two come apart.
            let incident = self
                .edges
                .iter()
                .filter(|e| e.a == ang.node || e.b == ang.node)
                .count();
            let mut pieces = Vec::new();
            if incident <= 2 {
                pieces.push(ang.node);
                pieces.push(self.detach(ang.node, ang.e2));
            } else {
                for e in [ang.e1, ang.e2] {
                    pieces.push(self.detach(ang.node, e));
                }
            }
            // Every pair at that joint that involved either member is gone.
            self.angles.retain(|a| {
                !(a.node == ang.node
                    && (a.e1 == ang.e1 || a.e1 == ang.e2 || a.e2 == ang.e1 || a.e2 == ang.e2))
            });
            let br = Break {
                node: ang.node,
                edges: (ang.e1, ang.e2),
                angle_deg: th,
                min_deg,
                pieces,
            };
            self.broken.push(br.clone());
            out.push(br);
        }
        out
    }

    /// Members stretched past their fracture strain tear and carry nothing
    /// from then on.
    ///
    /// This is the other half of "a member that has given way": the force cap
    /// bounds what a member pulls with, but on its own it lets a member stretch
    /// without limit, so a span could hang on members drawn metres long. Real
    /// steel tears: S355 has a yield strain of 0.17% and fractures at 20-22%
    /// over its gauge length (EN 10025-2), and the uniform elongation before
    /// necking is around 10%. A member past that is gone, and the pieces either
    /// side of it are separate bodies.
    ///
    /// Compression does not tear: a member in compression buckles, and a
    /// buckled member is still there, just useless.
    pub fn tear_members(&mut self) -> Vec<usize> {
        let mut out = Vec::new();
        for (i, e) in self.edges.iter_mut().enumerate() {
            if e.torn || !e.fracture_strain.is_finite() || e.l0 < 1e-9 {
                continue;
            }
            let l = (self.nodes[e.b].pos - self.nodes[e.a].pos).norm();
            if (l - e.l0) / e.l0 > e.fracture_strain {
                e.torn = true;
                out.push(i);
            }
        }
        out
    }

    /// Move one end of `edge` off `node` onto a fresh node at the same place.
    /// The new node is never fixed: a member that tore out of a support is
    /// free at that end.
    ///
    /// The member is left stress-free: its rest length becomes the length it
    /// has right now. A member torn out of a joint is a free bar with nothing
    /// pulling on it, and the strain energy it was holding went into the
    /// fracture. Keeping the old rest length instead is what made a break
    /// explosive: the bar snapped back to a length it no longer had any reason
    /// to hold, and flung itself and its neighbours across the scene. Losing
    /// that energy is dissipation, which the ledger allows; gaining it is not.
    fn detach(&mut self, node: usize, edge: usize) -> usize {
        let pos = self.nodes[node].pos;
        let vel = self.nodes[node].vel;
        let new = self.nodes.len();
        self.nodes.push(NodeState {
            pos,
            vel,
            acc: Vector3::zeros(),
            fixed: false,
        });
        self.external.push(Vector3::zeros());
        self.extra_mass.push(0.0);
        if self.edges[edge].a == node {
            self.edges[edge].a = new;
        } else {
            self.edges[edge].b = new;
        }
        let e = &mut self.edges[edge];
        e.l0 = (self.nodes[e.b].pos - self.nodes[e.a].pos).norm().max(1e-6);
        new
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

    /// Record each node's acceleration, so a load can tell whether the node it
    /// rests on is still holding it up.
    pub fn set_accelerations(&mut self, a: &DVector<f64>) {
        for i in 0..self.nodes.len() {
            self.nodes[i].acc = Vector3::new(a[dof(i, 0)], a[dof(i, 1)], a[dof(i, 2)]);
        }
    }

    pub fn is_fixed(&self, n: usize) -> bool {
        self.nodes[n].fixed
    }

    /// Lumped mass at each node: half of every incident member.
    pub fn mass(&self) -> DVector<f64> {
        let mut m = DVector::zeros(self.ndof());
        for e in &self.edges {
            // A torn member still weighs: the steel is still there, hanging
            // off its ends. Only its stiffness is gone.
            let half = 0.5 * e.mass_per_len * e.l0;
            for c in 0..3 {
                m[dof(e.a, c)] += half;
                m[dof(e.b, c)] += half;
            }
        }
        // A node with no member still needs a mass, or the solve divides by zero.
        for i in 0..self.nodes.len() {
            let extra = self.extra_mass.get(i).copied().unwrap_or(0.0);
            for c in 0..3 {
                m[dof(i, c)] += extra;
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
            if e.torn {
                continue;
            }
            let pa = Vector3::new(x[dof(e.a, 0)], x[dof(e.a, 1)], x[dof(e.a, 2)]);
            let pb = Vector3::new(x[dof(e.b, 0)], x[dof(e.b, 1)], x[dof(e.b, 2)]);
            let Some(ev) = fem::bar(&pa, &pb, e.l0, e.ea, e.caps) else {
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
            if !self.angle_spring {
                break;
            }
            let pn = Vector3::new(
                x[dof(ang.node, 0)],
                x[dof(ang.node, 1)],
                x[dof(ang.node, 2)],
            );
            let pa = Vector3::new(x[dof(ang.a, 0)], x[dof(ang.a, 1)], x[dof(ang.a, 2)]);
            let pb = Vector3::new(x[dof(ang.b, 0)], x[dof(ang.b, 1)], x[dof(ang.b, 2)]);
            let Some(ev) = fem::angle_penalty(&pn, &pa, &pb, self.min_angle, self.angle_stiffness)
            else {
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
            let (load, dload) = self.load_at(i, x[dof(i, 1)]);
            for c in 0..3 {
                f[dof(i, c)] -= m[dof(i, c)] * self.gravity[c] + load[c];
            }
            // The load fades with height, so it contributes to the tangent.
            // R = f_int - load, so dR/dy = -dload/dy.
            k[(dof(i, 1), dof(i, 1))] -= dload.y;
        }

        (f, k)
    }

    /// Elastic energy only (bar + angle springs). No gravity, no kinetic.
    pub fn elastic_energy(&self, x: &DVector<f64>) -> f64 {
        let mut e = 0.0;
        for ed in &self.edges {
            let pa = Vector3::new(x[dof(ed.a, 0)], x[dof(ed.a, 1)], x[dof(ed.a, 2)]);
            let pb = Vector3::new(x[dof(ed.b, 0)], x[dof(ed.b, 1)], x[dof(ed.b, 2)]);
            if let Some(ev) = fem::bar(&pa, &pb, ed.l0, ed.ea, ed.caps) {
                e += ev.energy;
            }
        }
        for ang in &self.angles {
            if !self.angle_spring {
                break;
            }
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

    /// Connected components of the member graph, as node lists. Two nodes are
    /// in the same component when a chain of members joins them. Components
    /// are independent: no member crosses between them, so the tangent
    /// stiffness is block diagonal in this ordering, and a broken bridge is
    /// dozens of small blocks rather than one big one.
    pub fn components(&self) -> Vec<Vec<usize>> {
        let n = self.nodes.len();
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        for e in &self.edges {
            let (ra, rb) = (find(&mut parent, e.a), find(&mut parent, e.b));
            if ra != rb {
                parent[ra] = rb;
            }
        }
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut index: Vec<Option<usize>> = vec![None; n];
        for i in 0..n {
            let r = find(&mut parent, i);
            match index[r] {
                Some(g) => groups[g].push(i),
                None => {
                    index[r] = Some(groups.len());
                    groups.push(vec![i]);
                }
            }
        }
        groups
    }

    /// The model as independent blocks: one per connected component, with the
    /// members that belong to it. No member crosses between blocks, so the
    /// tangent stiffness is block diagonal in this ordering.
    pub fn blocks(&self) -> Vec<Block> {
        let n = self.nodes.len();
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }
        for e in &self.edges {
            if e.torn {
                // A torn member carries nothing, so it does not tie its two
                // ends together: the pieces either side are separate bodies.
                continue;
            }
            let (ra, rb) = (find(&mut parent, e.a), find(&mut parent, e.b));
            if ra != rb {
                parent[ra] = rb;
            }
        }
        let mut groups: Vec<Vec<usize>> = Vec::new();
        let mut index: Vec<Option<usize>> = vec![None; n];
        for i in 0..n {
            let r = find(&mut parent, i);
            match index[r] {
                Some(g) => groups[g].push(i),
                None => {
                    index[r] = Some(groups.len());
                    groups.push(vec![i]);
                }
            }
        }
        let mut block_of = vec![0usize; n];
        for (bi, g) in groups.iter().enumerate() {
            for &nd in g {
                block_of[nd] = bi;
            }
        }
        let mut blocks: Vec<Block> = groups
            .into_iter()
            .map(|nodes| Block {
                nodes,
                edges: Vec::new(),
            })
            .collect();
        for (ei, e) in self.edges.iter().enumerate() {
            blocks[block_of[e.a]].edges.push(ei);
        }
        blocks
    }

    /// Internal force and tangent of one block, in the block's own DOF
    /// numbering (`3 * local node index + component`).
    ///
    /// This is the same assembly as `assemble`, restricted to one component,
    /// so a broken bridge costs the sum of its pieces squared instead of the
    /// whole node count squared.
    pub fn assemble_block(
        &self,
        x: &DVector<f64>,
        block: &Block,
        mass: &DVector<f64>,
    ) -> (DVector<f64>, DMatrix<f64>) {
        let m = 3 * block.nodes.len();
        let mut f = DVector::zeros(m);
        let mut k = DMatrix::zeros(m, m);
        let local = |nd: usize| -> usize {
            block
                .nodes
                .binary_search(&nd)
                .expect("block must contain its own nodes")
        };

        for &ei in &block.edges {
            let e = &self.edges[ei];
            if e.torn {
                continue;
            }
            let (la, lb) = (local(e.a), local(e.b));
            let pa = Vector3::new(x[dof(e.a, 0)], x[dof(e.a, 1)], x[dof(e.a, 2)]);
            let pb = Vector3::new(x[dof(e.b, 0)], x[dof(e.b, 1)], x[dof(e.b, 2)]);
            let Some(ev) = fem::bar(&pa, &pb, e.l0, e.ea, e.caps) else {
                continue;
            };
            for c in 0..3 {
                f[3 * la + c] += ev.fa[c];
                f[3 * lb + c] += ev.fb[c];
            }
            for i in 0..3 {
                for j in 0..3 {
                    k[(3 * la + i, 3 * la + j)] += ev.kaa[(i, j)];
                    k[(3 * la + i, 3 * lb + j)] += ev.kab[(i, j)];
                    k[(3 * lb + i, 3 * la + j)] += ev.kab[(j, i)];
                    k[(3 * lb + i, 3 * lb + j)] += ev.kaa[(i, j)];
                }
            }
        }

        if self.angle_spring {
            for ang in &self.angles {
                if block.nodes.binary_search(&ang.node).is_err() {
                    continue;
                }
                let pn = Vector3::new(
                    x[dof(ang.node, 0)],
                    x[dof(ang.node, 1)],
                    x[dof(ang.node, 2)],
                );
                let pa = Vector3::new(x[dof(ang.a, 0)], x[dof(ang.a, 1)], x[dof(ang.a, 2)]);
                let pb = Vector3::new(x[dof(ang.b, 0)], x[dof(ang.b, 1)], x[dof(ang.b, 2)]);
                let Some(ev) =
                    fem::angle_penalty(&pn, &pa, &pb, self.min_angle, self.angle_stiffness)
                else {
                    continue;
                };
                let idx = [local(ang.node), local(ang.a), local(ang.b)];
                for i in 0..3 {
                    for c in 0..3 {
                        f[3 * idx[i] + c] += ev.f[i][c];
                    }
                }
                for i in 0..3 {
                    for j in 0..3 {
                        for a in 0..3 {
                            for b in 0..3 {
                                k[(3 * idx[i] + a, 3 * idx[j] + b)] += ev.k[i][j][(a, b)];
                            }
                        }
                    }
                }
            }
        }

        for (li, &nd) in block.nodes.iter().enumerate() {
            let (load, dload) = self.load_at(nd, x[dof(nd, 1)]);
            for c in 0..3 {
                f[3 * li + c] -= mass[dof(nd, c)] * self.gravity[c] + load[c];
            }
            k[(3 * li + 1, 3 * li + 1)] -= dload.y;
        }

        (f, k)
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
