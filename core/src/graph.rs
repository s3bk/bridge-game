//! The bridge as a graph: nodes are joints, edges are members.
//!
//! A node carries a position and a `fixed` flag. An edge carries two node
//! indices and a cross-section. Nothing here knows about time or forces; this
//! is the data the builder edits and the solver reads.

use nalgebra::Vector3;

#[derive(Clone, Debug)]
pub struct Node {
    pub pos: Vector3<f64>,
    pub fixed: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct Section {
    pub area: f64,
    pub e: f64,
    pub density: f64,
    /// Yield strength in Pa. Infinite means the member never fails by force,
    /// which is what a section built with `new` does: it is a stiffness, not a
    /// real profile.
    pub fy: f64,
    /// Second moment of area about the weak axis, in m^4. Zero means the
    /// member cannot buckle, only yield.
    pub inertia: f64,
    /// Strain at which the member tears, as a fraction.
    ///
    /// Real S355: E = 210 GPa, fy = 355 MPa, so it yields at 0.17% strain
    /// (1.7 mm per metre), reaches its ultimate 470-630 MPa at a uniform
    /// elongation of 10-15%, and fractures at 20-22% over its gauge length
    /// (EN 10025-2, A5 >= 22% for t <= 16 mm). Steel itself therefore carries
    /// a fifth of its length in stretch before it breaks, and in compression
    /// it has no strain limit at all: it yields at the same 355 MPa and then
    /// buckles (Euler), which is why `compression_capacity` is a force, not a
    /// strain.
    ///
    /// A truss member never gets to use the steel's 20%: the connection at its
    /// end fails first, and a welded or bolted gusset has a few millimetres of
    /// deformation capacity, not tens of centimetres. 0.5% is 5 mm on a 1 m
    /// member and 1 cm on a 2 m one, which is what a torn gusset looks like.
    /// It is also what stops a member from being dragged long while it still
    /// pulls at its full capacity: past yield the axial stiffness falls to 1%
    /// of EA, so without a tear limit a member at capacity is nearly free to
    /// stretch and the span hangs on members drawn metres long.
    /// Infinite means the member never tears.
    pub fracture_strain: f64,
}

impl Section {
    /// A section with stiffness and mass but no strength: it never fails.
    pub fn new(area: f64, e: f64, density: f64) -> Self {
        Self {
            area,
            e,
            density,
            fy: f64::INFINITY,
            inertia: 0.0,
            fracture_strain: f64::INFINITY,
        }
    }

    /// A square hollow section of `area` m^2 with an 8 mm wall, in S355 steel.
    /// The wall thickness is what turns an area into a profile: the side
    /// length follows from the area, and the second moment from the side and
    /// the wall.
    pub fn steel(area: f64) -> Self {
        const WALL: f64 = 0.008;
        let side = (area + 4.0 * WALL * WALL) / (4.0 * WALL);
        let inner = (side - 2.0 * WALL).max(1e-6);
        let inertia = (side.powi(4) - inner.powi(4)) / 12.0;
        Self {
            area,
            e: 2.1e11,
            density: 7850.0,
            fy: 355.0e6,
            inertia,
            fracture_strain: 0.005,
        }
    }

    /// Axial rigidity EA.
    pub fn ea(&self) -> f64 {
        self.e * self.area
    }
    /// Mass per unit length.
    pub fn mass_per_len(&self) -> f64 {
        self.density * self.area
    }
    /// Force at which the member yields in tension, in newtons.
    pub fn tension_capacity(&self) -> f64 {
        self.fy * self.area
    }
    /// Force at which the member gives way in compression: yield, or Euler
    /// buckling over `l0`, whichever comes first. A long member buckles well
    /// below its yield load, which is how a real truss fails.
    pub fn compression_capacity(&self, l0: f64) -> f64 {
        let yield_load = self.fy * self.area;
        if self.inertia <= 0.0 || l0 <= 0.0 {
            return yield_load;
        }
        let euler = std::f64::consts::PI.powi(2) * self.e * self.inertia / (l0 * l0);
        euler.min(yield_load)
    }
}

#[derive(Clone, Debug)]
pub struct Edge {
    pub a: usize,
    pub b: usize,
    pub section: Section,
}

/// Two edges at one node that sit closer together than the minimum angle.
#[derive(Clone, Debug)]
pub struct Violation {
    pub node: usize,
    pub e1: usize,
    pub e2: usize,
    pub angle_deg: f64,
    pub min_deg: f64,
}

#[derive(Clone, Debug)]
pub struct Graph {
    pub nodes: Vec<Node>,
    pub edges: Vec<Edge>,
    /// Minimum angle between two edges sharing a node, in radians.
    pub min_angle: f64,
}

impl Graph {
    pub fn new(min_angle_deg: f64) -> Self {
        Self {
            nodes: Vec::new(),
            edges: Vec::new(),
            min_angle: min_angle_deg.to_radians(),
        }
    }

    pub fn add_node(&mut self, pos: Vector3<f64>, fixed: bool) -> usize {
        self.nodes.push(Node { pos, fixed });
        self.nodes.len() - 1
    }

    pub fn add_edge(&mut self, a: usize, b: usize, section: Section) -> usize {
        self.edges.push(Edge { a, b, section });
        self.edges.len() - 1
    }

    /// Rest length, taken from the built geometry. A member is stress-free at
    /// the length it was placed at.
    pub fn rest_length(&self, e: &Edge) -> f64 {
        (self.nodes[e.b].pos - self.nodes[e.a].pos).norm()
    }

    pub fn incident(&self, node: usize) -> Vec<usize> {
        self.edges
            .iter()
            .enumerate()
            .filter(|(_, e)| e.a == node || e.b == node)
            .map(|(i, _)| i)
            .collect()
    }

    pub fn other_end(&self, e: &Edge, node: usize) -> usize {
        if e.a == node {
            e.b
        } else {
            e.a
        }
    }

    /// Every (node, far_a, far_b) triple: two edges meeting at `node`.
    pub fn edge_pairs(&self) -> Vec<(usize, usize, usize)> {
        let mut out = Vec::new();
        for n in 0..self.nodes.len() {
            let inc = self.incident(n);
            for i in 0..inc.len() {
                for j in (i + 1)..inc.len() {
                    let a = self.other_end(&self.edges[inc[i]], n);
                    let b = self.other_end(&self.edges[inc[j]], n);
                    out.push((n, a, b));
                }
            }
        }
        out
    }

    /// Angle at `node` between the two edges towards `a` and `b`, in radians.
    pub fn angle_at(&self, node: usize, a: usize, b: usize) -> Option<f64> {
        let pn = self.nodes[node].pos;
        let u = (self.nodes[a].pos - pn).try_normalize(1e-9)?;
        let w = (self.nodes[b].pos - pn).try_normalize(1e-9)?;
        Some(u.dot(&w).clamp(-1.0, 1.0).acos())
    }

    /// Angle at `node` between the two edges towards `a` and `b`, in degrees.
    pub fn angle_at_deg(&self, node: usize, a: usize, b: usize) -> Option<f64> {
        self.angle_at(node, a, b).map(|t| t.to_degrees())
    }

    /// Build-time check: every pair of edges that folds closer than the
    /// minimum angle. This is the "(no intersecting -> explode)" rule at the
    /// geometry level, before any force is applied.
    pub fn violations(&self) -> Vec<Violation> {
        let mut out = Vec::new();
        for n in 0..self.nodes.len() {
            let inc = self.incident(n);
            for i in 0..inc.len() {
                for j in (i + 1)..inc.len() {
                    let a = self.other_end(&self.edges[inc[i]], n);
                    let b = self.other_end(&self.edges[inc[j]], n);
                    if let Some(th) = self.angle_at(n, a, b) {
                        if th < self.min_angle {
                            out.push(Violation {
                                node: n,
                                e1: inc[i],
                                e2: inc[j],
                                angle_deg: th.to_degrees(),
                                min_deg: self.min_angle.to_degrees(),
                            });
                        }
                    }
                }
            }
        }
        out
    }

    /// Connected components over the edge graph, as node lists.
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

    /// Components with no fixed node: free bodies that fall.
    pub fn unsupported(&self) -> Vec<Vec<usize>> {
        self.components()
            .into_iter()
            .filter(|c| !c.iter().any(|&i| self.nodes[i].fixed))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Vector3<f64> {
        Vector3::new(x, y, z)
    }

    #[test]
    fn angle_between_edges() {
        let mut g = Graph::new(20.0);
        let n = g.add_node(v(0.0, 0.0, 0.0), false);
        let a = g.add_node(v(1.0, 0.0, 0.0), false);
        let b = g.add_node(v(0.0, 1.0, 0.0), false);
        let th = g.angle_at(n, a, b).unwrap();
        assert!((th.to_degrees() - 90.0).abs() < 1e-9);
    }

    #[test]
    fn folded_edges_are_a_violation() {
        let mut g = Graph::new(20.0);
        let n = g.add_node(v(0.0, 0.0, 0.0), false);
        let a = g.add_node(v(1.0, 0.0, 0.0), false);
        let b = g.add_node(v(1.0, 0.05, 0.0), false);
        g.add_edge(n, a, Section::new(1.0, 1.0, 1.0));
        g.add_edge(n, b, Section::new(1.0, 1.0, 1.0));
        let vs = g.violations();
        assert_eq!(vs.len(), 1);
        assert!(vs[0].angle_deg < 20.0);
    }

    #[test]
    fn disconnected_piece_is_unsupported() {
        let mut g = Graph::new(20.0);
        let s = Section::new(1.0, 1.0, 1.0);
        let a = g.add_node(v(0.0, 0.0, 0.0), true);
        let b = g.add_node(v(1.0, 0.0, 0.0), false);
        g.add_edge(a, b, s);
        let c = g.add_node(v(5.0, 0.0, 0.0), false);
        let d = g.add_node(v(6.0, 0.0, 0.0), false);
        g.add_edge(c, d, s);
        let u = g.unsupported();
        assert_eq!(u.len(), 1);
        assert_eq!(u[0], vec![c, d]);
    }
}
