//! The browser shell for the bridge game.
//!
//! This is the thin layer between `bridge-core` and a page: it owns the model
//! and the solver, steps them, and hands the renderer flat arrays of node
//! positions, member end points and member forces. No rendering happens here,
//! so the same crate can be driven by a Bevy shell later without touching the
//! physics.

use bridge_core::model::Model;
use bridge_core::scene;
use bridge_core::solver::Solver;
use nalgebra::Vector3;
use wasm_bindgen::prelude::*;

/// Everything the page needs, in one object.
#[wasm_bindgen]
pub struct Game {
    model: Model,
    solver: Solver,
    deck: Vec<usize>,
    /// Load on each deck node, in newtons, downwards.
    load: f64,
    steps: usize,
    worst_gain: f64,
    projected: f64,
    min_angle_deg: f64,
    /// Starting height of every node, so the page can show how far it sagged.
    rest_y: Vec<f64>,
}

#[wasm_bindgen]
impl Game {
    #[wasm_bindgen(constructor)]
    pub fn new() -> Game {
        let sc = scene::demo_bridge();
        let model = Model::from_graph(&sc.graph, 1e7);
        let min_angle_deg = model.min_angle.to_degrees();
        let mut solver = Solver::new(1e-3, -0.05);
        solver.rayleigh_stiffness = 1e-4;
        let rest_y = model.nodes.iter().map(|n| n.pos.y).collect();
        let mut g = Game {
            model,
            solver,
            deck: sc.deck_nodes,
            load: 5.0e3,
            steps: 0,
            worst_gain: f64::NEG_INFINITY,
            projected: 0.0,
            min_angle_deg,
            rest_y,
        };
        g.apply_load();
        g
    }

    /// Load per deck node, in kilonewtons.
    pub fn set_load_kn(&mut self, kn: f64) {
        self.load = kn.max(0.0) * 1e3;
        self.apply_load();
    }

    pub fn load_kn(&self) -> f64 {
        self.load / 1e3
    }

    /// Advance the simulation by `n` steps of the solver's own dt.
    pub fn step(&mut self, n: usize) {
        for _ in 0..n {
            let r = self.solver.step(&mut self.model);
            self.steps += 1;
            if r.energy_error > self.worst_gain {
                self.worst_gain = r.energy_error;
            }
            self.projected += r.energy_projected;
        }
    }

    /// Simulated time, in seconds.
    pub fn time(&self) -> f64 {
        self.solver.time()
    }

    pub fn steps(&self) -> usize {
        self.steps
    }

    pub fn node_count(&self) -> usize {
        self.model.nodes.len()
    }

    pub fn edge_count(&self) -> usize {
        self.model.edges.len()
    }

    /// Node positions, x y z per node, in metres.
    pub fn positions(&self) -> Vec<f32> {
        let mut out = Vec::with_capacity(3 * self.model.nodes.len());
        for n in &self.model.nodes {
            out.push(n.pos.x as f32);
            out.push(n.pos.y as f32);
            out.push(n.pos.z as f32);
        }
        out
    }

    /// Member end points as node indices, a b per member.
    pub fn edges(&self) -> Vec<u32> {
        let mut out = Vec::with_capacity(2 * self.model.edges.len());
        for e in &self.model.edges {
            out.push(e.a as u32);
            out.push(e.b as u32);
        }
        out
    }

    /// Axial force per member in kilonewtons: positive tension, negative
    /// compression. This is what the renderer colours by.
    pub fn forces(&self) -> Vec<f32> {
        let mut out = Vec::with_capacity(self.model.edges.len());
        for e in &self.model.edges {
            let pa = self.model.nodes[e.a].pos;
            let pb = self.model.nodes[e.b].pos;
            let l = (pb - pa).norm();
            let strain = if e.l0 > 1e-9 { (l - e.l0) / e.l0 } else { 0.0 };
            out.push((e.ea * strain / 1e3) as f32);
        }
        out
    }

    /// 1 for a fixed node, 0 otherwise.
    pub fn fixed_flags(&self) -> Vec<u8> {
        self.model.nodes.iter().map(|n| n.fixed as u8).collect()
    }

    /// Joints that have failed so far.
    pub fn broken_count(&self) -> usize {
        self.model.broken.len()
    }

    /// The failed joints as JSON, for the page's log.
    pub fn broken_json(&self) -> String {
        let mut s = String::from("[");
        for (i, b) in self.model.broken.iter().enumerate() {
            if i > 0 {
                s.push(',');
            }
            s.push_str(&format!(
                "{{\"node\":{},\"angle\":{:.2},\"min\":{:.1},\"edges\":[{},{}]}}",
                b.node, b.angle_deg, b.min_deg, b.edges.0, b.edges.1
            ));
        }
        s.push(']');
        s
    }

    /// Where the failed joints were, x y z per break, so they can be marked.
    pub fn broken_points(&self) -> Vec<f32> {
        let mut out = Vec::new();
        for b in &self.model.broken {
            let p = self.model.nodes[b.pieces[0]].pos;
            out.push(p.x as f32);
            out.push(p.y as f32);
            out.push(p.z as f32);
        }
        out
    }

    /// Largest energy gain in one step, in joules. Negative means the run has
    /// never gained anything.
    pub fn worst_gain(&self) -> f64 {
        self.worst_gain
    }

    /// Energy the projection has removed over the run, in joules.
    pub fn projected(&self) -> f64 {
        self.projected
    }

    pub fn min_angle_deg(&self) -> f64 {
        self.min_angle_deg
    }

    /// Lowest node, so the page can tell when the structure has fallen.
    pub fn lowest_y(&self) -> f64 {
        self.model
            .nodes
            .iter()
            .map(|n| n.pos.y)
            .fold(f64::INFINITY, f64::min)
    }

    /// Largest downward movement of any node since the start, in metres. This
    /// is the sag the HUD reports, so it is not confused with the lowest node.
    pub fn max_sag(&self) -> f64 {
        let mut worst: f64 = 0.0;
        for (i, n) in self.model.nodes.iter().enumerate() {
            let rest = self.rest_y.get(i).copied().unwrap_or(n.pos.y);
            worst = worst.max(rest - n.pos.y);
        }
        worst
    }

    /// Start over with the same scene and the same load.
    pub fn reset(&mut self) {
        let load = self.load;
        *self = Game::new();
        self.set_load_kn(load / 1e3);
    }
}

impl Game {
    fn apply_load(&mut self) {
        for n in &mut self.model.external {
            *n = Vector3::zeros();
        }
        for &n in &self.deck {
            self.model.external[n] = Vector3::new(0.0, -self.load, 0.0);
        }
    }
}

impl Default for Game {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The arrays the page reads must stay consistent when a joint breaks and
    /// the model grows a node: every member index in range, three floats per
    /// node, one force per member.
    #[test]
    fn arrays_stay_consistent_after_a_break() {
        let mut g = Game::new();
        // Far past anything the bridge carries: members fold and joints fail.
        // With the cross-frame diagonals in, the truss is stiff enough that
        // 4000 kN/node no longer tears it, so this goes well past that.
        g.set_load_kn(40000.0);
        for _ in 0..400 {
            g.step(5);
            if g.broken_count() > 0 {
                break;
            }
        }
        assert!(g.broken_count() > 0, "no joint broke under 4000 kN/node");
        let n = g.node_count();
        assert_eq!(g.positions().len(), 3 * n);
        assert_eq!(g.fixed_flags().len(), n);
        let edges = g.edges();
        assert_eq!(edges.len(), 2 * g.edge_count());
        assert!(edges.iter().all(|&i| (i as usize) < n));
        assert_eq!(g.forces().len(), g.edge_count());
        assert_eq!(g.broken_points().len(), 3 * g.broken_count());
        assert!(g.broken_json().starts_with('['));
    }

    #[test]
    fn reset_returns_to_the_start() {
        let mut g = Game::new();
        let nodes = g.node_count();
        g.step(50);
        g.reset();
        assert_eq!(g.node_count(), nodes);
        assert_eq!(g.steps(), 0);
        assert_eq!(g.time(), 0.0);
        assert_eq!(g.broken_count(), 0);
        assert_eq!(g.load_kn(), 5.0);
    }
}
