//! A two-bar shallow truss, loaded at the apex: the smallest structure that
//! snaps through. Used to check that the geometric stiffness produces the
//! instability rather than a linear model that never yields.
//!
//! The apex is deliberately shallow (h/L = 0.05). A deep truss is so stiff
//! that no load in this range moves it; a shallow one has a limit point.

use bridge_core::graph::{Graph, Section};
use bridge_core::model::Model;
use bridge_core::solver::Solver;
use nalgebra::Vector3;

fn truss(load: f64, height: f64) -> (Model, usize) {
    let mut g = Graph::new(5.0);
    let s = Section::new(0.002, 2.1e11, 7850.0);
    let l = g.add_node(Vector3::new(-1.0, 0.0, 0.0), true);
    let r = g.add_node(Vector3::new(1.0, 0.0, 0.0), true);
    let apex = g.add_node(Vector3::new(0.0, height, 0.0), false);
    g.add_edge(l, apex, s);
    g.add_edge(r, apex, s);
    let mut m = Model::from_graph(&g, 1e6);
    m.gravity = Vector3::zeros();
    m.external[apex] = Vector3::new(0.0, -load, 0.0);
    (m, apex)
}

fn main() {
    let height = 0.05;
    println!("shallow two-bar truss, h = {height} m, span 2 m");
    println!(
        "{:>10}  {:>10}  {:>10}  {:>6}  {:>6}  {:>10}",
        "P [N]", "apex x", "apex y", "conv", "sing", "dE/E"
    );
    for &load in &[1.0e3, 5.0e3, 1.0e4, 2.0e4, 3.0e4, 5.0e4, 1.0e5, 2.0e5] {
        let (mut m, apex) = truss(load, height);
        // A tiny lateral nudge so the symmetric solution is not the only one.
        m.nodes[apex].pos.x += 1e-5;
        let mut s = Solver::new(1e-4, -0.05);
        s.max_step = 0.02;
        let reports = s.run(&mut m, 0.3);
        let last = reports.last().unwrap();
        let scale = bridge_core::solver::energy_scale(&reports);
        println!(
            "{:>10.0}  {:>10.5}  {:>10.5}  {:>6}  {:>6}  {:>10.2e}",
            load,
            m.nodes[apex].pos.x,
            m.nodes[apex].pos.y,
            last.converged,
            last.singular,
            Solver::worst_gain(&reports) / scale
        );
    }
}
