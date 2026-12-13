//! How much load the demo bridge actually carries.
//!
//! Sweeps the deck load and reports, for each, the sag and whether the bridge
//! survived. This is what sets the slider's range: a slider whose top end is
//! ten times what the bridge can carry is a slider with one useful position.
//!
//! `cargo run --release --example capacity`

use bridge_core::model::Model;
use bridge_core::scene;
use bridge_core::solver::Solver;

fn main() {
    let sc = scene::demo_bridge();
    println!(
        "{:>10} {:>9} {:>9} {:>8} {:>7}",
        "kN/node", "sag m", "lowest y", "broken", "steps"
    );
    for kn in [
        0.0, 10.0, 20.0, 50.0, 100.0, 200.0, 400.0, 800.0, 1600.0, 3200.0, 6400.0,
    ] {
        let mut m = Model::from_graph(&sc.graph, 1e7);
        m.load_floor = -0.5;
        m.load_taper = 0.5;
        // The load is mass, as the page applies it: a 400 kN deck load is a
        // 40 t weight, and a weight has mass. A bare force on a 1.4 t node
        // accelerates the deck at 285 m/s^2 and the collapse is a slingshot.
        let slab = 12.0 * 2.4 * 0.25 * 2400.0;
        let load_mass = kn * 1e3 / 9.81;
        for &n in &sc.deck_nodes {
            m.extra_mass[n] = slab / sc.deck_nodes.len() as f64 + load_mass;
        }
        let rest: Vec<f64> = m.nodes.iter().map(|n| n.pos.y).collect();
        let mut s = Solver::new(1e-3, -0.05);
        s.rayleigh_stiffness = 1e-4;
        let mut steps = 0;
        for _ in 0..3000 {
            s.step(&mut m);
            steps += 1;
            if !m.broken.is_empty() || m.edges.iter().any(|e| e.torn) {
                break;
            }
        }
        let sag = m
            .nodes
            .iter()
            .enumerate()
            .map(|(i, n)| rest.get(i).copied().unwrap_or(n.pos.y) - n.pos.y)
            .fold(0.0f64, f64::max);
        let low = m
            .nodes
            .iter()
            .map(|n| n.pos.y)
            .fold(f64::INFINITY, f64::min);
        println!(
            "{:>10.0} {:>9.4} {:>9.3} {:>8} {:>7}",
            kn,
            sag,
            low,
            m.broken.len() + m.edges.iter().filter(|e| e.torn).count(),
            steps
        );
    }
}
