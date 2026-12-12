//! Run the demo bridge and print what the solver did.
//!
//! `cargo run --release --example demo`

use bridge_core::graph::Graph;
use bridge_core::model::Model;
use bridge_core::scene;
use bridge_core::solver::{energy_scale, Solver};
use nalgebra::Vector3;

fn main() {
    let sc = scene::demo_bridge();
    let g: &Graph = &sc.graph;
    println!(
        "demo bridge: {} nodes, {} members, min angle {:.0} deg",
        g.nodes.len(),
        g.edges.len(),
        g.min_angle.to_degrees()
    );

    // Build-time checks: what the builder would show before running anything.
    let violations = g.violations();
    println!("angle violations: {}", violations.len());
    for v in &violations {
        println!(
            "  node {}: edges {} and {} at {:.1} deg (min {:.1})",
            v.node, v.e1, v.e2, v.angle_deg, v.min_deg
        );
    }
    let unsupported = g.unsupported();
    println!("unsupported components: {}", unsupported.len());
    for c in &unsupported {
        println!("  {} nodes with no support", c.len());
    }

    let mut m = Model::from_graph(g, 1e7);
    // Load the deck: 5 kN on every deck node, as a truck would.
    for &n in &sc.deck_nodes {
        m.external[n] = Vector3::new(0.0, -5.0e3, 0.0);
    }

    let mut s = Solver::new(1e-3, -0.05);
    s.rayleigh_stiffness = 1e-4;
    let reports = s.run(&mut m, 0.5);

    let converged = reports.iter().filter(|r| r.converged).count();
    let singular = reports.iter().filter(|r| r.singular).count();
    let scale = energy_scale(&reports);
    println!(
        "\n{} steps, {} converged, {} singular tangents",
        reports.len(),
        converged,
        singular
    );
    println!(
        "energy: start {:.4e} J, end {:.4e} J, worst gain {:.3e} J ({:.2e} of scale)",
        reports.first().map(|r| r.energy_before).unwrap_or(0.0),
        reports.last().map(|r| r.energy_after).unwrap_or(0.0),
        Solver::worst_gain(&reports),
        Solver::worst_gain(&reports) / scale
    );
    println!(
        "energy removed by projection: {:.3e} J over the run",
        Solver::total_projected(&reports)
    );
    println!(
        "joints broken (below {:.0} deg): {}",
        g.min_angle.to_degrees(),
        m.broken.len()
    );

    // A few nodes, so the shape is visible in text.
    println!("\nmid-span deck nodes (x, y, z):");
    for &n in &sc.deck_nodes {
        let p = m.nodes[n].pos;
        if (p.x - 3.0).abs() < 1e-6 {
            println!("  ({:+.4}, {:+.6}, {:+.4})", p.x, p.y, p.z);
        }
    }
}
