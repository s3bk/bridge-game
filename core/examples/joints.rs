//! The joint rule, on the smallest structure that shows it.
//!
//! A two-member chain hangs from one fixed node with a compressive load on the
//! free end. With no bending stiffness a member in compression has nothing to
//! hold it straight, so the chain folds at the middle joint: the angle there
//! closes from 180 deg, and when it drops below the minimum the joint fails.
//! The two members come apart, each on a node of its own, and the chain is in
//! two pieces.
//!
//! `cargo run --release --example joints`

use bridge_core::graph::{Graph, Section};
use bridge_core::model::Model;
use bridge_core::solver::{energy_scale, Solver};
use nalgebra::Vector3;

fn main() {
    let min_deg = 30.0;
    let mut g = Graph::new(min_deg);
    let s = Section::new(0.002, 2.1e11, 7850.0);

    // Along x from the fixed node. The 1 mm offset gives the fold a direction:
    // a perfectly straight chain has none.
    let a = g.add_node(Vector3::new(0.0, 0.0, 0.0), true);
    let b = g.add_node(Vector3::new(1.0, 0.001, 0.0), false);
    let c = g.add_node(Vector3::new(2.0, 0.0, 0.0), false);
    g.add_edge(a, b, s);
    g.add_edge(b, c, s);

    println!(
        "chain of {} members, joint angle {:.1} deg, minimum {min_deg:.0} deg",
        g.edges.len(),
        g.angle_at_deg(b, a, c).unwrap()
    );

    let mut m = Model::from_graph(&g, 1e7);
    m.gravity = Vector3::zeros();
    // Push the free end back towards the support: the chain is in compression.
    m.external[c] = Vector3::new(-3.0e4, 0.0, 0.0);

    let mut s = Solver::new(1e-4, -0.05);
    s.max_step = 0.02;
    // Step until the joint fails, then stop: after the break the pieces are
    // free bodies under a load that never lets up, and they leave the scene.
    let mut reports = Vec::new();
    for _ in 0..5000 {
        let r = s.step(&mut m);
        let broke = r.broke;
        reports.push(r);
        if broke > 0 {
            break;
        }
    }

    println!(
        "after {:.2} s: {} joint(s) broken, {} nodes (was 3)",
        s.time(),
        m.broken.len(),
        m.nodes.len()
    );
    for br in &m.broken {
        println!(
            "  joint {} failed at {:.1} deg (min {:.0}): members {:?} now end at nodes {:?}",
            br.node, br.angle_deg, br.min_deg, br.edges, br.pieces
        );
    }
    let broke: usize = reports.iter().map(|r| r.broke).sum();
    println!("steps that broke a joint: {broke}");

    let scale = energy_scale(&reports);
    println!(
        "energy: worst gain {:.3e} J ({:.2e} of scale), projection removed {:.3e} J",
        Solver::worst_gain(&reports),
        Solver::worst_gain(&reports) / scale,
        Solver::total_projected(&reports)
    );
    println!(
        "middle node at ({:+.4}, {:+.4}), free end at ({:+.4}, {:+.4})",
        m.nodes[b].pos.x, m.nodes[b].pos.y, m.nodes[c].pos.x, m.nodes[c].pos.y
    );
}
