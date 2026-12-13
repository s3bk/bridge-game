//! How far do members actually stretch, and which ones?
//!
//! Prints, once per frame, the worst member strain (tension and compression
//! separately), how many members are past their capacity, and how many are
//! stretched past the fracture strain without having torn. A member that is
//! drawn metres long and still pulling is a bug in the tear rule, not a
//! property of steel.
//!
//! `cargo run --release --example strain -- [load_kn]`

use bridge_core::model::Model;
use bridge_core::scene;
use bridge_core::solver::Solver;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let load_kn: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(400.0);

    let sc = scene::demo_bridge();
    let mut m = Model::from_graph(&sc.graph, 1e7);
    m.load_floor = -2.0;
    m.load_taper = 1.0;
    let slab = 12.0 * 2.4 * 0.25 * 2400.0;
    let load_mass = load_kn * 1e3 / 9.81;
    for &n in &sc.deck_nodes {
        m.extra_mass[n] = slab / sc.deck_nodes.len() as f64 + load_mass;
    }
    let mut s = Solver::new(1e-3, -0.05);
    s.rayleigh_stiffness = 1e-4;

    println!(
        "{:>7} {:>9} {:>9} {:>9} {:>9} {:>8} {:>8} {:>8}",
        "t", "max +strain", "max -strain", "max |strain|", "len ratio", "yielded", "torn", "over"
    );
    for _frame in 0..60 {
        for _ in 0..20 {
            s.step(&mut m);
        }
        let mut worst_pos = (f64::NEG_INFINITY, usize::MAX);
        let mut worst_neg = (f64::INFINITY, usize::MAX);
        let mut worst_abs = (0.0f64, usize::MAX);
        let mut yielded = 0;
        let mut torn = 0;
        let mut over = 0;
        for (i, e) in m.edges.iter().enumerate() {
            if e.torn {
                torn += 1;
                continue;
            }
            let l = (m.nodes[e.b].pos - m.nodes[e.a].pos).norm();
            let strain = (l - e.l0) / e.l0;
            if strain > worst_pos.0 {
                worst_pos = (strain, i);
            }
            if strain < worst_neg.0 {
                worst_neg = (strain, i);
            }
            if strain.abs() > worst_abs.0 {
                worst_abs = (strain.abs(), i);
            }
            let cap = if strain >= 0.0 {
                e.caps.tension
            } else {
                e.caps.compression
            };
            if (e.ea * strain).abs() > cap {
                yielded += 1;
            }
            if strain > e.fracture_strain {
                over += 1;
            }
        }
        let i = worst_abs.1;
        let (ratio, l0, len) = if i == usize::MAX {
            (1.0, 0.0, 0.0)
        } else {
            let e = &m.edges[i];
            let l = (m.nodes[e.b].pos - m.nodes[e.a].pos).norm();
            (l / e.l0, e.l0, l)
        };
        println!(
            "{:>7.2} {:>9.4} {:>9.4} {:>9.4} {:>9.3} {:>8} {:>8} {:>8}  edge {i} l0={l0:.3} l={len:.3}",
            s.time(),
            worst_pos.0,
            worst_neg.0,
            worst_abs.0,
            ratio,
            yielded,
            torn,
            over
        );
    }
}
