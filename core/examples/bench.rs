//! Where the time goes once the bridge explodes.
//!
//! Runs the demo bridge at a load that tears it apart and prints, per block of
//! 20 steps (one browser frame), the wall time, the node count, the Newton
//! iterations and how many steps failed to converge. Flushes every block so a
//! run that wedges still shows where.
//!
//! `cargo run --release --example bench -- [load_kn] [blocks]`

use bridge_core::model::Model;
use bridge_core::scene;
use bridge_core::solver::Solver;
use nalgebra::Vector3;
use std::io::Write;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let load_kn: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(2000.0);
    let nblocks: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(150);

    let sc = scene::demo_bridge();
    let mut model = Model::from_graph(&sc.graph, 1e7);
    // The same setup the page uses: a deck slab, and loads that fade out
    // below the deck so a collapsed span is not pumped full of energy by its
    // own traffic.
    model.load_floor = -0.5;
    model.load_taper = 0.5;
    let slab = 12.0 * 2.4 * 0.25 * 2400.0;
    for &n in &sc.deck_nodes {
        model.extra_mass[n] = slab / sc.deck_nodes.len() as f64;
    }
    let mut solver = Solver::new(1e-3, -0.05);
    solver.rayleigh_stiffness = 1e-4;
    for &n in &sc.deck_nodes {
        model.external[n] = Vector3::new(0.0, -load_kn * 1e3, 0.0);
    }

    println!(
        "{:>5} {:>7} {:>6} {:>9} {:>9} {:>6} {:>6} {:>10}",
        "block", "t", "nodes", "ms/frame", "iters/st", "unconv", "broke", "lowest y"
    );
    let mut out = std::io::stdout();
    for block in 0..nblocks {
        let t0 = Instant::now();
        let mut iters = 0usize;
        let mut unconv = 0usize;
        let mut broke = 0usize;
        for _ in 0..20 {
            let r = solver.step(&mut model);
            iters += r.newton_iters;
            broke += r.broke;
            if !r.converged {
                unconv += 1;
            }
        }
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        let low = model
            .nodes
            .iter()
            .map(|n| n.pos.y)
            .fold(f64::INFINITY, f64::min);
        if block % 2 == 0 || broke > 0 || unconv > 0 {
            println!(
                "{:>5} {:>7.2} {:>6} {:>9.2} {:>9.1} {:>6} {:>6} {:>10.2}",
                block,
                solver.time(),
                model.nodes.len(),
                ms,
                iters as f64 / 20.0,
                unconv,
                broke,
                low
            );
            let _ = out.flush();
        }
        if ms > 5000.0 {
            println!("stopping: a frame took {ms:.0} ms");
            break;
        }
    }
}
