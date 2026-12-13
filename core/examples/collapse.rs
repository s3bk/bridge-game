//! How a collapse looks: does it fall, or does it explode?
//!
//! Runs the demo bridge past its capacity and prints, once per frame, the
//! fastest node, the highest node and how far the debris has spread. A bridge
//! that fails should sag, shed members and drop; a bridge that explodes shows
//! up here as speeds in the hundreds of metres per second and pieces leaving
//! the scene.
//!
//! `cargo run --release --example collapse -- [load_kn]`

use bridge_core::model::Model;
use bridge_core::scene;
use bridge_core::solver::Solver;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let load_kn: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(400.0);

    let sc = scene::demo_bridge();
    let mut m = Model::from_graph(&sc.graph, 1e7);
    // The load fades out once the deck has dropped away, not as soon as it
    // sags: a deck that is still there is still carrying its traffic, and a
    // deck that has fallen is not. The floor is where the deck has genuinely
    // gone, so the traffic goes with it.
    m.load_floor = -2.0;
    m.load_taper = 1.0;
    let slab = 12.0 * 2.4 * 0.25 * 2400.0;
    for &n in &sc.deck_nodes {
        m.extra_mass[n] = slab / sc.deck_nodes.len() as f64;
    }
    // The load is mass, as the page applies it: a 400 kN deck load is a 40 t
    // weight, and a weight has mass. A bare force on a 1.4 t node accelerates
    // the deck at 285 m/s^2 and the collapse is a slingshot.
    let load_mass = load_kn * 1e3 / 9.81;
    for &n in &sc.deck_nodes {
        m.extra_mass[n] += load_mass;
    }
    let mut s = Solver::new(1e-3, -0.05);
    s.rayleigh_stiffness = 1e-4;

    println!(
        "{:>7} {:>6} {:>9} {:>9} {:>9} {:>8} {:>11} {:>10}",
        "t", "nodes", "fastest", "lowest y", "spread x", "broken", "energy", "worst gain"
    );
    let mut worst_speed: f64 = 0.0;
    for frame in 0..120 {
        let mut worst_gain = f64::NEG_INFINITY;
        for _ in 0..20 {
            let r = s.step(&mut m);
            worst_gain = worst_gain.max(r.energy_error);
        }
        let (fastest, which) = m
            .nodes
            .iter()
            .enumerate()
            .map(|(i, n)| (n.vel.norm(), i))
            .fold((0.0f64, 0usize), |a, b| if b.0 > a.0 { b } else { a });
        worst_speed = worst_speed.max(fastest);
        let low = m
            .nodes
            .iter()
            .map(|n| n.pos.y)
            .fold(f64::INFINITY, f64::min);
        let (xmin, xmax) = m.nodes.iter().fold((f64::MAX, f64::MIN), |(a, b), n| {
            (a.min(n.pos.x), b.max(n.pos.x))
        });
        if frame % 4 == 0 || frame < 8 || fastest > 40.0 {
            let mass = m.mass();
            println!(
                "{:>7.2} {:>6} {:>9.2} {:>9.2} {:>9.2} {:>8} {:>11.3e} {:>10.2e}  node {which} m={:.0} kg",
                s.time(),
                m.nodes.len(),
                fastest,
                low,
                xmax - xmin,
                m.broken.len(),
                m.total_energy(&m.positions(), &m.velocities()),
                worst_gain,
                mass[3 * which],
            );
        }
    }
    println!("\nfastest node over the run: {worst_speed:.1} m/s");
    println!("free fall from the deck for 1 s would be {:.1} m/s", 9.81);
}
