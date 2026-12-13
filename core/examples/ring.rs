//! Does the bridge come back, or does it keep ringing?
//!
//! Drives the car across, then runs on with the deck load only and prints the
//! sag every second. A bridge that comes back is at the same sag it started
//! at; a bridge that rings is still moving; a bridge that keeps a set has
//! yielded somewhere and does not return at all.
//!
//! `cargo run --release --example ring -- [load_kn] [car_t] [damping]`

use bridge_core::car::Car;
use bridge_core::model::Model;
use bridge_core::scene;
use bridge_core::solver::Solver;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let load_kn: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(140.0);
    let car_t: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(60.0);
    let damping: f64 = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(1e-4);

    let sc = scene::demo_bridge();
    let slab = 12.0 * 2.4 * 0.25 * 2400.0;
    let load_mass = load_kn * 1e3 / 9.81;

    let mut m = Model::from_graph(&sc.graph, 1e7);
    m.load_floor = -2.0;
    m.load_taper = 1.0;
    let mut s = Solver::new(1e-3, -0.05);
    s.rayleigh_stiffness = damping;

    let rest: Vec<f64> = m.nodes.iter().map(|n| n.pos.y).collect();
    let sag = |m: &Model| {
        m.nodes
            .iter()
            .enumerate()
            .map(|(i, n)| rest.get(i).copied().unwrap_or(n.pos.y) - n.pos.y)
            .fold(0.0f64, f64::max)
    };
    let apply = |m: &mut Model, car: Option<&Car>| {
        m.extra_mass.fill(0.0);
        for &n in &sc.deck_nodes {
            m.extra_mass[n] = slab / sc.deck_nodes.len() as f64 + load_mass;
        }
        if let Some(c) = car {
            for w in c.loads(&sc) {
                m.extra_mass[w.node] += c.mass * w.share;
            }
        }
    };
    let settle = |s: &mut Solver, m: &mut Model, secs: f64| {
        for _ in 0..(secs / s.dt) as usize {
            s.step(m);
        }
    };

    apply(&mut m, None);
    settle(&mut s, &mut m, 20.0);
    let at_rest = sag(&m);
    println!("deck load only, settled: sag {at_rest:.4} m");

    let mut car = Car::default();
    car.mass = car_t * 1e3;
    let mut x = -1.0;
    let mut peak = 0.0f64;
    while x < sc.span + 6.0 {
        car.x = x;
        apply(&mut m, Some(&car));
        s.step(&mut m);
        peak = peak.max(sag(&m));
        x += car.speed * s.dt;
    }
    apply(&mut m, None);
    println!(
        "car gone at t={:.2} s, peak sag under it {peak:.4} m",
        s.time()
    );
    println!("{:>7} {:>9} {:>9}", "t after", "sag m", "vs rest");
    for i in 1..=60 {
        settle(&mut s, &mut m, 1.0);
        println!("{:>7} {:>9.4} {:>+9.4}", i, sag(&m), sag(&m) - at_rest);
    }
}
