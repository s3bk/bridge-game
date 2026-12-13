//! Does the bridge spring back when the car has gone?
//!
//! Three scenarios on the demo bridge, each settled long enough to be at rest:
//!
//! 1. the deck load alone,
//! 2. the deck load with the car driven across it,
//! 3. the deck load again, after the car has gone,
//!
//! and a fourth that takes the deck load off entirely. A bridge that keeps a
//! set after the car has gone has yielded somewhere: past its capacity a
//! member carries no more than the capacity and its axial stiffness falls to a
//! hundredth of EA, so it is nearly slack and the deck's own weight holds it
//! down. A bridge that does not come back when the load is taken off has a
//! rest length that moved, which nothing in the model should do.
//!
//! `cargo run --release --example recover -- [load_kn] [car_t]`

use bridge_core::car::Car;
use bridge_core::model::Model;
use bridge_core::scene;
use bridge_core::solver::Solver;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let load_kn: f64 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(140.0);
    let car_t: f64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(60.0);

    let sc = scene::demo_bridge();
    let slab = 12.0 * 2.4 * 0.25 * 2400.0;
    let load_mass = load_kn * 1e3 / 9.81;

    let mut m = Model::from_graph(&sc.graph, 1e7);
    m.load_floor = -2.0;
    m.load_taper = 1.0;
    let mut s = Solver::new(1e-3, -0.05);
    s.rayleigh_stiffness = 1e-4;

    let rest: Vec<f64> = m.nodes.iter().map(|n| n.pos.y).collect();
    let sag = |m: &Model| {
        m.nodes
            .iter()
            .enumerate()
            .map(|(i, n)| rest.get(i).copied().unwrap_or(n.pos.y) - n.pos.y)
            .fold(0.0f64, f64::max)
    };
    let report = |m: &Model, t: f64, tag: &str| {
        let mut yielded = 0;
        let mut worst = 0.0f64;
        for e in &m.edges {
            if e.torn {
                continue;
            }
            let l = (m.nodes[e.b].pos - m.nodes[e.a].pos).norm();
            let strain = (l - e.l0) / e.l0;
            worst = worst.max(strain);
            let cap = if strain >= 0.0 {
                e.caps.tension
            } else {
                e.caps.compression
            };
            if (e.ea * strain).abs() > cap {
                yielded += 1;
            }
        }
        println!(
            "{tag:<24} t={:>6.2} s  sag={:>7.4} m  worst strain={:>8.4}  yielded={:>3}  torn={:>3}  broken={:>3}",
            t,
            sag(m),
            worst,
            yielded,
            m.edges.iter().filter(|e| e.torn).count(),
            m.broken.len()
        );
    };
    // The deck load, and the car on top of it if `car` is Some.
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

    // 1. The deck load alone.
    apply(&mut m, None);
    settle(&mut s, &mut m, 8.0);
    report(&m, s.time(), "deck load only");

    // 2. The car, driven across at its own speed.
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
    report(&m, s.time(), "car at the far end");
    println!("{:<24} peak sag under the car = {:.4} m", "", peak);

    // 3. The car gone, the deck load only again.
    apply(&mut m, None);
    settle(&mut s, &mut m, 8.0);
    report(&m, s.time(), "car gone, settled");

    // 4. And the deck load off entirely: it should come back to level.
    m.extra_mass.fill(0.0);
    settle(&mut s, &mut m, 8.0);
    report(&m, s.time(), "load off, settled");

    // 5. Repeated passes: does the set ratchet, or is it the same every time?
    // A bridge that keeps a little more of the bend after each lorry is one
    // that yields a little more each time, and that is the complaint.
    apply(&mut m, None);
    settle(&mut s, &mut m, 8.0);
    let before: Vec<f64> = sc
        .deck_line
        .iter()
        .map(|&(l, r)| 0.5 * (m.nodes[l].pos.y + m.nodes[r].pos.y))
        .collect();
    println!("\npass  residual (mm, deck stations left to right)");
    for pass in 1..=5 {
        let mut car = Car::default();
        car.mass = car_t * 1e3;
        let mut x = -1.0;
        while x < sc.span + 6.0 {
            car.x = x;
            apply(&mut m, Some(&car));
            s.step(&mut m);
            x += car.speed * s.dt;
        }
        apply(&mut m, None);
        settle(&mut s, &mut m, 8.0);
        let now: Vec<f64> = sc
            .deck_line
            .iter()
            .map(|&(l, r)| 0.5 * (m.nodes[l].pos.y + m.nodes[r].pos.y))
            .collect();
        let d: Vec<String> = before
            .iter()
            .zip(&now)
            .map(|(a, b)| format!("{:+.1}", (b - a) * 1e3))
            .collect();
        println!("{pass:>4}  {}", d.join(" "));
    }
}
