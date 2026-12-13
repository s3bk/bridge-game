//! The browser shell for the bridge game.
//!
//! This is the thin layer between `bridge-core` and a page: it owns the model,
//! the solver and the car, steps them, and hands the renderer flat arrays of
//! node positions, member end points, member forces, the deck surface and the
//! car. No rendering happens here, so the same crate can be driven by a Bevy
//! shell later without touching the physics.

use bridge_core::car::Car;
use bridge_core::model::Model;
use bridge_core::scene::{self, Scene};
use bridge_core::solver::Solver;
use nalgebra::Vector3;
use wasm_bindgen::prelude::*;

/// Everything the page needs, in one object.
#[wasm_bindgen]
pub struct Game {
    model: Model,
    solver: Solver,
    scene: Scene,
    car: Car,
    /// Load on each deck node, in newtons, downwards. This is what is applied
    /// now; `load_target` is what the slider asks for, and the difference is
    /// ramped in over a fraction of a second.
    load: f64,
    /// The load the slider asks for, in newtons.
    load_target: f64,
    /// Whether the car is driving.
    car_on: bool,
    /// Stop the simulation when the first joint fails.
    pause_on_break: bool,
    /// Set when a step broke a joint and the run stopped for it.
    paused_by_break: bool,
    /// True once anything has failed (a joint or a member). The run stops at
    /// the first failure only: a collapse is a cascade, and stopping at every
    /// tear would stop it a step at a time.
    failed_once: bool,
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
        let mut model = Model::from_graph(&sc.graph, 1e7);
        // A load on a deck that has fallen away is a load on nothing: it fades
        // out below the deck, so a collapsed span is not pumped full of energy
        // by its own traffic. The floor is where the deck has genuinely gone,
        // not where it has merely sagged: a deck two metres down is still
        // carrying its traffic.
        model.load_floor = -2.0;
        model.load_taper = 1.0;
        let min_angle_deg = model.min_angle.to_degrees();
        let mut solver = Solver::new(1e-3, -0.05);
        solver.rayleigh_stiffness = 1e-4;
        let rest_y = model.nodes.iter().map(|n| n.pos.y).collect();
        let mut g = Game {
            model,
            solver,
            scene: sc,
            car: Car::default(),
            load: 0.0,
            load_target: 0.0,
            car_on: true,
            pause_on_break: true,
            paused_by_break: false,
            failed_once: false,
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
    ///
    /// The load is ramped in over a fraction of a second rather than applied
    /// in one step. A load that appears at once is an impact: at 400 kN per
    /// node the deck accelerates at 292 m/s^2, so it is already moving at
    /// 33 m/s before a single member has given way, and the collapse that
    /// follows is a collision, not a failure. Traffic arrives, it does not
    /// land from orbit.
    pub fn set_load_kn(&mut self, kn: f64) {
        self.load_target = kn.max(0.0) * 1e3;
    }

    pub fn load_kn(&self) -> f64 {
        self.load_target / 1e3
    }

    /// Move the applied load towards what the slider asks for, over about a
    /// tenth of a second.
    fn ramp_load(&mut self, dt: f64) {
        let k = (dt / 0.1).clamp(0.0, 1.0);
        self.load += (self.load_target - self.load) * k;
        if (self.load_target - self.load).abs() < 1.0 {
            self.load = self.load_target;
        }
    }

    /// Put the car on the road, or take it off.
    pub fn set_car_on(&mut self, on: bool) {
        self.car_on = on;
        if !on {
            self.car = self.fresh_car();
            self.car.x = -100.0;
        } else if self.car.gone(self.scene.span) || self.car.x < -50.0 {
            // Back to the start of the approach, ready for another run.
            self.car = self.fresh_car();
        }
        self.apply_load();
    }

    pub fn car_on(&self) -> bool {
        self.car_on
    }

    /// Car speed in km/h.
    pub fn set_car_speed(&mut self, kmh: f64) {
        self.car.speed = (kmh / 3.6).max(0.0);
    }

    pub fn car_speed(&self) -> f64 {
        self.car.speed * 3.6
    }

    /// Car mass in tonnes. The load it puts on the deck follows at once, so
    /// the slider bends the bridge while the car is standing on it.
    pub fn set_car_mass_t(&mut self, t: f64) {
        self.car.mass = t.max(0.0) * 1e3;
        self.apply_load();
    }

    pub fn car_mass_t(&self) -> f64 {
        self.car.mass / 1e3
    }

    /// A fresh car that keeps the settings the sliders set: speed and mass
    /// belong to the driver, not to the particular vehicle on the road.
    fn fresh_car(&self) -> Car {
        let mut car = Car::default();
        car.speed = self.car.speed;
        car.mass = self.car.mass;
        car
    }

    /// Stop the run when the first joint fails, so the failure can be looked
    /// at instead of scrolling past.
    pub fn set_pause_on_break(&mut self, on: bool) {
        self.pause_on_break = on;
    }

    pub fn pause_on_break(&self) -> bool {
        self.pause_on_break
    }

    /// True if the run stopped because a joint failed. Cleared by `resume`.
    pub fn paused_by_break(&self) -> bool {
        self.paused_by_break
    }

    /// Carry on after a break stopped the run.
    pub fn resume(&mut self) {
        self.paused_by_break = false;
    }

    /// How many members have torn so far.
    pub fn torn_count(&self) -> usize {
        self.model.edges.iter().filter(|e| e.torn).count()
    }

    /// Advance the simulation by `n` steps of the solver's own dt.
    ///
    /// Returns the number of steps actually taken: fewer than `n` when a joint
    /// failed and the run is set to stop for it.
    pub fn step(&mut self, n: usize) -> usize {
        if self.paused_by_break {
            return 0;
        }
        let dt = self.solver.dt;
        let mut taken = 0;
        for _ in 0..n {
            let before = self.model.broken.len();
            let torn_before = self.model.edges.iter().filter(|e| e.torn).count();
            let r = self.solver.step(&mut self.model);
            self.steps += 1;
            taken += 1;
            if r.energy_error > self.worst_gain {
                self.worst_gain = r.energy_error;
            }
            self.projected += r.energy_projected;
            // The car drives and follows the deck. It is advanced after the
            // solve, so the load it applies next step is the load at the
            // position it has reached.
            if self.car_on {
                self.car.advance(dt, self.scene.span);
                if self.car.gone(self.scene.span) {
                    // Off the far end: another car comes along, so the demo
                    // keeps running without anyone pressing reset.
                    self.car = self.fresh_car();
                }
                let deck_y = self.deck_heights();
                self.car.settle(&self.scene, &deck_y, dt);
            }
            self.ramp_load(dt);
            self.apply_load();
            let torn_now = self.model.edges.iter().filter(|e| e.torn).count();
            let failed = self.model.broken.len() > before || torn_now > torn_before;
            if failed && self.pause_on_break && !self.failed_once {
                self.failed_once = true;
                self.paused_by_break = true;
                break;
            }
        }
        taken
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
            if e.torn {
                out.push(0.0);
                continue;
            }
            let pa = self.model.nodes[e.a].pos;
            let pb = self.model.nodes[e.b].pos;
            let l = (pb - pa).norm();
            let strain = if e.l0 > 1e-9 { (l - e.l0) / e.l0 } else { 0.0 };
            let f = (e.ea * strain).clamp(-e.caps.compression, e.caps.tension);
            out.push((f / 1e3) as f32);
        }
        out
    }

    /// 1 for a member at its capacity (yielding or buckling), 0 otherwise.
    pub fn yielded_flags(&self) -> Vec<u8> {
        self.model
            .edges
            .iter()
            .map(|e| {
                if e.torn {
                    return 0;
                }
                let pa = self.model.nodes[e.a].pos;
                let pb = self.model.nodes[e.b].pos;
                let l = (pb - pa).norm();
                let strain = if e.l0 > 1e-9 { (l - e.l0) / e.l0 } else { 0.0 };
                let f = e.ea * strain;
                (f > e.caps.tension || f < -e.caps.compression) as u8
            })
            .collect()
    }

    /// 1 for a member that has torn, so the page can leave it out.
    pub fn torn_flags(&self) -> Vec<u8> {
        self.model.edges.iter().map(|e| e.torn as u8).collect()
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

    /// The canyon floor, in metres below the deck.
    pub fn canyon_floor(&self) -> f64 {
        self.scene.canyon_floor
    }

    /// The unloaded height of the deck surface, for the page's colour ramp.
    pub fn deck_height(&self) -> f64 {
        self.scene.deck_y + self.scene.deck_top
    }

    /// Height of each deck station, averaged over the two deck lines.
    pub fn deck_heights(&self) -> Vec<f64> {
        self.scene
            .deck_line
            .iter()
            .map(|&(l, r)| 0.5 * (self.model.nodes[l].pos.y + self.model.nodes[r].pos.y))
            .collect()
    }

    /// The deck surface as triangles: x y z per vertex, six vertices per panel,
    /// plus the panel's normal so the page can shade it.
    ///
    /// The slab sits on top of the bottom chord and is `deck_top` thick, so the
    /// car drives over the floor beams and the deck-plane diagonals instead of
    /// through them, and the slab reads as a deck rather than as a sheet.
    pub fn deck_surface(&self) -> Vec<f32> {
        let mut out = Vec::new();
        let top = self.scene.deck_top;
        let mut quad = |a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]| {
            for tri in [[a, b, c], [a, c, d]] {
                for v in tri {
                    out.push(v[0] as f32);
                    out.push(v[1] as f32);
                    out.push(v[2] as f32);
                }
            }
        };
        for i in 0..self.scene.deck_line.len() - 1 {
            let (l0, r0) = self.scene.deck_line[i];
            let (l1, r1) = self.scene.deck_line[i + 1];
            let p = |n: usize, dy: f64| {
                let q = self.model.nodes[n].pos;
                [q.x, q.y + dy, q.z]
            };
            // Top face, then the two side faces down to the chord. The slab
            // sits on the chord, so the deck-plane bracing at chord level runs
            // along its underside and the car drives over it.
            quad(p(l0, top), p(r0, top), p(r1, top), p(l1, top));
            for (a, b) in [(l0, l1), (r0, r1)] {
                quad(p(a, 0.0), p(b, 0.0), p(b, top), p(a, top));
            }
        }
        // The approach road at each end, so the car drives onto the bridge
        // instead of appearing out of the air. It is at the top of the slab,
        // so the car does not step down at the abutment.
        let z = 1.2f32;
        let y = self.scene.deck_top as f32;
        let ends = [
            (-8.0f32, 0.0f32),
            (self.scene.span as f32, self.scene.span as f32 + 8.0),
        ];
        for (x0, x1) in ends {
            for tri in [
                [[x0, y, -z], [x1, y, -z], [x1, y, z]],
                [[x0, y, -z], [x1, y, z], [x0, y, z]],
            ] {
                for v in tri {
                    out.extend_from_slice(&v);
                }
            }
        }
        out
    }

    /// The canyon the bridge crosses, as triangles: x y z per vertex.
    ///
    /// Two plateau tops at road level either side of the gorge, the gorge
    /// walls down to the floor, and the floor itself. The channel runs along z
    /// and is open at both ends, so it reads as a canyon the bridge crosses
    /// rather than as a hole in a table. The page colours it by height: grass
    /// on the plateaus, rock in the gorge.
    pub fn canyon_surface(&self) -> Vec<f32> {
        let top = self.scene.deck_top;
        let floor = self.scene.canyon_floor;
        let (x0, x1) = self.scene.gorge;
        let half = 16.0;
        let reach = 10.0;
        let mut out = Vec::new();
        let mut quad = |a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]| {
            for tri in [[a, b, c], [a, c, d]] {
                for v in tri {
                    out.push(v[0] as f32);
                    out.push(v[1] as f32);
                    out.push(v[2] as f32);
                }
            }
        };
        // Plateau tops, either side of the gorge.
        quad(
            [x0 - reach, top, -half],
            [x0, top, -half],
            [x0, top, half],
            [x0 - reach, top, half],
        );
        quad(
            [x1, top, -half],
            [x1 + reach, top, -half],
            [x1 + reach, top, half],
            [x1, top, half],
        );
        // The gorge walls, and the floor between them.
        quad(
            [x0, floor, -half],
            [x0, top, -half],
            [x0, top, half],
            [x0, floor, half],
        );
        quad(
            [x1, floor, -half],
            [x1, top, -half],
            [x1, top, half],
            [x1, floor, half],
        );
        quad(
            [x0, floor, -half],
            [x1, floor, -half],
            [x1, floor, half],
            [x0, floor, half],
        );
        out
    }

    /// The car, as a box: centre x y z, then half extents x y z, then its
    /// state: 0 on the deck, 1 in the air, 2 down in the gorge.
    pub fn car_box(&self) -> Vec<f32> {
        if !self.car_on || self.car.gone(self.scene.span) {
            return Vec::new();
        }
        let state = if self.car.crashed {
            2.0
        } else if self.car.airborne {
            1.0
        } else {
            0.0
        };
        vec![
            self.car.x as f32,
            (self.car.y + 0.5 * self.car.height) as f32,
            0.0,
            (0.5 * self.car.wheelbase) as f32,
            (0.5 * self.car.height) as f32,
            self.car.half_width as f32,
            state,
        ]
    }

    /// Start over with the same scene and the same load.
    pub fn reset(&mut self) {
        let load = self.load_target / 1e3;
        let speed = self.car.speed;
        let mass = self.car.mass;
        let car_on = self.car_on;
        let pause = self.pause_on_break;
        *self = Game::new();
        self.set_load_kn(load);
        self.car.speed = speed;
        self.car.mass = mass;
        self.set_car_on(car_on);
        self.pause_on_break = pause;
    }
}

impl Game {
    /// Put the deck load and the car's weight on the model.
    ///
    /// The load is added as *mass*, not as a force. A 400 kN deck load is a
    /// 40 t weight, and a weight has mass: adding it as a bare force makes the
    /// deck accelerate at 285 m/s^2, because a 40 t load is being carried by a
    /// 1.4 t node, and the collapse that follows is a slingshot rather than a
    /// failure. With the mass added, gravity does the work: the deck sags
    /// under the load at the rate a loaded deck sags, the members carry it,
    /// and when they give way the load falls at g like everything else.
    ///
    /// The mass ratio stays sane this way. A 40 t load on a 5 t slab node is
    /// 8:1; the same load as a force on a 20 kg truss node was 2000:1, which
    /// is what flung the pieces.
    fn apply_load(&mut self) {
        let slab = 12.0 * 2.4 * 0.25 * 2400.0;
        let slab_share = slab / self.scene.deck_nodes.len() as f64;
        for n in &mut self.model.external {
            *n = Vector3::zeros();
        }
        self.model.extra_mass.fill(0.0);
        let load_mass = self.load / 9.81;
        for &n in &self.scene.deck_nodes {
            self.model.extra_mass[n] = slab_share + load_mass;
        }
        if self.car_on && !self.car.gone(self.scene.span) {
            for l in self.car.loads(&self.scene) {
                self.model.extra_mass[l.node] += self.car.mass * l.share;
            }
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
        g.set_car_on(false);
        // Far past anything the bridge carries: members fold and joints fail.
        g.set_load_kn(40000.0);
        g.set_pause_on_break(false);
        for _ in 0..400 {
            g.step(5);
            if g.broken_count() > 0 {
                break;
            }
        }
        assert!(g.broken_count() > 0, "no joint broke under 40000 kN/node");
        let n = g.node_count();
        assert_eq!(g.positions().len(), 3 * n);
        assert_eq!(g.fixed_flags().len(), n);
        let edges = g.edges();
        assert_eq!(edges.len(), 2 * g.edge_count());
        assert!(edges.iter().all(|&i| (i as usize) < n));
        assert_eq!(g.forces().len(), g.edge_count());
        assert_eq!(g.yielded_flags().len(), g.edge_count());
        assert_eq!(g.broken_points().len(), 3 * g.broken_count());
        assert!(g.broken_json().starts_with('['));
        assert_eq!(g.deck_surface().len() % 9, 0);
        assert_eq!(g.deck_heights().len(), g.scene.deck_x.len());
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
        assert_eq!(g.load_kn(), 0.0);
    }

    #[test]
    fn the_run_stops_at_the_first_break() {
        let mut g = Game::new();
        g.set_car_on(false);
        g.set_load_kn(40000.0);
        assert!(g.pause_on_break());
        let mut steps = 0;
        for _ in 0..2000 {
            steps += g.step(5);
            if g.paused_by_break() {
                break;
            }
        }
        assert!(steps > 0, "the run must have taken steps");
        assert!(g.paused_by_break(), "the run must stop for the break");
        // The run stops at the first failure of either kind: a joint folding
        // below the minimum angle, or a member tearing. At this load it is a
        // tear, so what matters is that it stopped at one, not at a dozen.
        let torn = g.torn_flags().iter().filter(|&&t| t > 0).count();
        assert_eq!(
            g.broken_count() + torn,
            1,
            "it must stop at the first failure"
        );
        // And it stays stopped until it is told to carry on.
        assert_eq!(g.step(5), 0);
        g.resume();
        assert!(g.step(5) > 0);
    }

    #[test]
    fn the_car_crosses_and_its_load_moves() {
        let mut g = Game::new();
        g.set_car_speed(30.0);
        let mut seen = std::collections::HashSet::new();
        for _ in 0..400 {
            g.step(5);
            let loaded: Vec<usize> = (0..g.node_count())
                .filter(|&i| g.model.extra_mass[i] > 1000.0)
                .collect();
            seen.extend(loaded);
        }
        assert!(seen.len() > 4, "the load must move across the deck");
        assert!(g.car.x > 0.0, "the car must have driven in");
    }

    #[test]
    fn a_heavier_car_loads_the_deck_more() {
        let mut g = Game::new();
        g.set_car_speed(0.0);
        // Put the car over the middle of the span, where both axles are on the
        // deck.
        g.car.x = 6.0;
        g.set_car_mass_t(10.0);
        g.apply_load();
        let light: f64 = g.model.extra_mass.iter().sum();
        g.set_car_mass_t(40.0);
        g.apply_load();
        let heavy: f64 = g.model.extra_mass.iter().sum();
        assert!(
            heavy - light > 29_000.0,
            "light {light}, heavy {heavy}: 30 t more must be on the model"
        );
        assert!((g.car_mass_t() - 40.0).abs() < 1e-12);
        // And the mass survives a reset, like the speed does.
        g.reset();
        assert!((g.car_mass_t() - 40.0).abs() < 1e-12);
    }
}
