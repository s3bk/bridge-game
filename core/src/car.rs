//! A car crossing the deck.
//!
//! The car is not a rigid body with wheels: it is a moving load, which is what
//! a bridge engineer means by a car and what the solver can carry exactly. Its
//! weight is split between the two deck stations it straddles and between the
//! two deck lines, by bilinear interpolation, so the load travels across the
//! structure the way a wheel load does.
//!
//! It rides the deck: its height is the deck's height under it, so when the
//! deck sags the car goes down with it, and when the deck is gone the car
//! falls. That is the whole point of driving one across.

use crate::scene::Scene;

#[derive(Clone, Debug)]
pub struct Car {
    /// Front axle position along the span, in metres.
    pub x: f64,
    /// Speed along the deck, in m/s.
    pub speed: f64,
    /// Total mass, in kg.
    pub mass: f64,
    /// Distance between the axles, in metres.
    pub wheelbase: f64,
    /// Height of the car's underside above the deck, in metres.
    pub ride_height: f64,
    /// Height of the car body, for drawing.
    pub height: f64,
    /// Half the track width, in metres.
    pub half_width: f64,
    /// Height of the car's underside, in metres, in the same frame as the
    /// deck. It follows the deck while the deck holds it and falls under
    /// gravity once the deck is gone.
    pub y: f64,
    /// Downward speed while falling, in m/s.
    pub fall_speed: f64,
    /// True once the deck has dropped away from under the car.
    pub airborne: bool,
    /// True once the car has come down on the canyon floor: it is out of the
    /// run, not standing on a deck.
    pub crashed: bool,
}

impl Default for Car {
    fn default() -> Self {
        Self {
            x: -1.0,
            speed: 4.0,
            // A loaded lorry. A 2 t car is one percent of what this bridge
            // carries, so it would not bend the deck at all; 30 t is a real
            // fraction of the capacity and the deck answers to it.
            mass: 30000.0,
            wheelbase: 3.4,
            ride_height: 0.02,
            height: 1.3,
            half_width: 0.9,
            // Placed by the game on top of the deck slab; `settle` corrects it
            // on the first step anyway.
            y: 0.0,
            fall_speed: 0.0,
            airborne: false,
            crashed: false,
        }
    }
}

/// One wheel's share of the car: which deck node, and how much of the weight.
#[derive(Clone, Copy, Debug)]
pub struct WheelLoad {
    pub node: usize,
    /// Fraction of the car's weight on this node.
    pub share: f64,
}

impl Car {
    /// Advance the car by `dt` seconds. It drives in from before the span,
    /// across it, and off the far end.
    pub fn advance(&mut self, dt: f64, span: f64) {
        self.x += self.speed * dt;
        if self.x > span + self.wheelbase + 2.0 {
            // Off the bridge and away: nothing left to draw or load.
            self.x = span + self.wheelbase + 2.0;
        }
    }

    /// True once the car has driven off the far end.
    pub fn gone(&self, span: f64) -> bool {
        self.x >= span + self.wheelbase + 2.0 - 1e-9
    }

    /// The car's weight, in newtons.
    pub fn weight(&self) -> f64 {
        self.mass * 9.81
    }

    /// Where the car's weight goes, given the scene's deck stations.
    ///
    /// Each axle sits between two stations; its half of the weight is split
    /// between them by distance, and each of those is split between the two
    /// deck lines. So four nodes per axle, eight in all. An axle that is off
    /// the end of the span carries nothing onto the bridge, which is why a car
    /// half on the deck loads it with half its weight.
    pub fn loads(&self, sc: &Scene) -> Vec<WheelLoad> {
        let mut out: Vec<WheelLoad> = Vec::new();
        if self.crashed {
            // On the canyon floor: it is not resting on the bridge.
            return out;
        }
        let mut add = |node: usize, share: f64| {
            if share <= 0.0 {
                return;
            }
            if let Some(w) = out.iter_mut().find(|w| w.node == node) {
                w.share += share;
            } else {
                out.push(WheelLoad { node, share });
            }
        };
        // Front and rear axle: the load is shared equally between them.
        for axle in [self.x, self.x - self.wheelbase] {
            let Some((i, t)) = station(&sc.deck_x, axle) else {
                continue;
            };
            let (left, right) = sc.deck_line[i];
            let (left2, right2) = sc.deck_line[i + 1];
            add(left, 0.25 * (1.0 - t));
            add(right, 0.25 * (1.0 - t));
            add(left2, 0.25 * t);
            add(right2, 0.25 * t);
        }
        out
    }

    /// The deck height under the car, interpolated along the span, or `None`
    /// if the car is off the end. This is the surface the wheels stand on: the
    /// top of the slab, not the chord it sits on.
    pub fn deck_height(&self, sc: &Scene, deck_y: &[f64]) -> Option<f64> {
        let (i, t) = station(&sc.deck_x, self.x)?;
        Some(deck_y[i] * (1.0 - t) + deck_y[i + 1] * t + sc.deck_top)
    }

    /// The surface the car is standing on: the deck over the span, and the
    /// approach road at deck level before and after it. Off the bridge the car
    /// is on the road, not in the air.
    pub fn ground(&self, sc: &Scene, deck_y: &[f64]) -> f64 {
        match self.deck_height(sc, deck_y) {
            Some(h) => h,
            None if self.x < sc.deck_x[0] => deck_y[0] + sc.deck_top,
            None => deck_y[deck_y.len() - 1] + sc.deck_top,
        }
    }

    /// Let the car follow the deck, or fall once the deck is gone.
    ///
    /// `deck_y` is the height of each deck station. The car's underside is
    /// held at the surface height plus `ride_height` while the surface is
    /// under it. A deck that sags is followed: a few centimetres of deflection
    /// is what a bridge does. A deck that is suddenly far below the car has
    /// fallen away, and the car is in the air and falls under gravity until it
    /// meets the deck again.
    pub fn settle(&mut self, sc: &Scene, deck_y: &[f64], dt: f64) {
        /// How far the deck may drop below the car in one step and still be
        /// followed. A sag is centimetres; a collapse is metres.
        const FOLLOW_GAP: f64 = 0.3;
        if self.crashed {
            return;
        }
        let target = self.ground(sc, deck_y) + self.ride_height;
        if !self.airborne {
            if target < self.y - FOLLOW_GAP {
                // The deck dropped away under the car.
                self.airborne = true;
            } else {
                self.y = target;
                self.fall_speed = 0.0;
                return;
            }
        }
        self.fall_speed += 9.81 * dt;
        self.y -= self.fall_speed * dt;
        // The canyon floor stops it: a car that loses the deck lands in the
        // gorge, it does not fall out of the world. It stays there, out of the
        // run, until the next car comes along.
        let floor = sc.canyon_floor + self.ride_height;
        if self.y <= floor {
            self.y = floor;
            self.fall_speed = 0.0;
            self.airborne = false;
            self.crashed = true;
            return;
        }
        if self.y <= target {
            self.y = target;
            self.fall_speed = 0.0;
            self.airborne = false;
        }
    }

    /// True while the car is standing on the deck.
    pub fn on_deck(&self) -> bool {
        !self.airborne && !self.crashed
    }
}

/// Which station pair `x` falls between, and how far along it (0 to 1).
fn station(xs: &[f64], x: f64) -> Option<(usize, f64)> {
    if xs.len() < 2 || x < xs[0] || x >= xs[xs.len() - 1] {
        return None;
    }
    // The stations are few (a dozen at most), so a scan is the clearest way to
    // find the pair, and it does not assume even spacing.
    for i in 0..xs.len() - 1 {
        if x >= xs[i] && x < xs[i + 1] {
            let t = (x - xs[i]) / (xs[i + 1] - xs[i]);
            return Some((i, t));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::scene;

    #[test]
    fn a_car_fully_on_the_deck_loads_it_with_its_whole_weight() {
        let sc = scene::demo_bridge();
        let mut car = Car::default();
        // Both axles over the span: the wheelbase is 4.2 m, so the front axle
        // must be past 4.2 and short of the far end.
        for x in [4.5, 5.5, 7.25, 9.0] {
            car.x = x;
            let loads = car.loads(&sc);
            let total: f64 = loads.iter().map(|w| w.share).sum();
            assert!(
                (total - 1.0).abs() < 1e-12,
                "at x = {x} the shares sum to {total}"
            );
            // Every node it loads is a deck node.
            for w in &loads {
                assert!(
                    sc.deck_nodes.contains(&w.node),
                    "node {} is not deck",
                    w.node
                );
            }
        }
    }

    #[test]
    fn a_car_half_on_the_deck_loads_it_with_half_its_weight() {
        let sc = scene::demo_bridge();
        let mut car = Car::default();
        // Front axle just on the deck, rear axle still off the end.
        car.x = 1.0;
        let total: f64 = car.loads(&sc).iter().map(|w| w.share).sum();
        assert!((total - 0.5).abs() < 1e-12, "total = {total}");
    }

    #[test]
    fn the_load_moves_with_the_car() {
        let sc = scene::demo_bridge();
        let mut car = Car::default();
        car.x = 5.0;
        let a: Vec<usize> = car.loads(&sc).iter().map(|w| w.node).collect();
        car.x = 9.0;
        let b: Vec<usize> = car.loads(&sc).iter().map(|w| w.node).collect();
        assert_ne!(a, b, "the load must follow the car");
    }

    #[test]
    fn a_car_off_the_end_loads_nothing() {
        let sc = scene::demo_bridge();
        let mut car = Car::default();
        car.x = -3.0;
        assert!(car.loads(&sc).is_empty());
        // Past the far end by more than the wheelbase, so no axle is on the
        // deck either.
        car.x = sc.span + car.wheelbase + 3.0;
        assert!(car.loads(&sc).is_empty());
    }

    #[test]
    fn the_car_rides_the_deck() {
        let sc = scene::demo_bridge();
        let mut car = Car::default();
        car.x = 5.0;
        // A deck that has sagged by 5 cm.
        let deck_y: Vec<f64> = sc.deck_x.iter().map(|_| -0.05).collect();
        let h = car.deck_height(&sc, &deck_y).unwrap();
        assert!((h - (sc.deck_top - 0.05)).abs() < 1e-12, "h = {h}");
        car.settle(&sc, &deck_y, 1e-3);
        assert!(car.on_deck());
        assert!(
            (car.y - (sc.deck_top - 0.05 + car.ride_height)).abs() < 1e-12,
            "y = {}",
            car.y
        );
    }

    #[test]
    fn a_car_over_a_hole_falls() {
        let sc = scene::demo_bridge();
        let mut car = Car::default();
        car.x = 5.0;
        let flat: Vec<f64> = sc.deck_x.iter().map(|_| 0.0).collect();
        car.settle(&sc, &flat, 1e-3);
        assert!(car.on_deck());
        // The deck under it drops away.
        let gone: Vec<f64> = sc.deck_x.iter().map(|_| -3.0).collect();
        car.settle(&sc, &gone, 1e-3);
        assert!(!car.on_deck(), "the car must be in the air");
        let y0 = car.y;
        for _ in 0..10 {
            car.settle(&sc, &gone, 1e-3);
        }
        assert!(car.y < y0, "the car must keep falling");
        assert!(car.fall_speed > 0.0);
    }

    #[test]
    fn a_car_off_the_span_is_on_the_road() {
        // Before it reaches the bridge the car is on the approach, not in the
        // air: it must not fall while it drives in.
        let sc = scene::demo_bridge();
        let mut car = Car::default();
        car.x = -1.0;
        let flat: Vec<f64> = sc.deck_x.iter().map(|_| 0.0).collect();
        for _ in 0..100 {
            car.settle(&sc, &flat, 1e-3);
        }
        assert!(car.on_deck(), "the car fell off the approach");
        assert!(
            (car.y - (sc.deck_top + car.ride_height)).abs() < 1e-12,
            "y = {}",
            car.y
        );
    }

    #[test]
    fn a_falling_car_lands_on_the_deck_again() {
        let sc = scene::demo_bridge();
        let mut car = Car::default();
        car.x = 5.0;
        let flat: Vec<f64> = sc.deck_x.iter().map(|_| 0.0).collect();
        car.y = 5.0;
        car.airborne = true;
        for _ in 0..2000 {
            car.settle(&sc, &flat, 1e-3);
            if car.on_deck() {
                break;
            }
        }
        assert!(car.on_deck(), "the car must land");
        assert!(
            (car.y - (sc.deck_top + car.ride_height)).abs() < 1e-9,
            "y = {}",
            car.y
        );
    }
}
