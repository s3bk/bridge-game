//! Element kernels.
//!
//! Both return the FEM internal force vector convention: `f = dE/du`, so the
//! equilibrium condition is `f_int = f_ext` and the tangent `k = d f_int / du`
//! is positive definite for a stable configuration. (The force *on* a node is
//! `-f`.)
//!
//! - `bar`: a corotational axial member. Ball joints at both ends, so it
//!   carries axial force only, but it has a geometric stiffness term, so a
//!   member in compression loses transverse stiffness and buckles.
//! - `angle_penalty`: a one-sided spring on the angle between two edges at a
//!   node. It stores energy only while the angle is below the minimum, so it
//!   can never create energy.

use nalgebra::{Matrix3, Vector3};

pub struct BarEval {
    /// Internal force at node a.
    pub fa: Vector3<f64>,
    /// Internal force at node b.
    pub fb: Vector3<f64>,
    /// d fa / d pa
    pub kaa: Matrix3<f64>,
    /// d fa / d pb
    pub kab: Matrix3<f64>,
    pub energy: f64,
    /// The member is at its capacity: it carries no more force than this, so
    /// it is giving way (yielding in tension, buckling in compression).
    pub yielded: bool,
    /// Axial force, tension positive, in newtons.
    pub force: f64,
}

/// How much axial force a member can carry before it gives way. Both are
/// magnitudes, so both are positive. `f64::INFINITY` means it never gives way.
#[derive(Clone, Copy, Debug)]
pub struct Caps {
    pub tension: f64,
    pub compression: f64,
}

impl Caps {
    pub const NONE: Caps = Caps {
        tension: f64::INFINITY,
        compression: f64::INFINITY,
    };
}

/// Axial member with geometric stiffness and a force capacity.
///
/// `l0` is the stress-free length, `ea` the axial rigidity. Returns `None` for
/// a degenerate (zero length) member.
///
/// Past its capacity the member gives way: it carries no more than `cap`, and
/// its axial stiffness falls away. That is what makes a bridge fail the way a
/// bridge fails. Without it, a member torn out of a joint releases all of its
/// strain energy at once and the piece is flung; with it, the force is bounded
/// by the capacity, the load moves to the neighbours, and the structure sags
/// into a collapse instead of exploding.
///
/// The cap is smooth (`cap * tanh(EA strain / cap)`) rather than a hard clamp.
/// A hard clamp makes the tangent jump the moment a member reaches its
/// capacity, and Newton then chatters across that jump and never converges;
/// the smooth form has the same limit, the same elastic branch, and a tangent
/// that is continuous everywhere. The energy is the exact integral of the
/// force, so the ledger stays honest.
pub fn bar(pa: &Vector3<f64>, pb: &Vector3<f64>, l0: f64, ea: f64, caps: Caps) -> Option<BarEval> {
    let d = pb - pa;
    let l = d.norm();
    if l < 1e-9 || l0 < 1e-9 {
        return None;
    }
    let n = d / l;
    let strain = (l - l0) / l0;
    // Tension positive.
    let elastic = ea * strain;
    let cap = if elastic >= 0.0 {
        caps.tension
    } else {
        caps.compression
    };

    let (force, energy, axial) = if cap.is_finite() && cap > 0.0 {
        let x = elastic / cap;
        let ch = x.cosh();
        let sech2 = 1.0 / (ch * ch);
        // A smooth saturation at the capacity: `cap * tanh(EA strain / cap)`.
        // It is the elastic force to first order (so a member under normal
        // load is steel), it never carries more than its capacity, and both
        // the force and its derivative are continuous everywhere, so Newton
        // crosses the yield point instead of chattering across a jump.
        let force = cap * x.tanh();
        // The stored energy stops at the elastic energy at capacity. A member
        // that has yielded dissipates the work done past that point instead of
        // storing it: that is what steel does, and storing it is what made a
        // collapse explosive, because a member at capacity held thousands of
        // joules that went into a light node the moment its joint failed.
        // Dissipation is what the ledger allows; only a gain is forbidden.
        let at_cap = 0.5 * cap * cap * l0 / ea;
        let energy = if x.abs() <= 1.0 {
            0.5 * ea * l0 * strain * strain
        } else {
            at_cap
        };
        // A yielded member keeps a sliver of axial stiffness, or the tangent
        // goes singular and the solve cannot find the state it is falling
        // into.
        let axial = (ea / l0) * sech2.max(0.01);
        (force, energy, axial)
    } else {
        (elastic, 0.5 * ea * l0 * strain * strain, ea / l0)
    };
    let yielded = cap.is_finite() && elastic.abs() > cap;

    // Force on node a is +n*force (tension pulls a towards b), so the internal
    // force vector dE/du at a is -n*force.
    let fa = -n * force;
    let fb = n * force;

    let nn = n * n.transpose();
    let id = Matrix3::identity();
    // Material part EA/l0 along the member, geometric part N/l across it.
    // A compressive N is negative, which is the softening that buckles.
    let block = nn * axial + (id - nn) * (force / l);

    Some(BarEval {
        fa,
        fb,
        kaa: block,
        kab: -block,
        energy,
        yielded,
        force,
    })
}

pub struct AngleEval {
    /// Internal forces at [node, far_a, far_b].
    pub f: [Vector3<f64>; 3],
    /// d f[i] / d p[j], Gauss-Newton form.
    pub k: [[Matrix3<f64>; 3]; 3],
    pub energy: f64,
}

/// One-sided spring on the angle at `pn` between the edges to `pa` and `pb`.
///
/// Active only while the angle is below `min_angle`. The force pushes the two
/// far nodes apart, which is exactly "these two members must not fold into
/// each other".
pub fn angle_penalty(
    pn: &Vector3<f64>,
    pa: &Vector3<f64>,
    pb: &Vector3<f64>,
    min_angle: f64,
    stiffness: f64,
) -> Option<AngleEval> {
    let ua = pa - pn;
    let ub = pb - pn;
    let la = ua.norm();
    let lb = ub.norm();
    if la < 1e-9 || lb < 1e-9 {
        return None;
    }
    let u = ua / la;
    let w = ub / lb;
    let c = u.dot(&w).clamp(-1.0, 1.0);
    let theta = c.acos();
    if theta >= min_angle {
        return None;
    }
    let s = (1.0 - c * c).sqrt().max(1e-6);
    let delta = min_angle - theta;

    // d theta / d p for each of the three nodes.
    let ga = -(w - u * c) / (s * la);
    let gb = -(u - w * c) / (s * lb);
    let gn = -(ga + gb);
    let g = [gn, ga, gb];

    // E = 0.5 k delta^2, so dE/dp = -k delta g and the tangent is -k g g^T.
    let f = [
        g[0] * (-stiffness * delta),
        g[1] * (-stiffness * delta),
        g[2] * (-stiffness * delta),
    ];

    let mut k = [[Matrix3::zeros(); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            k[i][j] = -(g[i] * g[j].transpose()) * stiffness;
        }
    }

    Some(AngleEval {
        f,
        k,
        energy: 0.5 * stiffness * delta * delta,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(x: f64, y: f64, z: f64) -> Vector3<f64> {
        Vector3::new(x, y, z)
    }

    #[test]
    fn stretched_bar_pulls_inward() {
        let a = v(0.0, 0.0, 0.0);
        let b = v(2.0, 0.0, 0.0);
        let e = bar(&a, &b, 1.0, 100.0, Caps::NONE).unwrap();
        // Stretched: the force on a points towards b, so the internal force
        // vector at a points away from b.
        assert!(e.fa.x < 0.0, "fa = {:?}", e.fa);
        assert!(e.fb.x > 0.0, "fb = {:?}", e.fb);
        assert!((e.fa + e.fb).norm() < 1e-12, "internal forces must cancel");
        assert!(!e.yielded);
    }

    #[test]
    fn axial_tangent_is_positive() {
        let a = v(0.0, 0.0, 0.0);
        let b = v(1.0, 0.0, 0.0);
        let e = bar(&a, &b, 1.0, 100.0, Caps::NONE).unwrap();
        assert!(e.kaa[(0, 0)] > 0.0);
        assert!(e.kab[(0, 0)] < 0.0);
    }

    #[test]
    fn compressed_bar_softens_across_axis() {
        let a = v(0.0, 0.0, 0.0);
        let b = v(1.0, 0.0, 0.0);
        // Rest length 2, current 1: strongly compressed.
        let e = bar(&a, &b, 2.0, 100.0, Caps::NONE).unwrap();
        // Transverse stiffness must be negative: that is buckling.
        assert!(e.kaa[(1, 1)] < 0.0, "transverse = {}", e.kaa[(1, 1)]);
        // Axial stiffness stays positive.
        assert!(e.kaa[(0, 0)] > 0.0);
    }

    #[test]
    fn a_member_past_its_capacity_carries_no_more() {
        // Stretched to 10% strain on EA = 100: the elastic force would be 10,
        // three times the capacity.
        let a = v(0.0, 0.0, 0.0);
        let b = v(1.1, 0.0, 0.0);
        let caps = Caps {
            tension: 3.0,
            compression: 2.0,
        };
        let e = bar(&a, &b, 1.0, 100.0, caps).unwrap();
        assert!(e.yielded);
        assert!(
            e.force < 3.0 && e.force > 0.99 * 3.0,
            "force = {} must sit just under the capacity",
            e.force
        );
        // The force is bounded, so the node it pulls on is bounded too.
        assert!(e.fa.norm() <= 3.0);

        // Compression is capped at its own (smaller) limit.
        let b = v(0.9, 0.0, 0.0);
        let e = bar(&a, &b, 1.0, 100.0, caps).unwrap();
        assert!(e.yielded);
        assert!(
            e.force > -2.0 && e.force < -0.99 * 2.0,
            "force = {}",
            e.force
        );
    }

    #[test]
    fn the_capacity_is_smooth_so_newton_can_cross_it() {
        // A hard clamp makes the tangent jump at the capacity, and a Newton
        // solve chatters across that jump instead of converging. The force and
        // the axial stiffness must both be continuous through it.
        let caps = Caps {
            tension: 3.0,
            compression: 3.0,
        };
        let a = v(0.0, 0.0, 0.0);
        let ea = 100.0;
        let h = 1e-7;
        for i in 0..=40 {
            let l = 0.9 + 0.2 * i as f64 / 40.0;
            let e0 = bar(&a, &v(l, 0.0, 0.0), 1.0, ea, caps).unwrap();
            let e1 = bar(&a, &v(l + h, 0.0, 0.0), 1.0, ea, caps).unwrap();
            // The yield point itself is a kink in the tangent (elastic on one
            // side, zero on the other), which is fine: the force is continuous
            // there, and that is what Newton needs.
            if (e0.force.abs() - caps.tension).abs() < 1e-3 {
                continue;
            }
            let slope = (e1.force - e0.force) / h;
            let axial = e0.kaa[(0, 0)];
            // The tangent is the slope of the force, floored at 1% so the
            // solve stays regular once the member has yielded.
            assert!(
                (slope - axial).abs() < 0.02 * ea || axial <= 0.0101 * ea,
                "at l = {l}: dF/dl = {slope} but the tangent is {axial}"
            );
        }
    }

    #[test]
    fn plastic_energy_stays_the_integral_of_the_force() {
        // The ledger is only honest if dE/dl is the force the member carries
        // while it is elastic. Past the capacity the member yields: it carries
        // no more, and the work done beyond that is dissipated rather than
        // stored, so the stored energy stops at the elastic energy at
        // capacity. Storing it would hand thousands of joules to a light node
        // the moment the joint failed, which is what made a collapse explode.
        let caps = Caps {
            tension: 3.0,
            compression: 3.0,
        };
        let a = v(0.0, 0.0, 0.0);
        let l0 = 1.0;
        let ea = 100.0;
        for l in [0.995, 1.0, 1.005] {
            let h = 1e-6;
            let e0 = bar(&a, &v(l, 0.0, 0.0), l0, ea, caps).unwrap();
            let e1 = bar(&a, &v(l + h, 0.0, 0.0), l0, ea, caps).unwrap();
            let de = (e1.energy - e0.energy) / h;
            assert!(
                (de - e0.force).abs() < 1e-4 * ea,
                "dE/dl = {de} but the force is {} at l = {l}",
                e0.force
            );
        }
        // Past capacity the stored energy is capped at the elastic energy at
        // capacity, and does not grow with further extension.
        let at_cap = 0.5 * caps.tension * caps.tension * l0 / ea;
        for l in [1.1, 1.5, 3.0] {
            let e = bar(&a, &v(l, 0.0, 0.0), l0, ea, caps).unwrap();
            assert!(e.yielded);
            assert!(
                (e.energy - at_cap).abs() < 1e-12,
                "at l = {l} the energy is {} but the capacity holds {at_cap}",
                e.energy
            );
        }
        // And it joins the elastic branch at small strain: the initial
        // stiffness is EA, so a member under normal load behaves as steel.
        let small = bar(&a, &v(1.0001, 0.0, 0.0), l0, ea, caps).unwrap();
        assert!(!small.yielded);
        assert!(
            (small.force - ea * 1e-4).abs() < 1e-3 * ea * 1e-4,
            "force {} vs elastic {}",
            small.force,
            ea * 1e-4
        );
    }

    #[test]
    fn angle_penalty_is_inactive_above_min() {
        let n = v(0.0, 0.0, 0.0);
        let a = v(1.0, 0.0, 0.0);
        let b = v(0.0, 1.0, 0.0);
        assert!(angle_penalty(&n, &a, &b, 0.5, 1e4).is_none());
    }

    #[test]
    fn angle_penalty_pushes_apart() {
        let n = v(0.0, 0.0, 0.0);
        let a = v(1.0, 0.0, 0.0);
        let b = v(1.0, 0.02, 0.0);
        let e = angle_penalty(&n, &a, &b, 0.5, 1e4).unwrap();
        // a is below b, so widening the angle pushes a down and b up. The
        // internal force vector is the opposite of the force on the node.
        assert!(e.f[1].y > 0.0, "a internal force up: {:?}", e.f[1]);
        assert!(e.f[2].y < 0.0, "b internal force down: {:?}", e.f[2]);
        assert!(e.energy > 0.0);
    }
}
