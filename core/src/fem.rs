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
}

/// Axial member with geometric stiffness.
///
/// `l0` is the stress-free length, `ea` the axial rigidity. Returns `None` for
/// a degenerate (zero length) member.
pub fn bar(pa: &Vector3<f64>, pb: &Vector3<f64>, l0: f64, ea: f64) -> Option<BarEval> {
    let d = pb - pa;
    let l = d.norm();
    if l < 1e-9 || l0 < 1e-9 {
        return None;
    }
    let n = d / l;
    let strain = (l - l0) / l0;
    // Tension positive.
    let force = ea * strain;

    // Force on node a is +n*force (tension pulls a towards b), so the internal
    // force vector dE/du at a is -n*force.
    let fa = -n * force;
    let fb = n * force;

    let nn = n * n.transpose();
    let id = Matrix3::identity();
    // Material part EA/l0 along the member, geometric part N/l across it.
    // A compressive N is negative, which is the softening that buckles.
    let block = nn * (ea / l0) + (id - nn) * (force / l);

    Some(BarEval {
        fa,
        fb,
        kaa: block,
        kab: -block,
        energy: 0.5 * ea * l0 * strain * strain,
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
        let e = bar(&a, &b, 1.0, 100.0).unwrap();
        // Stretched: the force on a points towards b, so the internal force
        // vector at a points away from b.
        assert!(e.fa.x < 0.0, "fa = {:?}", e.fa);
        assert!(e.fb.x > 0.0, "fb = {:?}", e.fb);
        assert!((e.fa + e.fb).norm() < 1e-12, "internal forces must cancel");
    }

    #[test]
    fn axial_tangent_is_positive() {
        let a = v(0.0, 0.0, 0.0);
        let b = v(1.0, 0.0, 0.0);
        let e = bar(&a, &b, 1.0, 100.0).unwrap();
        assert!(e.kaa[(0, 0)] > 0.0);
        assert!(e.kab[(0, 0)] < 0.0);
    }

    #[test]
    fn compressed_bar_softens_across_axis() {
        let a = v(0.0, 0.0, 0.0);
        let b = v(1.0, 0.0, 0.0);
        // Rest length 2, current 1: strongly compressed.
        let e = bar(&a, &b, 2.0, 100.0).unwrap();
        // Transverse stiffness must be negative: that is buckling.
        assert!(e.kaa[(1, 1)] < 0.0, "transverse = {}", e.kaa[(1, 1)]);
        // Axial stiffness stays positive.
        assert!(e.kaa[(0, 0)] > 0.0);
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
