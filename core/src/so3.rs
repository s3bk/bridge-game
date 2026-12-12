//! SO(3) exponential and logarithm maps, guarded near 0 and near pi.
//!
//! The corotational beam needs both: `exp` turns a nodal rotation vector into a
//! rotation matrix, `log` turns the relative rotation back into the small local
//! rotation the element stiffness is written in.

use nalgebra::{Matrix3, Vector3};

/// Skew-symmetric matrix of a rotation vector.
pub fn hat(w: &Vector3<f64>) -> Matrix3<f64> {
    Matrix3::new(0.0, -w.z, w.y, w.z, 0.0, -w.x, -w.y, w.x, 0.0)
}

/// Rodrigues: rotation vector to rotation matrix.
pub fn exp(w: &Vector3<f64>) -> Matrix3<f64> {
    let th = w.norm();
    if th < 1e-12 {
        return Matrix3::identity() + hat(w);
    }
    let k = hat(&(w / th));
    Matrix3::identity() + k * th.sin() + k * k * (1.0 - th.cos())
}

/// Rotation matrix to rotation vector, with the usual guards.
pub fn log(r: &Matrix3<f64>) -> Vector3<f64> {
    let c = ((r.trace() - 1.0) * 0.5).clamp(-1.0, 1.0);
    let th = c.acos();
    if th < 1e-9 {
        return Vector3::zeros();
    }
    if std::f64::consts::PI - th < 1e-6 {
        // Near pi the antisymmetric part vanishes, so recover the axis from R + I.
        let d = Vector3::new(r[(0, 0)], r[(1, 1)], r[(2, 2)]);
        let i = if d[0] >= d[1] && d[0] >= d[2] {
            0
        } else if d[1] >= d[2] {
            1
        } else {
            2
        };
        let mut a = Vector3::zeros();
        a[i] = ((d[i] + 1.0) * 0.5).max(0.0).sqrt();
        if a[i] < 1e-8 {
            return Vector3::zeros();
        }
        let (j, k) = match i {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        a[j] = (r[(i, j)] + r[(j, i)]) / (4.0 * a[i]);
        a[k] = (r[(i, k)] + r[(k, i)]) / (4.0 * a[i]);
        return a.normalize() * th;
    }
    let v = Vector3::new(
        r[(2, 1)] - r[(1, 2)],
        r[(0, 2)] - r[(2, 0)],
        r[(1, 0)] - r[(0, 1)],
    );
    v * (th / (2.0 * th.sin()))
}

/// The rotation that takes unit vector `from` onto unit vector `to`, by the
/// shortest arc. This is the element's rigid rotation in the corotational split.
pub fn align(from: &Vector3<f64>, to: &Vector3<f64>) -> Matrix3<f64> {
    let c = from.dot(to).clamp(-1.0, 1.0);
    if c > 1.0 - 1e-12 {
        return Matrix3::identity();
    }
    if c < -1.0 + 1e-12 {
        let helper = if from.x.abs() < 0.9 {
            Vector3::new(1.0, 0.0, 0.0)
        } else {
            Vector3::new(0.0, 1.0, 0.0)
        };
        let axis = from.cross(&helper).normalize();
        return exp(&(axis * std::f64::consts::PI));
    }
    let axis = from.cross(to);
    let s = axis.norm();
    let angle = s.atan2(c);
    exp(&(axis / s * angle))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: &Matrix3<f64>, b: &Matrix3<f64>) -> bool {
        (a - b).norm() < 1e-9
    }

    #[test]
    fn exp_log_roundtrip_small() {
        let w = Vector3::new(1e-3, -2e-3, 5e-4);
        let r = exp(&w);
        let back = log(&r);
        assert!((back - w).norm() < 1e-9, "{back:?} vs {w:?}");
    }

    #[test]
    fn exp_log_roundtrip_large() {
        for &s in &[0.1, 0.5, 1.0, 2.0, 3.0] {
            let w = Vector3::new(0.3, -0.5, 0.8).normalize() * s;
            let r = exp(&w);
            let back = log(&r);
            assert!((back - w).norm() < 1e-7, "s={s}: {back:?} vs {w:?}");
        }
    }

    #[test]
    fn exp_is_a_rotation() {
        let w = Vector3::new(0.4, 1.2, -0.7);
        let r = exp(&w);
        assert!(close(&(r * r.transpose()), &Matrix3::identity()));
        assert!((r.determinant() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn align_maps_axis_onto_axis() {
        let from = Vector3::new(1.0, 0.0, 0.0);
        let to = Vector3::new(0.3, 0.5, -0.8).normalize();
        let r = align(&from, &to);
        assert!((r * from - to).norm() < 1e-12);
        assert!(close(&(r * r.transpose()), &Matrix3::identity()));
    }

    #[test]
    fn align_antiparallel() {
        let from = Vector3::new(1.0, 0.0, 0.0);
        let to = Vector3::new(-1.0, 0.0, 0.0);
        let r = align(&from, &to);
        assert!((r * from - to).norm() < 1e-9);
    }
}
