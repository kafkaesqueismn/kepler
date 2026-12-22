//! Lambert's problem and transfer planning.
use crate::{Vec3, orbit::stumpff};
use std::f64::consts::{PI, TAU};

/// Departure and arrival velocities for a zero-revolution transfer.
/// Prograde means h.z >= 0. For a polar plane choose the short arc for
/// prograde (both arcs have h.z = 0). Collinear endpoints lack a unique
/// transfer plane. Return None for these, invalid inputs or numerical failure.
pub fn lambert(mu: f64, r1: Vec3, r2: Vec3, tof: f64, prograde: bool) -> Option<(Vec3, Vec3)> {
    let (a, b) = (r1.norm(), r2.norm());
    if ![mu, a, b, tof].iter().all(|&x| x.is_finite() && x > 0.0) {
        return None;
    }
    let normal = r1.cross(r2);
    if normal.norm() <= 4.0 * f64::EPSILON * a * b || (normal.z == 0.0 && !prograde) {
        return None;
    }
    let short = (normal.z >= 0.0) == prograde;
    let (p, q) = (r1 / a, r2 / b);
    // B = sqrt(2) A = 2 sqrt(a b) cos(transfer angle / 2). The vector
    // sum retains the small half-angle cosine near opposition.
    let magnitude = (a * b).sqrt() * (p + q).norm();
    let big_b = if short { magnitude } else { -magnitude };
    let sum = a + b;
    // Rationalize a+b-|B| for nearly coincident endpoints.
    let chord = r2 - r1;
    let gap = chord.norm_sq() / (sum + magnitude);
    let target = mu.sqrt() * tof;

    // Universal Lambert equation: sqrt(mu) t = sqrt(y/2) (y H + B),
    // H = sqrt(2) C3 / C2^(3/2), y = a + b - B cos(sqrt(z)/2).
    // For z < 0 replace cos with cosh. Negative y is below the physical branch.
    let flight = |z: f64| {
        let u = 0.5 * z.abs().sqrt();
        let x = if z < 0.0 { u.cosh() } else { u.cos() };
        // Half-angle identities preserve y at both ends of a nearly full orbit.
        let y = if short && z < 0.0 {
            gap - 2.0 * magnitude * (0.5 * u).sinh().powi(2)
        } else if short {
            gap + 2.0 * magnitude * (0.5 * u).sin().powi(2)
        } else if z > 0.0 {
            gap + 2.0 * magnitude * (0.5 * u).cos().powi(2)
        } else {
            sum - big_b * x
        };
        let (c2, c3) = stumpff(z);
        let h = 2.0_f64.sqrt() * c3 / (c2 * c2.sqrt());
        let factor = if !short && z < -4.0 {
            // On fast long arcs y H nearly cancels B. Expand as
            // (a+b) H + B (1-x H), with 1-x H = (u cosh u - sinh u)/sinh^3 u.
            let s = u.sinh();
            sum * h + big_b * (u * x - s) / s.powi(3)
        } else {
            y * h + big_b
        };
        let time = (0.5 * y.max(0.0)).sqrt() * factor;
        (time, y, x, factor)
    };

    // Time increases up to the first pole of C2 at z = (2 pi)^2.
    // Hyperbolic transfers have no fixed lower bound.
    let (mut lo, mut hi) = (-1.0, TAU * TAU);
    while flight(lo).0 > target {
        lo *= 2.0;
    }
    for _ in 0..160 {
        let z = lo.midpoint(hi);
        let (time, y, x, factor) = flight(z);
        if (time - target).abs() <= 8.0 * f64::EPSILON * target || z == lo || z == hi {
            // Recover sqrt(y/2) from the time equation on very fast short
            // arcs, where y is the difference of nearly equal lengths.
            let scale = if short && y < 0.01 * sum { tof / factor } else { (0.5 * y / mu).sqrt() };
            // Lagrange f = 1-y/a, g = B sqrt(y/(2 mu)), gdot = 1-y/b.
            // Cancel B analytically near opposition before dividing by g.
            let (v1, v2) = if p.dot(q) < 0.0 {
                // (p cross q) cross (p-q) is parallel to p+q and stays
                // perpendicular to p-q even when p+q loses significant digits.
                let bisector = normal.cross(p - q).unit() / (a * b).sqrt().copysign(big_b);
                ((bisector * b - p * x) / scale, (q * x - bisector * a) / scale)
            } else {
                let g = big_b * scale;
                ((chord + p * y) / g, (chord - q * y) / g)
            };
            return (v1.norm_sq().is_finite() && v2.norm_sq().is_finite()).then_some((v1, v2));
        }
        if time < target {
            lo = z;
        } else {
            hi = z;
        }
    }
    None
}

/// Signed tangential burns and coast time between coplanar circular orbits.
/// Vis-viva at each apsis gives the transfer speed. The coast takes half a period.
pub fn hohmann(mu: f64, r1: f64, r2: f64) -> (f64, f64, f64) {
    let a = r1.midpoint(r2);
    let dv1 = (mu / r1).sqrt() * ((r2 / a).sqrt() - 1.0);
    let dv2 = (mu / r2).sqrt() * (1.0 - (r1 / a).sqrt());
    (dv1, dv2, PI * a * (a / mu).sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbit::propagate;

    const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
    const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);

    #[test]
    fn short_and_long_circular_arcs() {
        for (dt, sign) in [(0.25 * TAU, 1.0), (0.75 * TAU, -1.0)] {
            let (v, w) = lambert(1.0, X, Y, dt, sign > 0.0).unwrap();
            assert!((v - Y * sign).norm() < 1e-13);
            assert!((w + X * sign).norm() < 1e-13);
        }
        for dt in [1e-9, TAU - 1e-7] {
            let end = X * dt.cos() + Y * dt.sin();
            let (v, _) = lambert(1.0, X, end, dt, true).unwrap();
            assert!((v - Y).norm() < 1e-8);
        }
    }

    #[test]
    fn polar_parabola_has_zero_z_angular_momentum() {
        // Barker's equation gives t = 4/3 for this quarter turn from periapsis.
        let z = Vec3::new(0.0, 0.0, 1.0);
        let (v, w) = lambert(2.0, X, 2.0 * z, 4.0 / 3.0, true).unwrap();
        assert!((v - 2.0 * z).norm() < 1e-13);
        assert!((w - (z - X)).norm() < 1e-13);
        assert!(lambert(2.0, X, 2.0 * z, 4.0 / 3.0, false).is_none());
    }

    #[test]
    fn transfers_reach_the_endpoint_in_both_directions() {
        let start = Vec3::new(1.0, -0.5, 0.3);
        let end = Vec3::new(-1.5, -0.6, 0.4);
        for dt in [0.05, 0.5, 2.0, 10.0, 100.0] {
            for prograde in [true, false] {
                let (v, w) = lambert(3.0, start, end, dt, prograde).unwrap();
                assert_eq!(start.cross(v).z >= 0.0, prograde);
                let (r, u) = propagate(3.0, start, v, dt).unwrap();
                assert!((r - end).norm() < 1e-8, "{dt} {prograde} {r:?}");
                assert!((u - w).norm() < 1e-8, "{dt} {prograde} {u:?}");
            }
        }
    }

    #[test]
    fn fast_short_arc_approaches_straight_line_motion() {
        let dt = 1e-9;
        let (v, w) = lambert(1.0, X, Y, dt, true).unwrap();
        assert!((v * dt - (Y - X)).norm() < 1e-14);
        assert!((w * dt - (Y - X)).norm() < 1e-14);
    }

    #[test]
    fn near_opposition_is_regular_but_collinear_endpoints_are_ambiguous() {
        let angle = PI - 1e-9;
        let end = X * angle.cos() + Y * angle.sin();
        let (v, _) = lambert(1.0, X, end, angle, true).unwrap();
        assert!((v - Y).norm() < 1e-8);
        let start = Vec3::new(1.0, 0.4, -0.23);
        let end = -start + Y * 1e-12;
        let (v, _) = lambert(1.0, start, end, 2.0, true).unwrap();
        let (r, _) = propagate(1.0, start, v, 2.0).unwrap();
        assert!((r - end).norm() < 1e-11);
        for r in [-X, 2.0 * X, Vec3::ZERO] {
            assert!(lambert(1.0, X, r, PI, true).is_none());
        }
        for bad in [-1.0, 0.0, f64::NAN, f64::INFINITY] {
            assert!(lambert(bad, X, Y, PI, true).is_none());
            assert!(lambert(1.0, X, Y, bad, true).is_none());
        }
    }

    #[test]
    fn hohmann_burns_connect_circular_orbits() {
        for (r1, r2) in [(1.0, 4.0), (4.0, 1.0), (2.0, 2.0)] {
            let (dv1, dv2, dt) = hohmann(1.0, r1, r2);
            let start_speed = 1.0 / r1.sqrt() + dv1;
            let (r, v) = propagate(1.0, X * r1, Y * start_speed, dt).unwrap();
            assert!((r + X * r2).norm() < 1e-13);
            assert!((v - Y * dv2 + Y / r2.sqrt()).norm() < 1e-13);
        }
    }
}
