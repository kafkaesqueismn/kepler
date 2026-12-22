//! Two-body orbits: elements, Kepler's equation, exact propagation.
use crate::Vec3;
use std::f64::consts::{PI, TAU};

/// Return the signed remainder nearest zero, preserving tiny negative arguments.
fn wrap(x: f64, period: f64) -> f64 {
    let r = x % period;
    if r.abs() > period / 2.0 { r - period.copysign(r) } else { r }
}

/// Solve Kepler's equation M = E - e sin E for E in [-pi, pi].
pub fn solve_kepler(mean_anomaly: f64, e: f64) -> f64 {
    assert!((0.0..1.0).contains(&e));
    // Trig argument reduction retains the phase even when the rounding
    // error in a single f64 approximation to 2 pi would accumulate.
    let m = if mean_anomaly.abs() > TAU {
        let (s, c) = mean_anomaly.sin_cos();
        s.atan2(c)
    } else {
        wrap(mean_anomaly, TAU)
    };
    if e == 0.0 || m == 0.0 {
        return m;
    }
    // Odd symmetry gives a monotone problem on [0, pi]. Start from the smaller
    // of the linear and cubic approximations to M near periapsis.
    let (mut lo, mut hi) = (0.0, PI);
    let mut x = (m.abs() / (1.0 - e)).min((6.0 * m.abs() / e).cbrt()).min(PI);
    for _ in 0..64 {
        // E - sin E = E^3 C3(E^2) avoids cancellation when e tends to one.
        let (c2, c3) = stumpff(x * x);
        let f = x * ((1.0 - e) + e * x * x * c3) - m.abs();
        let slope = (1.0 - e) + e * x * x * c2;
        let next = x - f / slope;
        if (next - x).abs() <= 4.0 * f64::EPSILON * x {
            break;
        }
        if f > 0.0 {
            hi = x;
        } else {
            lo = x;
        }
        x = if lo < next && next < hi { next } else { lo.midpoint(hi) };
    }
    x.copysign(m)
}

/// Classical elements for non-radial ellipses and hyperbolas (a < 0).
/// Parabolas have no finite semi-major axis. All angles are in radians.
#[derive(Clone, Copy, Debug)]
pub struct Elements {
    /// Semi-major axis.
    pub a: f64,
    /// Eccentricity.
    pub e: f64,
    /// Inclination to the xy plane, in [0, pi].
    pub i: f64,
    /// Right ascension of the ascending node.
    pub raan: f64,
    /// Argument of periapsis.
    pub argp: f64,
    /// True anomaly measured from periapsis.
    pub nu: f64,
}

impl Elements {
    /// Equatorial orbits use +x as the node (raan = 0). Circular orbits use
    /// that orbit's ascending node as periapsis (argp = 0). Measure angles
    /// about h even for retrograde motion. For choosing the reference directions
    /// treat e or sin(i) below 1e-13 as zero.
    pub fn from_state(mu: f64, r: Vec3, v: Vec3) -> Self {
        let h = r.cross(v);
        let normal = h.unit();
        let node = Vec3::new(-normal.y, normal.x, 0.0);
        let sin_i = node.norm();
        let (raan, start) = if sin_i < 1e-13 {
            (0.0, Vec3::new(1.0, 0.0, 0.0))
        } else {
            (node.y.atan2(node.x), node / sin_i)
        };
        // The eccentricity vector points to periapsis. Vis-viva gives 1/a.
        let ecc = v.cross(h) / mu - r.unit();
        let e = ecc.norm();
        let angle = |u: Vec3, w: Vec3| normal.dot(u.cross(w)).atan2(u.dot(w));
        let (argp, peri) = if e < 1e-13 { (0.0, start) } else { (angle(start, ecc), ecc / e) };
        Elements {
            a: 1.0 / (2.0 / r.norm() - v.norm_sq() / mu),
            e,
            i: sin_i.atan2(normal.z),
            raan,
            argp,
            nu: angle(peri, r),
        }
    }

    pub fn to_state(&self, mu: f64) -> (Vec3, Vec3) {
        let (sn, cn) = self.raan.sin_cos();
        let (si, ci) = self.i.sin_cos();
        let (sw, cw) = self.argp.sin_cos();
        let (s, c) = self.nu.sin_cos();
        // Rotate the node and its in-plane perpendicular into the perifocal basis.
        let node = Vec3::new(cn, sn, 0.0);
        let across = Vec3::new(-sn * ci, cn * ci, si);
        let peri = node * cw + across * sw;
        let tangent = across * cw - node * sw;
        // Conic equation and its derivative, using r^2 d(nu)/dt = sqrt(mu p).
        let p = self.a * (1.0 - self.e) * (1.0 + self.e);
        let r = (peri * c + tangent * s) * (p / (1.0 + self.e * c));
        let v = (tangent * (self.e + c) - peri * s) * (mu / p).sqrt();
        (r, v)
    }
}

/// Stumpff functions C2 and C3. Ck(z) = sum_j (-z)^j / (2j + k)!.
pub fn stumpff(z: f64) -> (f64, f64) {
    if z.abs() < 0.5 {
        // At |z| <= 1/2 the first omitted C2 term is at most (1/2)^9 / 20!.
        let (mut a, mut b) = (0.5, 1.0 / 6.0);
        let (mut c2, mut c3) = (a, b);
        for j in 1..=8 {
            let k = (2 * j + 2) as f64;
            a *= -z / ((k - 1.0) * k);
            b *= -z / (k * (k + 1.0));
            c2 += a;
            c3 += b;
        }
        (c2, c3)
    } else if z > 0.0 {
        let x = z.sqrt();
        (2.0 * (0.5 * x).sin().powi(2) / z, (1.0 - x.sin() / x) / z)
    } else {
        let x = (-z).sqrt();
        ((1.0 - x.cosh()) / z, (1.0 - x.sinh() / x) / z)
    }
}

/// Advance a collision-free relative state by signed time dt on any conic.
/// Returns None if the universal Kepler equation fails to converge.
pub fn propagate(mu: f64, r0: Vec3, v0: Vec3, dt: f64) -> Option<(Vec3, Vec3)> {
    let radius = r0.norm();
    let root_mu = mu.sqrt();
    let alpha = 2.0 / radius - v0.norm_sq() / mu;
    // Remove whole periods before solving to keep the anomaly and g well scaled.
    let dt = if alpha > 0.0 { wrap(dt, TAU / (root_mu * alpha * alpha.sqrt())) } else { dt };
    if dt == 0.0 {
        return Some((r0, v0));
    }
    // Time reversal lets us bracket a positive universal anomaly chi.
    let sign = dt.signum();
    let sigma = sign * r0.dot(v0) / root_mu;
    let target = root_mu * dt.abs();
    let beta = 1.0 - alpha * radius;
    let (mut lo, mut hi) = (0.0, f64::INFINITY);
    // Start at the local linear estimate, limiting the first hyperbolic argument.
    let mut chi = (target / radius).min(1.0 / alpha.abs().sqrt()).min((6.0 * target).cbrt());
    for _ in 0..128 {
        let z = alpha * chi * chi;
        let (c2, c3) = stumpff(z);
        let u1 = chi * (1.0 - z * c3);
        let u2 = chi * chi * c2;
        let u3 = chi * chi * chi * c3;
        // Universal Kepler equation. Its derivative is the current distance.
        let (residual, distance) = if z < -1.0 && sigma < 0.0 {
            // For an incoming hyperbola, sinh H and cosh H can nearly cancel.
            // Group their growing terms using (beta+k sigma)(beta-k sigma) = e^2.
            let k = (-alpha).sqrt();
            let h = k * chi;
            let decay = (-h).exp();
            let e_sq = 1.0 - alpha * r0.cross(v0).norm_sq() / mu;
            let growing = e_sq / (beta - k * sigma);
            let time = (growing * k * k * u2 + beta * (1.0 - decay) - h) / k.powi(3);
            let r = (growing * k * u1 + beta * decay - 1.0) / (k * k);
            (time - target, r)
        } else {
            (radius * chi + sigma * u2 + beta * u3 - target, radius + sigma * u1 + beta * u2)
        };
        let step = residual / distance;
        let tol = 8.0 * f64::EPSILON * chi;
        if (step.abs() <= tol || hi - lo <= tol) && distance > 0.0 {
            // Lagrange coefficients. Substitute the time equation into g
            // to avoid subtracting two large times near a parabola.
            let f = 1.0 - u2 / radius;
            let g = if z < -1.0 && sigma < 0.0 {
                sign * (target - u3) / root_mu
            } else {
                sign * (radius * u1 + sigma * u2) / root_mu
            };
            let fdot = -sign * root_mu * u1 / (radius * distance);
            let gdot = 1.0 - u2 / distance;
            return Some((r0 * f + v0 * g, r0 * fdot + v0 * gdot));
        }
        if residual < 0.0 {
            lo = chi;
        } else {
            hi = chi;
        }
        // Double until bracketed, then safeguard Newton by bisection.
        // On wide hyperbolic intervals Newton can crawl by one unit of H per step.
        let next = chi - step;
        chi = if hi.is_infinite() {
            next.min(2.0 * chi)
        } else if lo < next && next < hi && (hi - lo) * (-alpha).max(0.0).sqrt() < 16.0 {
            next
        } else {
            lo.midpoint(hi)
        };
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Direct, Method, Stepper, System};

    const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
    const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);

    #[test]
    fn kepler_wraps_and_resolves_periapsis() {
        for e in [0.0, 0.6, 0.999, 1.0 - 1e-12] {
            for m in [-2.7, -0.01, 0.0, 0.2, PI] {
                let x = solve_kepler(m + 10.0 * TAU, e);
                // At the branch cut either sign of pi is valid.
                let error = (x - e * x.sin() - m).abs();
                assert!(error < 1e-13 || (error - TAU).abs() < 1e-13);
            }
        }
        // In the linear limit E ~ M/(1-e), even when direct subtraction loses digits.
        let e = 1.0 - 1e-12;
        assert!((solve_kepler(-1e-26, e) * (1.0 - e) / -1e-26 - 1.0).abs() < 1e-14);
        for m in [1e12, -1e30, f64::MAX] {
            let x = solve_kepler(m, 0.999);
            let phase = x - 0.999 * x.sin();
            assert!((phase.sin() - m.sin()).abs() < 1e-13);
            assert!((phase.cos() - m.cos()).abs() < 1e-13);
        }
    }

    #[test]
    fn stumpff_limits_and_special_values() {
        assert_eq!(stumpff(0.0), (0.5, 1.0 / 6.0));
        for z in [-1e-7, 1e-7] {
            let (c, s) = stumpff(z);
            assert!((c - (0.5 - z / 24.0)).abs() < 1e-16);
            assert!((s - (1.0 / 6.0 - z / 120.0)).abs() < 1e-16);
        }
        let (c, s) = stumpff(PI * PI);
        assert!((c * PI * PI - 2.0).abs() < 1e-15);
        assert!((s * PI * PI - 1.0).abs() < 1e-15);
    }

    #[test]
    fn polar_hyperbola_starts_at_its_ascending_node() {
        let z = Vec3::new(0.0, 0.0, 1.0);
        // At unit radius and speed 2, specific energy is 1 and h = 2.
        let el = Elements::from_state(1.0, Y, 2.0 * z);
        assert_eq!((el.a, el.e), (-0.5, 3.0));
        assert!((el.i - PI / 2.0).abs() < 1e-14);
        assert!((el.raan - PI / 2.0).abs() < 1e-14);
        assert_eq!((el.argp, el.nu), (0.0, 0.0));
    }

    #[test]
    fn state_round_trips_including_degenerate_angles() {
        let mut seed = 41_u64;
        let mut random = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as f64 / 4294967296.0
        };
        for _ in 0..100 {
            for i in [0.0, PI, PI * random()] {
                for e in [0.0, random(), 1.1 + random()] {
                    let a = if e < 1.0 { 4.0 } else { -4.0 };
                    let el = Elements {
                        a,
                        e,
                        i,
                        raan: TAU * random(),
                        argp: TAU * random(),
                        nu: (random() - 0.5) * if e < 1.0 { TAU } else { PI },
                    };
                    let (r, v) = el.to_state(3.0);
                    let back = Elements::from_state(3.0, r, v);
                    assert!((back.a - a).abs() < 1e-10);
                    assert!((back.i - i).abs() < 1e-13);
                    if e == 0.0 {
                        assert_eq!(back.argp, 0.0);
                    }
                    if i == 0.0 || i == PI {
                        assert_eq!(back.raan, 0.0);
                    }
                    let (p, w) = back.to_state(3.0);
                    assert!((p - r).norm() < 1e-10 * r.norm());
                    assert!((w - v).norm() < 1e-10 * v.norm());
                }
            }
        }
    }

    #[test]
    fn circular_revolutions_and_parabolic_escape() {
        let (r, v) = propagate(1.0, X, Y, 500.25 * TAU).unwrap();
        assert!((r - Y).norm() < 1e-12 && (v + X).norm() < 1e-12);
        // Barker's equation at true anomaly +/- pi/2, q = 1, mu = 2.
        for sign in [-1.0, 1.0] {
            let (r, v) = propagate(2.0, X, 2.0 * Y, sign * 4.0 / 3.0).unwrap();
            assert!((r - sign * 2.0 * Y).norm() < 1e-14);
            assert!((v - (Y - sign * X)).norm() < 1e-14);
        }
    }

    #[test]
    fn all_conics_match_fine_step_integration() {
        for speed in [1.1, 2.0 - 1e-10, 2.0, 2.0 + 1e-10, 3.5] {
            for dt in [-3.0, 4.0] {
                let v0 = speed * Vec3::new(-0.6, 0.0, 0.8);
                let mut s = System::default();
                s.push(2.0, Vec3::ZERO, Vec3::ZERO);
                s.push(0.0, X, v0);
                let mut stepper = Stepper::new(Method::Rk4, Direct::default());
                for _ in 0..20_000 {
                    stepper.step(&mut s, dt / 20_000.0);
                }
                let (r, v) = propagate(2.0, X, v0, dt).unwrap();
                assert!((r - s.pos[1]).norm() < 1e-10, "{speed} {dt}");
                assert!((v - s.vel[1]).norm() < 1e-10);
            }
        }
    }
}
