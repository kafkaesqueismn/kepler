//! Three-body chaos: how fast do two almost identical systems separate?
//!
//! Rather than run two copies and subtract, this evolves the *derivative* of the flow. A small
//! displacement (dr, dv) obeys the linearised (variational) equations
//!
//!   d(dr_i)/dt = dv_i
//!   d(dv_i)/dt = sum_j mu_j * [ s / r^3 - 3 (d . s) d / r^5 ],   d = r_j - r_i,  s = dr_j - dr_i
//!
//! and its long-run exponential growth rate is the largest Lyapunov exponent.

use crate::integrator::yoshida_weights;
use crate::{System, Vec3};

/// A displacement of the whole state.
#[derive(Clone, Debug)]
pub struct Tangent {
    pub pos: Vec<Vec3>,
    pub vel: Vec<Vec3>,
}

impl Tangent {
    pub fn norm(&self) -> f64 {
        self.pos.iter().chain(&self.vel).map(|v| v.norm_sq()).sum::<f64>().sqrt()
    }

    pub fn scale(&mut self, k: f64) {
        self.pos.iter_mut().chain(&mut self.vel).for_each(|v| *v = *v * k);
    }
}

/// One Verlet step of the system and, exactly, of its derivative: every line for the system is
/// followed by that line differentiated. The tangent step is therefore a symplectic matrix.
pub fn step_with_tangent(s: &mut System, t: &mut Tangent, dt: f64) {
    kick(s, t, 0.5 * dt);
    for i in 0..s.len() {
        s.pos[i] += s.vel[i] * dt;
        t.pos[i] += t.vel[i] * dt;
    }
    kick(s, t, 0.5 * dt);
}

/// Runs to `time` with fourth-order steps that shrink as bodies approach each other, and returns
/// log10 of how much the displacement `t` grew. `t` is rescaled to length 1 on the way.
///
/// Each step is `eta` times the shortest free-fall time sqrt(r^3 / mu) over all pairs. Changing the
/// step gives up the symplectic energy guarantee, but a fixed step cannot survive a near-collision.
/// Panics if `eta` or `t` is unusable, or if bodies collide, where the equations break down.
/// `watch` sees the time and state after every step.
pub fn run_adaptive(
    s: &mut System,
    t: &mut Tangent,
    time: f64,
    eta: f64,
    mut watch: impl FnMut(f64, &System, f64),
) -> f64 {
    assert!(eta.is_finite() && eta > 0.0, "eta must be positive");
    let start = t.norm();
    assert!(start.is_finite() && start > 0.0, "the displacement must be finite and nonzero");
    t.scale(1.0 / start);
    let (mut now, mut log_growth) = (0.0, 0.0);
    while now < time {
        let mut shortest = f64::INFINITY;
        for i in 0..s.len() {
            for j in i + 1..s.len() {
                let r = (s.pos[j] - s.pos[i]).norm();
                shortest = shortest.min((r.powi(3) / (s.mu[i] + s.mu[j])).sqrt());
            }
        }
        let dt = (eta * shortest).min(time - now);
        assert!(now + dt > now, "step vanished at t = {now}: bodies collided");
        for w in yoshida_weights() {
            step_with_tangent(s, t, w * dt);
        }
        now = if dt < time - now { now + dt } else { time };
        let size = t.norm();
        t.scale(1.0 / size);
        log_growth += size.log10();
        watch(now, s, log_growth);
    }
    log_growth
}

fn kick(s: &mut System, t: &mut Tangent, dt: f64) {
    for i in 0..s.len() {
        for j in i + 1..s.len() {
            let d = s.pos[j] - s.pos[i];
            let sep = t.pos[j] - t.pos[i];
            let r_sq = d.norm_sq();
            let inv_r3 = 1.0 / (r_sq * r_sq.sqrt());
            let pull = d * inv_r3;
            let tide = (sep - d * (3.0 * d.dot(sep) / r_sq)) * inv_r3;
            s.vel[i] += pull * (s.mu[j] * dt);
            s.vel[j] -= pull * (s.mu[i] * dt);
            t.vel[i] += tide * (s.mu[j] * dt);
            t.vel[j] -= tide * (s.mu[i] * dt);
        }
    }
}

/// Estimates the largest Lyapunov exponent from growth between `settle` and `time`.
/// The settling part lets the displacement turn towards the fastest-growing direction.
pub fn lyapunov(start: &System, settle: f64, time: f64, dt: f64) -> f64 {
    let mut s = start.clone();
    let n = s.len();
    // Unequal components, so the start is not trapped in a symmetric, non-growing direction.
    let seed = |i: usize, k: f64| Vec3::new(k + i as f64, 1.0 - k * i as f64, 0.0);
    let mut t = Tangent {
        pos: (0..n).map(|i| seed(i, 0.3)).collect(),
        vel: (0..n).map(|i| seed(i, 0.7)).collect(),
    };
    let start = t.norm();
    t.scale(1.0 / start);
    let steps = (time / dt).round() as usize;
    let settle_steps = (settle / dt).round() as usize;
    assert!(dt > 0.0 && steps > settle_steps, "need dt > 0 and time > settle");
    let mut log_growth = 0.0;
    for step in 0..steps {
        step_with_tangent(&mut s, &mut t, dt);
        // Rescaling keeps the numbers finite. The equations are linear, so nothing is lost.
        let size = t.norm();
        t.scale(1.0 / size);
        if step >= settle_steps {
            log_growth += size.ln();
        }
    }
    log_growth / ((steps - settle_steps) as f64 * dt)
}

/// The figure-eight orbit of three equal masses (Moore 1993, Chenciner and Montgomery 2000).
pub fn figure_eight() -> System {
    let r = Vec3::new(0.970_004_36, -0.243_087_53, 0.0);
    let v = Vec3::new(-0.932_407_37, -0.864_731_46, 0.0);
    let mut s = System::default();
    s.push(1.0, r, v * -0.5);
    s.push(1.0, -r, v * -0.5);
    s.push(1.0, Vec3::ZERO, v);
    s
}

pub const FIGURE_EIGHT_PERIOD: f64 = 6.325_913_98;

/// Burrau's problem: masses 3, 4, 5 released from rest at the corners of a 3-4-5 triangle.
pub fn pythagorean() -> System {
    let mut s = System::default();
    s.push(3.0, Vec3::new(1.0, 3.0, 0.0), Vec3::ZERO);
    s.push(4.0, Vec3::new(-2.0, -1.0, 0.0), Vec3::ZERO);
    s.push(5.0, Vec3::new(1.0, -1.0, 0.0), Vec3::ZERO);
    s
}

/// Two bodies circling each other (separation 1, angular speed 1, the lighter holding `ratio`
/// of the mass) with a massless third body at the L4 point, 60 degrees ahead of the lighter one.
pub fn lagrange_l4(ratio: f64) -> System {
    let mut s = System::default();
    let mut orbiting = |mu: f64, x: f64, y: f64| {
        s.push(mu, Vec3::new(x, y, 0.0), Vec3::new(-y, x, 0.0));
    };
    orbiting(1.0 - ratio, -ratio, 0.0);
    orbiting(ratio, 1.0 - ratio, 0.0);
    orbiting(0.0, 0.5 - ratio, 0.75f64.sqrt());
    s
}

/// Exact growth rate at L4: the largest real part among the roots of the characteristic equation
/// lambda^4 + lambda^2 + (27/4) ratio (1 - ratio) = 0. It is zero below Routh's critical ratio,
/// (1 - sqrt(23/27)) / 2 = 0.0385.
pub fn l4_growth_rate(ratio: f64) -> f64 {
    let q = 6.75 * ratio * (1.0 - ratio);
    if 1.0 - 4.0 * q >= 0.0 {
        return 0.0;
    }
    // lambda^2 = (-1 + i sqrt(4q - 1)) / 2 has modulus sqrt(q); Re(sqrt(z)) = sqrt((|z| + Re z) / 2).
    ((q.sqrt() - 0.5) / 2.0).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Direct, Method, Stepper};

    #[test]
    fn tangent_matches_the_difference_of_two_runs() {
        let start = figure_eight();
        let h = 1e-6;
        let mut shifted = start.clone();
        shifted.pos[0].x += h;
        let mut s = start.clone();
        let mut t = Tangent { pos: vec![Vec3::ZERO; 3], vel: vec![Vec3::ZERO; 3] };
        t.pos[0].x = 1.0;
        let mut plain = Stepper::new(Method::Verlet, Direct::default());
        for _ in 0..2_000 {
            step_with_tangent(&mut s, &mut t, 1e-3);
            plain.step(&mut shifted, 1e-3);
        }
        for i in 0..3 {
            let finite = (shifted.pos[i] - s.pos[i]) / h;
            assert!((finite - t.pos[i]).norm() < 1e-4 * t.norm(), "{finite:?} {:?}", t.pos[i]);
        }
    }

    #[test]
    fn tangent_flow_preserves_the_symplectic_form() {
        // omega(a, b) = sum_i m_i (dr_a . dv_b - dv_a . dr_b) is constant along the flow.
        let start = pythagorean();
        let unit = |i: usize, in_pos: bool| {
            let mut t = Tangent { pos: vec![Vec3::ZERO; 3], vel: vec![Vec3::ZERO; 3] };
            let slot = if in_pos { &mut t.pos[i] } else { &mut t.vel[i] };
            *slot = Vec3::new(0.6, 0.8, 0.0);
            t
        };
        let omega = |a: &Tangent, b: &Tangent| -> f64 {
            (0..3)
                .map(|i| start.mu[i] * (a.pos[i].dot(b.vel[i]) - a.vel[i].dot(b.pos[i])))
                .sum()
        };
        let (mut a, mut b) = (unit(0, true), unit(0, false));
        let before = omega(&a, &b);
        let (mut s1, mut s2) = (start.clone(), start.clone());
        for _ in 0..1_000 {
            step_with_tangent(&mut s1, &mut a, 1e-3);
            step_with_tangent(&mut s2, &mut b, 1e-3);
        }
        assert!((omega(&a, &b) - before).abs() < 1e-9 * a.norm() * b.norm());
    }

    #[test]
    fn figure_eight_closes_on_itself() {
        let start = figure_eight();
        let mut s = start.clone();
        let mut stepper = Stepper::new(Method::Yoshida4, Direct::default());
        let mut advance = |s: &mut System| {
            for _ in 0..4_000 {
                stepper.step(s, FIGURE_EIGHT_PERIOD / 12_000.0);
            }
        };
        // All three share one curve, so after a third of a period each stands in another's place.
        advance(&mut s);
        for i in 0..3 {
            let near = |j: usize| (s.pos[i] - start.pos[j]).norm() < 1e-6;
            assert!(!near(i) && (0..3).any(near));
        }
        advance(&mut s);
        advance(&mut s);
        for i in 0..3 {
            assert!((s.pos[i] - start.pos[i]).norm() < 1e-6);
            assert!((s.vel[i] - start.vel[i]).norm() < 1e-6);
        }
    }

    #[test]
    fn burrau_matches_the_published_outcome() {
        // Szebehely and Peters (1967): closest pass near t = 15.83, then 3 escapes from a 4-5 pair.
        let run = |eta, time| {
            let mut s = pythagorean();
            let e0 = s.energy();
            let mut t = Tangent { pos: vec![Vec3::ZERO; 3], vel: vec![Vec3::ZERO; 3] };
            t.pos[0].x = 1.0;
            let mut closest = (f64::INFINITY, 0.0);
            run_adaptive(&mut s, &mut t, time, eta, |now, s, _| {
                let gap = (s.pos[2] - s.pos[1]).norm();
                if gap < closest.0 {
                    closest = (gap, now);
                }
            });
            assert!(((s.energy() - e0) / e0).abs() < 1e-6);
            (s, closest)
        };
        let (end, (gap, when)) = run(0.0025, 70.0);
        assert!((gap - 4.138e-4).abs() < 1e-6 && (when - 15.830).abs() < 1e-3, "{gap} {when}");
        // Two-body energies: 4 and 5 are bound, while 3 leaves their centre of mass for good.
        let energy = |r: Vec3, v: Vec3, mu: f64| 0.5 * v.norm_sq() - mu / r.norm();
        assert!(energy(end.pos[2] - end.pos[1], end.vel[2] - end.vel[1], 9.0) < 0.0);
        let r = end.pos[0] - (end.pos[1] * 4.0 + end.pos[2] * 5.0) / 9.0;
        let v = end.vel[0] - (end.vel[1] * 4.0 + end.vel[2] * 5.0) / 9.0;
        assert!(energy(r, v, 12.0) > 0.0 && r.dot(v) > 0.0);
        // Positions converge to t = 40. By t = 70 amplified rounding error has taken over.
        let (a, b) = (run(0.0025, 40.0).0, run(0.00125, 40.0).0);
        assert!((a.pos[0] - b.pos[0]).norm() < 1e-3);
    }

    #[test]
    fn measured_growth_at_l4_matches_the_exact_eigenvalue() {
        // Complex eigenvalues make the growth oscillate, an error of about 1/window, so use a long
        // window. It must still end before rounding error (1e-16 e^(rate t)) leaves L4.
        for (ratio, time) in [(0.1, 70.0), (0.3, 40.0)] {
            let measured = lyapunov(&lagrange_l4(ratio), 15.0, time, 1e-3);
            let exact = l4_growth_rate(ratio);
            assert!((measured - exact).abs() < 0.02 * exact, "{ratio}: {measured} vs {exact}");
        }
        // With no settling time, the arbitrary size of the starting displacement must not leak in.
        assert!((lyapunov(&lagrange_l4(0.3), 0.0, 40.0, 1e-3) - l4_growth_rate(0.3)).abs() < 0.01);
        // Below Routh's ratio growth is at most polynomial, so the estimate tends to zero.
        assert_eq!(l4_growth_rate(0.01), 0.0);
        assert!(lyapunov(&lagrange_l4(0.01), 100.0, 1_000.0, 5e-3) < 0.01);
    }
}
