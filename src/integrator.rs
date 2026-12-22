use crate::{Gravity, System, Vec3};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Method {
    /// Forward Euler, order 1. Gains energy on every orbit.
    Euler,
    /// Semi-implicit Euler, order 1, symplectic.
    SymplecticEuler,
    /// Velocity Verlet (kick-drift-kick), order 2, symplectic and time-reversible.
    Verlet,
    /// Classical Runge-Kutta, order 4, not symplectic.
    Rk4,
    /// Yoshida's composition of three Verlet steps, order 4, symplectic.
    Yoshida4,
}

impl Method {
    pub const ALL: [Method; 5] =
        [Method::Euler, Method::SymplecticEuler, Method::Verlet, Method::Rk4, Method::Yoshida4];

    pub fn name(self) -> &'static str {
        match self {
            Method::Euler => "euler",
            Method::SymplecticEuler => "symplectic-euler",
            Method::Verlet => "verlet",
            Method::Rk4 => "rk4",
            Method::Yoshida4 => "yoshida4",
        }
    }

    pub fn order(self) -> u32 {
        match self {
            Method::Euler | Method::SymplecticEuler => 1,
            Method::Verlet => 2,
            Method::Rk4 | Method::Yoshida4 => 4,
        }
    }
}

/// Advances one system. Keeps the last acceleration so Verlet needs one force evaluation per step,
/// so call `reset` after changing the system's positions or masses by hand.
pub struct Stepper<G> {
    method: Method,
    gravity: G,
    /// Force evaluations so far: the honest unit of cost when comparing methods.
    pub evaluations: u64,
    acc: Vec<Vec3>,
    fresh: bool,
}

impl<G: Gravity> Stepper<G> {
    pub fn new(method: Method, gravity: G) -> Self {
        assert!(
            !G::USES_VELOCITY || matches!(method, Method::Euler | Method::Rk4),
            "{} needs forces that depend on position only",
            method.name()
        );
        Stepper { method, gravity, evaluations: 0, acc: Vec::new(), fresh: false }
    }

    pub fn reset(&mut self) {
        self.fresh = false;
    }

    pub fn step(&mut self, s: &mut System, dt: f64) {
        match self.method {
            Method::Euler => {
                self.refresh(s);
                drift(s, dt);
                self.kick(s, dt);
                self.fresh = false;
            }
            Method::SymplecticEuler => {
                self.refresh(s);
                self.kick(s, dt);
                drift(s, dt);
                self.fresh = false;
            }
            Method::Verlet => self.verlet(s, dt),
            Method::Yoshida4 => {
                for w in yoshida_weights() {
                    self.verlet(s, w * dt);
                }
            }
            Method::Rk4 => self.rk4(s, dt),
        }
    }

    fn evaluate(&mut self, s: &System, acc: &mut Vec<Vec3>) {
        acc.resize(s.len(), Vec3::ZERO);
        self.gravity.accelerations(&s.mu, &s.pos, acc);
        self.gravity.velocity_terms(&s.mu, &s.pos, &s.vel, acc);
        self.evaluations += 1;
    }

    fn refresh(&mut self, s: &System) {
        if !self.fresh || self.acc.len() != s.len() {
            let mut acc = std::mem::take(&mut self.acc);
            self.evaluate(s, &mut acc);
            self.acc = acc;
            self.fresh = true;
        }
    }

    fn kick(&self, s: &mut System, dt: f64) {
        for (v, &a) in s.vel.iter_mut().zip(&self.acc) {
            *v += a * dt;
        }
    }

    fn verlet(&mut self, s: &mut System, dt: f64) {
        self.refresh(s);
        self.kick(s, 0.5 * dt);
        drift(s, dt);
        self.fresh = false;
        self.refresh(s);
        self.kick(s, 0.5 * dt);
    }

    fn rk4(&mut self, s: &mut System, dt: f64) {
        let (r0, v0) = (s.pos.clone(), s.vel.clone());
        let (mut sum_v, mut sum_a) = (vec![Vec3::ZERO; s.len()], vec![Vec3::ZERO; s.len()]);
        let mut acc = std::mem::take(&mut self.acc);
        // Each stage samples the slope at an offset from the start; weights are 1, 2, 2, 1 over 6.
        for (weight, next) in [(1.0, 0.5), (2.0, 0.5), (2.0, 1.0), (1.0, 0.0)] {
            self.evaluate(s, &mut acc);
            for i in 0..s.len() {
                let (slope_r, slope_v) = (s.vel[i], acc[i]);
                sum_v[i] += slope_r * weight;
                sum_a[i] += slope_v * weight;
                s.pos[i] = r0[i] + slope_r * (next * dt);
                s.vel[i] = v0[i] + slope_v * (next * dt);
            }
        }
        for i in 0..s.len() {
            s.pos[i] = r0[i] + sum_v[i] * (dt / 6.0);
            s.vel[i] = v0[i] + sum_a[i] * (dt / 6.0);
        }
        self.acc = acc;
        self.fresh = false;
    }
}

/// Sizes of the three Verlet steps that make one fourth-order step. They solve
/// 2 w1 + w0 = 1 and 2 w1^3 + w0^3 = 0, which cancels the dt^3 error.
pub fn yoshida_weights() -> [f64; 3] {
    let cbrt2 = 2f64.cbrt();
    let w1 = 1.0 / (2.0 - cbrt2);
    [w1, -cbrt2 * w1, w1]
}

fn drift(s: &mut System, dt: f64) {
    for (r, &v) in s.pos.iter_mut().zip(&s.vel) {
        *r += v * dt;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Direct;
    use std::f64::consts::TAU;

    /// Two bodies, total mu = 1, semi-major axis 1, so the period is exactly 2 pi.
    fn binary(e: f64) -> System {
        let mut s = System::default();
        let speed = ((1.0 + e) / (1.0 - e)).sqrt();
        s.push(0.7, Vec3::ZERO, Vec3::ZERO);
        s.push(0.3, Vec3::new(1.0 - e, 0.0, 0.0), Vec3::new(0.0, speed, 0.0));
        s.recentre();
        s
    }

    fn run(method: Method, start: &System, steps: usize, time: f64) -> System {
        let mut s = start.clone();
        let mut stepper = Stepper::new(method, Direct::default());
        for _ in 0..steps {
            stepper.step(&mut s, time / steps as f64);
        }
        s
    }

    #[test]
    fn every_method_converges_at_its_theoretical_order() {
        // Compare with the exact orbit at an arbitrary time. After a whole period the leading
        // error of symplectic Euler cancels and it would look second order.
        let start = binary(0.3);
        let time = 4.0;
        let (r0, v0) = (start.pos[1] - start.pos[0], start.vel[1] - start.vel[0]);
        let (r, v) = crate::orbit::propagate(1.0, r0, v0, time).unwrap();
        for method in Method::ALL {
            let error = |n| {
                let s = run(method, &start, n, time);
                (s.pos[1] - s.pos[0] - r).norm() + (s.vel[1] - s.vel[0] - v).norm()
            };
            let n = if method.order() == 1 { 40_000 } else { 1_000 };
            for n in [n, 2 * n] {
                let observed = (error(n) / error(2 * n)).log2();
                let expected = method.order() as f64;
                assert!((observed - expected).abs() < 0.1, "{}: order {observed}", method.name());
            }
        }
    }

    #[test]
    fn verlet_runs_backwards_to_where_it_started() {
        let start = binary(0.5);
        let there = run(Method::Verlet, &start, 5_000, 20.0);
        assert!((there.pos[1] - start.pos[1]).norm() > 0.1);
        let back = run(Method::Verlet, &there, 5_000, -20.0);
        for i in 0..2 {
            assert!((back.pos[i] - start.pos[i]).norm() < 1e-10);
            assert!((back.vel[i] - start.vel[i]).norm() < 1e-10);
        }
    }

    #[test]
    fn symplectic_energy_error_stays_bounded_while_euler_drifts() {
        let start = binary(0.3);
        let e0 = start.energy();
        // Worst error at any step in each block of 20 orbits.
        let peaks = |method, blocks: usize| -> Vec<f64> {
            let mut s = start.clone();
            let mut stepper = Stepper::new(method, Direct::default());
            let mut block = || {
                (0..10_000).fold(0.0, |worst: f64, _| {
                    stepper.step(&mut s, TAU / 500.0);
                    worst.max(((s.energy() - e0) / e0).abs())
                })
            };
            (0..blocks).map(|_| block()).collect()
        };
        let verlet = peaks(Method::Verlet, 10);
        assert!(verlet[0] > 0.0 && verlet.iter().all(|p| *p < 1.01 * verlet[0]), "{verlet:?}");
        assert!(peaks(Method::Euler, 1)[0] > 0.05);
    }

    #[test]
    fn momentum_and_angular_momentum_survive_a_verlet_run() {
        let start = binary(0.6);
        let end = run(Method::Verlet, &start, 20_000, 10.0 * TAU);
        assert!(end.momentum().norm() < 1e-13);
        assert!((end.angular_momentum() - start.angular_momentum()).norm() < 1e-12);
    }
}
