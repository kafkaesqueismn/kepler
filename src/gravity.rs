use crate::Vec3;

/// Anything that turns positions into gravitational accelerations.
pub trait Gravity {
    /// True when `velocity_terms` does something. Verlet assumes forces depend on position only,
    /// so `Stepper` refuses to pair such a force with it.
    const USES_VELOCITY: bool = false;

    /// Overwrites `acc`. All three slices have the same length.
    fn accelerations(&self, mu: &[f64], pos: &[Vec3], acc: &mut [Vec3]);

    /// Adds any velocity-dependent part to `acc`. Newtonian gravity has none.
    fn velocity_terms(&self, _mu: &[f64], _pos: &[Vec3], _vel: &[Vec3], _acc: &mut [Vec3]) {}
}

/// Newton's law summed over every pair: exact up to rounding, O(n^2).
///
/// `softening` is a length eps that replaces r^2 with r^2 + eps^2, which keeps close encounters
/// finite in large clusters. Use 0 for real orbits. Bodies at exactly the same point exert no force
/// on each other, since the direction is undefined.
#[derive(Clone, Copy, Debug, Default)]
pub struct Direct {
    pub softening: f64,
}

impl Gravity for Direct {
    fn accelerations(&self, mu: &[f64], pos: &[Vec3], acc: &mut [Vec3]) {
        acc.fill(Vec3::ZERO);
        let eps_sq = self.softening * self.softening;
        for i in 0..pos.len() {
            for j in i + 1..pos.len() {
                let d = pos[j] - pos[i];
                let r_sq = d.norm_sq() + eps_sq;
                if r_sq == 0.0 {
                    continue;
                }
                let inv_r3 = 1.0 / (r_sq * r_sq.sqrt());
                // Newton's third law: one distance serves both bodies.
                acc[i] += d * (mu[j] * inv_r3);
                acc[j] -= d * (mu[i] * inv_r3);
            }
        }
    }
}

/// Speed of light in km/s (exact by definition).
pub const LIGHT_SPEED: f64 = 299_792.458;

/// Newtonian gravity plus the first post-Newtonian correction from the Sun, which is body 0:
///
///   a = mu / (c^2 r^3) * [ (4 mu / r - v^2) r + 4 (r . v) v ]
///
/// with r and v measured from the Sun. Units must be km and s.
#[derive(Clone, Copy, Debug, Default)]
pub struct Relativistic;

impl Gravity for Relativistic {
    const USES_VELOCITY: bool = true;

    fn accelerations(&self, mu: &[f64], pos: &[Vec3], acc: &mut [Vec3]) {
        Direct::default().accelerations(mu, pos, acc);
    }

    fn velocity_terms(&self, mu: &[f64], pos: &[Vec3], vel: &[Vec3], acc: &mut [Vec3]) {
        for i in 1..pos.len() {
            let (r, v) = (pos[i] - pos[0], vel[i] - vel[0]);
            let dist = r.norm();
            let k = mu[0] / (LIGHT_SPEED * LIGHT_SPEED * dist.powi(3));
            let a = (r * (4.0 * mu[0] / dist - v.norm_sq()) + v * (4.0 * r.dot(v))) * k;
            acc[i] += a;
            acc[0] -= a * (mu[i] / mu[0]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coincident_bodies_do_not_poison_the_rest() {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let mut acc = [Vec3::ZERO; 3];
        Direct::default().accelerations(&[1.0, 0.0, 2.0], &[Vec3::ZERO, Vec3::ZERO, x], &mut acc);
        assert_eq!(acc, [x * 2.0, x * 2.0, -x]);
    }
}
