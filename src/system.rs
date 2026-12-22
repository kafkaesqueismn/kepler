use crate::Vec3;

#[derive(Clone, Debug, Default)]
pub struct System {
    pub mu: Vec<f64>,
    pub pos: Vec<Vec3>,
    pub vel: Vec<Vec3>,
}

impl System {
    pub fn push(&mut self, mu: f64, pos: Vec3, vel: Vec3) {
        self.mu.push(mu);
        self.pos.push(pos);
        self.vel.push(vel);
    }

    pub fn len(&self) -> usize {
        self.mu.len()
    }

    pub fn is_empty(&self) -> bool {
        self.mu.is_empty()
    }

    /// Total energy times G (because bodies carry mu, not mass). Conserved for unsoftened gravity.
    pub fn energy(&self) -> f64 {
        self.energy_softened(0.0)
    }

    pub fn energy_softened(&self, softening: f64) -> f64 {
        let mut e = 0.0;
        for i in 0..self.len() {
            e += 0.5 * self.mu[i] * self.vel[i].norm_sq();
            for j in i + 1..self.len() {
                let r_sq = (self.pos[j] - self.pos[i]).norm_sq() + softening * softening;
                e -= self.mu[i] * self.mu[j] / r_sq.sqrt();
            }
        }
        e
    }

    /// Total momentum times G.
    pub fn momentum(&self) -> Vec3 {
        self.mu.iter().zip(&self.vel).fold(Vec3::ZERO, |p, (&m, &v)| p + v * m)
    }

    /// Total angular momentum about the origin, times G.
    pub fn angular_momentum(&self) -> Vec3 {
        (0..self.len()).fold(Vec3::ZERO, |l, i| l + self.pos[i].cross(self.vel[i]) * self.mu[i])
    }

    /// Moves to the frame where the centre of mass sits still at the origin.
    pub fn recentre(&mut self) {
        let total: f64 = self.mu.iter().sum();
        let centre = self.mu.iter().zip(&self.pos).fold(Vec3::ZERO, |c, (&m, &r)| c + r * m) / total;
        let drift = self.momentum() / total;
        self.pos.iter_mut().for_each(|r| *r -= centre);
        self.vel.iter_mut().for_each(|v| *v -= drift);
    }
}
