//! The real solar system: start from NASA JPL Horizons vectors at J2000, integrate forward, and
//! measure how far the result lands from where JPL says each planet actually was.

use crate::gravity::Relativistic;
use crate::{Direct, Gravity, Method, Stepper, System, Vec3};

pub const DAY: f64 = 86_400.0;
pub const J2000: f64 = 2_451_545.0;
/// Days between rows of the reference data (one Julian year).
pub const YEAR_DAYS: f64 = 365.25;

/// Names and GM values in km^3/s^2, from JPL's gm_de440.tpc.
/// Mars outwards are whole planetary systems, moons included.
pub const BODIES: [(&str, f64); 10] = [
    ("sun", 132_712_440_041.279_42),
    ("mercury", 22_031.868_551_4),
    ("venus", 324_858.592),
    ("earth", 398_600.435_507_022_66),
    ("moon", 4_902.800_118_457_55),
    ("mars", 42_828.375_815_756_1),
    ("jupiter", 126_712_764.1),
    ("saturn", 37_940_584.841_8),
    ("uranus", 5_794_556.4),
    ("neptune", 6_836_527.100_580_4),
];

const DATA: &str = include_str!("../data/horizons.csv");

/// Index of a body in `BODIES` and in every `System` this module builds.
pub fn index(name: &str) -> Option<usize> {
    BODIES.iter().position(|b| b.0 == name)
}

/// JPL's solar system `year` Julian years after J2000 (0 to 30), barycentric J2000 ecliptic.
pub fn reference(year: usize) -> Option<System> {
    let jd = J2000 + year as f64 * YEAR_DAYS;
    let mut system = System::default();
    for (name, mu) in BODIES {
        let row = DATA.lines().skip(1).find_map(|line| {
            let mut cells = line.split(',');
            if cells.next()? != name {
                return None;
            }
            let n: Vec<f64> = cells.map(|c| c.parse().ok()).collect::<Option<_>>()?;
            (n.len() == 7 && (n[0] - jd).abs() < 1e-6).then_some(n)
        })?;
        system.push(mu, Vec3::new(row[1], row[2], row[3]), Vec3::new(row[4], row[5], row[6]));
    }
    Some(system)
}

/// Distance in km between two versions of the solar system, body by body, measured from the Sun.
pub fn errors(ours: &System, jpl: &System) -> Vec<f64> {
    (0..ours.len())
        .map(|i| ((ours.pos[i] - ours.pos[0]) - (jpl.pos[i] - jpl.pos[0])).norm())
        .collect()
}

/// RK4 steps a year at which every 30-year position has settled to within about 100 m, except the
/// Moon's (a few hundred metres). Fewer steps are not enough: at 4,000 Mercury is 30 km off.
pub const STEPS_PER_YEAR: usize = 16_000;

/// Integrates from J2000 with RK4 and returns the system after each whole year.
pub fn simulate(relativistic: bool, years: usize, steps_per_year: usize) -> Vec<System> {
    fn go<G: Gravity>(gravity: G, years: usize, steps: usize) -> Vec<System> {
        let mut system = reference(0).expect("bundled data covers J2000");
        let mut stepper = Stepper::new(Method::Rk4, gravity);
        (0..years)
            .map(|_| {
                for _ in 0..steps {
                    stepper.step(&mut system, YEAR_DAYS * DAY / steps as f64);
                }
                system.clone()
            })
            .collect()
    }
    if relativistic {
        go(Relativistic, years, steps_per_year)
    } else {
        go(Direct::default(), years, steps_per_year)
    }
}

/// Rotation of Mercury's perihelion in arcseconds per century, with only the Sun acting on it.
/// Newton predicts 0. General relativity predicts 6 pi mu / (c^2 a (1 - e^2)) per orbit, which
/// is the famous 43 arcseconds.
pub fn mercury_precession(relativistic: bool, years: f64, step_days: f64) -> f64 {
    fn go<G: Gravity>(gravity: G, years: f64, step_days: f64) -> f64 {
        let full = reference(0).expect("bundled data covers J2000");
        let mut s = System::default();
        for i in 0..2 {
            s.push(full.mu[i], full.pos[i], full.vel[i]);
        }
        s.recentre();
        let mu = s.mu[0] + s.mu[1];
        let mut stepper = Stepper::new(Method::Rk4, gravity);
        // Axes in the orbit plane, so the perihelion direction becomes one angle.
        let (r0, v0) = (s.pos[1] - s.pos[0], s.vel[1] - s.vel[0]);
        let x = r0.unit();
        let y = r0.cross(v0).cross(r0).unit();
        // The eccentricity vector (Laplace-Runge-Lenz) points at perihelion.
        let sample = |s: &System| {
            let (r, v) = (s.pos[1] - s.pos[0], s.vel[1] - s.vel[0]);
            let e = v.cross(r.cross(v)) / mu - r.unit();
            (r.dot(v), e.dot(y).atan2(e.dot(x)))
        };
        let mut before = sample(&s);
        let (mut first, mut last) = (None, (0.0, 0.0));
        for n in 1..=(years * YEAR_DAYS / step_days) as u64 {
            stepper.step(&mut s, step_days * DAY);
            let now = sample(&s);
            // r . v turns positive at perihelion. Always sampling there removes the wobble
            // relativity adds within each orbit.
            if before.0 < 0.0 && now.0 >= 0.0 {
                let f = before.0 / (before.0 - now.0);
                last = ((n as f64 - 1.0 + f) * step_days, before.1 + f * (now.1 - before.1));
                first.get_or_insert(last);
            }
            before = now;
        }
        let first = first.expect("run covers at least one perihelion");
        (last.1 - first.1).to_degrees() * 3600.0 / (last.0 - first.0) * YEAR_DAYS * 100.0
    }
    if relativistic {
        go(Relativistic, years, step_days)
    } else {
        go(Direct::default(), years, step_days)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reference_covers_every_body_and_year() {
        assert!((0..=30).all(|y| reference(y).is_some_and(|s| s.len() == BODIES.len())));
        assert!(reference(31).is_none());
        let s = reference(0).unwrap();
        let au = (s.pos[3] - s.pos[0]).norm() / 149_597_870.7;
        assert!((0.98..0.99).contains(&au), "Earth is near perihelion in January, got {au} au");
    }

    #[test]
    fn relativity_gives_mercury_its_43_arcseconds() {
        // RK4's own false precession is 0.14 at 0.1 days and falls 16-fold per halving.
        let newton = mercury_precession(false, 10.0, 0.05);
        let einstein = mercury_precession(true, 10.0, 0.05);
        assert!(newton.abs() < 0.01, "newton {newton}");
        assert!((einstein - 42.98).abs() < 0.02, "einstein {einstein}");
    }

    #[test]
    fn one_year_lands_close_to_jpl() {
        let err = errors(&simulate(true, 1, 4_000)[0], &reference(1).unwrap());
        for i in 1..BODIES.len() {
            assert!(err[i] < 25.0, "{} is {} km out", BODIES[i].0, err[i]);
        }
    }
}
