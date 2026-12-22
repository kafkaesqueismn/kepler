//! Each call returns a sample count or a negative error. Copy the output before
//! the next call. The only unsafe attributes give this standalone module unique
//! export names. No caller-supplied pointers or mutable statics are needed.

use kepler::{Direct, Gravity, Method, Stepper, System, Vec3, chaos, gravity::Relativistic, solar};
use std::cell::RefCell;

const INVALID: i32 = -1;
const FAILED: i32 = -2;
const SAMPLES: usize = 200;

#[derive(Default)]
struct Orbit {
    system: System,
    year: usize,
}

thread_local! {
    static ORBITS: RefCell<[Orbit; 2]> = RefCell::default();
    static OUTPUT: RefCell<Vec<f64>> = const { RefCell::new(Vec::new()) };
}

#[unsafe(no_mangle)]
pub extern "C" fn output() -> *const f64 {
    OUTPUT.with_borrow(|out| out.as_ptr())
}

fn sample_solar(s: &System, out: &mut Vec<f64>) {
    for i in 0..s.len() {
        let r = s.pos[i] - s.pos[0];
        let v = s.vel[i] - s.vel[0];
        out.extend([r.x, r.y, r.z, v.x, v.y, v.z]);
    }
}

fn advance(s: &mut System, gravity: impl Gravity, out: &mut Vec<f64>) {
    const STEPS: usize = solar::STEPS_PER_YEAR;
    const { assert!(STEPS.is_multiple_of(SAMPLES)) };
    const DT: f64 = solar::YEAR_DAYS * solar::DAY / STEPS as f64;
    let mut stepper = Stepper::new(Method::Rk4, gravity);
    for _ in 0..SAMPLES {
        for _ in 0..STEPS / SAMPLES {
            stepper.step(s, DT);
        }
        sample_solar(s, out);
    }
}

/// Model 0 = Newton, 1 = Einstein. Year 0 resets that model. Samples are
/// followed by one distance error per body, all in solar::BODIES order. The
/// Moon's error is relative to Earth, the rest are relative to the Sun.
#[unsafe(no_mangle)]
pub extern "C" fn solar_year(model: usize, year: usize) -> i32 {
    ORBITS.with_borrow_mut(|orbits| {
        let Some(orbit) = orbits.get_mut(model) else {
            return INVALID;
        };
        if year > 30 || (year != 0 && (orbit.system.is_empty() || year != orbit.year + 1)) {
            return INVALID;
        }
        let Some(jpl) = solar::reference(year) else {
            return FAILED;
        };
        orbit.year = year;
        OUTPUT.with_borrow_mut(|out| {
            out.clear();
            if year == 0 {
                orbit.system = jpl;
                sample_solar(&orbit.system, out);
                out.extend([0.0; solar::BODIES.len()]);
                return 1;
            }
            if model == 0 {
                advance(&mut orbit.system, Direct::default(), out);
            } else {
                advance(&mut orbit.system, Relativistic, out);
            }
            let mut errors = solar::errors(&orbit.system, &jpl);
            // The page draws the Moon around Earth, so compare that, not its place around the Sun.
            let moon = |s: &System| s.pos[4] - s.pos[3];
            errors[4] = (moon(&orbit.system) - moon(&jpl)).norm();
            out.extend(errors);
            SAMPLES as i32
        })
    })
}

fn sample_xy(s: &System, out: &mut Vec<f64>) {
    for p in &s.pos {
        out.extend([p.x, p.y]);
    }
}

const ETA: f64 = 0.00125;

/// Match run_adaptive's free-fall limit so we can reject a vanishing step
/// before its collision assertion (a panic would trap on wasm).
fn step_limit(s: &System) -> f64 {
    let mut shortest = f64::INFINITY;
    for i in 0..3 {
        for j in i + 1..3 {
            let cube = (s.pos[j] - s.pos[i]).norm().powi(3);
            if !cube.is_finite() {
                return 0.0;
            }
            shortest = shortest.min((cube / (s.mu[i] + s.mu[j])).sqrt());
        }
    }
    ETA * shortest
}

fn trajectory(mut s: System, time: f64, dt: f64, out: &mut Vec<f64>) -> i32 {
    let initial = s.energy();
    let mut tangent = chaos::Tangent {
        pos: vec![Vec3::ZERO; 3],
        vel: vec![Vec3::ZERO; 3],
    };
    tangent.pos[0].x = 1.0;
    out.clear();
    sample_xy(&s, out);
    let mut now = 0.0;
    let mut count = 1;
    // Bound the work for pathological nudges that produce tight binaries.
    for _ in 0..2_000_000 {
        let h = step_limit(&s).min(time - now);
        if now + h <= now {
            return FAILED;
        }
        let next = if h < time - now { now + h } else { time };
        let before = [s.pos[0], s.pos[1], s.pos[2]];
        let velocity = [s.vel[0], s.vel[1], s.vel[2]];
        let growth = chaos::run_adaptive(&mut s, &mut tangent, h, ETA, |_, _, _| {});
        if !growth.is_finite() {
            return FAILED;
        }
        // Cubic Hermite interpolation preserves the adaptive trajectory while
        // sampling both runs on exactly the same clock.
        while count as f64 * dt <= next + 2.0 * f64::EPSILON * next {
            let u = ((count as f64 * dt - now) / h).min(1.0);
            let v = 1.0 - u;
            for i in 0..3 {
                let p = before[i] * (v * v * (1.0 + 2.0 * u))
                    + s.pos[i] * (u * u * (1.0 + 2.0 * v))
                    + (velocity[i] * v - s.vel[i] * u) * (h * u * v);
                out.extend([p.x, p.y]);
            }
            count += 1;
        }
        now = next;
        if now == time {
            out.push(((s.energy() - initial) / initial).abs());
            return if out.iter().all(|x| x.is_finite()) {
                count
            } else {
                FAILED
            };
        }
    }
    FAILED
}

/// Preset 0 = Burrau, 1 = figure eight. Six xy coordinates per sample,
/// followed by the absolute relative energy error at the requested time.
#[unsafe(no_mangle)]
pub extern "C" fn chaos_run(preset: u32, nudge: f64, time: f64, dt: f64) -> i32 {
    if !nudge.is_finite() || !(time > 0.0 && time <= 100.0) || !dt.is_finite() || dt < 0.001 {
        return INVALID;
    }
    let mut s = match preset {
        0 => chaos::pythagorean(),
        1 => chaos::figure_eight(),
        _ => return INVALID,
    };
    s.pos[0].x += nudge;
    OUTPUT.with_borrow_mut(|out| trajectory(s, time, dt, out))
}
