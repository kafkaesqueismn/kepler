//! Earth to Mars: a porkchop plot from our own integrated planets and our own Lambert solver.

use crate::{Result, csv};
use kepler::gravity::Relativistic;
use kepler::lambert::{hohmann, lambert};
use kepler::solar::{self, DAY};
use kepler::{Method, Stepper, Vec3};
use std::io::Write;

const STEPS_PER_DAY: usize = 10;
/// 2026-01-01 12:00, in days after J2000.
const FIRST_DAY: usize = 9_497;
/// Through 2029-12-31. 2028 is a leap year.
const DAYS: usize = 1_461;

#[derive(Clone, Copy)]
struct Planet {
    pos: Vec3,
    vel: Vec3,
}

pub fn plan() -> Result {
    let mut system = solar::reference(0).ok_or("missing J2000 data")?;
    let body = |name| solar::index(name).ok_or("unknown body");
    let (earth, mars) = (body("earth")?, body("mars")?);
    let mu = system.mu[0];

    // Daily positions relative to the Sun, from J2000 to the end of the search.
    let mut stepper = Stepper::new(Method::Rk4, Relativistic);
    let mut track: Vec<[Planet; 2]> = Vec::with_capacity(DAYS);
    for day in 0..FIRST_DAY + DAYS {
        if day >= FIRST_DAY {
            track.push([earth, mars].map(|i| Planet {
                pos: system.pos[i] - system.pos[0],
                vel: system.vel[i] - system.vel[0],
            }));
        }
        for _ in 0..STEPS_PER_DAY {
            stepper.step(&mut system, DAY / STEPS_PER_DAY as f64);
        }
    }

    let mut out = csv("porkchop", "depart_day,flight_days,v_inf_depart,v_inf_arrive")?;
    let mut best: Option<(f64, usize, usize, f64, f64)> = None;
    for depart in (0..DAYS - 100).step_by(3) {
        for flight in (100..=420).step_by(3).take_while(|f| depart + f < DAYS) {
            let (from, to) = (track[depart][0], track[depart + flight][1]);
            let Some((v1, v2)) = lambert(mu, from.pos, to.pos, flight as f64 * DAY, true) else {
                continue;
            };
            let (leave, arrive) = ((v1 - from.vel).norm(), (v2 - to.vel).norm());
            writeln!(out, "{depart},{flight},{leave},{arrive}")?;
            if best.is_none_or(|b| leave + arrive < b.0) {
                best = Some((leave + arrive, depart, flight, leave, arrive));
            }
        }
    }
    out.flush()?;

    let (total, depart, flight, leave, arrive) = best.ok_or("no transfer found")?;
    println!("cheapest sampled transfer in 2026-2029 by total excess speed (3-day grid)");
    println!("  leave Earth   {}", date(depart));
    println!("  reach Mars    {}  ({flight} days)", date(depart + flight));
    println!("  excess speed  {leave:.2} km/s leaving, {arrive:.2} km/s arriving, {total:.2} total");
    const AU: f64 = 149_597_870.7;
    let (dv1, dv2, time) = hohmann(mu, AU, 1.523_68 * AU);
    println!(
        "  Hohmann ideal {dv1:.2} + {dv2:.2} = {:.2} km/s over {:.0} days (circular, coplanar orbits)",
        dv1 + dv2,
        time / DAY
    );
    Ok(())
}

/// Calendar date `day` days after 2026-01-01.
fn date(day: usize) -> String {
    let (mut year, mut left) = (2026, day);
    loop {
        let leap = year % 4 == 0; // enough between 1901 and 2099
        let months = [31, 28 + leap as usize, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
        for (m, days) in months.into_iter().enumerate() {
            if left < days {
                return format!("{year}-{:02}-{:02}", m + 1, left + 1);
            }
            left -= days;
        }
        year += 1;
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn dates_cross_years_and_leap_days() {
        assert_eq!(super::date(0), "2026-01-01");
        assert_eq!(super::date(365), "2027-01-01");
        assert_eq!(super::date(365 * 2 + 59), "2028-02-29");
        assert_eq!(super::date(365 * 3 + 1), "2029-01-01");
    }
}
