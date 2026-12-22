use kepler::barnes_hut::BarnesHut;
use kepler::chaos::{self, Tangent};
use kepler::solar::{self, BODIES, DAY};
use kepler::{Direct, Gravity, Method, Stepper, System, Vec3};
use std::error::Error;
use std::f64::consts::{PI, TAU};
use std::fs;
use std::io::{BufWriter, Write};
use std::time::Instant;

mod mars;

type Result<T = ()> = std::result::Result<T, Box<dyn Error>>;
type Command = (&'static str, fn() -> Result);

const HELP: &str = "kepler: orbital mechanics from first principles

  kepler integrators   compare five integrators: accuracy, energy drift, cost
  kepler solar         integrate the solar system 30 years and check it against NASA JPL
  kepler mercury       perihelion precession under Newton and under Einstein
  kepler chaos         figure-eight, Burrau's problem, Lyapunov exponents, L4 stability
  kepler cluster       Barnes-Hut against direct summation: speed and error
  kepler mars          search Earth-Mars transfers from 2026 to 2029
  kepler all           everything above

Each command prints a summary. All but mercury also write their data to out/*.csv.";

fn main() -> Result {
    let command = std::env::args().nth(1).unwrap_or_default();
    let all = command == "all";
    let commands: [Command; 6] = [
        ("integrators", integrators),
        ("solar", solar_system),
        ("mercury", mercury),
        ("chaos", chaos_study),
        ("cluster", cluster),
        ("mars", mars::plan),
    ];
    if !all && !commands.iter().any(|c| c.0 == command) {
        println!("{HELP}");
        return if ["", "help", "--help", "-h"].contains(&command.as_str()) {
            Ok(())
        } else {
            Err(format!("unknown command '{command}'").into())
        };
    }
    for (name, run) in commands {
        if all || command == name {
            println!("== {name}");
            run()?;
            println!();
        }
    }
    Ok(())
}

fn csv(name: &str, header: &str) -> Result<BufWriter<fs::File>> {
    fs::create_dir_all("out")?;
    let mut file = BufWriter::new(fs::File::create(format!("out/{name}.csv"))?);
    writeln!(file, "{header}")?;
    Ok(file)
}

/// Two equal-footing bodies with period 2 pi and eccentricity `e`, starting at periapsis.
fn binary(e: f64) -> System {
    let mut s = System::default();
    s.push(0.7, Vec3::ZERO, Vec3::ZERO);
    let speed = ((1.0 + e) / (1.0 - e)).sqrt();
    s.push(0.3, Vec3::new(1.0 - e, 0.0, 0.0), Vec3::new(0.0, speed, 0.0));
    s.recentre();
    s
}

fn integrators() -> Result {
    let start = binary(0.5);
    let e0 = start.energy();

    let mut out = csv("convergence", "method,evaluations_per_orbit,position_error")?;
    println!("position error after one orbit (e = 0.5), by force evaluations spent");
    for method in Method::ALL {
        print!("{:>17}", method.name());
        for k in 7..=16 {
            let per_step = match method {
                Method::Rk4 => 4,
                Method::Yoshida4 => 3,
                _ => 1,
            };
            let steps = (1 << k) / per_step;
            let mut s = start.clone();
            let mut stepper = Stepper::new(method, Direct::default());
            for _ in 0..steps {
                stepper.step(&mut s, TAU / steps as f64);
            }
            let err = (s.pos[1] - start.pos[1]).norm();
            writeln!(out, "{},{},{err:e}", method.name(), stepper.evaluations)?;
            if k % 3 == 1 {
                print!("  {:>6}: {err:8.1e}", stepper.evaluations);
            }
        }
        println!();
    }
    out.flush()?;

    let mut out = csv("energy", "method,period,relative_energy_error")?;
    println!("worst energy error in the 1000th orbital period, 300 steps per period");
    for method in Method::ALL {
        let mut s = start.clone();
        let mut stepper = Stepper::new(method, Direct::default());
        let mut err = 0.0;
        for period in 1..=1000 {
            // The worst error within the period, since symplectic errors oscillate back to zero.
            err = 0f64;
            for _ in 0..300 {
                stepper.step(&mut s, TAU / 300.0);
                err = err.max(((s.energy() - e0) / e0).abs());
            }
            writeln!(out, "{},{period},{err:e}", method.name())?;
        }
        println!("{:>17}  {err:.1e}", method.name());
    }
    Ok(out.flush()?)
}

fn solar_system() -> Result {
    let mut out = csv("solar", "model,year,body,error_km")?;
    let mut finals = Vec::new();
    for (name, relativistic) in [("newton", false), ("einstein", true)] {
        let years = solar::simulate(relativistic, 30, solar::STEPS_PER_YEAR);
        for (year, system) in (1..).zip(&years) {
            let jpl = solar::reference(year).ok_or("reference data stops early")?;
            let errors = solar::errors(system, &jpl);
            for (body, err) in BODIES.iter().zip(&errors).skip(1) {
                writeln!(out, "{name},{year},{},{err}", body.0)?;
            }
            if year == 30 {
                finals.push(errors);
            }
        }
        if relativistic {
            // Did we use enough steps? Halve them and see how far the final positions move.
            let coarse = solar::simulate(true, 30, solar::STEPS_PER_YEAR / 2);
            finals.push(solar::errors(&coarse[29], &years[29]));
        }
    }
    println!("km from JPL's position after 30 years ({} RK4 steps a year)", solar::STEPS_PER_YEAR);
    println!("{:>9} {:>10} {:>10} {:>22}", "", "Newton", "Einstein", "moved by half steps");
    for (i, (name, _)) in BODIES.iter().enumerate().skip(1) {
        println!("{name:>9} {:>10.1} {:>10.1} {:>22.2}", finals[0][i], finals[1][i], finals[2][i]);
    }
    Ok(out.flush()?)
}

fn mercury() -> Result {
    let (newton, einstein) =
        (solar::mercury_precession(false, 100.0, 0.025), solar::mercury_precession(true, 100.0, 0.025));
    let s = solar::reference(0).ok_or("missing J2000 data")?;
    let (r, v) = (s.pos[1] - s.pos[0], s.vel[1] - s.vel[0]);
    let mu = s.mu[0] + s.mu[1];
    let a = 1.0 / (2.0 / r.norm() - v.norm_sq() / mu);
    let one_minus_e_sq = r.cross(v).norm_sq() / (mu * a);
    let period_days = TAU * (a.powi(3) / mu).sqrt() / DAY;
    let c = kepler::gravity::LIGHT_SPEED;
    let theory = 6.0 * PI * mu / (c * c * a * one_minus_e_sq);
    let theory = theory.to_degrees() * 3600.0 * 36_525.0 / period_days;
    println!("perihelion shift, arcseconds per century, Sun and Mercury only");
    println!("  simulated, Newton    {newton:7.3}\n  simulated, Einstein  {einstein:7.3}");
    println!("  6 pi mu/(c^2 a(1-e^2)) {theory:6.3}");
    Ok(())
}

fn chaos_study() -> Result {
    let mut out = csv("figure_eight", "t,body,x,y")?;
    let mut s = chaos::figure_eight();
    let mut stepper = Stepper::new(Method::Yoshida4, Direct::default());
    for n in 0..=600 {
        for (i, r) in s.pos.iter().enumerate() {
            writeln!(out, "{},{i},{},{}", n as f64 / 600.0, r.x, r.y)?;
        }
        stepper.step(&mut s, chaos::FIGURE_EIGHT_PERIOD / 600.0);
    }
    out.flush()?;

    let mut paths = csv("burrau", "t,body,x,y")?;
    let mut growth = csv("divergence", "t,log10_growth")?;
    let mut s = chaos::pythagorean();
    let e0 = s.energy();
    let mut t = Tangent { pos: vec![Vec3::ZERO; 3], vel: vec![Vec3::ZERO; 3] };
    t.pos[0].x = 1.0;
    let (mut next, mut failed) = (0.0, None);
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    // eta = 0.00125 balances truncation error (falls with eta) against rounding (grows).
    let total = chaos::run_adaptive(&mut s, &mut t, 70.0, 0.00125, |now, s, log_growth| {
        // Growth spikes at close passes are briefer than the sampling interval, so keep its range.
        (low, high) = (low.min(log_growth), high.max(log_growth));
        if now >= next {
            next += 0.02;
            let mut write = || -> std::io::Result<()> {
                for (i, r) in s.pos.iter().enumerate() {
                    writeln!(paths, "{now},{i},{},{}", r.x, r.y)?;
                }
                writeln!(growth, "{now},{low}\n{now},{high}")
            };
            if let Err(e) = write() {
                failed.get_or_insert(e);
            }
            (low, high) = (f64::INFINITY, f64::NEG_INFINITY);
        }
    });
    if let Some(e) = failed {
        return Err(e.into());
    }
    paths.flush()?;
    growth.flush()?;
    println!("Burrau's 3-4-5 problem to t = 70: energy error {:.1e}", ((s.energy() - e0) / e0).abs());
    for (m, r) in [3, 4, 5].iter().zip(&s.pos) {
        println!("  mass {m} ends {:.1} from the centre", r.norm());
    }
    println!("  an initial error grows about 10^{total:.0} times, so rounding error makes these final");
    println!("  positions unreliable. The path is good to about 1e-5 at t = 40 and 1e-2 at t = 50.");

    let mut out = csv("l4", "mass_ratio,measured,exact")?;
    println!("growth rate at L4 (stable below mass ratio 0.0385)");
    for n in 1..=50 {
        let ratio = n as f64 / 100.0;
        let exact = chaos::l4_growth_rate(ratio);
        // Stop before rounding error, about 1e-16 e^(rate t), pushes the body off L4.
        let time = if exact > 0.0 { (24.0 / exact).min(400.0) } else { 400.0 };
        let measured = chaos::lyapunov(&chaos::lagrange_l4(ratio), time * 0.2, time, 1e-3);
        writeln!(out, "{ratio},{measured},{exact}")?;
        if [1, 3, 5, 10, 30, 50].contains(&n) {
            println!("  ratio {ratio:.2}: measured {measured:.4}, exact {exact:.4}");
        }
    }
    Ok(out.flush()?)
}

/// A Plummer sphere of `n` equal bodies in virial balance, G = M = 1 (Aarseth, Henon, Wielen 1974).
fn plummer(n: usize) -> System {
    // xorshift64: small, fast, and repeatable from run to run.
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut random = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut s = System::default();
    while s.len() < n {
        let r = (random().max(1e-10).powf(-2.0 / 3.0) - 1.0).sqrt().recip();
        if r > 10.0 {
            continue; // the model has a thin infinite tail
        }
        // Speed as a fraction of escape speed has density q^2 (1 - q^2)^(7/2): rejection sampling.
        let q = loop {
            let (q, y) = (random(), 0.1 * random());
            if y < q * q * (1.0 - q * q).powf(3.5) {
                break q;
            }
        };
        let speed = q * 2f64.sqrt() * (1.0 + r * r).powf(-0.25);
        let mut direction = || {
            let (z, phi) = (2.0 * random() - 1.0, TAU * random());
            let flat = (1.0 - z * z).sqrt();
            Vec3::new(flat * phi.cos(), flat * phi.sin(), z)
        };
        s.push(1.0 / n as f64, direction() * r, direction() * speed);
    }
    s.recentre();
    s
}

fn cluster() -> Result {
    const SOFTENING: f64 = 0.01;
    let timed = |gravity: &dyn Fn(&mut [Vec3]), n: usize| {
        let mut acc = vec![Vec3::ZERO; n];
        let clock = Instant::now();
        gravity(&mut acc);
        (acc, clock.elapsed().as_secs_f64())
    };
    let mut out = csv("cluster", "n,theta,direct_s,tree_s,rms_error")?;
    println!("one force evaluation; error is RMS relative to direct summation");
    println!("{:>8} {:>6} {:>11} {:>11} {:>9} {:>9}", "bodies", "theta", "direct", "tree", "speedup", "error");
    for n in [1_000, 3_000, 10_000, 30_000, 100_000] {
        let s = plummer(n);
        let direct = Direct { softening: SOFTENING };
        let (exact, direct_s) = timed(&|acc| direct.accelerations(&s.mu, &s.pos, acc), n);
        for theta in [0.3, 0.5, 0.8] {
            let tree = BarnesHut { theta, softening: SOFTENING };
            let (approx, tree_s) = timed(&|acc| tree.accelerations(&s.mu, &s.pos, acc), n);
            let sum: f64 =
                exact.iter().zip(&approx).map(|(&a, &b)| (b - a).norm_sq() / a.norm_sq()).sum();
            let error = (sum / n as f64).sqrt();
            writeln!(out, "{n},{theta},{direct_s},{tree_s},{error}")?;
            println!(
                "{n:>8} {theta:>6} {:>8.1} ms {:>8.1} ms {:>8.0}x {error:>9.1e}",
                direct_s * 1e3,
                tree_s * 1e3,
                direct_s / tree_s
            );
        }
    }
    Ok(out.flush()?)
}
