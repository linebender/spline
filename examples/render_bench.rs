//! Benchmark of rendering hyperbeziers to cubic Béziers.
//!
//! This compares the crate's renderer with kurbo's general curve fitting, on
//! cubic count, accuracy and speed, over a set of test curves.
//!
//! Run with `cargo run --release --example render_bench -- [count|time]`.
//! The `REPS` environment variable sets the number of timing repetitions.

use kurbo::{fit_to_bezpath, fit_to_bezpath_opt, BezPath, CubicBez, ParamCurveNearest, Point};
use spline::{HyperbezParams, Hyperbezier};

const TOLERANCES: [f64; 3] = [1e-2, 1e-4, 1e-6];

/// A tiny deterministic PRNG.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(6364136223846793005).wrapping_add(1))
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let x = (self.0 >> 11) as f64 * (1.0 / (1u64 << 53) as f64);
        lo + (hi - lo) * x
    }
}

/// Parameters with the given denominator values, total turn, and ratio of
/// end to start numerator.
fn curve(q0: f64, q1: f64, turn: f64, ratio: f64) -> HyperbezParams {
    let unit = HyperbezParams::new(q0, q1, 1.0, ratio);
    let scale = turn / unit.total_turn();
    HyperbezParams::new(q0, q1, scale, scale * ratio)
}

fn test_curves() -> Vec<HyperbezParams> {
    let mut curves = vec![
        curve(1.0, 1.0, 1.57, 1.0),
        HyperbezParams::euler(1.0, 3.0),
        HyperbezParams::euler(2.0, -2.0),
        curve(30.0, 30.0, 1.57, 1.0),
        curve(1000.0, 1000.0, 1.57, 1.0),
        curve(0.01, 1.0, 1.0, 1.0),
        curve(1e-4, 1.0, 1.0, 1.0),
        curve(20.0, 1.0, 1.0, 1.0),
        curve(0.05, 5.0, 0.5, -2.0),
        HyperbezParams::euler(1.0, -3.0),
        curve(4.0, 0.5, 0.0, -1.0),
    ];
    let mut rng = Rng::new(5);
    for _ in 0..30 {
        let q0 = rng.range(-6.0, 4.0).exp();
        let q1 = rng.range(-6.0, 4.0).exp();
        let n0 = rng.range(-3.0, 3.0) * q0.sqrt();
        let n1 = rng.range(-3.0, 3.0) * q1.sqrt();
        let p = HyperbezParams::new(q0, q1, n0, n1);
        let scale = (4.0 / p.total_turn().abs()).min(1.0);
        curves.push(HyperbezParams::new(q0, q1, n0 * scale, n1 * scale));
    }
    curves
}

/// The curve with unit arc length, so tolerances are relative.
fn hyperbez(p: HyperbezParams) -> Hyperbezier {
    Hyperbezier::from_points_params(p, Point::ZERO, p.integrate(1.0).to_point())
}

fn path_cubics(path: &BezPath) -> Vec<CubicBez> {
    path.segments().map(|seg| seg.to_cubic()).collect()
}

/// Maximum distance from points on the curve to the cubics.
fn max_err(p: &HyperbezParams, cubics: &[CubicBez]) -> f64 {
    const N: usize = 1000;
    (0..=N)
        .map(|i| {
            let z = p.integrate(i as f64 / N as f64).to_point();
            cubics
                .iter()
                .map(|c| c.nearest(z, 1e-13).distance_sq)
                .fold(f64::INFINITY, f64::min)
                .sqrt()
        })
        .fold(0.0, f64::max)
}

fn count(curves: &[HyperbezParams]) {
    println!("cubics (worst err/tol): crate, fit_to_bezpath_opt, fit_to_bezpath");
    for tol in TOLERANCES {
        let mut totals = [0; 3];
        let mut worst = [0.0f64; 3];
        for p in curves {
            let hb = hyperbez(*p);
            let results = [
                hb.cubics(tol),
                path_cubics(&fit_to_bezpath_opt(&hb, tol)),
                path_cubics(&fit_to_bezpath(&hb, tol)),
            ];
            for (i, cubics) in results.iter().enumerate() {
                totals[i] += cubics.len();
                worst[i] = worst[i].max(max_err(p, cubics) / tol);
            }
        }
        print!("tol {tol:.0e}:");
        for (n, w) in totals.iter().zip(worst) {
            print!("  {n:4} ({w:.2})");
        }
        println!();
    }
}

fn time(curves: &[HyperbezParams]) {
    let curves: Vec<Hyperbezier> = curves.iter().map(|p| hyperbez(*p)).collect();
    let reps: usize = std::env::var("REPS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(200);
    for tol in TOLERANCES {
        // Best of several runs, to reduce timing noise.
        let mut per_curve = f64::INFINITY;
        for _ in 0..5 {
            let t = std::time::Instant::now();
            for _ in 0..reps {
                for hb in &curves {
                    std::hint::black_box(hb.cubics(tol));
                }
            }
            per_curve = per_curve.min(t.elapsed().as_secs_f64() / (reps * curves.len()) as f64);
        }
        println!("tol {tol:.0e}: {:.2} µs/curve", per_curve * 1e6);
    }
}

fn main() {
    let curves = test_curves();
    match std::env::args().nth(1).as_deref() {
        Some("count") => count(&curves),
        Some("time") => time(&curves),
        None => {
            count(&curves);
            time(&curves);
        }
        Some(other) => eprintln!("unknown mode {other}; expected count or time"),
    }
}
