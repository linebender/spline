#![allow(clippy::too_many_arguments)]
//! Evaluation harness for rendering hyperbeziers to cubic Béziers.
//!
//! This compares candidate methods for choosing the cubic arm lengths of each
//! piece, and candidate subdivision strategies. It's an experiment, not part of
//! the public API.
//!
//! Run with `cargo run --release --example render_eval -- <study>`.

use kurbo::{CubicBez, ParamCurve, ParamCurveNearest, Point, Vec2};
use spline::HyperbezParams;

/// A piece of the normalized curve, with exact endpoints and tangents.
#[derive(Clone, Copy, Debug)]
struct Piece {
    s0: f64,
    s1: f64,
    p0: Point,
    p3: Point,
    th0: f64,
    th1: f64,
}

impl Piece {
    fn new(p: &HyperbezParams, s0: f64, s1: f64) -> Piece {
        Piece {
            s0,
            s1,
            p0: p.integrate(s0).to_point(),
            p3: p.integrate(s1).to_point(),
            th0: p.theta(s0),
            th1: p.theta(s1),
        }
    }

    fn cubic(&self, a0: f64, a1: f64) -> CubicBez {
        CubicBez::new(
            self.p0,
            self.p0 + a0 * Vec2::from_angle(self.th0),
            self.p3 - a1 * Vec2::from_angle(self.th1),
            self.p3,
        )
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Method {
    /// Arms are one third of the arc length.
    Hermite,
    /// Arms from the parabola rule, exact for circular arcs.
    Parabola,
    /// Arms solved so the cubic midpoint is on the curve.
    Midpoint,
}

const METHODS: [Method; 3] = [Method::Hermite, Method::Parabola, Method::Midpoint];

fn parabola_arms(pc: &Piece) -> (f64, f64) {
    let chord = pc.p3 - pc.p0;
    let ch = chord.hypot();
    let ca = chord.atan2();
    let a0 = ch * 2.0 / (3.0 * (1.0 + (pc.th0 - ca).cos()));
    let a1 = ch * 2.0 / (3.0 * (1.0 + (pc.th1 - ca).cos()));
    (a0, a1)
}

fn approx(p: &HyperbezParams, pc: &Piece, method: Method) -> CubicBez {
    match method {
        Method::Hermite => {
            let a = (pc.s1 - pc.s0) / 3.0;
            pc.cubic(a, a)
        }
        Method::Parabola => {
            let (a0, a1) = parabola_arms(pc);
            pc.cubic(a0, a1)
        }
        Method::Midpoint => {
            let m = p.integrate(0.5 * (pc.s0 + pc.s1)).to_point();
            let r = (m - pc.p0.midpoint(pc.p3)) * (8.0 / 3.0);
            let u = Vec2::from_angle(pc.th0);
            let v = -Vec2::from_angle(pc.th1);
            let det = u.cross(v);
            let a0 = r.cross(v) / det;
            let a1 = u.cross(r) / det;
            if det.abs() < 1e-12 || !(a0 > 0.0 && a1 > 0.0) {
                let (a0, a1) = parabola_arms(pc);
                pc.cubic(a0, a1)
            } else {
                pc.cubic(a0, a1)
            }
        }
    }
}

/// Cubics matching area and x-moment, given unit chord (ported from kurbo).
fn cubic_fit(th0: f64, th1: f64, area: f64, mx: f64) -> Vec<(CubicBez, f64, f64)> {
    use kurbo::common::{factor_quartic_inner, solve_cubic, solve_quadratic};
    let (s0, c0) = th0.sin_cos();
    let (s1, c1) = th1.sin_cos();
    let a4 = -9.
        * c0
        * (((2. * s1 * c1 * c0 + s0 * (2. * c1 * c1 - 1.)) * c0 - 2. * s1 * c1) * c0
            - c1 * c1 * s0);
    let a3 = 12.
        * ((((c1 * (30. * area * c1 - s1) - 15. * area) * c0 + 2. * s0
            - c1 * s0 * (c1 + 30. * area * s1))
            * c0
            + c1 * (s1 - 15. * area * c1))
            * c0
            - s0 * c1 * c1);
    let a2 = 12.
        * ((((70. * mx + 15. * area) * s1 * s1 + c1 * (9. * s1 - 70. * c1 * mx - 5. * c1 * area))
            * c0
            - 5. * s0 * s1 * (3. * s1 - 4. * c1 * (7. * mx + area)))
            * c0
            - c1 * (9. * s1 - 70. * c1 * mx - 5. * c1 * area));
    let a1 = 16.
        * (((12. * s0 - 5. * c0 * (42. * mx - 17. * area)) * s1
            - 70. * c1 * (3. * mx - area) * s0
            - 75. * c0 * c1 * area * area)
            * s1
            - 75. * c1 * c1 * area * area * s0);
    let a0 = 80. * s1 * (42. * s1 * mx - 25. * area * (s1 - c1 * area));
    let mut roots = vec![];
    const EPS: f64 = 1e-12;
    if a4.abs() > EPS {
        let (a, b, c, d) = (a3 / a4, a2 / a4, a1 / a4, a0 / a4);
        if let Some(quads) = factor_quartic_inner(a, b, c, d, false) {
            for (qc1, qc0) in quads {
                let qroots = solve_quadratic(qc0, qc1, 1.0);
                if qroots.is_empty() {
                    roots.push(-0.5 * qc1);
                } else {
                    roots.extend(qroots);
                }
            }
        }
    } else if a3.abs() > EPS {
        roots.extend(solve_cubic(a0, a1, a2, a3));
    } else if a2.abs() > EPS || a1.abs() > EPS || a0.abs() > EPS {
        roots.extend(solve_quadratic(a0, a1, a2));
    } else {
        return vec![(
            CubicBez::new((0.0, 0.0), (1. / 3., 0.0), (2. / 3., 0.0), (1., 0.0)),
            1. / 3.,
            1. / 3.,
        )];
    }
    let s01 = s0 * c1 + s1 * c0;
    roots
        .iter()
        .filter_map(|&d0| {
            let (d0, d1) = if d0 > 0.0 {
                let d1 = (d0 * s0 - area * (10. / 3.)) / (0.5 * d0 * s01 - s1);
                if d1 > 0.0 {
                    (d0, d1)
                } else {
                    (s1 / s01, 0.0)
                }
            } else {
                (0.0, s0 / s01)
            };
            if d0 >= 0.0 && d1 >= 0.0 {
                Some((
                    CubicBez::new(
                        (0.0, 0.0),
                        (d0 * c0, d0 * s0),
                        (1.0 - d1 * c1, d1 * s1),
                        (1.0, 0.0),
                    ),
                    d0,
                    d1,
                ))
            } else {
                None
            }
        })
        .collect()
}

/// Candidate cubics matching area and moment of a piece, computed accurately.
fn area_moment_cubics(p: &HyperbezParams, pc: &Piece) -> Vec<CubicBez> {
    use kurbo::common::GAUSS_LEGENDRE_COEFFS_16;
    use kurbo::Affine;
    let d = pc.p3 - pc.p0;
    let ch = d.hypot();
    let ang = d.atan2();
    let to_unit =
        Affine::scale(1.0 / ch) * Affine::rotate(-ang) * Affine::translate(-pc.p0.to_vec2());
    let h = pc.s1 - pc.s0;
    let (mut area, mut mx) = (0.0, 0.0);
    for &(w, x) in GAUSS_LEGENDRE_COEFFS_16 {
        let s = pc.s0 + 0.5 * h * (1.0 + x);
        let z = to_unit * p.integrate(s).to_point();
        // dx in unit frame, per unit s.
        let dx = (p.theta(s) - ang).cos() / ch;
        area += w * z.y * dx;
        mx += w * z.x * z.y * dx;
    }
    area *= 0.5 * h;
    mx *= 0.5 * h;
    let th0 = pc.th0 - ang;
    let th1 = ang - pc.th1;
    let from_unit = to_unit.inverse();
    cubic_fit(th0, th1, area, mx)
        .into_iter()
        .map(|(c, _, _)| from_unit * c)
        .collect()
}

/// Maximum distance from the true curve to the cubic, sampled.
fn piece_err(p: &HyperbezParams, pc: &Piece, c: &CubicBez, n: usize) -> f64 {
    let mut err: f64 = 0.0;
    for i in 1..n {
        let s = pc.s0 + (pc.s1 - pc.s0) * (i as f64 / n as f64);
        let pt = p.integrate(s).to_point();
        err = err.max(c.nearest(pt, 1e-14).distance_sq.sqrt());
    }
    err
}

/// Parameters with the given end tangent ratio and total turn.
///
/// `ratio` is `n1 / n0`; for example 1 is symmetric and -1 an S-curve.
fn curve(q0: f64, q1: f64, turn: f64, ratio: f64) -> HyperbezParams {
    let unit = HyperbezParams::new(q0, q1, 1.0, ratio);
    let scale = turn / unit.total_turn();
    HyperbezParams::new(q0, q1, scale, scale * ratio)
}

fn test_curves() -> Vec<(&'static str, HyperbezParams)> {
    vec![
        ("circle 90°", curve(1.0, 1.0, 1.57, 1.0)),
        ("euler k 1..3", HyperbezParams::euler(1.0, 3.0)),
        ("s-curve euler", HyperbezParams::euler(2.0, -2.0)),
        ("corner q=30 90°", curve(30.0, 30.0, 1.57, 1.0)),
        ("corner q=1000 90°", curve(1000.0, 1000.0, 1.57, 1.0)),
        ("cusp start q0=0.01", curve(0.01, 1.0, 1.0, 1.0)),
        ("cusp start q0=1e-4", curve(1e-4, 1.0, 1.0, 1.0)),
        ("flat start q0=20", curve(20.0, 1.0, 1.0, 1.0)),
        ("mixed s-curve", curve(0.05, 5.0, 0.5, -2.0)),
        ("s-curve euler 1..-3", HyperbezParams::euler(1.0, -3.0)),
        ("s-curve q 4,0.5", curve(4.0, 0.5, 0.0, -1.0)),
    ]
}

/// Study 1: error of a single piece as a function of its length.
fn study_scaling() {
    for (name, p) in test_curves() {
        println!("== {name}  (turn {:.3})", p.total_turn());
        for (loc_name, loc) in [("start", 0.0f64), ("middle", 0.5), ("end", 1.0)] {
            print!("  {loc_name:6}");
            for method in METHODS {
                let mut errs = vec![];
                let mut h: f64 = 0.5;
                while h > 0.004 {
                    let s0 = (loc - 0.5 * h).clamp(0.0, 1.0 - h);
                    let pc = Piece::new(&p, s0, s0 + h);
                    let c = approx(&p, &pc, method);
                    errs.push(piece_err(&p, &pc, &c, 32));
                    h *= 0.5;
                }
                // Report error at h = 0.5, 0.125, 1/32 and the local slopes.
                let slopes: Vec<String> = errs
                    .windows(2)
                    .map(|w| format!("{:.1}", (w[0] / w[1]).log2()))
                    .collect();
                print!(
                    "  {method:?}: {:.1e} {:.1e} {:.1e} [{}]",
                    errs[0],
                    errs[2],
                    errs[4],
                    slopes.join(" ")
                );
            }
            println!();
        }
    }
}

/// A tiny deterministic PRNG.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(6364136223846793005).wrapping_add(1))
    }

    fn next_f64(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next_f64()
    }
}

/// Random curve parameters with realistic shape (total turn at most 4).
fn random_params(rng: &mut Rng, lo: f64, hi: f64) -> HyperbezParams {
    let q0 = rng.range(lo, hi).exp();
    let q1 = rng.range(lo, hi).exp();
    let n0 = rng.range(-3.0, 3.0) * q0.sqrt();
    let n1 = rng.range(-3.0, 3.0) * q1.sqrt();
    let p = HyperbezParams::new(q0, q1, n0, n1);
    let turn = p.total_turn().abs();
    if turn > 4.0 {
        HyperbezParams::new(q0, q1, n0 * 4.0 / turn, n1 * 4.0 / turn)
    } else {
        p
    }
}

/// Estimate the error of a cubic approximating a piece by probing.
///
/// Curve points at the given fractions of arc length are projected onto the
/// cubic with one Newton step from the same parameter value.
fn probe_err(p: &HyperbezParams, pc: &Piece, c: &CubicBez, us: &[f64]) -> f64 {
    use kurbo::ParamCurveDeriv;
    let d = c.deriv();
    let mut err: f64 = 0.0;
    for &u in us {
        let z = p.integrate(pc.s0 + u * (pc.s1 - pc.s0)).to_point();
        let mut t = u;
        let b = c.eval(t);
        let db = d.eval(t).to_vec2();
        t += (z - b).dot(db) / db.hypot2();
        err = err.max((z - c.eval(t)).hypot());
    }
    err
}

/// Study 2: how well probing estimates the true error.
fn study_probe() {
    let mut rng = Rng::new(1);
    for method in METHODS {
        for probes in [&[0.5][..], &[0.276, 0.724][..], &[0.25, 0.5, 0.75][..]] {
            let mut ratios = vec![];
            while ratios.len() < 2000 {
                let p = random_params(&mut rng, -6.0, 4.0);
                let h = rng.range(-6.0, -0.7).exp2();
                let s0 = rng.range(0.0, 1.0 - h);
                let mut s1 = s0 + h;
                // Keep pieces convex.
                let mut s0 = s0;
                if let Some(si) = p.inflection() {
                    if si > s0 && si < s1 {
                        if si - s0 > s1 - si {
                            s1 = si;
                        } else {
                            s0 = si;
                        }
                    }
                }
                let pc = Piece::new(&p, s0, s1);
                let c = approx(&p, &pc, method);
                let err = piece_err(&p, &pc, &c, 64);
                if err < 1e-12 * (s1 - s0) {
                    continue;
                }
                let est = probe_err(&p, &pc, &c, probes);
                ratios.push(est / err);
            }
            ratios.sort_by(f64::total_cmp);
            let q = |f: f64| ratios[((ratios.len() - 1) as f64 * f) as usize];
            println!(
                "{method:?} probes {probes:?}: est/true min {:.3} 1% {:.3} 10% {:.3} median {:.3} max {:.3}",
                q(0.0),
                q(0.01),
                q(0.1),
                q(0.5),
                q(1.0)
            );
        }
    }
}

/// Initial subdivision: cut at the inflection point, and bisect until each
/// piece is far enough from the singularities (roots of Q) and turns by a
/// bounded amount.
fn initial_breaks(p: &HyperbezParams, ratio: f64, max_turn: f64) -> Vec<f64> {
    // Recompute the roots of Q from the public parameters.
    let (q0, qm, q1) = (p.q0(), p.qm(), p.q1());
    let alpha = q0 - 2.0 * qm + q1;
    let beta = 2.0 * (qm - q0);
    let delta = q0 * q1 - qm * qm;
    let mut sings = vec![];
    if delta > 0.0 {
        sings.push((-0.5 * beta / alpha, delta.sqrt() / alpha));
    } else {
        for r in kurbo::common::solve_quadratic(q0, beta, alpha) {
            sings.push((r, 0.0));
        }
    }
    let mut cuts = vec![0.0, 1.0];
    if let Some(s) = p.inflection() {
        cuts.push(s);
    }
    for &(x, _) in &sings {
        if x > 1e-9 && x < 1.0 - 1e-9 {
            cuts.push(x);
        }
    }
    cuts.sort_by(f64::total_cmp);
    let ok = |a: f64, b: f64| {
        let hw = 0.5 * (b - a);
        let c = 0.5 * (a + b);
        hw < 1e-9
            || (sings
                .iter()
                .all(|&(x, y)| (c - x).powi(2) + y * y >= (ratio * hw).powi(2))
                && (p.theta(b) - p.theta(a)).abs() <= max_turn)
    };
    let mut breaks = vec![0.0];
    for w in cuts.windows(2) {
        let mut stack = vec![(w[0], w[1])];
        while let Some((a, b)) = stack.pop() {
            if ok(a, b) {
                breaks.push(b);
            } else {
                let m = 0.5 * (a + b);
                stack.push((m, b));
                stack.push((a, m));
            }
        }
    }
    breaks
}

/// Midpoint G1 cubic from a piece's endpoints, tangents and midpoint.
fn midpoint_cubic(p0: Point, p3: Point, th0: f64, th1: f64, m: Point) -> Option<CubicBez> {
    let r = (m - p0.midpoint(p3)) * (8.0 / 3.0);
    let u = Vec2::from_angle(th0);
    let v = -Vec2::from_angle(th1);
    let det = u.cross(v);
    let a0 = r.cross(v) / det;
    let a1 = u.cross(r) / det;
    if det.abs() < 1e-12 || !(a0 > 0.0 && a1 > 0.0) {
        return None;
    }
    Some(CubicBez::new(p0, p0 + a0 * u, p3 - a1 * v * -1.0, p3))
}

#[derive(Clone, Copy, Debug)]
enum Init {
    /// Graded toward singularities, as for quadrature.
    Graded,
    /// Graded toward singularities with given ratio and turn limit.
    GradedWith(f64, f64),
    /// Cuts at the inflection and interior minimum of Q only.
    Cuts,
}

#[derive(Clone, Copy, Debug)]
enum Split {
    Bisect,
    Uniform,
    Weighted,
}

/// Breaks at the inflection and the interior minimum of Q, plus enough
/// to keep each piece's turning below `max_turn`.
fn cut_breaks(p: &HyperbezParams, max_turn: f64) -> Vec<f64> {
    let mut cuts = vec![0.0, 1.0];
    if let Some(s) = p.inflection() {
        cuts.push(s);
    }
    let alpha = p.q0() - 2.0 * p.qm() + p.q1();
    if alpha > 0.0 {
        let sv = (p.q0() - p.qm()) / alpha;
        if sv > 1e-9 && sv < 1.0 - 1e-9 {
            cuts.push(sv);
        }
    }
    cuts.sort_by(f64::total_cmp);
    let mut breaks = vec![0.0];
    for w in cuts.windows(2) {
        let n = ((p.theta(w[1]) - p.theta(w[0])).abs() / max_turn)
            .ceil()
            .max(1.0) as usize;
        for i in 1..=n {
            breaks.push(if i == n {
                w[1]
            } else {
                w[0] + (w[1] - w[0]) * i as f64 / n as f64
            });
        }
    }
    breaks
}

/// Adaptive midpoint renderer, on the normalized curve.
///
/// Returns the cubics and the number of positions computed.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Fit {
    Midpoint,
    AreaMoment,
    /// Match endpoint curvatures (G2 Hermite, de Boor-Höllig-Sabin).
    G2,
}

/// G2 Hermite cubics: match endpoint positions, tangents and curvatures.
fn g2_cubics(z0: Point, p3: Point, th0: f64, th1: f64, k0: f64, k1: f64) -> Vec<CubicBez> {
    use kurbo::Affine;
    let d = p3 - z0;
    let ch = d.hypot();
    let ang = d.atan2();
    let t0 = Vec2::from_angle(th0 - ang);
    let t1 = Vec2::from_angle(th1 - ang);
    let dd = Vec2::new(1.0, 0.0);
    // Curvatures in the unit chord frame.
    let (k0, k1) = (k0 * ch, k1 * ch);
    let c = t0.cross(t1);
    let d0 = t0.cross(dd);
    let d1 = dd.cross(t1);
    let mut arms = vec![];
    if c.abs() < 1e-12 {
        let a = (2.0 / 3.0 * d0 / k0).sqrt();
        let b = (2.0 / 3.0 * d1 / k1).sqrt();
        if a > 0.0 && b > 0.0 {
            arms.push((a, b));
        }
    } else {
        let roots = kurbo::common::solve_quartic(
            k1 * d0 * d0 - 2.0 / 3.0 * c * c * d1,
            2.0 / 3.0 * c * c * c,
            -3.0 * k1 * k0 * d0,
            0.0,
            2.25 * k1 * k0 * k0,
        );
        for a in roots {
            let b = (d0 - 1.5 * k0 * a * a) / c;
            if a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite() {
                arms.push((a, b));
            }
        }
    }
    let from_unit = Affine::translate(z0.to_vec2()) * Affine::rotate(ang) * Affine::scale(ch);
    arms.into_iter()
        .map(|(a, b)| {
            from_unit
                * CubicBez::new(
                    Point::ZERO,
                    (a * t0).to_point(),
                    (dd - b * t1).to_point(),
                    dd.to_point(),
                )
        })
        .collect()
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Est {
    Probe,
    True,
}

fn render_midpoint(
    p: &HyperbezParams,
    tol: f64,
    init: Init,
    split: Split,
) -> (Vec<CubicBez>, usize) {
    render_adaptive(p, tol, init, split, Fit::Midpoint, Est::Probe)
}

fn render_adaptive(
    p: &HyperbezParams,
    tol: f64,
    init: Init,
    split: Split,
    fit: Fit,
    est_kind: Est,
) -> (Vec<CubicBez>, usize) {
    render_adaptive_probes(p, tol, init, split, fit, est_kind, &[0.276, 0.724])
}

fn render_adaptive_probes(
    p: &HyperbezParams,
    tol: f64,
    init: Init,
    split: Split,
    fit: Fit,
    est_kind: Est,
    probes: &[f64],
) -> (Vec<CubicBez>, usize) {
    use kurbo::ParamCurveDeriv;
    let breaks = match init {
        Init::Graded => initial_breaks(p, 2.0, 1.0),
        Init::GradedWith(r, t) => initial_breaks(p, r, t),
        Init::Cuts => cut_breaks(p, 1.5),
    };
    let mut cubics = vec![];
    let mut n_evals = 0;
    let mut z0 = Point::ZERO;
    for w in breaks.windows(2) {
        let mut stack = vec![(w[0], w[1])];
        while let Some((a, b)) = stack.pop() {
            let h = b - a;
            let at = |u: f64| z0 + p.integrate_range(a, a + u * h);
            let m = at(0.5);
            let p3 = at(1.0);
            n_evals += 2;
            let (th0, th1) = (p.theta(a), p.theta(b));
            let pc = Piece {
                s0: a,
                s1: b,
                p0: z0,
                p3,
                th0,
                th1,
            };
            let fallback = || {
                let (a0, a1) = parabola_arms(&pc);
                pc.cubic(a0, a1)
            };
            let candidates = match fit {
                Fit::Midpoint => vec![midpoint_cubic(z0, p3, th0, th1, m).unwrap_or_else(fallback)],
                Fit::AreaMoment => {
                    let mut cands = area_moment_cubics(p, &pc);
                    if cands.is_empty() {
                        cands.push(fallback());
                    }
                    cands
                }
                Fit::G2 => {
                    let mut cands = g2_cubics(z0, p3, th0, th1, p.curvature(a), p.curvature(b));
                    if cands.is_empty() {
                        cands.push(fallback());
                    }
                    cands
                }
            };
            let probe = |c: &CubicBez, u: f64| {
                let d = c.deriv();
                let z = at(u);
                let mut t = u;
                for _ in 0..2 {
                    let db = d.eval(t).to_vec2();
                    t += (z - c.eval(t)).dot(db) / db.hypot2();
                }
                (z - c.eval(t)).hypot()
            };
            let mut best: Option<(CubicBez, f64, [f64; 2])> = None;
            for c in candidates {
                let errs = match est_kind {
                    Est::Probe => {
                        n_evals += probes.len();
                        // Left and right halves, for split weighting.
                        let mut e = [0.0f64; 2];
                        for &u in probes {
                            let side = if u < 0.5 { 0 } else { 1 };
                            e[side] = e[side].max(probe(&c, u));
                        }
                        e
                    }
                    Est::True => {
                        // True error on each half, for split weighting.
                        let e = piece_err(p, &pc, &c, 32);
                        [e, e]
                    }
                };
                let e = errs[0].max(errs[1]);
                if best.as_ref().map(|b| e < b.1).unwrap_or(true) {
                    best = Some((c, e, errs));
                }
            }
            let (c, est, errs) = best.unwrap();
            if est <= tol || h < 1e-9 {
                cubics.push(c);
                z0 = p3;
                continue;
            }
            // Split, pushing pieces in reverse order so they pop in order.
            let mut pieces = vec![];
            match split {
                Split::Bisect => {
                    let m = a + 0.5 * h;
                    pieces.push((a, m));
                    pieces.push((m, b));
                }
                Split::Uniform => {
                    let n = ((est / tol).powf(0.2) * 1.1).ceil().max(2.0) as usize;
                    for i in 0..n {
                        let s_b = if i == n - 1 {
                            b
                        } else {
                            a + h * (i + 1) as f64 / n as f64
                        };
                        pieces.push((a + h * i as f64 / n as f64, s_b));
                    }
                }
                Split::Weighted => {
                    // Error density (per unit length, to the 1/5 power) on each
                    // half; distribute breaks evenly in its integral.
                    let dl = (errs[0] / tol).powf(0.2);
                    let dr = (errs[1] / tol).powf(0.2);
                    let total = 0.5 * (dl + dr);
                    let n = (total * 1.1).ceil().max(2.0) as usize;
                    let inv = |f: f64| {
                        // Cumulative density is piecewise linear in u.
                        let x = f * total;
                        if x <= 0.5 * dl {
                            x / dl
                        } else {
                            0.5 + (x - 0.5 * dl) / dr
                        }
                    };
                    let mut s_a = a;
                    for i in 1..=n {
                        let s_b = if i == n {
                            b
                        } else {
                            a + h * inv(i as f64 / n as f64)
                        };
                        pieces.push((s_a, s_b));
                        s_a = s_b;
                    }
                }
            }
            stack.extend(pieces.into_iter().rev());
        }
    }
    (cubics, n_evals)
}

/// Fit one piece; returns the cubic, end point and estimated error.
fn fit_piece(
    p: &HyperbezParams,
    z0: Point,
    a: f64,
    b: f64,
    fit: Fit,
    est_kind: Est,
    probes: &[f64],
    n_evals: &mut usize,
) -> (CubicBez, Point, f64) {
    use kurbo::ParamCurveDeriv;
    let h = b - a;
    let at = |u: f64| z0 + p.integrate_range(a, a + u * h);
    let m = at(0.5);
    let p3 = at(1.0);
    *n_evals += 2;
    let (th0, th1) = (p.theta(a), p.theta(b));
    let pc = Piece {
        s0: a,
        s1: b,
        p0: z0,
        p3,
        th0,
        th1,
    };
    let fallback = || {
        let (a0, a1) = parabola_arms(&pc);
        pc.cubic(a0, a1)
    };
    let candidates = match fit {
        Fit::Midpoint => vec![midpoint_cubic(z0, p3, th0, th1, m).unwrap_or_else(fallback)],
        Fit::AreaMoment => {
            let mut cands = area_moment_cubics(p, &pc);
            if cands.is_empty() {
                cands.push(fallback());
            }
            cands
        }
        Fit::G2 => {
            let mut cands = g2_cubics(z0, p3, th0, th1, p.curvature(a), p.curvature(b));
            if cands.is_empty() {
                cands.push(midpoint_cubic(z0, p3, th0, th1, m).unwrap_or_else(fallback));
            }
            cands
        }
    };
    let mut best: Option<(CubicBez, f64)> = None;
    for c in candidates {
        let e = match est_kind {
            Est::Probe => {
                let d = c.deriv();
                let mut e: f64 = 0.0;
                for &u in probes {
                    let z = at(u);
                    *n_evals += 1;
                    let mut t = u;
                    for _ in 0..2 {
                        let db = d.eval(t).to_vec2();
                        t += (z - c.eval(t)).dot(db) / db.hypot2();
                    }
                    e = e.max((z - c.eval(t)).hypot());
                }
                e
            }
            Est::True => piece_err(p, &pc, &c, 32),
        };
        if best.map(|b| e < b.1).unwrap_or(true) {
            best = Some((c, e));
        }
    }
    let (c, e) = best.unwrap();
    (c, p3, e)
}

/// Greedy renderer: make each piece as long as possible within tolerance.
fn render_greedy(
    p: &HyperbezParams,
    tol: f64,
    init: Init,
    fit: Fit,
    est_kind: Est,
    probes: &[f64],
) -> (Vec<CubicBez>, usize) {
    let breaks = match init {
        Init::Graded => initial_breaks(p, 2.0, 1.0),
        Init::GradedWith(r, t) => initial_breaks(p, r, t),
        Init::Cuts => cut_breaks(p, 1.5),
    };
    let mut cubics = vec![];
    let mut n_evals = 0;
    let mut z0 = Point::ZERO;
    for w in breaks.windows(2) {
        let (big_a, big_b) = (w[0], w[1]);
        let mut s = big_a;
        let mut h_guess = big_b - big_a;
        while s < big_b {
            let mut h = h_guess.min(big_b - s);
            let mut accepted: Option<(f64, CubicBez, Point)> = None;
            for _ in 0..40 {
                let b = if s + h >= big_b { big_b } else { s + h };
                let (c, p3, e) = fit_piece(p, z0, s, b, fit, est_kind, probes, &mut n_evals);
                let ratio = (0.9 * tol / e.max(1e-300)).powf(0.2);
                if e <= tol || h < 1e-9 {
                    accepted = Some((b - s, c, p3));
                    if b == big_b || ratio < 1.05 {
                        break;
                    }
                    let h2 = (h * ratio.min(2.0)).min(big_b - s);
                    if h2 <= h {
                        break;
                    }
                    h = h2;
                } else if accepted.is_some() {
                    // Growing overshot; keep the last accepted piece.
                    break;
                } else {
                    h *= ratio.clamp(0.3, 0.9);
                }
            }
            let (h_acc, c, p3) = accepted.expect("no piece accepted");
            cubics.push(c);
            z0 = p3;
            s += h_acc;
            if big_b - s < 1e-12 {
                s = big_b;
            }
            h_guess = h_acc;
        }
    }
    (cubics, n_evals)
}

/// Study 7: greedy piece lengths.
fn study_greedy() {
    use std::time::Instant;
    let curves = render_curves();
    let p4: &[f64] = &[0.1, 0.276, 0.724, 0.9];
    for tol in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
        for (label, fit, est, probes) in [
            ("midpoint probe4", Fit::Midpoint, Est::Probe, p4),
            ("midpoint true", Fit::Midpoint, Est::True, p4),
            ("area-moment true", Fit::AreaMoment, Est::True, p4),
            ("g2 true", Fit::G2, Est::True, p4),
            ("g2 probe1", Fit::G2, Est::Probe, &[0.5][..]),
            ("g2 probe3", Fit::G2, Est::Probe, &[0.25, 0.5, 0.75][..]),
            (
                "g2 probe5",
                Fit::G2,
                Est::Probe,
                &[0.1, 0.3, 0.5, 0.7, 0.9][..],
            ),
        ] {
            let (mut count, mut evals, mut time, mut worst, mut n_over) = (0, 0, 0.0, 0.0f64, 0);
            for (_, p) in &curves {
                let t = Instant::now();
                let (cubics, n) = render_greedy(p, tol, Init::Cuts, fit, est, probes);
                time += t.elapsed().as_secs_f64();
                count += cubics.len();
                evals += n;
                let e = path_err(p, &cubics, 1000) / tol;
                worst = worst.max(e);
                if e > 1.0 {
                    n_over += 1;
                }
            }
            println!(
                "tol {tol:.0e} greedy {label:18} cubics {count:5}  evals {evals:6}  time {:8.1} µs  worst {worst:5.2}  over {n_over}",
                time * 1e6
            );
        }
    }
}

/// Maximum distance from the curve to a set of cubics, by dense sampling.
fn path_err(p: &HyperbezParams, cubics: &[CubicBez], n: usize) -> f64 {
    let mut err: f64 = 0.0;
    for i in 0..=n {
        let s = i as f64 / n as f64;
        let z = p.integrate(s).to_point();
        let d = cubics
            .iter()
            .map(|c| c.nearest(z, 1e-12).distance_sq)
            .fold(f64::INFINITY, f64::min);
        err = err.max(d.sqrt());
    }
    err
}

fn bezpath_cubics(path: &kurbo::BezPath) -> Vec<CubicBez> {
    path.segments()
        .map(|seg| match seg {
            kurbo::PathSeg::Cubic(c) => c,
            kurbo::PathSeg::Quad(q) => q.raise(),
            kurbo::PathSeg::Line(l) => CubicBez::new(l.p0, l.p0, l.p1, l.p1),
        })
        .collect()
}

fn render_curves() -> Vec<(&'static str, HyperbezParams)> {
    let mut curves = test_curves();
    let mut rng = Rng::new(5);
    for _ in 0..30 {
        curves.push(("random", random_params(&mut rng, -6.0, 4.0)));
    }
    curves
}

/// Study 3: full rendering with kurbo's curve fitting, as a baseline.
fn study_fit() {
    use spline::Hyperbezier;
    use std::time::Instant;
    let curves = render_curves();
    for tol in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
        for (label, opt) in [("fit_to_bezpath", false), ("fit_to_bezpath_opt", true)] {
            let (mut count, mut time, mut worst) = (0, 0.0, 0.0f64);
            for (_, p) in &curves {
                let hb =
                    Hyperbezier::from_points_params(*p, Point::ZERO, p.integrate(1.0).to_point());
                let t = Instant::now();
                let path = if opt {
                    kurbo::fit_to_bezpath_opt(&hb, tol)
                } else {
                    kurbo::fit_to_bezpath(&hb, tol)
                };
                time += t.elapsed().as_secs_f64();
                let cubics = bezpath_cubics(&path);
                count += cubics.len();
                worst = worst.max(path_err(p, &cubics, 1000) / tol);
            }
            println!(
                "tol {tol:.0e} {label:24} cubics {count:5}  time {:9.1} µs  worst err/tol {worst:.2}",
                time * 1e6
            );
        }
    }
}

/// Study 5: midpoint vs area-moment fits, with true or probed error.
fn study_methods() {
    use std::time::Instant;
    let curves = render_curves();
    for tol in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
        for (fit, est) in [
            (Fit::Midpoint, Est::True),
            (Fit::Midpoint, Est::Probe),
            (Fit::AreaMoment, Est::True),
            (Fit::AreaMoment, Est::Probe),
        ] {
            let (mut count, mut time, mut worst) = (0, 0.0, 0.0f64);
            for (_, p) in &curves {
                let t = Instant::now();
                let (cubics, _) = render_adaptive(p, tol, Init::Cuts, Split::Bisect, fit, est);
                time += t.elapsed().as_secs_f64();
                count += cubics.len();
                worst = worst.max(path_err(p, &cubics, 1000) / tol);
            }
            println!(
                "tol {tol:.0e} {:24} cubics {count:5}  time {:9.1} µs  worst err/tol {worst:.2}",
                format!("{fit:?}/{est:?}"),
                time * 1e6
            );
        }
    }
}

/// Study 6: robustness of the probed midpoint renderer.
fn study_robust() {
    let curves = render_curves();
    let p2: &[f64] = &[0.276, 0.724];
    let p4: &[f64] = &[0.1, 0.276, 0.724, 0.9];
    let variants: Vec<(&str, Init, &[f64])> = vec![
        ("cuts p2", Init::Cuts, p2),
        ("cuts p4", Init::Cuts, p4),
        ("graded 0.5/1.5 p2", Init::GradedWith(0.5, 1.5), p2),
        ("graded 0.5/1.5 p4", Init::GradedWith(0.5, 1.5), p4),
        ("graded 1/1.5 p2", Init::GradedWith(1.0, 1.5), p2),
        ("graded 1/1.5 p4", Init::GradedWith(1.0, 1.5), p4),
        ("graded 2/1 p2", Init::Graded, p2),
    ];
    for tol in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
        for (label, init, probes) in &variants {
            let (mut count, mut evals, mut worst, mut n_over) = (0, 0, 0.0f64, 0);
            for (_, p) in &curves {
                let (cubics, n) = render_adaptive_probes(
                    p,
                    tol,
                    *init,
                    Split::Bisect,
                    Fit::Midpoint,
                    Est::Probe,
                    probes,
                );
                count += cubics.len();
                evals += n;
                let e = path_err(p, &cubics, 1000) / tol;
                worst = worst.max(e);
                if e > 1.0 {
                    n_over += 1;
                }
            }
            println!(
                "tol {tol:.0e} {label:20} cubics {count:5}  evals {evals:5}  worst err/tol {worst:5.2}  over tol {n_over}/{}",
                curves.len()
            );
        }
    }
}

/// Study 8: the crate's renderer against kurbo's generic fitting.
fn study_crate() {
    use spline::Hyperbezier;
    use std::time::Instant;
    let curves: Vec<Hyperbezier> = render_curves()
        .into_iter()
        .map(|(_, p)| Hyperbezier::from_points_params(p, Point::ZERO, p.integrate(1.0).to_point()))
        .collect();
    for tol in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
        let reps = 50;
        let t = Instant::now();
        let mut out = vec![];
        for _ in 0..reps {
            out = curves.iter().map(|hb| hb.cubics(tol)).collect::<Vec<_>>();
        }
        let time = t.elapsed().as_secs_f64() / reps as f64;
        let count: usize = out.iter().map(|c| c.len()).sum();
        let worst = curves
            .iter()
            .zip(&out)
            .map(|(hb, c)| path_err(hb.params(), c, 1000) / tol)
            .fold(0.0, f64::max);
        let t = Instant::now();
        let kurbo_out: Vec<Vec<CubicBez>> = curves
            .iter()
            .map(|hb| bezpath_cubics(&kurbo::fit_to_bezpath(hb, tol)))
            .collect();
        let ktime = t.elapsed().as_secs_f64();
        let kcount: usize = kurbo_out.iter().map(|c| c.len()).sum();
        let ocount: usize = curves
            .iter()
            .map(|hb| bezpath_cubics(&kurbo::fit_to_bezpath_opt(hb, tol)).len())
            .sum();
        print!("opt {ocount:4}  ");
        println!(
            "tol {tol:.0e}  crate: {count:4} cubics {:8.1} µs worst {worst:.2}   fit_to_bezpath: {kcount:4} cubics {:8.1} µs",
            time * 1e6,
            ktime * 1e6
        );
    }
}

/// Study 9: arc length midpoint vs tangent-matched midpoint.
fn study_tangent() {
    use spline::render::experimental;
    use spline::render::MidMethod;
    use std::time::Instant;
    println!("-- convergence (true error at h = 0.5, 1/8, 1/32; slopes; Newton ok count)");
    for (name, p) in test_curves() {
        println!("== {name}  (turn {:.3})", p.total_turn());
        for (loc_name, loc) in [("start", 0.0f64), ("middle", 0.5), ("end", 1.0)] {
            print!("  {loc_name:6}");
            for method in [
                MidMethod::ArcLength,
                MidMethod::Tangent,
                MidMethod::TangentS,
            ] {
                let mut errs = vec![];
                let mut n_ok = 0;
                let mut h: f64 = 0.5;
                while h > 0.004 {
                    let s0 = (loc - 0.5 * h).clamp(0.0, 1.0 - h);
                    let pc = Piece::new(&p, s0, s0 + h);
                    let (c, _, ok) = experimental::fit_section(&p, s0, s0 + h, method);
                    n_ok += ok as usize;
                    errs.push(piece_err(&p, &pc, &c, 32));
                    h *= 0.5;
                }
                let slopes: Vec<String> = errs
                    .windows(2)
                    .map(|w| format!("{:.1}", (w[0] / w[1]).log2()))
                    .collect();
                print!(
                    "  {:9}: {:.1e} {:.1e} {:.1e} [{}] ok {n_ok}/{}",
                    format!("{method:?}"),
                    errs[0],
                    errs[2],
                    errs[4],
                    slopes.join(" "),
                    errs.len()
                );
            }
            println!();
        }
    }
    println!("-- full render over the test set");
    let curves = render_curves();
    for tol in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
        for method in [
            MidMethod::ArcLength,
            MidMethod::Tangent,
            MidMethod::TangentS,
        ] {
            let reps = 20;
            let t = Instant::now();
            let mut out = vec![];
            for _ in 0..reps {
                out = curves
                    .iter()
                    .map(|(_, p)| experimental::render(p, tol, method))
                    .collect::<Vec<_>>();
            }
            let time = t.elapsed().as_secs_f64() / reps as f64;
            let count: usize = out.iter().map(|o| o.0.len()).sum();
            let fits: usize = out.iter().map(|o| o.1).sum();
            let fails: usize = out.iter().map(|o| o.2).sum();
            let worst = curves
                .iter()
                .zip(&out)
                .map(|((_, p), o)| path_err(p, &o.0, 1000) / tol)
                .fold(0.0, f64::max);
            println!(
                "tol {tol:.0e} {:13} cubics {count:4}  {:7.1} µs  worst {worst:.2}  newton fails {fails}/{fits}",
                format!("{method:?}"),
                time * 1e6
            );
        }
    }
}

/// Study 4: variants of the adaptive midpoint renderer.
fn study_render() {
    use std::time::Instant;
    let curves = render_curves();
    for tol in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
        for init in [Init::Graded, Init::Cuts] {
            for split in [Split::Bisect, Split::Uniform, Split::Weighted] {
                let (mut count, mut evals, mut time, mut worst) = (0, 0, 0.0, 0.0f64);
                for (_, p) in &curves {
                    let t = Instant::now();
                    let (cubics, n) = render_midpoint(p, tol, init, split);
                    time += t.elapsed().as_secs_f64();
                    count += cubics.len();
                    evals += n;
                    worst = worst.max(path_err(p, &cubics, 1000) / tol);
                }
                println!(
                    "tol {tol:.0e} {:24} cubics {count:5}  evals {evals:5}  time {:7.1} µs  worst err/tol {worst:.2}",
                    format!("{init:?}/{split:?}"),
                    time * 1e6
                );
            }
        }
    }
}

fn main() {
    let study = std::env::args().nth(1).unwrap_or_else(|| "scaling".into());
    match study.as_str() {
        "scaling" => study_scaling(),
        "probe" => study_probe(),
        "render" => study_render(),
        "fit" => study_fit(),
        "methods" => study_methods(),
        "robust" => study_robust(),
        "greedy" => study_greedy(),
        "crate" => study_crate(),
        "tangent" => study_tangent(),
        "bench" => {
            let curves: Vec<spline::Hyperbezier> = render_curves()
                .into_iter()
                .map(|(_, p)| {
                    spline::Hyperbezier::from_points_params(
                        p,
                        Point::ZERO,
                        p.integrate(1.0).to_point(),
                    )
                })
                .collect();
            let reps: usize = std::env::var("REPS")
                .ok()
                .and_then(|v| v.parse().ok())
                .unwrap_or(200);
            for tol in [1e-2, 1e-4, 1e-6] {
                // Best of several runs, to reduce timing noise.
                let mut per_curve = f64::INFINITY;
                let mut n = 0;
                for _ in 0..5 {
                    let t = std::time::Instant::now();
                    n = 0;
                    for _ in 0..reps {
                        for hb in &curves {
                            n += hb.cubics(tol).len();
                        }
                    }
                    per_curve =
                        per_curve.min(t.elapsed().as_secs_f64() / (reps * curves.len()) as f64);
                }
                println!(
                    "tol {tol:.0e}: {:.2} µs/curve, {} cubics/curve",
                    per_curve * 1e6,
                    n as f64 / (reps * curves.len()) as f64
                );
            }
        }
        "vsopt" => {
            let curves = render_curves();
            for tol in [1e-2, 1e-4, 1e-6] {
                let (mut a_tot, mut o_tot, mut worst) = (0, 0, 0.0f64);
                for (name, p) in &curves {
                    let hb = spline::Hyperbezier::from_points_params(
                        *p,
                        Point::ZERO,
                        p.integrate(1.0).to_point(),
                    );
                    let cubics = hb.cubics(tol);
                    worst = worst.max(path_err(p, &cubics, 1000) / tol);
                    let a = cubics.len();
                    let o = bezpath_cubics(&kurbo::fit_to_bezpath_opt(&hb, tol)).len();
                    a_tot += a;
                    o_tot += o;
                    if std::env::var("VERBOSE").is_ok() && a > o {
                        println!(
                            "  tol {tol:.0e} {name:22} turn {:6.2} infl {:5}  crate {a} opt {o}",
                            p.total_turn(),
                            p.inflection().is_some()
                        );
                    }
                }
                println!("tol {tol:.0e} crate {a_tot} opt {o_tot} worst {worst:.3}");
            }
        }
        "under" => {
            use kurbo::ParamCurveNearest;
            let mut curves = render_curves();
            curves.push((
                "test case",
                HyperbezParams::new(
                    0.0031811372165363636,
                    0.19679375856257741,
                    0.015365552781853285,
                    0.8850968273846959,
                ),
            ));
            for tol in [1e-4, 1e-5, 3e-6, 1e-6, 3e-7] {
                for (name, p) in &curves {
                    let hb = spline::Hyperbezier::from_points_params(
                        *p,
                        Point::ZERO,
                        p.integrate(1.0).to_point(),
                    );
                    let cubics = hb.cubics(tol);
                    let e = path_err(p, &cubics, 1000) / tol;
                    if e > 1.0 {
                        println!(
                            "tol {tol:.0e} {name} err/tol {e:.2}  {p:?} infl {:?}",
                            p.inflection()
                        );
                        // Locate the bad cubic, and the worst u within it.
                        for c in &cubics {
                            let (mut worst, mut ws) = (0.0f64, 0.0);
                            let mut s_lo = f64::NAN;
                            let mut s_hi = f64::NAN;
                            for i in 0..=4000 {
                                let s = i as f64 / 4000.0;
                                let z = p.integrate(s).to_point();
                                let n = c.nearest(z, 1e-12);
                                // Points that project into the interior belong to this cubic.
                                if n.t > 1e-9 && n.t < 1.0 - 1e-9 {
                                    if s_lo.is_nan() {
                                        s_lo = s;
                                    }
                                    s_hi = s;
                                    let d = n.distance_sq.sqrt();
                                    if d > worst {
                                        worst = d;
                                        ws = s;
                                    }
                                }
                            }
                            if worst > tol {
                                println!(
                                    "   cubic over [{s_lo:.4}, {s_hi:.4}] err/tol {:.2} at u {:.3}",
                                    worst / tol,
                                    (ws - s_lo) / (s_hi - s_lo)
                                );
                            }
                        }
                    }
                }
            }
        }
        "inflections" => {
            let curves = render_curves();
            let n = curves
                .iter()
                .filter(|(_, p)| p.inflection().is_some())
                .count();
            println!("{n}/{} curves have an inflection", curves.len());
            // Per-curve counts at 1e-4, crate vs kurbo, for curves where crate is worse.
            for (name, p) in &curves {
                let hb = spline::Hyperbezier::from_points_params(
                    *p,
                    Point::ZERO,
                    p.integrate(1.0).to_point(),
                );
                let a = hb.cubics(1e-4).len();
                let b = bezpath_cubics(&kurbo::fit_to_bezpath(&hb, 1e-4)).len();
                if a > b + 1 {
                    use spline::render::{experimental, MidMethod};
                    let pc = Piece::new(p, 0.0, 1.0);
                    for m in [MidMethod::ArcLength, MidMethod::Tangent] {
                        let (c, est, ok) = experimental::fit_section(p, 0.0, 1.0, m);
                        print!(
                            "    whole {m:?}: est {est:.1e} true {:.1e} ok {ok};",
                            piece_err(p, &pc, &c, 64)
                        );
                    }
                    let kc = bezpath_cubics(&kurbo::fit_to_bezpath(&hb, 1e-4));
                    if kc.len() == 1 {
                        print!(" kurbo true {:.1e}", piece_err(p, &pc, &kc[0], 64));
                    }
                    println!();
                    println!(
                        "  {name:24} turn {:6.2} infl {:?}  crate {a} kurbo {b}",
                        p.total_turn(),
                        p.inflection().map(|x| (x * 100.0).round() / 100.0)
                    );
                }
            }
        }
        _ => eprintln!("unknown study {study}"),
    }
}
