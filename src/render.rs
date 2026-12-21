//! Rendering hyperbeziers to cubic Béziers.
//!
//! Each cubic matches the hyperbezier's position and tangent direction at both
//! ends of its section of the curve. The two remaining degrees of freedom, the
//! arm lengths, are chosen so that the cubic's `t = 0.5` point lies on the
//! curve, at a point where the curve's tangent is parallel to the cubic's
//! there. Within a section that doesn't span the inflection, the arm lengths
//! are eliminated using the position condition, and the point is found by
//! Newton iteration on the arc length, with a bracketing search as backup.
//! When no such point exists (as with nearly parabolic sections), the arc
//! length midpoint of the section is used instead. Across the inflection the
//! end tangents may be nearly parallel, making that elimination
//! ill-conditioned, so the arm lengths and the point are solved for together.
//! The error scales as the sixth power of the section length, or the fifth
//! power with the fallback.
//!
//! The error of each candidate cubic is estimated by measuring the distance
//! from a set of probe points on the curve to the cubic. Besides probes at
//! fixed arc length fractions, these include probes spaced by turning angle
//! and geometrically spaced probes toward ends near a singularity of the
//! curvature, where the error concentrates.
//!
//! Sections are greedily made as long as the tolerance allows.
//!
//! To make all this cheap, the position of the curve is first represented as
//! a piecewise Chebyshev polynomial over quadrature panels, so that every
//! subsequent position query is just a polynomial evaluation.

use std::sync::OnceLock;

use arrayvec::ArrayVec;
use kurbo::{BezPath, CubicBez, ParamCurve, ParamCurveDeriv, Point, Vec2};

use crate::hyperbezier::{HyperbezParams, Hyperbezier, MAX_EDGES};

/// Degree of the Chebyshev interpolant of the unit tangent on each panel.
const CHEB_N: usize = 16;

/// Maximum turning angle of a section.
///
/// Beyond this, a cubic may loop, and the error probes can't be trusted.
const MAX_SECTION_TURN: f64 = 2.5;

/// Points at which the error of a candidate cubic is probed.
///
/// These bracket the extrema of the leading-order error profile, whose
/// location shifts when higher order terms matter.
const PROBES: [f64; 6] = [0.1, 0.2, 0.3, 0.7, 0.8, 0.9];

/// Values of the blended parameter (see [`solve_blend`]) at which the error
/// is also probed.
///
/// Near a cusp-like end, or the apex of a sharp corner, most of the turning
/// happens in a tiny fraction of the arc length, and so does the error.
const TURN_PROBES: [f64; 6] = [0.05, 0.15, 0.3, 0.7, 0.85, 0.95];

/// Where geometric probing toward a nearby singularity starts, as a fraction
/// of the section; successive probes halve the distance to the end.
const GEOM_PROBE_START: f64 = 0.05;

/// Maximum total number of probes in a section.
const MAX_PROBES: usize = 64;

/// Accept a cubic when its probed error is below this fraction of the
/// tolerance, to allow for probes slightly underestimating the true error.
const SAFETY: f64 = 0.85;

/// Predicted section lengths aim for this fraction of the error target, so
/// that most first tries are accepted.
const AIM: f64 = 0.8;

/// When only growing a section, stop if it's predicted to be within this
/// relative distance of the longest possible.
const GROW_PRECISION: f64 = 0.1;

/// A fit whose error clearly exceeds the target, by this factor, is
/// rejected without probing further.
const EARLY_REJECT: f64 = 2.0;

/// Accuracy of the representation of position, relative to the tolerance.
const DENSE_ACCURACY: f64 = 1e-3;

/// Relative precision of the search for the longest section within tolerance.
const SEARCH_PRECISION: f64 = 0.1;

/// The shortest section (as a fraction of arc length) that will be subdivided.
const MIN_SECTION: f64 = 1e-9;

/// `cos(j k π / n)` for `j, k ≤ n`, for `n = CHEB_N` and `n = CHEB_N / 2`.
type DctMatrices = (
    [[f64; CHEB_N + 1]; CHEB_N + 1],
    [[f64; CHEB_N / 2 + 1]; CHEB_N / 2 + 1],
);

fn dct_matrices() -> &'static DctMatrices {
    static TABLE: OnceLock<DctMatrices> = OnceLock::new();
    TABLE.get_or_init(|| {
        let pi = std::f64::consts::PI;
        (
            core::array::from_fn(|j| {
                core::array::from_fn(|k| ((j * k) as f64 * pi / CHEB_N as f64).cos())
            }),
            core::array::from_fn(|j| {
                core::array::from_fn(|k| ((j * k) as f64 * pi / (CHEB_N / 2) as f64).cos())
            }),
        )
    })
}

fn cos_table() -> &'static [f64; 2 * CHEB_N] {
    static TABLE: OnceLock<[f64; 2 * CHEB_N]> = OnceLock::new();
    TABLE.get_or_init(|| {
        core::array::from_fn(|m| (m as f64 * std::f64::consts::PI / CHEB_N as f64).cos())
    })
}

/// Chebyshev coefficients of the degree `N` interpolant through `f[k]` at
/// `x_k = cos(kπ/N)`, given the matrix `m[j][k] = cos(jkπ/N)`. Entries past
/// `N` are zero.
fn cheb_coeffs<const N1: usize>(f: &[Vec2; N1], m: &[[f64; N1]; N1]) -> [Vec2; CHEB_N + 3] {
    let n = N1 - 1;
    let mut a = [Vec2::ZERO; CHEB_N + 3];
    for (a_j, row) in a.iter_mut().zip(m) {
        let mut sum = 0.5 * (f[0] * row[0] + f[n] * row[n]);
        for k in 1..n {
            sum += f[k] * row[k];
        }
        *a_j = sum * (2.0 / n as f64);
    }
    a[0] *= 0.5;
    a[n] *= 0.5;
    a
}

/// A Chebyshev representation of position on one panel.
struct Panel {
    s0: f64,
    s1: f64,
    /// Position at `s0`.
    z0: Vec2,
    /// Chebyshev coefficients (in `x ∈ [-1, 1]`) of position relative to `z0`.
    c: [Vec2; CHEB_N + 2],
    /// Number of coefficients in use; the rest are negligible.
    n: usize,
}

impl Panel {
    fn new(params: &HyperbezParams, s0: f64, s1: f64, z0: Vec2, eps: f64) -> Self {
        let hw = 0.5 * (s1 - s0);
        let mid = 0.5 * (s0 + s1);
        let cos = cos_table();
        // Unit tangent at Chebyshev points x_k = cos(kπ/N), for N = CHEB_N.
        // Those for N = CHEB_N / 2 are the even ones, so start with those.
        let node = |k: usize| Vec2::from_angle(params.theta(mid + hw * cos[k]));
        let mut f = [Vec2::ZERO; CHEB_N + 1];
        for k in (0..=CHEB_N).step_by(2) {
            f[k] = node(k);
        }
        let (m16, m8) = dct_matrices();
        let mut n = CHEB_N / 2;
        let f8: [Vec2; CHEB_N / 2 + 1] = core::array::from_fn(|k| f[2 * k]);
        let mut a = cheb_coeffs(&f8, m8);
        // Estimate the interpolation error from the trailing coefficients,
        // conservatively, and refine if needed.
        if 4.0 * hw * (a[n - 1].hypot() + a[n].hypot()) > eps {
            for k in (1..CHEB_N).step_by(2) {
                f[k] = node(k);
            }
            n = CHEB_N;
            a = cheb_coeffs(&f, m16);
        }
        // Integrate: C_1 = a_0 - a_2 / 2, C_k = (a_{k-1} - a_{k+1}) / 2k.
        let mut c = [Vec2::ZERO; CHEB_N + 2];
        c[1] = a[0] - 0.5 * a[2];
        for k in 2..n + 2 {
            c[k] = (a[k - 1] - a[k + 1]) * (0.5 / k as f64);
        }
        // Choose the constant so the integral vanishes at x = -1, and scale
        // from x to s.
        let mut c0 = Vec2::ZERO;
        for (k, c_k) in c.iter_mut().enumerate().skip(1) {
            *c_k *= hw;
            if k % 2 == 0 {
                c0 -= *c_k;
            } else {
                c0 += *c_k;
            }
        }
        c[0] = c0;
        // Drop trailing coefficients while their total is below eps, which
        // bounds the error of doing so.
        let mut n = n + 2;
        let mut dropped = 0.0;
        while n > 2 {
            let m = c[n - 1].hypot();
            if dropped + m > eps {
                break;
            }
            dropped += m;
            n -= 1;
        }
        Panel { s0, s1, z0, c, n }
    }

    /// Position at the end of the panel, relative to its start.
    fn delta(&self) -> Vec2 {
        self.c.iter().fold(Vec2::ZERO, |acc, c| acc + *c)
    }

    fn eval(&self, s: f64) -> Vec2 {
        let x = (2.0 * s - self.s0 - self.s1) / (self.s1 - self.s0);
        // Clenshaw recurrence.
        let (mut b1, mut b2) = (Vec2::ZERO, Vec2::ZERO);
        for c_k in self.c[1..self.n].iter().rev() {
            let b0 = *c_k + 2.0 * x * b1 - b2;
            b2 = b1;
            b1 = b0;
        }
        self.z0 + self.c[0] + x * b1 - b2
    }
}

/// A piecewise polynomial representation of the normalized curve's position.
pub(crate) struct DenseCurve {
    panels: Vec<Panel>,
}

impl DenseCurve {
    /// Build the representation, accurate to about `eps` (plus 1e-13).
    pub(crate) fn new(params: &HyperbezParams, eps: f64) -> Self {
        // Coarser than the panels used for quadrature, as Chebyshev
        // interpolation of this degree is still accurate to about 1e-13.
        Self::with_panels(params, 2.5, 1.0, eps)
    }

    pub(crate) fn with_panels(
        params: &HyperbezParams,
        sing_ratio: f64,
        max_turn: f64,
        eps: f64,
    ) -> Self {
        let mut edges = ArrayVec::<f64, MAX_EDGES>::new();
        params.panel_edges_with(0.0, 1.0, sing_ratio, max_turn, &mut edges);
        let mut panels = Vec::with_capacity(edges.len() - 1);
        let mut z = Vec2::ZERO;
        for w in edges.windows(2) {
            let panel = Panel::new(params, w[0], w[1], z, eps);
            z += panel.delta();
            panels.push(panel);
        }
        DenseCurve { panels }
    }

    /// Position on the normalized curve at arc length `s`.
    pub(crate) fn eval(&self, s: f64) -> Vec2 {
        let i = self
            .panels
            .partition_point(|p| p.s1 < s)
            .min(self.panels.len() - 1);
        self.panels[i].eval(s)
    }
}

/// Solve the midpoint G1 cubic, or `None` if it's degenerate.
fn midpoint_cubic(p0: Point, p3: Point, u: Vec2, v: Vec2, m: Point) -> Option<CubicBez> {
    // B(1/2) = (p0 + p3) / 2 + 3/8 (a u - b v), with u and v the unit
    // tangents at the start and end.
    let r = (m - p0.midpoint(p3)) * (8.0 / 3.0);
    let det = u.cross(v);
    if det.abs() < 1e-12 {
        return None;
    }
    let a = r.cross(v) / det;
    let b = -u.cross(r) / det;
    // This also rejects NaN.
    (a > 0.0 && b > 0.0).then(|| CubicBez::new(p0, p0 + a * u, p3 - b * v, p3))
}

/// The parabola rule for arm lengths, exact for circular arcs.
///
/// Used as a fallback when the midpoint solution is degenerate, which happens
/// for nearly straight sections.
fn parabola_cubic(p0: Point, p3: Point, u: Vec2, v: Vec2) -> CubicBez {
    let d = p3 - p0;
    let ch2 = d.hypot2();
    let ch = ch2.sqrt();
    // Cosines of the tangent angles relative to the chord.
    let cos0 = u.dot(d) / ch;
    let cos1 = v.dot(d) / ch;
    let a = ch * 2.0 / (3.0 * (1.0 + cos0).max(1e-3));
    let b = ch * 2.0 / (3.0 * (1.0 + cos1).max(1e-3));
    CubicBez::new(p0, p0 + a * u, p3 - b * v, p3)
}

/// Distance from `z` to the cubic, starting the search at parameter `t`.
fn probe_dist(c: &CubicBez, d: &kurbo::QuadBez, z: Point, mut t: f64) -> f64 {
    for _ in 0..8 {
        let db = d.eval(t).to_vec2();
        let t_new = (t + (z - c.eval(t)).dot(db) / db.hypot2()).clamp(0.0, 1.0);
        // The distance is stationary at the foot point, so this is plenty.
        let done = (t_new - t).abs() < 1e-5;
        t = t_new;
        if done {
            break;
        }
    }
    (z - c.eval(t)).hypot()
}

/// The section fraction at which the blended parameter reaches `phi`.
///
/// The blended parameter is the average of the arc length fraction and the
/// fraction of the section's turning angle.
fn solve_blend(params: &HyperbezParams, s0: f64, s1: f64, phi: f64) -> f64 {
    let h = s1 - s0;
    let th0 = params.theta(s0);
    let infl = params.inflection().filter(|&si| si > s0 && si < s1);
    // Turning accumulated from s0, as a total variation of the angle.
    let tv = |s: f64| match infl {
        Some(si) if s > si => {
            (params.theta(si) - th0).abs() + (params.theta(s) - params.theta(si)).abs()
        }
        _ => (params.theta(s) - th0).abs(),
    };
    let total = tv(s1);
    if total < 1e-9 {
        return phi;
    }
    let f = |s: f64| 0.5 * ((s - s0) / h + tv(s) / total) - phi;
    let (mut lo, mut hi) = (s0, s1);
    let mut s = s0 + phi * h;
    for _ in 0..40 {
        let fv = f(s);
        if fv < 0.0 {
            lo = s;
        } else {
            hi = s;
        }
        let df = 0.5 * (1.0 / h + params.curvature(s).abs() / total);
        let mut next = s - fv / df;
        if !(next > lo && next < hi) {
            next = 0.5 * (lo + hi);
        }
        // Probe placement needn't be precise.
        let done = (next - s).abs() < 1e-3 * h;
        s = next;
        if done {
            break;
        }
    }
    (s - s0) / h
}

/// Initial guess for the cubic parameter nearest the curve at fraction `u` of
/// the section, given that the cubic's `t = 0.5` point is at fraction `um`.
fn t_guess(u: f64, um: f64) -> f64 {
    if u < um {
        0.5 * u / um
    } else {
        0.5 + 0.5 * (u - um) / (1.0 - um)
    }
}

/// How the interior point matched by the cubic's `t = 0.5` point is chosen.
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MidMethod {
    /// The arc length midpoint of the section.
    ArcLength,
    /// The point where the curve's tangent is parallel to the cubic's tangent
    /// at `t = 0.5`, found by Newton iteration from the arc length midpoint
    /// (falling back to it if the iteration fails).
    Tangent,
    /// As `Tangent`, but sections may span the inflection point, solving the
    /// full system for both arm lengths and the matched point at once.
    TangentS,
}

/// Solve for the point at which the curve's tangent is parallel to the
/// tangent at `t = 0.5` of the cubic through it.
///
/// Returns the cubic, or `None` if the Newton iteration fails.
#[allow(clippy::too_many_arguments)]
/// Number of points sampled when searching for a bracket.
const BRACKET_SAMPLES: usize = 16;

/// Solve for the point at which the curve's tangent is parallel to the
/// tangent at `t = 0.5` of the cubic through it.
///
/// Newton iteration from the arc length midpoint is tried first. If it fails,
/// the section is sampled for the sign change of the tangent condition nearest
/// the middle (with positive arm lengths), which is then refined by Newton
/// iteration safeguarded with bisection.
///
/// Returns the cubic and the section fraction its `t = 0.5` point matches, or
/// `None` if no solution is found.
#[allow(clippy::too_many_arguments)]
fn tangent_match_cubic(
    params: &HyperbezParams,
    dense: &DenseCurve,
    p0: Point,
    p3: Point,
    u: Vec2,
    v: Vec2,
    s0: f64,
    s1: f64,
) -> Option<(CubicBez, f64)> {
    let det = u.cross(v);
    if det.abs() < 1e-12 {
        return None;
    }
    let mid = p0.midpoint(p3);
    let dd = 2.0 * (p3 - p0);
    let h = s1 - s0;
    // The tangent condition, its derivative, and whether the arms are positive.
    let g = |s: f64| {
        let z = dense.eval(s).to_point();
        let t = Vec2::from_angle(params.theta(s));
        let r = (z - mid) * (8.0 / 3.0);
        let (a, b) = (r.cross(v) / det, -u.cross(r) / det);
        // The cubic's tangent at t = 0.5 is proportional to w.
        let w = dd - a * u - b * v;
        let dr = t * (8.0 / 3.0);
        let dw = -(dr.cross(v) / det) * u + (u.cross(dr) / det) * v;
        let dg = dw.cross(t) + params.curvature(s) * w.dot(t);
        (w.cross(t), dg, a > 0.0 && b > 0.0)
    };
    let finish =
        |s: f64| midpoint_cubic(p0, p3, u, v, dense.eval(s).to_point()).map(|c| (c, (s - s0) / h));
    // Plain Newton from the middle.
    let mut s = 0.5 * (s0 + s1);
    for _ in 0..8 {
        let (gv, dg, _) = g(s);
        let ds = -gv / dg;
        s += ds;
        if !ds.is_finite() || s <= s0 || s >= s1 {
            break;
        }
        // Position stays exactly on the curve whatever s is, so a small
        // error in s only perturbs the tangent condition.
        if ds.abs() < 1e-9 * h {
            if let Some(c) = finish(s) {
                return Some(c);
            }
            break;
        }
    }
    // Find the bracket nearest the middle.
    let n = BRACKET_SAMPLES;
    let samples: [(f64, (f64, f64, bool)); BRACKET_SAMPLES + 1] = core::array::from_fn(|i| {
        let s = s0 + h * (i as f64 / n as f64).clamp(1e-6, 1.0 - 1e-6);
        (s, g(s))
    });
    let mut best: Option<(f64, f64, f64, f64)> = None;
    for w in samples.windows(2) {
        let ((sa, (ga, _, oka)), (sb, (gb, _, okb))) = (w[0], w[1]);
        if oka && okb && ga.signum() != gb.signum() {
            let dist = (0.5 * (sa + sb) - 0.5 * (s0 + s1)).abs();
            if best
                .map(|b| dist < (0.5 * (b.0 + b.1) - 0.5 * (s0 + s1)).abs())
                .unwrap_or(true)
            {
                best = Some((sa, sb, ga, gb));
            }
        }
    }
    let (mut lo, mut hi, glo, _) = best?;
    // Safeguarded Newton within [lo, hi].
    let lo_sign = glo.signum();
    let mut s = 0.5 * (lo + hi);
    for _ in 0..30 {
        let (gv, dg, _) = g(s);
        if gv.signum() == lo_sign {
            lo = s;
        } else {
            hi = s;
        }
        let mut next = s - gv / dg;
        if !(next > lo && next < hi) {
            next = 0.5 * (lo + hi);
        }
        let done = (next - s).abs() < 1e-9 * h;
        s = next;
        if done {
            break;
        }
    }
    finish(s)
}

/// Solve the full midpoint G1 system for arm lengths `a`, `b` and the matched
/// arc length `s` together:
///
/// - position: `(p0 + p3) / 2 + 3/8 (a u - b v) = C(s)`
/// - tangent: `(2 (p3 - p0) - a u - b v) × T(s) = 0`
///
/// Unlike eliminating the arms from the position equations alone, this stays
/// well-posed when the end tangents are parallel, as across an inflection.
#[allow(clippy::too_many_arguments)]
fn solve_full(
    params: &HyperbezParams,
    dense: &DenseCurve,
    p0: Point,
    p3: Point,
    u: Vec2,
    v: Vec2,
    s0: f64,
    s1: f64,
) -> Option<(CubicBez, f64)> {
    let h = s1 - s0;
    let mid = p0.midpoint(p3);
    let dd = 2.0 * (p3 - p0);
    let chord = (p3 - p0).hypot();
    let (mut a, mut b, mut s) = (chord / 3.0, chord / 3.0, 0.5 * (s0 + s1));
    for _ in 0..20 {
        let z = dense.eval(s).to_point();
        let t = Vec2::from_angle(params.theta(s));
        let w = dd - a * u - b * v;
        let f12 = mid + 0.375 * (a * u - b * v) - z;
        let f3 = w.cross(t);
        // Jacobian columns, (x, y, tangent condition).
        let ja = (0.375 * u, -u.cross(t));
        let jb = (-0.375 * v, -v.cross(t));
        let js = (-t, params.curvature(s) * w.dot(t));
        let det3 = |c0: (Vec2, f64), c1: (Vec2, f64), c2: (Vec2, f64)| {
            c0.0.x * (c1.0.y * c2.1 - c1.1 * c2.0.y) - c1.0.x * (c0.0.y * c2.1 - c0.1 * c2.0.y)
                + c2.0.x * (c0.0.y * c1.1 - c0.1 * c1.0.y)
        };
        let det = det3(ja, jb, js);
        if det.abs() <= 1e-300 || det.is_nan() {
            return None;
        }
        let rhs = (-f12, -f3);
        let da = det3(rhs, jb, js) / det;
        let db = det3(ja, rhs, js) / det;
        let ds = det3(ja, jb, rhs) / det;
        a += da;
        b += db;
        s += ds;
        if !(s > s0 && s < s1) || !a.is_finite() || !b.is_finite() {
            return None;
        }
        if ds.abs() < 1e-9 * h && da.abs().max(db.abs()) < 1e-9 * chord {
            if !(a > 0.0 && b > 0.0) {
                return None;
            }
            return Some((CubicBez::new(p0, p0 + a * u, p3 - b * v, p3), (s - s0) / h));
        }
    }
    None
}

/// Fit a cubic to the section `[s0, s1]`, returning it, its estimated error,
/// and whether the preferred midpoint method succeeded.
fn fit_section_with(
    params: &HyperbezParams,
    dense: &DenseCurve,
    z0: Point,
    s0: f64,
    s1: f64,
    method: MidMethod,
    reject_above: f64,
) -> (CubicBez, f64, bool) {
    let h = s1 - s0;
    let at = |u: f64| dense.eval(s0 + u * h).to_point();
    let p3 = at(1.0);
    let u = Vec2::from_angle(params.theta(s0));
    let v = Vec2::from_angle(params.theta(s1));
    let spans_inflection = params.inflection().is_some_and(|si| si > s0 && si < s1);
    let tangent = match method {
        MidMethod::ArcLength => None,
        MidMethod::TangentS if spans_inflection => solve_full(params, dense, z0, p3, u, v, s0, s1),
        MidMethod::Tangent | MidMethod::TangentS => {
            tangent_match_cubic(params, dense, z0, p3, u, v, s0, s1)
        }
    };
    let ok = tangent.is_some() || method == MidMethod::ArcLength;
    if spans_inflection && tangent.is_none() {
        // No fallback across an inflection; the caller will shrink the section.
        return (CubicBez::new(z0, z0, p3, p3), f64::INFINITY, false);
    }
    let arc =
        || midpoint_cubic(z0, p3, u, v, at(0.5)).unwrap_or_else(|| parabola_cubic(z0, p3, u, v));
    let (c, um) = tangent.unwrap_or_else(|| (arc(), 0.5));
    let d = c.deriv();
    // Errors at the probes, plus the points where the error is known to
    // vanish: the ends and the matched interior point.
    let mut pts = ArrayVec::<(f64, f64), { MAX_PROBES + 3 }>::new();
    pts.extend([(0.0, 0.0), (um, 0.0), (1.0, 0.0)]);
    let probe = |t: f64, pts: &mut ArrayVec<(f64, f64), { MAX_PROBES + 3 }>| {
        let e = probe_dist(&c, &d, at(t), t_guess(t, um));
        pts.push((t, e));
        e
    };
    // Cheap probes first, so that a clearly failing fit is rejected early.
    let mut emax: f64 = 0.0;
    for &t in &PROBES {
        emax = emax.max(probe(t, &mut pts));
    }
    if emax > reject_above {
        return (c, emax, ok);
    }
    for &phi in &TURN_PROBES {
        emax = emax.max(probe(solve_blend(params, s0, s1, phi), &mut pts));
    }
    // Near a singularity of Q the error can be concentrated at a scale set by
    // the singularity's distance, so probe geometrically toward that end.
    for (x, y) in params.singularities() {
        for (end, dir) in [(s0, 1.0), (s1, -1.0)] {
            let dist = (x - end).hypot(y) / h;
            let mut t = GEOM_PROBE_START;
            while t > dist && !pts.is_full() {
                emax = emax.max(probe(if dir > 0.0 { t } else { 1.0 - t }, &mut pts));
                t *= 0.5;
            }
        }
    }
    if emax > reject_above {
        return (c, emax, ok);
    }
    pts.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let i = pts
        .iter()
        .enumerate()
        .max_by(|a, b| a.1 .1.total_cmp(&b.1 .1))
        .unwrap()
        .0;
    if i == 0 || i == pts.len() - 1 {
        return (c, emax, ok);
    }
    // One more probe at the vertex of the parabola through the peak.
    let ((x0, y0), (x1, y1), (x2, y2)) = (pts[i - 1], pts[i], pts[i + 1]);
    let den = (x0 - x1) * (y1 - y2) - (x1 - x2) * (y0 - y1);
    let num = (x0 - x1) * (x0 + x1) * (y1 - y2) - (x1 - x2) * (x1 + x2) * (y0 - y1);
    let xv = 0.5 * num / den;
    if xv > x0 && xv < x2 && (xv - x1).abs() >= 1e-3 * (x2 - x0) {
        emax = emax.max(probe_dist(&c, &d, at(xv), t_guess(xv, um)));
    }
    let err = emax;
    (c, err, ok)
}

fn fit_section(
    params: &HyperbezParams,
    dense: &DenseCurve,
    z0: Point,
    s0: f64,
    s1: f64,
    method: MidMethod,
) -> (CubicBez, f64) {
    let (c, err, _) = fit_section_with(params, dense, z0, s0, s1, method, f64::INFINITY);
    (c, err)
}

/// Experimental hooks for evaluating rendering strategies. Not stable API.
#[doc(hidden)]
pub mod experimental {
    use super::*;

    /// Fit a single section of the normalized curve; returns the cubic, its
    /// probed error, and whether the preferred midpoint method succeeded.
    pub fn fit_section(
        params: &HyperbezParams,
        s0: f64,
        s1: f64,
        method: MidMethod,
    ) -> (CubicBez, f64, bool) {
        let dense = DenseCurve::new(params, 0.0);
        let z0 = dense.eval(s0).to_point();
        fit_section_with(params, &dense, z0, s0, s1, method, f64::INFINITY)
    }

    /// Render the normalized curve; returns cubics and the number of
    /// sections where the preferred midpoint method failed.
    pub fn render(
        params: &HyperbezParams,
        tol: f64,
        method: MidMethod,
    ) -> (Vec<CubicBez>, usize, usize) {
        let mut cubics = vec![];
        let (mut fits, mut fails) = (0, 0);
        render_normalized(
            params,
            tol,
            method,
            DENSE_ACCURACY,
            |_, _, c| cubics.push(c),
            &mut |ok| {
                fits += 1;
                if !ok {
                    fails += 1;
                }
            },
        );
        (cubics, fits, fails)
    }
}

/// Section boundaries: the ends, and optionally the inflection point.
fn section_breaks(params: &HyperbezParams, cut_inflection: bool) -> ArrayVec<f64, 3> {
    let mut breaks = ArrayVec::new();
    breaks.push(0.0);
    if cut_inflection {
        breaks.extend(params.inflection());
    }
    breaks.push(1.0);
    breaks
}

/// Total turning (variation of the tangent angle) over `[s0, s1]`.
fn turning(params: &HyperbezParams, s0: f64, s1: f64) -> f64 {
    match params.inflection().filter(|&si| si > s0 && si < s1) {
        Some(si) => {
            (params.theta(si) - params.theta(s0)).abs()
                + (params.theta(s1) - params.theta(si)).abs()
        }
        None => (params.theta(s1) - params.theta(s0)).abs(),
    }
}

/// Render the normalized curve to cubics, calling `f` for each.
///
/// `tol` is relative to the arc length, which is 1.
fn render_normalized(
    params: &HyperbezParams,
    tol: f64,
    method: MidMethod,
    dense_accuracy: f64,
    mut f: impl FnMut(f64, f64, CubicBez),
    stats: &mut dyn FnMut(bool),
) {
    let dense = DenseCurve::new(params, dense_accuracy * tol);
    let target = SAFETY * tol;
    let aim_ln = AIM.ln();
    let mut z0 = Point::ZERO;
    for w in section_breaks(params, method != MidMethod::TangentS).windows(2) {
        let (big_a, big_b) = (w[0], w[1]);
        let mut s = big_a;
        let mut h_guess = big_b - big_a;
        while s < big_b {
            let mut h = h_guess.min(big_b - s);
            // The longest accepted section (with its cubic and log error) and
            // the shortest rejected one.
            let mut accepted: Option<(f64, CubicBez, f64)> = None;
            let mut rejected: Option<(f64, f64)> = None;
            // The previous shortest rejected section, for estimating the
            // local error exponent.
            let mut rejected_prev: Option<(f64, f64)> = None;
            // Search for the longest section that meets the tolerance, using
            // the h⁶ error scaling to make steps.
            for _ in 0..40 {
                let s1 = if s + h >= big_b { big_b } else { s + h };
                let h_try = s1 - s;
                let turn = turning(params, s, s1);
                if turn > MAX_SECTION_TURN && h_try > MIN_SECTION {
                    if rejected.is_none_or(|r| h_try < r.0) {
                        rejected = Some((h_try, f64::INFINITY));
                    }
                    h = h_try * (0.95 * MAX_SECTION_TURN / turn).max(0.3);
                    if let Some((ha, _, _)) = accepted {
                        h = h.max(0.5 * (ha + h_try));
                    }
                    continue;
                }
                let (c, err, ok) =
                    fit_section_with(params, &dense, z0, s, s1, method, EARLY_REJECT * target);
                stats(ok);
                let lerr = err.max(1e-300).ln();
                if err.is_infinite() {
                    // The fit across the inflection failed; end the section
                    // there instead, rather than creeping up on it.
                    if let Some(si) = params.inflection().filter(|&si| si > s && si < s1) {
                        if rejected.is_none_or(|r| h_try < r.0) {
                            rejected_prev = rejected;
                            rejected = Some((h_try, lerr));
                        }
                        h = si - s;
                        continue;
                    }
                }
                if err <= target || h_try < MIN_SECTION {
                    if accepted.is_none_or(|a| h_try > a.0) {
                        accepted = Some((h_try, c, lerr));
                    }
                    if s1 == big_b || h_try < MIN_SECTION {
                        break;
                    }
                } else if rejected.is_none_or(|r| h_try < r.0) {
                    rejected_prev = rejected;
                    rejected = Some((h_try, lerr));
                }
                let lt = target.ln();
                let lt_aim = lt + aim_ln;
                h = match (accepted, rejected) {
                    (Some((ha, _, ea)), Some((hr, er))) => {
                        if hr / ha < 1.0 + SEARCH_PRECISION {
                            break;
                        }
                        // Interpolate log error against log length, staying
                        // well inside the bracket.
                        let (la, lr) = (ha.ln(), hr.ln());
                        let x = if er > ea {
                            (lt_aim - ea) / (er - ea)
                        } else {
                            0.5
                        };
                        (la + x.clamp(0.2, 0.8) * (lr - la)).exp()
                    }
                    (Some((ha, _, ea)), None) => {
                        let grow = ((lt - ea) / 6.0).exp();
                        if grow < 1.0 + GROW_PRECISION {
                            // Predicted to be within precision of the longest.
                            break;
                        }
                        ha * ((lt_aim - ea) / 6.0)
                            .exp()
                            .clamp(1.0 + SEARCH_PRECISION, 2.0)
                    }
                    (None, Some((hr, er))) => {
                        // Long sections often have error growing slower than
                        // h⁶, so estimate the exponent when possible.
                        let p = match rejected_prev {
                            Some((h2, e2)) if e2.is_finite() && er.is_finite() && h2 > hr => {
                                ((e2 - er) / (h2 / hr).ln()).clamp(2.0, 8.0)
                            }
                            _ => 6.0,
                        };
                        hr * ((lt_aim - er) / p).exp().clamp(0.05, 0.9)
                    }
                    (None, None) => unreachable!(),
                }
                .min(big_b - s);
            }
            let next_guess =
                accepted.map(|a| a.0 * ((target.ln() + aim_ln - a.2) / 6.0).exp().clamp(0.7, 2.0));
            let (h_acc, c) = accepted.map(|a| (a.0, a.1)).unwrap_or_else(|| {
                // Not expected, but guarantee progress.
                let s1 = (s + h).min(big_b);
                (s1 - s, fit_section(params, &dense, z0, s, s1, method).0)
            });
            f(s, s + h_acc, c);
            z0 = c.p3;
            s += h_acc;
            if big_b - s < 1e-12 {
                s = big_b;
            }
            h_guess = next_guess.unwrap_or(h_acc);
        }
    }
}

impl Hyperbezier {
    /// Approximate the curve with cubic Béziers, to the given accuracy.
    ///
    /// The cubics join with G1 continuity (matching tangent directions), start
    /// and end exactly at the curve's endpoints, and deviate from the curve by
    /// no more than (approximately) `accuracy`.
    pub fn cubics(&self, accuracy: f64) -> Vec<CubicBez> {
        let mut result = vec![];
        self.render_cubics(accuracy, |c| result.push(c));
        result
    }

    /// Render the curve to a Bézier path.
    pub fn render(&self, accuracy: f64) -> BezPath {
        let mut path = BezPath::new();
        path.move_to(self.start());
        self.render_extend(accuracy, &mut path);
        path
    }

    /// Render the curve, appending to the given path.
    ///
    /// This does not include the initial `move_to`; the path's current point
    /// is assumed to be the start of the curve.
    pub fn render_extend(&self, accuracy: f64, path: &mut BezPath) {
        self.render_cubics(accuracy, |c| path.curve_to(c.p1, c.p2, c.p3));
    }

    fn render_cubics(&self, accuracy: f64, mut f: impl FnMut(CubicBez)) {
        let len = self.arc_length();
        let (p0, p1) = (self.start(), self.end());
        let nondegenerate = len > 0.0 && len.is_finite();
        if !nondegenerate {
            f(CubicBez::new(p0, p0, p1, p1));
            return;
        }
        let a = self.world_xform();
        let mut cubics = ArrayVec::<CubicBez, 1>::new();
        let mut first = true;
        // Hold back one cubic so the last can be snapped to the end point.
        render_normalized(
            self.params(),
            accuracy / len,
            MidMethod::TangentS,
            DENSE_ACCURACY,
            |_, _, c| {
                let mut c = a * c;
                if first {
                    c.p0 = p0;
                    first = false;
                }
                if let Some(prev) = cubics.pop() {
                    f(prev);
                }
                cubics.push(c);
            },
            &mut |_| {},
        );
        if let Some(mut last) = cubics.pop() {
            last.p3 = p1;
            f(last);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hyperbezier::tests::random_params_in;
    use crate::hyperbezier::tests::Rng;
    use kurbo::ParamCurveNearest;

    /// Maximum distance from densely sampled points on the curve to the cubics.
    fn max_err(hb: &Hyperbezier, cubics: &[CubicBez], n: usize) -> f64 {
        let mut err: f64 = 0.0;
        for i in 0..=n {
            let z = hb.eval(i as f64 / n as f64);
            let d = cubics
                .iter()
                .map(|c| c.nearest(z, 1e-12).distance_sq)
                .fold(f64::INFINITY, f64::min);
            err = err.max(d.sqrt());
        }
        err
    }

    #[test]
    #[ignore]
    fn dense_panel_sweep() {
        for (ratio, turn) in [
            (4.0, 0.5),
            (3.0, 0.75),
            (2.5, 1.0),
            (2.0, 1.0),
            (2.0, 1.5),
            (1.5, 1.5),
            (1.5, 2.0),
        ] {
            let mut rng = Rng::new(10);
            let (mut worst, mut panels) = (0.0f64, 0);
            for _ in 0..300 {
                let p = random_params_in(&mut rng, -10.0, 5.0);
                let dense = DenseCurve::with_panels(&p, ratio, turn, 0.0);
                panels += dense.panels.len();
                for i in 0..=200 {
                    let s = i as f64 / 200.0;
                    worst = worst.max((dense.eval(s) - p.integrate(s)).hypot());
                }
            }
            println!(
                "ratio {ratio} turn {turn}: mean panels {:.1} worst err {worst:.1e}",
                panels as f64 / 300.0
            );
        }
    }

    #[test]
    fn dense_accuracy_eps() {
        let mut rng = Rng::new(13);
        for eps in [1e-5, 1e-8] {
            let mut worst: f64 = 0.0;
            for _ in 0..100 {
                let p = random_params_in(&mut rng, -10.0, 5.0);
                let dense = DenseCurve::new(&p, eps);
                for i in 0..=100 {
                    let s = i as f64 / 100.0;
                    worst = worst.max((dense.eval(s) - p.integrate(s)).hypot());
                }
            }
            assert!(worst < eps, "eps {eps:e}: err {worst:e}");
        }
    }

    #[test]
    fn dense_matches_integrate() {
        let mut rng = Rng::new(10);
        for _ in 0..100 {
            let p = random_params_in(&mut rng, -10.0, 5.0);
            let dense = DenseCurve::new(&p, 0.0);
            for s in [0.0, 0.01, 0.37, 0.5, 0.99, 1.0] {
                let err = (dense.eval(s) - p.integrate(s)).hypot();
                assert!(err < 1e-12, "{p:?} s={s} err {err:e}");
            }
        }
    }

    #[test]
    fn render_within_accuracy() {
        let mut rng = Rng::new(11);
        let mut worst: f64 = 0.0;
        for _ in 0..60 {
            let p = random_params_in(&mut rng, -6.0, 4.0);
            let hb =
                Hyperbezier::from_points_params(p, Point::new(10., 20.), Point::new(310., 120.));
            for accuracy in [1.0, 0.1, 0.01, 1e-3] {
                let cubics = hb.cubics(accuracy);
                let err = max_err(&hb, &cubics, 500);
                worst = worst.max(err / accuracy);
                assert!(
                    err <= 1.05 * accuracy,
                    "{p:?} accuracy {accuracy}: err {err}"
                );
            }
        }
        println!("worst err/accuracy {worst:.3}");
    }

    #[test]
    fn render_continuity() {
        let mut rng = Rng::new(12);
        for _ in 0..30 {
            let p = random_params_in(&mut rng, -6.0, 4.0);
            let hb = Hyperbezier::from_points_params(p, Point::new(-5., 3.), Point::new(7., 9.));
            let cubics = hb.cubics(1e-3);
            assert_eq!(cubics[0].p0, hb.start());
            assert_eq!(cubics.last().unwrap().p3, hb.end());
            for w in cubics.windows(2) {
                assert_eq!(w[0].p3, w[1].p0);
                let t0 = w[0].p3 - w[0].p2;
                let t1 = w[1].p1 - w[1].p0;
                let angle = t0.cross(t1).atan2(t0.dot(t1));
                assert!(angle.abs() < 1e-9, "tangent mismatch {angle}");
            }
        }
    }

    #[test]
    fn circle_is_one_cubic() {
        let p = HyperbezParams::euler(1.0, 1.0);
        let hb = Hyperbezier::from_points_params(p, Point::ZERO, p.integrate(1.0).to_point());
        // A one radian arc of radius 1 is within 2e-5 of a single cubic.
        assert_eq!(hb.cubics(1e-4).len(), 1);
    }

    #[test]
    fn degenerate() {
        let p = HyperbezParams::euler(0.0, 0.0);
        let hb = Hyperbezier::from_points_params(p, Point::new(1., 1.), Point::new(1., 1.));
        let path = hb.render(0.1);
        assert_eq!(path.elements().len(), 2);
    }
}

#[cfg(test)]
mod stress_tests {
    use super::*;
    use crate::hyperbezier::tests::{random_params_in, Rng};
    use kurbo::ParamCurveNearest;

    #[test]
    #[ignore]
    fn stress() {
        let mut rng = Rng::new(99);
        let (mut worst, mut n_over, mut total) = (0.0f64, 0, 0);
        let mut cubics_total = 0;
        let mut per_tol = [0usize; 3];
        for _ in 0..400 {
            let p = random_params_in(&mut rng, -10.0, 5.0);
            let hb = Hyperbezier::from_points_params(p, Point::ZERO, p.integrate(1.0).to_point());
            for (ti, tol) in [1e-2, 1e-4, 1e-6].into_iter().enumerate() {
                let cubics = hb.cubics(tol);
                cubics_total += cubics.len();
                per_tol[ti] += cubics.len();
                let mut err: f64 = 0.0;
                for i in 0..=2000 {
                    let z = hb.eval(i as f64 / 2000.0);
                    let d = cubics
                        .iter()
                        .map(|c| c.nearest(z, 1e-13).distance_sq)
                        .fold(f64::INFINITY, f64::min);
                    err = err.max(d.sqrt());
                }
                // Also from the cubics to the curve, to catch bulges or loops.
                let samples: Vec<Point> = (0..=4000).map(|i| hb.eval(i as f64 / 4000.0)).collect();
                for c in &cubics {
                    for j in 0..=50 {
                        let z = c.eval(j as f64 / 50.0);
                        let d = samples
                            .iter()
                            .map(|q| (*q - z).hypot2())
                            .fold(f64::INFINITY, f64::min);
                        // Sampling the curve adds error up to half the spacing.
                        err = err.max(d.sqrt() - 0.5 * hb.arc_length() / 4000.0);
                    }
                }
                let r = err / tol;
                total += 1;
                if r > 1.0 {
                    n_over += 1;
                    println!(
                        "over: {p:?} tol {tol:e} ratio {r:.3} cubics {}",
                        cubics.len()
                    );
                }
                worst = worst.max(r);
            }
        }
        println!(
            "worst {worst:.3} over {n_over}/{total} cubics {cubics_total} per tol {per_tol:?}"
        );
    }
}
