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
//! a piecewise Chebyshev polynomial, so that every subsequent position query
//! is just a polynomial evaluation.

use std::sync::OnceLock;

use arrayvec::ArrayVec;
use kurbo::{BezPath, CubicBez, ParamCurve, ParamCurveDeriv, Point, QuadBez, Vec2};

use crate::hyperbezier::{HyperbezParams, Hyperbezier, MAX_EDGES};

/// Maximum degree of the Chebyshev interpolant of the unit tangent on each
/// panel. Panels use either this or half of it.
const CHEB_N: usize = 16;

/// Accuracy of the representation of position, relative to the tolerance.
const DENSE_ACCURACY: f64 = 1e-3;

/// Panel subdivision parameters for the representation of position (see
/// [`HyperbezParams::panel_edges_with`]). These are coarser than those used
/// for quadrature, but Chebyshev interpolation of degree [`CHEB_N`] on them is
/// still accurate to about 1e-13.
const DENSE_SING_RATIO: f64 = 2.5;
const DENSE_MAX_TURN: f64 = 1.0;

/// Maximum turning angle of a section.
///
/// Beyond this, a cubic may loop, and the error probes can't be trusted.
const MAX_SECTION_TURN: f64 = 2.5;

/// Section fractions at which the error of a candidate cubic is probed.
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

/// A fit whose error clearly exceeds the target, by this factor, is
/// rejected without probing further.
const EARLY_REJECT: f64 = 2.0;

/// Predicted section lengths aim for this fraction of the error target, so
/// that most first tries are accepted.
const AIM: f64 = 0.8;

/// Relative precision of the search for the longest section within tolerance.
const SEARCH_PRECISION: f64 = 0.1;

/// The shortest section (as a fraction of arc length) that will be subdivided.
const MIN_SECTION: f64 = 1e-9;

/// Number of points sampled when searching for a bracket of the tangent
/// condition.
const BRACKET_SAMPLES: usize = 16;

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
        let (m16, m8) = dct_matrices();
        // Unit tangent at Chebyshev points x_k = cos(kπ/N), for N = CHEB_N.
        // Those for N = CHEB_N / 2 are the even ones, so start with those.
        let node = |k: usize| Vec2::from_angle(params.theta(mid + hw * m16[1][k]));
        let mut f = [Vec2::ZERO; CHEB_N + 1];
        for k in (0..=CHEB_N).step_by(2) {
            f[k] = node(k);
        }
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
struct DenseCurve {
    panels: Vec<Panel>,
}

impl DenseCurve {
    /// Build the representation, accurate to about `eps` (plus 1e-13).
    fn new(params: &HyperbezParams, eps: f64) -> Self {
        let mut edges = ArrayVec::<f64, MAX_EDGES>::new();
        params.panel_edges_with(0.0, 1.0, DENSE_SING_RATIO, DENSE_MAX_TURN, &mut edges);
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
    fn eval(&self, s: f64) -> Vec2 {
        let i = self
            .panels
            .partition_point(|p| p.s1 < s)
            .min(self.panels.len() - 1);
        self.panels[i].eval(s)
    }

    fn point(&self, s: f64) -> Point {
        self.eval(s).to_point()
    }
}

/// Find the root of an increasing or decreasing function, given a bracket
/// `[lo, hi]` and a starting point, by Newton iteration safeguarded with
/// bisection.
///
/// `f` returns the value and derivative, and `lo_sign` is the sign of the
/// value at `lo`. Iteration stops when the step is below `tol`.
fn solve_bracketed(
    f: impl Fn(f64) -> (f64, f64),
    mut lo: f64,
    mut hi: f64,
    lo_sign: f64,
    x0: f64,
    tol: f64,
) -> f64 {
    let mut x = x0;
    for _ in 0..40 {
        let (fx, dfx) = f(x);
        if fx.signum() == lo_sign {
            lo = x;
        } else {
            hi = x;
        }
        let mut next = x - fx / dfx;
        if !(next > lo && next < hi) {
            next = 0.5 * (lo + hi);
        }
        let done = (next - x).abs() < tol;
        x = next;
        if done {
            break;
        }
    }
    x
}

/// The inflection point, if it lies strictly inside `(s0, s1)`.
fn inflection_in(params: &HyperbezParams, s0: f64, s1: f64) -> Option<f64> {
    params.inflection().filter(|&si| si > s0 && si < s1)
}

/// Total turning (variation of the tangent angle) over `[s0, s1]`.
fn turning(params: &HyperbezParams, s0: f64, s1: f64) -> f64 {
    match inflection_in(params, s0, s1) {
        Some(si) => {
            (params.theta(si) - params.theta(s0)).abs()
                + (params.theta(s1) - params.theta(si)).abs()
        }
        None => (params.theta(s1) - params.theta(s0)).abs(),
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
    let ch = d.hypot();
    // Cosines of the tangent angles relative to the chord.
    let cos0 = u.dot(d) / ch;
    let cos1 = v.dot(d) / ch;
    let a = ch * 2.0 / (3.0 * (1.0 + cos0).max(1e-3));
    let b = ch * 2.0 / (3.0 * (1.0 + cos1).max(1e-3));
    CubicBez::new(p0, p0 + a * u, p3 - b * v, p3)
}

/// A section of the curve to be fit by a cubic.
struct Section<'a> {
    params: &'a HyperbezParams,
    dense: &'a DenseCurve,
    s0: f64,
    s1: f64,
    /// Start point, as the end of the previous cubic.
    p0: Point,
    p3: Point,
    /// Unit tangents at the start and end.
    u: Vec2,
    v: Vec2,
}

impl<'a> Section<'a> {
    fn new(params: &'a HyperbezParams, dense: &'a DenseCurve, p0: Point, s0: f64, s1: f64) -> Self {
        Section {
            params,
            dense,
            s0,
            s1,
            p0,
            p3: dense.point(s1),
            u: Vec2::from_angle(params.theta(s0)),
            v: Vec2::from_angle(params.theta(s1)),
        }
    }

    fn h(&self) -> f64 {
        self.s1 - self.s0
    }

    /// The point at fraction `t` of the section.
    fn at(&self, t: f64) -> Point {
        self.dense.point(self.s0 + t * self.h())
    }

    /// Fit a cubic, returning it with the section fraction its `t = 0.5`
    /// point matches, or `None` if that's impossible across the inflection.
    fn fit(&self) -> Option<(CubicBez, f64)> {
        if inflection_in(self.params, self.s0, self.s1).is_some() {
            return self.solve_full();
        }
        self.tangent_match().or_else(|| {
            let c = midpoint_cubic(self.p0, self.p3, self.u, self.v, self.at(0.5))
                .unwrap_or_else(|| parabola_cubic(self.p0, self.p3, self.u, self.v));
            Some((c, 0.5))
        })
    }

    /// Solve for the point at which the curve's tangent is parallel to the
    /// tangent at `t = 0.5` of the cubic through it, eliminating the arm
    /// lengths using the position condition.
    ///
    /// Newton iteration from the arc length midpoint is tried first. If it
    /// fails, the section is sampled for the sign change of the tangent
    /// condition nearest the middle (with positive arm lengths), which is then
    /// refined.
    fn tangent_match(&self) -> Option<(CubicBez, f64)> {
        let Section { p0, p3, u, v, .. } = *self;
        let (s0, s1, h) = (self.s0, self.s1, self.h());
        let det = u.cross(v);
        if det.abs() < 1e-12 {
            return None;
        }
        let mid = p0.midpoint(p3);
        let dd = 2.0 * (p3 - p0);
        // The tangent condition, its derivative, and whether the arms are
        // positive.
        let g = |s: f64| {
            let z = self.dense.point(s);
            let t = Vec2::from_angle(self.params.theta(s));
            let r = (z - mid) * (8.0 / 3.0);
            let (a, b) = (r.cross(v) / det, -u.cross(r) / det);
            // The cubic's tangent at t = 0.5 is proportional to w.
            let w = dd - a * u - b * v;
            let dr = t * (8.0 / 3.0);
            let dw = -(dr.cross(v) / det) * u + (u.cross(dr) / det) * v;
            let dg = dw.cross(t) + self.params.curvature(s) * w.dot(t);
            (w.cross(t), dg, a > 0.0 && b > 0.0)
        };
        let finish =
            |s: f64| midpoint_cubic(p0, p3, u, v, self.dense.point(s)).map(|c| (c, (s - s0) / h));
        // Plain Newton from the middle. Position stays exactly on the curve
        // whatever s is, so a small error in s only perturbs the tangent
        // condition.
        let mut s = 0.5 * (s0 + s1);
        for _ in 0..8 {
            let (gv, dg, _) = g(s);
            let ds = -gv / dg;
            s += ds;
            if !ds.is_finite() || s <= s0 || s >= s1 {
                break;
            }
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
        let dist_to_mid = |sa: f64, sb: f64| (0.5 * (sa + sb) - 0.5 * (s0 + s1)).abs();
        let (lo, hi, glo) = samples
            .windows(2)
            .filter(|w| w[0].1 .2 && w[1].1 .2 && w[0].1 .0.signum() != w[1].1 .0.signum())
            .map(|w| (w[0].0, w[1].0, w[0].1 .0))
            .min_by(|a, b| dist_to_mid(a.0, a.1).total_cmp(&dist_to_mid(b.0, b.1)))?;
        let gd = |s: f64| {
            let (gv, dg, _) = g(s);
            (gv, dg)
        };
        finish(solve_bracketed(
            gd,
            lo,
            hi,
            glo.signum(),
            0.5 * (lo + hi),
            1e-9 * h,
        ))
    }

    /// Solve for the arm lengths `a`, `b` and the matched arc length `s`
    /// together:
    ///
    /// - position: `(p0 + p3) / 2 + 3/8 (a u - b v) = C(s)`
    /// - tangent: `(2 (p3 - p0) - a u - b v) × T(s) = 0`
    ///
    /// Unlike eliminating the arms from the position equations alone, this
    /// stays well-posed when the end tangents are parallel, as across an
    /// inflection.
    fn solve_full(&self) -> Option<(CubicBez, f64)> {
        let Section { p0, p3, u, v, .. } = *self;
        let (s0, s1, h) = (self.s0, self.s1, self.h());
        let mid = p0.midpoint(p3);
        let dd = 2.0 * (p3 - p0);
        let chord = (p3 - p0).hypot();
        let (mut a, mut b, mut s) = (chord / 3.0, chord / 3.0, 0.5 * (s0 + s1));
        // Determinant of a 3×3 matrix given by columns, each a vector (the
        // position equations) and a scalar (the tangent equation).
        let det3 = |c0: (Vec2, f64), c1: (Vec2, f64), c2: (Vec2, f64)| {
            c0.0.x * (c1.0.y * c2.1 - c1.1 * c2.0.y) - c1.0.x * (c0.0.y * c2.1 - c0.1 * c2.0.y)
                + c2.0.x * (c0.0.y * c1.1 - c0.1 * c1.0.y)
        };
        for _ in 0..20 {
            let z = self.dense.point(s);
            let t = Vec2::from_angle(self.params.theta(s));
            let w = dd - a * u - b * v;
            let rhs = (z - (mid + 0.375 * (a * u - b * v)), -w.cross(t));
            let ja = (0.375 * u, -u.cross(t));
            let jb = (-0.375 * v, -v.cross(t));
            let js = (-t, self.params.curvature(s) * w.dot(t));
            let det = det3(ja, jb, js);
            if det.abs() <= 1e-300 || det.is_nan() {
                return None;
            }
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
                return (a > 0.0 && b > 0.0)
                    .then(|| (CubicBez::new(p0, p0 + a * u, p3 - b * v, p3), (s - s0) / h));
            }
        }
        None
    }

    /// The section fraction at which the blended parameter reaches `phi`.
    ///
    /// The blended parameter is the average of the arc length fraction and the
    /// fraction of the section's turning.
    fn solve_blend(&self, phi: f64) -> f64 {
        let (params, s0, h) = (self.params, self.s0, self.h());
        let th0 = params.theta(s0);
        let infl = inflection_in(params, s0, self.s1).map(|si| (si, params.theta(si)));
        // Turning accumulated from s0.
        let turn = |s: f64| match infl {
            Some((si, thi)) if s > si => (thi - th0).abs() + (params.theta(s) - thi).abs(),
            _ => (params.theta(s) - th0).abs(),
        };
        let total = turn(self.s1);
        if total < 1e-9 {
            return phi;
        }
        let f = |s: f64| {
            let value = 0.5 * ((s - s0) / h + turn(s) / total) - phi;
            let deriv = 0.5 * (1.0 / h + params.curvature(s).abs() / total);
            (value, deriv)
        };
        // Probe placement needn't be precise.
        let s = solve_bracketed(f, s0, self.s1, -1.0, s0 + phi * h, 1e-3 * h);
        (s - s0) / h
    }

    /// Estimate the error of a cubic fit, as the maximum distance from probe
    /// points on the curve.
    ///
    /// Once the estimate exceeds `reject_above`, it may stop early, and then
    /// it's only a lower bound.
    fn estimate_error(&self, c: &CubicBez, um: f64, reject_above: f64) -> f64 {
        let mut probes = ErrorProbes::new(c, um);
        // Cheap probes first, so that a clearly failing fit is rejected early.
        for &t in &PROBES {
            probes.probe(t, self.at(t));
        }
        if probes.max > reject_above {
            return probes.max;
        }
        for &phi in &TURN_PROBES {
            let t = self.solve_blend(phi);
            probes.probe(t, self.at(t));
        }
        // Near a singularity of Q the error can be concentrated at a scale
        // set by the singularity's distance, so probe geometrically toward
        // that end.
        for (x, y) in self.params.singularities() {
            for (end, from_start) in [(self.s0, true), (self.s1, false)] {
                let dist = (x - end).hypot(y) / self.h();
                let mut d = GEOM_PROBE_START;
                while d > dist && !probes.is_full() {
                    let t = if from_start { d } else { 1.0 - d };
                    probes.probe(t, self.at(t));
                    d *= 0.5;
                }
            }
        }
        if probes.max <= reject_above {
            if let Some(t) = probes.peak_vertex() {
                probes.probe(t, self.at(t));
            }
        }
        probes.max
    }
}

/// Distances from points on the curve to a candidate cubic.
struct ErrorProbes<'a> {
    cubic: &'a CubicBez,
    deriv: QuadBez,
    /// The section fraction matched by the cubic's `t = 0.5` point.
    um: f64,
    /// Section fractions and distances, including the points where the error
    /// is known to vanish: the ends and the matched point.
    pts: ArrayVec<(f64, f64), { MAX_PROBES + 4 }>,
    max: f64,
}

impl<'a> ErrorProbes<'a> {
    fn new(cubic: &'a CubicBez, um: f64) -> Self {
        let mut pts = ArrayVec::new();
        pts.extend([(0.0, 0.0), (um, 0.0), (1.0, 0.0)]);
        ErrorProbes {
            cubic,
            deriv: cubic.deriv(),
            um,
            pts,
            max: 0.0,
        }
    }

    fn is_full(&self) -> bool {
        self.pts.len() >= MAX_PROBES + 3
    }

    /// Probe at point `z`, at fraction `u` of the section.
    fn probe(&mut self, u: f64, z: Point) {
        // Initial guess for the parameter of the nearest point on the cubic.
        let mut t = if u < self.um {
            0.5 * u / self.um
        } else {
            0.5 + 0.5 * (u - self.um) / (1.0 - self.um)
        };
        for _ in 0..8 {
            let db = self.deriv.eval(t).to_vec2();
            let t_new = (t + (z - self.cubic.eval(t)).dot(db) / db.hypot2()).clamp(0.0, 1.0);
            // The distance is stationary at the foot point, so this is plenty.
            let done = (t_new - t).abs() < 1e-5;
            t = t_new;
            if done {
                break;
            }
        }
        let e = (z - self.cubic.eval(t)).hypot();
        self.max = self.max.max(e);
        if !self.pts.is_full() {
            self.pts.push((u, e));
        }
    }

    /// The vertex of the parabola through the largest error and its
    /// neighbors, for one more probe near the true maximum.
    fn peak_vertex(&mut self) -> Option<f64> {
        self.pts.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let (i, _) = self
            .pts
            .iter()
            .enumerate()
            .max_by(|a, b| a.1 .1.total_cmp(&b.1 .1))?;
        if i == 0 || i == self.pts.len() - 1 {
            return None;
        }
        let ((x0, y0), (x1, y1), (x2, y2)) = (self.pts[i - 1], self.pts[i], self.pts[i + 1]);
        let den = (x0 - x1) * (y1 - y2) - (x1 - x2) * (y0 - y1);
        let num = (x0 - x1) * (x0 + x1) * (y1 - y2) - (x1 - x2) * (x1 + x2) * (y0 - y1);
        let xv = 0.5 * num / den;
        (xv > x0 && xv < x2 && (xv - x1).abs() >= 1e-3 * (x2 - x0)).then_some(xv)
    }
}

/// A fit of one section: its length, cubic, and the log of its error.
#[derive(Clone, Copy)]
struct Accepted {
    h: f64,
    cubic: CubicBez,
    log_err: f64,
}

/// Find the longest section starting at `s` (at point `p0`) whose fit meets
/// the error target, starting the search at length `h`.
///
/// Steps use the h⁶ scaling of the error, and once there's a bracket,
/// interpolation of log error against log length.
fn longest_section(
    params: &HyperbezParams,
    dense: &DenseCurve,
    p0: Point,
    s: f64,
    mut h: f64,
    target: f64,
) -> Accepted {
    let (lt, lt_aim) = (target.ln(), (AIM * target).ln());
    let mut accepted: Option<Accepted> = None;
    // The shortest rejected section, as length and log error, and the
    // previous one, for estimating the local error exponent.
    let mut rejected: Option<(f64, f64)> = None;
    let mut rejected_prev: Option<(f64, f64)> = None;
    h = h.min(1.0 - s);
    for _ in 0..40 {
        let s1 = if s + h >= 1.0 { 1.0 } else { s + h };
        let h_try = s1 - s;
        let turn = turning(params, s, s1);
        if turn > MAX_SECTION_TURN && h_try > MIN_SECTION {
            // Too much turning for a fit to be trusted; shrink toward the cap.
            if rejected.is_none_or(|r| h_try < r.0) {
                rejected = Some((h_try, f64::INFINITY));
            }
            h = h_try * (0.95 * MAX_SECTION_TURN / turn).max(0.3);
            if let Some(a) = accepted {
                h = h.max(0.5 * (a.h + h_try));
            }
            continue;
        }
        let section = Section::new(params, dense, p0, s, s1);
        let (cubic, err) = match section.fit() {
            Some((c, um)) => (c, section.estimate_error(&c, um, EARLY_REJECT * target)),
            None => (CubicBez::new(p0, p0, section.p3, section.p3), f64::INFINITY),
        };
        let log_err = err.max(1e-300).ln();
        if err <= target || h_try < MIN_SECTION {
            if accepted.is_none_or(|a| h_try > a.h) {
                accepted = Some(Accepted {
                    h: h_try,
                    cubic,
                    log_err,
                });
            }
            if s1 == 1.0 || h_try < MIN_SECTION {
                break;
            }
        } else if rejected.is_none_or(|r| h_try < r.0) {
            rejected_prev = rejected;
            rejected = Some((h_try, log_err));
        }
        if err.is_infinite() {
            // The fit across the inflection failed; end the section there
            // instead, rather than creeping up on it.
            if let Some(si) = inflection_in(params, s, s1) {
                h = si - s;
                continue;
            }
        }
        h = match (accepted, rejected) {
            (Some(a), Some((hr, er))) => {
                if hr / a.h < 1.0 + SEARCH_PRECISION {
                    break;
                }
                // Interpolate log error against log length, staying well
                // inside the bracket.
                let (la, lr) = (a.h.ln(), hr.ln());
                let x = if er > a.log_err {
                    (lt_aim - a.log_err) / (er - a.log_err)
                } else {
                    0.5
                };
                (la + x.clamp(0.2, 0.8) * (lr - la)).exp()
            }
            (Some(a), None) => {
                if ((lt - a.log_err) / 6.0).exp() < 1.0 + SEARCH_PRECISION {
                    // Predicted to be within precision of the longest.
                    break;
                }
                a.h * ((lt_aim - a.log_err) / 6.0)
                    .exp()
                    .clamp(1.0 + SEARCH_PRECISION, 2.0)
            }
            (None, Some((hr, er))) => {
                // Long sections often have error growing slower than h⁶, so
                // estimate the exponent when possible.
                let p = match rejected_prev {
                    Some((h2, e2)) if e2.is_finite() && er.is_finite() => {
                        ((e2 - er) / (h2 / hr).ln()).clamp(2.0, 8.0)
                    }
                    _ => 6.0,
                };
                hr * ((lt_aim - er) / p).exp().clamp(0.05, 0.9)
            }
            (None, None) => unreachable!(),
        }
        .min(1.0 - s);
    }
    accepted.unwrap_or_else(|| {
        // Not expected, but guarantee progress.
        let s1 = (s + h).min(1.0);
        let section = Section::new(params, dense, p0, s, s1);
        let cubic = section
            .fit()
            .map(|(c, _)| c)
            .unwrap_or_else(|| parabola_cubic(section.p0, section.p3, section.u, section.v));
        Accepted {
            h: s1 - s,
            cubic,
            log_err: lt,
        }
    })
}

/// Render the normalized curve to cubics, calling `f` for each.
///
/// `tol` is relative to the arc length, which is 1.
fn render_normalized(params: &HyperbezParams, tol: f64, mut f: impl FnMut(CubicBez)) {
    let dense = DenseCurve::new(params, DENSE_ACCURACY * tol);
    let target = SAFETY * tol;
    let mut s = 0.0;
    let mut p0 = Point::ZERO;
    let mut h = 1.0;
    while s < 1.0 {
        let a = longest_section(params, &dense, p0, s, h, target);
        f(a.cubic);
        p0 = a.cubic.p3;
        s += a.h;
        if 1.0 - s < 1e-12 {
            s = 1.0;
        }
        // Predict the next section's length from this one's error.
        h = a.h
            * (((AIM * target).ln() - a.log_err) / 6.0)
                .exp()
                .clamp(0.7, 2.0);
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
        let nondegenerate = len > 0.0 && len.is_finite();
        if !nondegenerate {
            let (p0, p1) = (self.start(), self.end());
            f(CubicBez::new(p0, p0, p1, p1));
            return;
        }
        // The transform maps the origin exactly to the start point. Hold back
        // one cubic so the last can be snapped exactly to the end point.
        let xform = self.world_xform();
        let mut pending: Option<CubicBez> = None;
        render_normalized(self.params(), accuracy / len, |c| {
            if let Some(prev) = pending.replace(xform * c) {
                f(prev);
            }
        });
        if let Some(mut last) = pending {
            last.p3 = self.end();
            f(last);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hyperbezier::tests::{random_params_in, Rng};
    use kurbo::ParamCurveNearest;

    /// Maximum distance from densely sampled points on the curve to the cubics.
    fn max_err(hb: &Hyperbezier, cubics: &[CubicBez], n: usize) -> f64 {
        let mut err: f64 = 0.0;
        for i in 0..=n {
            let z = hb.eval(i as f64 / n as f64);
            let d = cubics
                .iter()
                .map(|c| c.nearest(z, 1e-13).distance_sq)
                .fold(f64::INFINITY, f64::min);
            err = err.max(d.sqrt());
        }
        err
    }

    /// Maximum distance from points on the cubics to the curve, to catch
    /// bulges or loops that `max_err` can miss.
    fn max_err_reverse(hb: &Hyperbezier, cubics: &[CubicBez]) -> f64 {
        const N: usize = 4000;
        let samples: Vec<Point> = (0..=N).map(|i| hb.eval(i as f64 / N as f64)).collect();
        let mut err: f64 = 0.0;
        for c in cubics {
            for j in 0..=50 {
                let z = c.eval(j as f64 / 50.0);
                let d = samples
                    .iter()
                    .map(|q| (*q - z).hypot2())
                    .fold(f64::INFINITY, f64::min);
                // Sampling the curve adds error up to half the spacing.
                err = err.max(d.sqrt() - 0.5 * hb.arc_length() / N as f64);
            }
        }
        err
    }

    #[test]
    fn dense_accuracy() {
        let mut rng = Rng::new(13);
        for eps in [0.0, 1e-5, 1e-8] {
            let mut worst: f64 = 0.0;
            for _ in 0..100 {
                let p = random_params_in(&mut rng, -10.0, 5.0);
                let dense = DenseCurve::new(&p, eps);
                for i in 0..=100 {
                    let s = i as f64 / 100.0;
                    worst = worst.max((dense.eval(s) - p.integrate(s)).hypot());
                }
            }
            assert!(worst < eps + 1e-12, "eps {eps:e}: err {worst:e}");
        }
    }

    #[test]
    fn render_within_accuracy() {
        let mut rng = Rng::new(11);
        for _ in 0..60 {
            let p = random_params_in(&mut rng, -6.0, 4.0);
            let hb =
                Hyperbezier::from_points_params(p, Point::new(10., 20.), Point::new(310., 120.));
            for accuracy in [1.0, 0.1, 0.01, 1e-3] {
                let cubics = hb.cubics(accuracy);
                let err = max_err(&hb, &cubics, 500);
                assert!(err <= accuracy, "{p:?} accuracy {accuracy}: err {err}");
            }
        }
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

    /// Check accuracy in both directions on extreme random curves.
    ///
    /// Run with `cargo test --release stress -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn stress() {
        let mut rng = Rng::new(99);
        let (mut worst, mut n_over) = (0.0f64, 0);
        let mut counts = [0usize; 3];
        for _ in 0..400 {
            let p = random_params_in(&mut rng, -10.0, 5.0);
            let hb = Hyperbezier::from_points_params(p, Point::ZERO, p.integrate(1.0).to_point());
            for (count, tol) in counts.iter_mut().zip([1e-2, 1e-4, 1e-6]) {
                let cubics = hb.cubics(tol);
                *count += cubics.len();
                let err = max_err(&hb, &cubics, 2000).max(max_err_reverse(&hb, &cubics));
                let r = err / tol;
                if r > 1.0 {
                    n_over += 1;
                    println!("over: {p:?} tol {tol:e} ratio {r:.3}");
                }
                worst = worst.max(r);
            }
        }
        println!("worst err/tol {worst:.3}, over {n_over}/1200, cubics per tol {counts:?}");
        assert_eq!(n_over, 0);
    }
}
