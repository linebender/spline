//! Representation and computation of hyperbeziers.
//!
//! A hyperbezier is defined by its Cesàro equation, curvature as a function
//! of arc length:
//!
//! ```text
//! κ(s) = N(s) / Q(s)^1.5
//! ```
//!
//! where `N` is linear and `Q` is a quadratic, positive on `[0, 1]`. Here both
//! are written in Bernstein form over the arc length interval `[0, 1]`:
//!
//! ```text
//! N(s) = n0 (1 - s) + n1 s
//! Q(s) = q0 (1 - s)² + 2 qm s (1 - s) + q1 s²
//! ```
//!
//! Scaling `Q` by `λ` and `N` by `λ^1.5` leaves the curve unchanged. We fix
//! that freedom by requiring `∫₀¹ Q^-1.5 ds = 1`, which determines `qm` from
//! `q0` and `q1`:
//!
//! ```text
//! qm = 1/√q0 + 1/√q1 - √(q0 q1)
//! ```
//!
//! With this normalization, any `q0, q1 > 0` gives a valid curve, `q0 = q1 = 1`
//! is exactly an Euler spiral (and a circular arc if also `n0 = n1`), and when
//! `n0 = n1 = n` the total turning angle is `n`. Small values of `q0` or `q1`
//! concentrate curvature toward that endpoint (a cusp in the limit), while
//! large values of both concentrate curvature in the interior (a corner in the
//! limit).

use arrayvec::ArrayVec;
use kurbo::{
    common::GAUSS_LEGENDRE_COEFFS_8, CurveFitSample, ParamCurve, ParamCurveArclen, ParamCurveFit,
    Point, Vec2,
};

#[cfg(feature = "serde")]
use serde_::{Deserialize, Serialize};

/// The shape parameters of a hyperbezier.
///
/// These describe the curve in a normalized frame: arc length is 1 and the
/// initial tangent is horizontal. They are independent of position, rotation
/// and scale, which are supplied by [`Hyperbezier`].
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(crate = "serde_", from = "SerParams", into = "SerParams")
)]
pub struct HyperbezParams {
    q0: f64,
    q1: f64,
    n0: f64,
    n1: f64,
    // Derived values.
    /// `√q0`.
    r0: f64,
    /// `√q1`.
    r1: f64,
    /// `1/√q0 + 1/√q1`, which equals `√(q0 q1) + qm`.
    sigma: f64,
    /// `q0 q1 - qm²`, the negated discriminant of `Q` (divided by 4).
    delta: f64,
}

#[cfg(feature = "serde")]
#[derive(Serialize, Deserialize)]
#[serde(crate = "serde_")]
struct SerParams {
    q0: f64,
    q1: f64,
    n0: f64,
    n1: f64,
}

#[cfg(feature = "serde")]
impl From<SerParams> for HyperbezParams {
    fn from(p: SerParams) -> Self {
        HyperbezParams::new(p.q0, p.q1, p.n0, p.n1)
    }
}

#[cfg(feature = "serde")]
impl From<HyperbezParams> for SerParams {
    fn from(p: HyperbezParams) -> Self {
        SerParams {
            q0: p.q0,
            q1: p.q1,
            n0: p.n0,
            n1: p.n1,
        }
    }
}

/// A hyperbezier curve segment, positioned between two endpoints.
#[derive(Clone, Copy, Debug)]
pub struct Hyperbezier {
    params: HyperbezParams,
    p0: Point,
    p1: Point,
    /// Complex multiplier taking the normalized curve to world space.
    scale_rot: Vec2,
}

/// Maximum turning angle within one quadrature panel.
const MAX_PANEL_TURN: f64 = 0.5;

/// Minimum distance from a panel's center to a singularity of the integrand,
/// in units of the panel's half-width.
///
/// The convergence rate of Gauss-Legendre quadrature is governed by the
/// Bernstein ellipse that avoids all singularities. With this ratio `R`, the
/// error of n-point quadrature scales as `(R + √(R²-1))^(-2n)`.
const SING_RATIO: f64 = 4.0;

/// Maximum number of panel edges.
pub(crate) const MAX_EDGES: usize = 256;

/// Panels narrower than this fraction of the range are not subdivided.
const MIN_PANEL: f64 = 1e-13;

impl HyperbezParams {
    /// A straight line.
    pub(crate) const LINE: Self = HyperbezParams {
        q0: 1.0,
        q1: 1.0,
        n0: 0.0,
        n1: 0.0,
        r0: 1.0,
        r1: 1.0,
        sigma: 2.0,
        delta: 0.0,
    };

    /// Create parameters in the normalized gauge.
    ///
    /// `q0` and `q1` must be positive. They are the values of the denominator
    /// quadratic at the start and end. `n0` and `n1` are the values of the
    /// numerator, so that the curvature at the start (for unit arc length) is
    /// `n0 / q0^1.5`, and similarly for the end.
    pub fn new(q0: f64, q1: f64, n0: f64, n1: f64) -> Self {
        debug_assert!(q0 > 0.0 && q1 > 0.0, "q0 and q1 must be positive");
        let r0 = q0.sqrt();
        let r1 = q1.sqrt();
        let sigma = 1.0 / r0 + 1.0 / r1;
        let delta = (2.0 * r0 * r1 - sigma) * sigma;
        HyperbezParams {
            q0,
            q1,
            n0,
            n1,
            r0,
            r1,
            sigma,
            delta,
        }
    }

    /// Create parameters from Bernstein coefficients in any gauge.
    ///
    /// The denominator must be positive on `[0, 1]`, which is the case when
    /// `q0 > 0`, `q1 > 0` and `qm > -√(q0 q1)`.
    pub fn from_bernstein(q0: f64, qm: f64, q1: f64, n0: f64, n1: f64) -> Self {
        Self::from_bernstein_delta(q0, qm, q1, q0 * q1 - qm * qm, n0, n1)
    }

    /// Create parameters from Bernstein coefficients, with `q0 q1 - qm²`
    /// supplied separately so it can be computed accurately by the caller.
    fn from_bernstein_delta(q0: f64, qm: f64, q1: f64, delta: f64, n0: f64, n1: f64) -> Self {
        let r0 = q0.sqrt();
        let r1 = q1.sqrt();
        let p = bern_denom(r0 * r1, qm, delta);
        debug_assert!(q0 > 0.0 && q1 > 0.0 && p > 0.0, "denominator not positive");
        // Integral of Q^-1.5 over [0, 1].
        let g = (r0 + r1) / (r0 * r1 * p);
        let lambda = g.powf(2.0 / 3.0);
        Self::new(q0 * lambda, q1 * lambda, n0 * g, n1 * g)
    }

    /// Create parameters from the Cesàro equation as written in the blog post.
    ///
    /// This is `κ(s) = (a s + b) / (c s² + d s + 1)^1.5`.
    pub fn from_cesaro(a: f64, b: f64, c: f64, d: f64) -> Self {
        Self::from_bernstein(1.0, 1.0 + 0.5 * d, 1.0 + c + d, b, a + b)
    }

    /// An Euler spiral with the given start and end curvatures.
    ///
    /// The curvatures are for unit arc length.
    pub fn euler(k0: f64, k1: f64) -> Self {
        Self::new(1.0, 1.0, k0, k1)
    }

    /// The value of the denominator quadratic at the start.
    pub fn q0(&self) -> f64 {
        self.q0
    }

    /// The value of the denominator quadratic at the end.
    pub fn q1(&self) -> f64 {
        self.q1
    }

    /// The middle Bernstein coefficient of the denominator quadratic.
    pub fn qm(&self) -> f64 {
        self.sigma - self.r0 * self.r1
    }

    /// The value of the numerator at the start.
    pub fn n0(&self) -> f64 {
        self.n0
    }

    /// The value of the numerator at the end.
    pub fn n1(&self) -> f64 {
        self.n1
    }

    /// The linear function `√q0 (1 - s) - √q1 s`.
    ///
    /// In the normalized gauge, `Q(s) = L(s)² + 2σ s (1 - s)`, a sum of
    /// nonnegative terms, so it can be evaluated without cancellation.
    #[inline]
    fn l(&self, s: f64) -> f64 {
        self.r0 - (self.r0 + self.r1) * s
    }

    /// The denominator quadratic `Q(s)`.
    #[inline]
    fn q(&self, s: f64) -> f64 {
        let l = self.l(s);
        l * l + 2.0 * self.sigma * s * (1.0 - s)
    }

    /// The numerator `N(s)`.
    #[inline]
    fn n(&self, s: f64) -> f64 {
        self.n0 + (self.n1 - self.n0) * s
    }

    /// The second Bernstein coefficient of `Q` restricted to `[s0, s1]`.
    #[inline]
    fn blossom(&self, s0: f64, s1: f64) -> f64 {
        self.l(s0) * self.l(s1) + self.sigma * (s0 + s1 - 2.0 * s0 * s1)
    }

    /// Curvature at arc length `s`, for the normalized (unit arc length) curve.
    pub fn curvature(&self, s: f64) -> f64 {
        let q = self.q(s);
        self.n(s) / (q * q.sqrt())
    }

    /// Tangent angle at arc length `s`, relative to the start tangent.
    ///
    /// This is the Whewell equation of the curve, the integral of curvature.
    /// It is evaluated in closed form.
    pub fn theta(&self, s: f64) -> f64 {
        // Restrict N and Q to [0, s], then apply the identity
        // ∫₀¹ (n0 (1-u) + n1 u) / Q(u)^1.5 du = (n0/√p0 + n1/√p1) / (√(p0 p1) + pm)
        // for Bernstein coefficients (p0, pm, p1) of Q. The denominator is
        // positive whenever Q is. Restricting to [0, s] scales the
        // discriminant by s².
        let q = self.q(s);
        let rq = q.sqrt();
        let pm = self.blossom(0.0, s);
        let denom = bern_denom(self.r0 * rq, pm, s * s * self.delta);
        s * (self.n0 / self.r0 + self.n(s) / rq) / denom
    }

    /// Total turning angle, the tangent angle at the end relative to the start.
    pub fn total_turn(&self) -> f64 {
        (self.n0 / self.r0 + self.n1 / self.r1) / self.sigma
    }

    /// The parameter of the inflection point, if there is one in `(0, 1)`.
    pub fn inflection(&self) -> Option<f64> {
        let dn = self.n0 - self.n1;
        if dn == 0.0 {
            return None;
        }
        let s = self.n0 / dn;
        (s > 0.0 && s < 1.0).then_some(s)
    }

    /// Parameters for the curve restricted to the arc length range `[s0, s1]`.
    ///
    /// The result is normalized as usual (unit arc length, horizontal start
    /// tangent). If `s1 < s0` the result is the reversed subsegment.
    pub fn subsegment(&self, s0: f64, s1: f64) -> Self {
        let ds = s1 - s0;
        Self::from_bernstein_delta(
            self.q(s0),
            self.blossom(s0, s1),
            self.q(s1),
            ds * ds * self.delta,
            self.n(s0) * ds,
            self.n(s1) * ds,
        )
    }

    /// Parameters for the curve traversed in the opposite direction.
    pub fn reverse(&self) -> Self {
        Self::new(self.q1, self.q0, -self.n1, -self.n0)
    }

    /// Position on the normalized curve at arc length `s`.
    ///
    /// The curve starts at the origin with a horizontal tangent and has unit
    /// arc length.
    pub fn integrate(&self, s: f64) -> Vec2 {
        self.integrate_range(0.0, s)
    }

    /// The integral of the unit tangent over `[s0, s1]`.
    ///
    /// This is the chord vector of that section of the normalized curve.
    pub fn integrate_range(&self, s0: f64, s1: f64) -> Vec2 {
        if s1 == s0 {
            return Vec2::ZERO;
        }
        if s1 < s0 {
            return -self.integrate_range(s1, s0);
        }
        let mut edges = ArrayVec::new();
        self.panel_edges(s0, s1, &mut edges);
        let mut xy = Vec2::ZERO;
        for w in edges.windows(2) {
            xy += self.gauss_panel(w[0], w[1]);
        }
        xy
    }

    fn gauss_panel(&self, a: f64, b: f64) -> Vec2 {
        let hw = 0.5 * (b - a);
        let c = 0.5 * (a + b);
        let mut xy = Vec2::ZERO;
        for &(wi, xi) in GAUSS_LEGENDRE_COEFFS_8 {
            xy += wi * Vec2::from_angle(self.theta(c + hw * xi));
        }
        hw * xy
    }

    /// The singularities of the integrand, which are the roots of `Q`.
    ///
    /// Each is given as a point `(x, y)` in the complex plane, with `y >= 0`.
    /// Real roots always lie outside `[0, 1]`.
    pub(crate) fn singularities(&self) -> ArrayVec<(f64, f64), 2> {
        // Monomial coefficients of Q, from the form L(s)² + 2σ s (1 - s).
        let rs = self.r0 + self.r1;
        let alpha = rs * rs - 2.0 * self.sigma;
        let beta = 2.0 * (self.sigma - self.r0 * rs);
        let mut result = ArrayVec::new();
        if self.delta > 0.0 {
            // Complex conjugate pair; alpha is necessarily positive.
            let x = -0.5 * beta / alpha;
            let y = self.delta.sqrt() / alpha;
            result.push((x, y));
        } else {
            for r in kurbo::common::solve_quadratic(self.q0, beta, alpha) {
                result.push((r, 0.0));
            }
        }
        result
    }

    /// Compute quadrature panel edges for the interval `[s0, s1]`.
    ///
    /// Panels are bisected until each is far enough (relative to its size)
    /// from every singularity of the integrand, and turns by a bounded angle.
    /// There are also cuts at the inflection point and at the points nearest
    /// the singularities.
    pub(crate) fn panel_edges(&self, s0: f64, s1: f64, edges: &mut ArrayVec<f64, MAX_EDGES>) {
        self.panel_edges_with(s0, s1, SING_RATIO, MAX_PANEL_TURN, edges);
    }

    /// Panel edges with the given singularity distance ratio and maximum
    /// turning per panel; see [`SING_RATIO`] and [`MAX_PANEL_TURN`].
    pub(crate) fn panel_edges_with(
        &self,
        s0: f64,
        s1: f64,
        sing_ratio: f64,
        max_turn: f64,
        edges: &mut ArrayVec<f64, MAX_EDGES>,
    ) {
        let len = s1 - s0;
        let min_w = MIN_PANEL * len;
        let sings = self.singularities();
        let mut cuts = ArrayVec::<f64, 5>::new();
        cuts.push(s0);
        cuts.push(s1);
        let mut add_cut = |s: f64| {
            if s > s0 + min_w && s < s1 - min_w {
                cuts.push(s);
            }
        };
        if let Some(s) = self.inflection() {
            add_cut(s);
        }
        for &(x, _) in &sings {
            add_cut(x);
        }
        cuts.sort_unstable_by(f64::total_cmp);
        let ok = |a: f64, b: f64| {
            let hw = 0.5 * (b - a);
            if hw < min_w {
                return true;
            }
            let c = 0.5 * (a + b);
            let r2 = (sing_ratio * hw).powi(2);
            sings.iter().all(|&(x, y)| (c - x).powi(2) + y * y >= r2)
                && (self.theta(b) - self.theta(a)).abs() <= max_turn
        };
        edges.push(s0);
        let mut stack = ArrayVec::<(f64, f64), 64>::new();
        let n_windows = cuts.len() - 1;
        for (i, w) in cuts.windows(2).enumerate() {
            // Edges still to come from later windows, at least one each.
            let reserve = n_windows - 1 - i;
            stack.push((w[0], w[1]));
            while let Some((a, b)) = stack.pop() {
                // Only subdivide if there's room for all the edges to come.
                let full = edges.len() + stack.len() + reserve + 2 > MAX_EDGES
                    || stack.remaining_capacity() < 2;
                if full || ok(a, b) {
                    edges.push(b);
                } else {
                    let m = 0.5 * (a + b);
                    stack.push((m, b));
                    stack.push((a, m));
                }
            }
        }
    }
}

/// Compute `√(p0 p1) + pm` accurately, given `rp = √(p0 p1)` and
/// `delta = p0 p1 - pm²`.
///
/// When `pm` is negative, the direct sum suffers from cancellation, so we use
/// `(p0 p1 - pm²) / (√(p0 p1) - pm)` instead.
#[inline]
fn bern_denom(rp: f64, pm: f64, delta: f64) -> f64 {
    if pm >= 0.0 {
        rp + pm
    } else {
        delta / (rp - pm)
    }
}

impl Hyperbezier {
    /// Create a new hyperbezier curve with given parameters and end points.
    pub fn from_points_params(params: HyperbezParams, p0: Point, p1: Point) -> Self {
        let uv = params.integrate(1.0);
        let uv_scaled = uv / uv.length_squared();
        let d = p1 - p0;
        let scale_rot = Vec2::new(uv_scaled.dot(d), uv_scaled.cross(d));
        Hyperbezier {
            params,
            p0,
            p1,
            scale_rot,
        }
    }

    /// The affine transform taking the normalized curve to world space.
    pub(crate) fn world_xform(&self) -> kurbo::Affine {
        let s = self.scale_rot;
        kurbo::Affine::new([s.x, s.y, -s.y, s.x, self.p0.x, self.p0.y])
    }

    /// The shape parameters.
    pub fn params(&self) -> &HyperbezParams {
        &self.params
    }

    /// Map a vector from the normalized frame to world space.
    #[inline]
    fn xform(&self, uv: Vec2) -> Vec2 {
        let s = self.scale_rot;
        Vec2::new(s.x * uv.x - s.y * uv.y, s.x * uv.y + s.y * uv.x)
    }

    /// The world tangent angle at the start.
    pub fn start_angle(&self) -> f64 {
        self.scale_rot.atan2()
    }

    /// The world tangent angle at parameter `t`.
    pub fn tangent_angle(&self, t: f64) -> f64 {
        self.start_angle() + self.params.theta(t)
    }

    /// The (signed) curvature at parameter `t`.
    ///
    /// Positive curvature is in the direction of positive angles, so
    /// counterclockwise in a y-up coordinate system.
    pub fn curvature(&self, t: f64) -> f64 {
        self.params.curvature(t) / self.scale_rot.hypot()
    }

    /// The arc length of the curve.
    pub fn arc_length(&self) -> f64 {
        self.scale_rot.hypot()
    }
}

impl ParamCurve for Hyperbezier {
    fn eval(&self, t: f64) -> Point {
        if t == 1.0 {
            self.p1
        } else {
            self.p0 + self.xform(self.params.integrate(t))
        }
    }

    fn start(&self) -> Point {
        self.p0
    }

    fn end(&self) -> Point {
        self.p1
    }

    fn subsegment(&self, range: std::ops::Range<f64>) -> Self {
        let params = self.params.subsegment(range.start, range.end);
        let p0 = self.eval(range.start);
        let p1 = self.eval(range.end);
        Hyperbezier::from_points_params(params, p0, p1)
    }
}

impl ParamCurveArclen for Hyperbezier {
    fn arclen(&self, _accuracy: f64) -> f64 {
        self.arc_length()
    }

    fn inv_arclen(&self, arclen: f64, _accuracy: f64) -> f64 {
        arclen / self.arc_length()
    }
}

impl ParamCurveFit for Hyperbezier {
    fn sample_pt_tangent(&self, t: f64, _sign: f64) -> CurveFitSample {
        let (p, tangent) = self.sample_pt_deriv(t);
        CurveFitSample { p, tangent }
    }

    fn sample_pt_deriv(&self, t: f64) -> (Point, Vec2) {
        let p = self.eval(t);
        let d = self.xform(Vec2::from_angle(self.params.theta(t)));
        (p, d)
    }

    fn break_cusp(&self, _: std::ops::Range<f64>) -> Option<f64> {
        None
    }
}

/// Reference quadrature, used for testing accuracy.
///
/// This is adaptive Gauss-Legendre quadrature of `f` over `[0, s]`, starting
/// from a fine uniform grid, without using any knowledge of the curve's
/// structure.
#[cfg(test)]
pub(crate) fn reference_quad(f: &impl Fn(f64) -> Vec2, s: f64) -> Vec2 {
    use kurbo::common::GAUSS_LEGENDRE_COEFFS_16;
    fn gl16(f: &impl Fn(f64) -> Vec2, a: f64, b: f64) -> Vec2 {
        let hw = 0.5 * (b - a);
        let c = 0.5 * (a + b);
        let mut xy = Vec2::ZERO;
        for &(wi, xi) in GAUSS_LEGENDRE_COEFFS_16 {
            xy += wi * f(c + hw * xi);
        }
        hw * xy
    }
    fn rec(f: &impl Fn(f64) -> Vec2, a: f64, b: f64, whole: Vec2, depth: usize) -> Vec2 {
        let m = 0.5 * (a + b);
        let l = gl16(f, a, m);
        let r = gl16(f, m, b);
        let sum = l + r;
        if depth > 30 || (sum - whole).hypot() <= 1e-13 * sum.hypot().max(b - a) {
            sum
        } else {
            rec(f, a, m, l, depth + 1) + rec(f, m, b, r, depth + 1)
        }
    }
    const N: usize = 256;
    let mut xy = Vec2::ZERO;
    for i in 0..N {
        let a = s * i as f64 / N as f64;
        let b = s * (i + 1) as f64 / N as f64;
        xy += rec(f, a, b, gl16(f, a, b), 0);
    }
    xy
}

/// Reference integration of the normalized curve position.
#[cfg(test)]
pub(crate) fn reference_integrate(params: &HyperbezParams, s: f64) -> Vec2 {
    reference_quad(&|u| Vec2::from_angle(params.theta(u)), s)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A tiny deterministic PRNG so tests don't need a dependency.
    pub(crate) struct Rng(u64);

    impl Rng {
        pub(crate) fn new(seed: u64) -> Self {
            Rng(seed.wrapping_mul(6364136223846793005).wrapping_add(1))
        }

        pub(crate) fn next_f64(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
        }

        pub(crate) fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.next_f64()
        }
    }

    fn assert_close(a: f64, b: f64, tol: f64) {
        assert!((a - b).abs() <= tol, "{a} vs {b}, diff {}", (a - b).abs());
    }

    /// Numerically integrate curvature to check the closed-form theta.
    fn theta_by_quadrature(p: &HyperbezParams, s: f64) -> f64 {
        reference_quad(&|u| Vec2::new(p.curvature(u), 0.0), s).x
    }

    /// Random parameters with `ln q` in the given range.
    ///
    /// The numerator is scaled so the total turn is at most 6 radians, so the
    /// curves are of a realistic shape.
    pub(crate) fn random_params_in(rng: &mut Rng, lo: f64, hi: f64) -> HyperbezParams {
        let q0 = rng.range(lo, hi).exp();
        let q1 = rng.range(lo, hi).exp();
        let mut n0 = rng.range(-3.0, 3.0) * q0.sqrt();
        let mut n1 = rng.range(-3.0, 3.0) * q1.sqrt();
        let turn = HyperbezParams::new(q0, q1, n0, n1).total_turn().abs();
        if turn > 6.0 {
            n0 *= 6.0 / turn;
            n1 *= 6.0 / turn;
        }
        HyperbezParams::new(q0, q1, n0, n1)
    }

    fn random_params(rng: &mut Rng) -> HyperbezParams {
        random_params_in(rng, -10.0, 5.0)
    }

    #[test]
    fn normalization() {
        let p = HyperbezParams::from_bernstein(2.0, -0.5, 3.0, 1.0, 1.0);
        // Integral of Q^-1.5 should be 1; check via curvature with N = 1.
        let unit = HyperbezParams::new(p.q0(), p.q1(), 1.0, 1.0);
        assert_close(theta_by_quadrature(&unit, 1.0), 1.0, 1e-12);
        assert_close(unit.total_turn(), 1.0, 1e-14);
        // Normalization doesn't change the curve shape.
        let raw_k0 = 1.0 / 2.0f64.powf(1.5);
        let raw_k1 = 1.0 / 3.0f64.powf(1.5);
        assert_close(p.curvature(0.0) / p.curvature(1.0), raw_k0 / raw_k1, 1e-12);
        assert_close(HyperbezParams::euler(1.0, 2.0).qm(), 1.0, 0.0);
    }

    #[test]
    fn theta_closed_form() {
        let mut rng = Rng::new(1);
        for _ in 0..200 {
            let p = random_params(&mut rng);
            for s in [0.1, 0.5, 0.9, 1.0] {
                let th = p.theta(s);
                let th_q = theta_by_quadrature(&p, s);
                assert_close(th, th_q, 1e-9 * (1.0 + th_q.abs()));
            }
            assert_close(
                p.total_turn(),
                p.theta(1.0),
                1e-12 * (1.0 + p.total_turn().abs()),
            );
        }
    }

    #[test]
    fn circle() {
        for k in [0.0, 1e-6, 0.5, 2.0, 5.0] {
            let p = HyperbezParams::euler(k, k);
            let z = p.integrate(1.0);
            let (x, y) = if k == 0.0 {
                (1.0, 0.0)
            } else {
                (k.sin() / k, 2.0 * (0.5 * k).sin().powi(2) / k)
            };
            assert_close(z.x, x, 1e-14);
            assert_close(z.y, y, 1e-14);
        }
    }

    #[test]
    fn integrate_vs_reference() {
        let mut rng = Rng::new(2);
        let mut worst: f64 = 0.0;
        for _ in 0..300 {
            let p = random_params(&mut rng);
            for s in [0.3, 1.0] {
                let z = p.integrate(s);
                let z_ref = reference_integrate(&p, s);
                let err = (z - z_ref).hypot();
                worst = worst.max(err);
                assert!(err < 1e-12, "{p:?} s={s}: err {err:e}");
            }
        }
        println!("worst integration error: {worst:e}");
    }

    #[test]
    fn subsegment_consistent() {
        let mut rng = Rng::new(3);
        for _ in 0..100 {
            let p = random_params(&mut rng);
            let (s0, s1) = (0.2, 0.7);
            let sub = p.subsegment(s0, s1);
            for u in [0.0, 0.3, 1.0] {
                let s = s0 + u * (s1 - s0);
                let k = p.curvature(s) * (s1 - s0);
                assert_close(sub.curvature(u), k, 1e-9 * (1.0 + k.abs()));
                let th = p.theta(s) - p.theta(s0);
                assert_close(sub.theta(u), th, 1e-9 * (1.0 + th.abs()));
            }
        }
    }

    #[test]
    fn reverse() {
        let mut rng = Rng::new(4);
        for _ in 0..50 {
            let p = random_params(&mut rng);
            let r = p.reverse();
            assert_close(r.curvature(0.3), -p.curvature(0.7), 1e-9);
            assert_close(r.total_turn(), -p.total_turn(), 1e-12);
            let r2 = p.subsegment(1.0, 0.0);
            assert_close(r2.curvature(0.3), r.curvature(0.3), 1e-9);
        }
    }

    #[test]
    fn curve_endpoints_and_subsegment() {
        let p = HyperbezParams::from_cesaro(-10., 5., 2.0, -2.0);
        let hb = Hyperbezier::from_points_params(p, Point::new(100., 100.), Point::new(300., 200.));
        let mid = hb.eval(0.5);
        let sub = hb.subsegment(0.5..1.0);
        assert!((sub.start() - mid).hypot() < 1e-12);
        let q = sub.eval(0.5);
        let q_ref = hb.eval(0.75);
        assert!((q - q_ref).hypot() < 1e-9, "{q:?} {q_ref:?}");
        assert_close(sub.arc_length(), 0.5 * hb.arc_length(), 1e-9);
    }

    /// Report quadrature panel counts and accuracy over parameter ranges.
    ///
    /// Run with `cargo test --release integration_stats -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn integration_stats() {
        for (lo, hi, label) in [
            (-1.0, 1.0, "mild"),
            (-10.0, 5.0, "test range"),
            (-15.0, 8.0, "mapping extremes"),
        ] {
            let mut rng = Rng::new(7);
            let (mut total, mut max_panels, mut worst) = (0, 0, 0.0f64);
            let n = 300;
            for _ in 0..n {
                let p = random_params_in(&mut rng, lo, hi);
                let mut edges = ArrayVec::new();
                p.panel_edges(0.0, 1.0, &mut edges);
                total += edges.len() - 1;
                max_panels = max_panels.max(edges.len() - 1);
                let err = (p.integrate(1.0) - reference_integrate(&p, 1.0)).hypot();
                worst = worst.max(err);
            }
            println!(
                "{label}: mean panels {:.1}, max {max_panels}, worst error {worst:e}",
                total as f64 / n as f64
            );
        }
    }
}
