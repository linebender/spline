//! Mapping between hyperbeziers and cubic Bézier-style control polygons.
//!
//! A control polygon gives the tangent angles at the two ends, as for a cubic
//! Bézier, and the lengths of the two arms, which set how the curvature is
//! distributed along the curve. Short arms concentrate it toward that end,
//! as a cusp in the limit, and long arms on both ends concentrate it in the
//! interior, as a corner in the limit.
//!
//! Each arm length, relative to the arm of the circular arc with the same
//! tangent angle, determines the value of the denominator quadratic `Q` at
//! that end. Arms of exactly that length give `Q = 1` at both ends, which is
//! an Euler spiral (or a circular arc). Given the denominator, the numerator
//! is then solved so that the curve meets both tangent angles.

use arrayvec::ArrayVec;
use kurbo::{common::GAUSS_LEGENDRE_COEFFS_8, CubicBez, ParamCurve, Vec2};

use crate::hyperbezier::{HyperbezParams, Hyperbezier, MAX_EDGES};

/// Slope of `ln q` against the log of the relative arm length, for arms
/// near that of a circular arc.
///
/// This value matches the cubic Bézier in the small angle limit.
const K: f64 = 2.0;

/// Additional steepening of `ln q` for long arms, so that corner-like shapes
/// are reached at moderate arm lengths.
const CK: f64 = 1.0;

/// Radius of the soft clamp of `ln q` above, leaving room for sharp corners.
const LN_Q_HI: f64 = 5.75;

/// Radius of the soft clamp of `ln q` below.
const LN_Q_LO: f64 = 15.0;

/// Floor of the unclamped `ln q`, so arms can shrink to zero.
const LN_Q_FLOOR: f64 = -60.0;

/// How far the tangent angle may go beyond the range between its values at
/// the ends, before the curve is considered to loop.
const LOOP_BAND: f64 = std::f64::consts::PI + 0.3;

/// The tangent angles and arm lengths of a control polygon.
///
/// These are in the frame of the chord, scaled to unit length: the polygon
/// runs from `(0, 0)` through `(l0 cos th0, l0 sin th0)` and
/// `(1 - l1 cos th1, -l1 sin th1)` to `(1, 0)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Handles {
    /// Tangent angle at the start, relative to the chord.
    pub th0: f64,
    /// Tangent angle at the end, relative to the chord.
    pub th1: f64,
    /// Length of the start arm, relative to the chord.
    pub l0: f64,
    /// Length of the end arm, relative to the chord.
    pub l1: f64,
}

/// Wrap an angle to `[-π, π)`.
fn wrap_angle(th: f64) -> f64 {
    let tau = std::f64::consts::TAU;
    th - tau * ((th + std::f64::consts::PI) / tau).floor()
}

/// The scale of an arm at tangent angle `th` relative to the chord: the
/// inverse of the arm length of a circular arc, as given by the parabola
/// rule.
fn arm_scale(th: f64) -> f64 {
    1.5 * (1.0 + th.cos()).max(1e-12)
}

/// A smooth clamp of `x` to `(-LN_Q_LO, LN_Q_HI)`.
fn soft_clamp(x: f64) -> f64 {
    let x = x.max(LN_Q_FLOOR);
    let r = if x >= 0.0 { LN_Q_HI } else { LN_Q_LO };
    x / (1.0 + (x / r).powi(4)).powf(0.25)
}

/// The inverse of [`soft_clamp`], saturating outside its range.
fn soft_clamp_inv(y: f64) -> f64 {
    let r = if y >= 0.0 { LN_Q_HI } else { LN_Q_LO };
    let w = (y / r).clamp(-1.0 + 1e-12, 1.0 - 1e-12);
    (r * w / (1.0 - w.powi(4)).powf(0.25)).max(LN_Q_FLOOR)
}

/// The value of `ln q` at an end, given the arm length and tangent angle.
pub(crate) fn arm_to_ln_q(l: f64, th: f64) -> f64 {
    let lu = (l * arm_scale(th)).max(1e-26).ln();
    soft_clamp(K * lu + CK * lu.max(0.0).powi(3))
}

/// The arm length, given the value of `ln q` at an end and tangent angle.
fn ln_q_to_arm(ln_q: f64, th: f64) -> f64 {
    let x = soft_clamp_inv(ln_q);
    let mut lu = x / K;
    if x > 0.0 {
        // Solve CK lu³ + K lu = x. The function is convex for lu > 0, and
        // the start is to the right of the root, so Newton converges
        // monotonically.
        for _ in 0..50 {
            let f = (CK * lu * lu + K) * lu - x;
            let step = f / (3.0 * CK * lu * lu + K);
            lu -= step;
            if step <= 1e-15 * lu {
                break;
            }
        }
    }
    lu.exp() / arm_scale(th)
}

impl HyperbezParams {
    /// Create parameters from a control polygon.
    ///
    /// Returns `None` if no curve meeting the tangent angles was found.
    pub fn from_handles(h: Handles) -> Option<Self> {
        let q0 = arm_to_ln_q(h.l0, h.th0).exp();
        let q1 = arm_to_ln_q(h.l1, h.th1).exp();
        Self::from_angles(q0, q1, h.th0, h.th1)
    }

    /// The control polygon of the curve.
    ///
    /// This is the inverse of [`from_handles`](Self::from_handles). The values
    /// of the denominator that no control polygon maps to are reached only
    /// in the limit of zero or infinite arm length; they map to very short or
    /// very long arms.
    pub fn handles(&self) -> Handles {
        let chord_angle = self.integrate(1.0).atan2();
        let th0 = wrap_angle(-chord_angle);
        let th1 = th0 + self.total_turn();
        Handles {
            th0,
            th1,
            l0: ln_q_to_arm(self.q0().ln(), th0),
            l1: ln_q_to_arm(self.q1().ln(), th1),
        }
    }

    /// Create parameters with the given denominator, meeting the given
    /// tangent angles relative to the chord at the start and end.
    ///
    /// The values `q0` and `q1` are of the denominator in the normalized
    /// gauge (see [`new`](Self::new)). The difference `th1 - th0` is the
    /// total turn, so it determines the winding.
    ///
    /// Returns `None` if no solution was found, or the only one found loops,
    /// with the tangent angle in the interior going more than half a turn
    /// beyond its range between the ends. Large values of both `q0` and `q1`
    /// make corner-like curves, which have solutions only for some pairs of
    /// angles.
    pub fn from_angles(q0: f64, q1: f64, th0: f64, th1: f64) -> Option<Self> {
        Self::solve_angles(q0, q1, th0, th1, None).map(|(p, _)| p)
    }

    /// As [`from_angles`](Self::from_angles), but starting from a nearby
    /// solution if one is given, and also returning the chord vector of the
    /// normalized curve.
    pub(crate) fn solve_angles(
        q0: f64,
        q1: f64,
        th0: f64,
        th1: f64,
        near: Option<&HyperbezParams>,
    ) -> Option<(Self, Vec2)> {
        let (r0, r1) = (q0.sqrt(), q1.sqrt());
        let dth = th1 - th0;
        // The numerators with total turn dth form a line, parametrized as
        // (n0, n1) = (dth + x r0, dth - x r1). The tangent angle is then
        // linear in x: θ = dth θ_c + x θ_x, where θ_c is the angle of the
        // circle-like curve with unit numerators and θ_x that of the
        // direction, which has zero total turn.
        let circ = HyperbezParams::new(q0, q1, 1.0, 1.0);
        let dir = HyperbezParams::new(q0, q1, r0, -r1);
        let at = |x: f64| HyperbezParams::new(q0, q1, dth + x * r0, dth - x * r1);
        // Beyond this, the tangent angle's excursion at the inflection is well
        // past the band for loops, so there are no acceptable solutions.
        let x_max = 2.0 * (LOOP_BAND + 2.0 * dth.abs()) / dir.theta(r0 / (r0 + r1));
        let solver = AngleSolver {
            circ,
            dir,
            dth,
            th0,
            x_max,
        };
        // Reject curves that loop around in the interior, with the tangent
        // angle making an excursion of a whole turn.
        let accept = |(x, chord): (f64, Vec2)| {
            let p = at(x);
            if let Some(si) = p.inflection() {
                let ex = p.theta(si);
                if ex < dth.min(0.0) - LOOP_BAND || ex > dth.max(0.0) + LOOP_BAND {
                    return None;
                }
            }
            Some((p, chord))
        };
        if let Some(near) = near {
            // The value of x for the nearby numerators, as a compromise
            // between matching each end.
            let x = 0.5 * ((near.n0() - dth) / r0 + (dth - near.n1()) / r1);
            let mut nodes = Nodes::new(&solver, &at(x));
            if let Some(result) = solver.solve(&mut nodes, &at, x).and_then(accept) {
                return Some(result);
            }
        }
        // The initial guess is the small angle approximation, in which the
        // chord angle is the mean tangent angle. This is accurate enough that
        // Newton iteration rarely fails to converge when there's a solution.
        let mut nodes = Nodes::new(&solver, &at(0.0));
        let (mean_c, mean_x) = nodes
            .nodes
            .iter()
            .fold((0.0, 0.0), |(c, x), n| (c + n.0 * n.1, x + n.0 * n.2));
        let x_lin = (-th0 - dth * mean_c) / mean_x;
        accept(solver.solve(&mut nodes, &at, x_lin)?)
    }
}

/// The one-dimensional problem of [`HyperbezParams::from_angles`].
struct AngleSolver {
    circ: HyperbezParams,
    dir: HyperbezParams,
    dth: f64,
    th0: f64,
    /// Bound on the magnitude of `x`.
    x_max: f64,
}

/// Quadrature nodes, with weight and the two basis tangent angles at each.
struct Nodes {
    nodes: Vec<(f64, f64, f64)>,
    edges: ArrayVec<f64, MAX_EDGES>,
}

impl Nodes {
    /// Nodes for the panels suited to `params`.
    fn new(solver: &AngleSolver, params: &HyperbezParams) -> Self {
        let mut edges = ArrayVec::new();
        params.panel_edges(0.0, 1.0, &mut edges);
        let mut nodes = Vec::with_capacity(8 * edges.len());
        for e in edges.windows(2) {
            let hw = 0.5 * (e[1] - e[0]);
            let c = 0.5 * (e[0] + e[1]);
            for &(wi, xi) in GAUSS_LEGENDRE_COEFFS_8 {
                let s = c + hw * xi;
                nodes.push((hw * wi, solver.circ.theta(s), solver.dir.theta(s)));
            }
        }
        Nodes { nodes, edges }
    }
}

impl AngleSolver {
    /// The error in the start tangent angle, as determined by the chord,
    /// its derivative with respect to `x`, and the chord.
    fn residual(&self, nodes: &Nodes, x: f64) -> Option<(f64, f64, Vec2)> {
        let mut z = Vec2::ZERO;
        let mut dz = Vec2::ZERO;
        for &(w, th_c, th_x) in &nodes.nodes {
            let t = w * Vec2::from_angle(self.dth * th_c + x * th_x);
            z += t;
            dz += th_x * t;
        }
        let len2 = z.hypot2();
        // The derivative of the chord angle is Im(i dz / z).
        (len2 > 1e-24).then(|| (wrap_angle(z.atan2() + self.th0), dz.dot(z) / len2, z))
    }

    /// Newton iteration from `x`, with backtracking so the residual
    /// decreases.
    fn newton(&self, nodes: &Nodes, mut x: f64) -> Option<f64> {
        let (mut r, mut dr, _) = self.residual(nodes, x)?;
        for _ in 0..30 {
            if r.abs() < 1e-13 {
                break;
            }
            let step = -r / dr;
            let mut lambda = 1.0;
            loop {
                if lambda < 1e-4 || !step.is_finite() {
                    return None;
                }
                let x_new = x + lambda * step;
                if x_new.abs() > self.x_max {
                    lambda *= 0.5;
                    continue;
                }
                if let Some((rn, drn, _)) = self.residual(nodes, x_new) {
                    if rn.abs() < r.abs() {
                        x = x_new;
                        (r, dr) = (rn, drn);
                        break;
                    }
                }
                lambda *= 0.5;
            }
        }
        (r.abs() <= 1e-9).then_some(x)
    }

    /// Solve from `x`, refining the quadrature panels until they suit the
    /// solution. Returns `x` and the chord.
    fn solve(
        &self,
        nodes: &mut Nodes,
        at: &impl Fn(f64) -> HyperbezParams,
        mut x: f64,
    ) -> Option<(f64, Vec2)> {
        for _ in 0..4 {
            x = self.newton(nodes, x)?;
            let refined = Nodes::new(self, &at(x));
            let same = refined.edges == nodes.edges;
            *nodes = refined;
            let (r, _, chord) = self.residual(nodes, x)?;
            if same || r.abs() <= 1e-12 {
                return Some((x, chord));
            }
        }
        x = self.newton(nodes, x)?;
        Some((x, self.residual(nodes, x)?.2))
    }
}

impl Hyperbezier {
    /// Create a curve from a control polygon, as for a cubic Bézier.
    ///
    /// The curve runs from `c.p0` to `c.p3`, with tangents in the directions
    /// of the arms, as described in [`HyperbezParams::from_handles`]. When an
    /// arm has zero length, its direction is taken from the next control
    /// point, as for a cubic Bézier.
    ///
    /// Returns `None` if the end points coincide or no curve was found.
    pub fn from_control_polygon(c: CubicBez) -> Option<Self> {
        let chord = c.p3 - c.p0;
        let len = chord.hypot();
        if len == 0.0 || !len.is_finite() {
            return None;
        }
        let first_nonzero = |vs: [Vec2; 3]| vs.into_iter().find(|v| *v != Vec2::ZERO).unwrap();
        let t0 = first_nonzero([c.p1 - c.p0, c.p2 - c.p0, chord]);
        let t1 = first_nonzero([c.p3 - c.p2, c.p3 - c.p1, chord]);
        let angle = chord.atan2();
        let h = Handles {
            th0: wrap_angle(t0.atan2() - angle),
            th1: wrap_angle(t1.atan2() - angle),
            l0: (c.p1 - c.p0).hypot() / len,
            l1: (c.p3 - c.p2).hypot() / len,
        };
        let params = HyperbezParams::from_handles(h)?;
        Some(Hyperbezier::from_points_params(params, c.p0, c.p3))
    }

    /// The control polygon of the curve.
    ///
    /// This is the inverse of [`from_control_polygon`](Self::from_control_polygon),
    /// as described in [`HyperbezParams::handles`].
    pub fn control_polygon(&self) -> CubicBez {
        let h = self.params().handles();
        let (p0, p3) = (self.start(), self.end());
        let chord = p3 - p0;
        let angle = chord.atan2();
        let len = chord.hypot();
        let arm = |th: f64, l: f64| l * len * Vec2::from_angle(angle + th);
        CubicBez::new(p0, p0 + arm(h.th0, h.l0), p3 - arm(h.th1, h.l1), p3)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hyperbezier::tests::Rng;
    use kurbo::Point;

    fn random_handles(rng: &mut Rng) -> Handles {
        Handles {
            th0: rng.range(-2.5, 2.5),
            th1: rng.range(-2.5, 2.5),
            l0: rng.range(0.02, 1.0),
            l1: rng.range(0.02, 1.0),
        }
    }

    fn assert_close(a: f64, b: f64, tol: f64, what: &str) {
        assert!((a - b).abs() <= tol, "{what}: {a} vs {b}");
    }

    #[test]
    fn arm_map_inverse() {
        for th in [0.0, 1.0, -2.5, 3.0] {
            for l in [1e-6, 0.01, 0.1, 0.3, 0.5, 1.0, 2.0, 5.0] {
                let l2 = ln_q_to_arm(arm_to_ln_q(l, th), th);
                assert_close(l2, l, 1e-9 * l, "arm");
            }
        }
        // A circular arc's arm gives q = 1.
        let th = 0.7;
        assert_close(arm_to_ln_q(1.0 / arm_scale(th), th), 0.0, 1e-15, "ln q");
    }

    #[test]
    fn circular_arc() {
        for th in [0.1, 0.5, 1.0, 1.5, 2.5] {
            let l = 1.0 / arm_scale(th);
            let h = Handles {
                th0: th,
                th1: -th,
                l0: l,
                l1: l,
            };
            let p = HyperbezParams::from_handles(h).unwrap();
            let k = -2.0 * th;
            assert_close(p.q0(), 1.0, 1e-12, "q0");
            assert_close(p.curvature(0.0), k, 1e-9, "k0");
            assert_close(p.curvature(1.0), k, 1e-9, "k1");
        }
    }

    #[test]
    fn handles_round_trip() {
        let mut rng = Rng::new(20);
        let mut fails = 0;
        for _ in 0..500 {
            let h = random_handles(&mut rng);
            let Some(p) = HyperbezParams::from_handles(h) else {
                fails += 1;
                continue;
            };
            let h2 = p.handles();
            assert_close(h2.th0, h.th0, 1e-10, "th0");
            assert_close(h2.th1, h.th1, 1e-10, "th1");
            assert_close(h2.l0, h.l0, 1e-9 * h.l0, "l0");
            assert_close(h2.l1, h.l1, 1e-9 * h.l1, "l1");
        }
        assert_eq!(fails, 0);
    }

    #[test]
    fn params_round_trip() {
        let mut rng = Rng::new(21);
        for _ in 0..300 {
            let h = random_handles(&mut rng);
            let p = HyperbezParams::from_handles(h).unwrap();
            let p2 = HyperbezParams::from_handles(p.handles()).unwrap();
            for s in [0.0, 0.3, 1.0] {
                let k = p.curvature(s);
                assert_close(p2.curvature(s), k, 1e-8 * (1.0 + k.abs()), "curvature");
            }
        }
    }

    #[test]
    fn from_angles_meets_angles() {
        let mut rng = Rng::new(22);
        for _ in 0..300 {
            // Larger values of q at both ends make corner-like curves, for
            // which only some pairs of angles have a solution.
            let q0 = rng.range(-8.0, 2.0).exp();
            let q1 = rng.range(-8.0, 2.0).exp();
            let th0 = rng.range(-1.5, 1.5);
            let th1 = rng.range(-1.5, 1.5);
            let p = HyperbezParams::from_angles(q0, q1, th0, th1).unwrap();
            let h = p.handles();
            assert_close(h.th0, th0, 1e-10, "th0");
            assert_close(h.th1, th1, 1e-10, "th1");
            assert_close(p.q0(), q0, 1e-12 * q0, "q0");
        }
    }

    #[test]
    fn control_polygon_round_trip() {
        let mut rng = Rng::new(23);
        for _ in 0..100 {
            let pt = |rng: &mut Rng| Point::new(rng.range(0.0, 100.0), rng.range(0.0, 100.0));
            let c = CubicBez::new(pt(&mut rng), pt(&mut rng), pt(&mut rng), pt(&mut rng));
            let Some(hb) = Hyperbezier::from_control_polygon(c) else {
                continue;
            };
            let c2 = hb.control_polygon();
            for (a, b) in [(c.p0, c2.p0), (c.p1, c2.p1), (c.p2, c2.p2), (c.p3, c2.p3)] {
                assert!((a - b).hypot() < 1e-7, "{c:?} vs {c2:?}");
            }
        }
    }

    /// Dragging a tangent angle through a full turn moves the curve
    /// continuously, without failures.
    #[test]
    fn angle_sweep_continuous() {
        let shape = |p: &HyperbezParams| -> Vec<Vec2> {
            let z = p.integrate(1.0);
            (0..=16)
                .map(|i| {
                    let q = p.integrate(i as f64 / 16.0);
                    Vec2::new(q.dot(z), z.cross(q)) / z.hypot2()
                })
                .collect()
        };
        for (th0, th1, l0, l1) in [
            (0.8, -0.8, 0.4, 0.4),
            (1.2, -0.3, 0.6, 0.15),
            (2.0, -2.0, 0.3, 0.3),
        ] {
            for end in [0, 1] {
                let mut prev: Option<Vec<Vec2>> = None;
                for i in 0..=400 {
                    let th = 3.1 * (2.0 * i as f64 / 400.0 - 1.0);
                    let mut h = Handles { th0, th1, l0, l1 };
                    if end == 0 {
                        h.th0 = th;
                    } else {
                        h.th1 = th;
                    }
                    let p = HyperbezParams::from_handles(h).expect("no solution");
                    let sh = shape(&p);
                    if let Some(prev) = prev {
                        let jump = sh.iter().zip(&prev).map(|(a, b)| (*a - *b).hypot());
                        assert!(jump.fold(0.0, f64::max) < 0.02, "{h:?}");
                    }
                    prev = Some(sh);
                }
            }
        }
    }

    #[test]
    fn zero_length_arm() {
        let c = CubicBez::new((0., 0.), (0., 0.), (80., 40.), (100., 0.));
        let hb = Hyperbezier::from_control_polygon(c).unwrap();
        // The start tangent points toward the second control point.
        let c2 = hb.control_polygon();
        assert!((c2.p1 - c.p0).hypot() < 1e-6, "{c2:?}");
        let angle = hb.tangent_angle(0.0);
        assert!((angle - 0.5f64.atan()).abs() < 1e-9, "{angle}");
    }
}
