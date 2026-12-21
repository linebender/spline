//! An interpolating spline through a sequence of knots, with continuous
//! curvature.
//!
//! The structure follows Aurimas Gasiulis's S9 spline, with each segment a
//! hyperbezier. A tangent angle is chosen at each knot, and each segment is
//! the curve meeting the tangent angles at its ends, with the value of the
//! denominator at each end (its tension) set from those angles. The angles
//! are then adjusted, one knot at a time as in Hobby's spline, until the
//! curvature is continuous at every knot.
//!
//! The solver is shared with [`SplineSpec`](crate::SplineSpec), where some
//! ends of segments have their angle, and possibly their tension, set
//! instead, and the unknown at a knot may be the tension of one end.
//!
//! The rules setting the tension from the angles ([`pole_axis`],
//! [`alignment`] and [`s9_weights`]) are ported from the reference
//! implementation of S9, at <https://github.com/aurimasg/splines>, which
//! carries the following notice:
//!
//! > MIT License
//! >
//! > Copyright (c) 2026 Aurimas Gasiulis
//! >
//! > Permission is hereby granted, free of charge, to any person obtaining a
//! > copy of this software and associated documentation files (the
//! > "Software"), to deal in the Software without restriction, including
//! > without limitation the rights to use, copy, modify, merge, publish,
//! > distribute, sublicense, and/or sell copies of the Software, and to
//! > permit persons to whom the Software is furnished to do so, subject to
//! > the following conditions:
//! >
//! > The above copyright notice and this permission notice shall be included
//! > in all copies or substantial portions of the Software.
//! >
//! > THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//! > OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//! > MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
//! > IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
//! > CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
//! > TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//! > SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

use std::f64::consts::PI;

use kurbo::{BezPath, ParamCurve, Point, Vec2};

use crate::{HyperbezParams, Hyperbezier};

/// Gain of the map from S9 weight to hyperbezier tension. Larger values
/// make tighter knots.
const TENSION_GAIN: f64 = 3.0;

/// Margin kept from the ends of the range of each knot's tangent angle.
const ANGLE_MARGIN: f64 = 1e-4;

/// Maximum number of sweeps over the knots.
const MAX_SWEEPS: usize = 40;

/// The sweeps stop when no knot's angle changes by more than this.
const CONVERGED: f64 = 1e-10;

/// Maximum number of Newton iterations for all the angles at once.
const MAX_NEWTON: usize = 20;

/// Newton iteration stops when the largest jump in curvature at a knot,
/// relative as in [`Spline::residual`], is below this.
const NEWTON_CONVERGED: f64 = 1e-12;

/// Sweeps hand off to Newton iteration once no angle changes by more than
/// this.
const NEWTON_HANDOFF: f64 = 0.1;

/// Maximum number of handoffs to Newton iteration.
const MAX_NEWTON_TRIES: usize = 3;

/// Newton iteration that stalls is still accepted below this error.
const NEWTON_STALLED: f64 = 1e-9;

/// The range of the adjustment to `ln q` from its S9 value, at an automatic
/// end where the tension is solved for continuous curvature.
const TENSION_LO: f64 = -2.0;
const TENSION_HI: f64 = 1.5;

/// The fraction of the change in a tension taken in each sweep.
const TENSION_DAMPING: f64 = 0.5;

/// The sweeps stop after this many without reducing the error.
const MAX_STALLED_SWEEPS: usize = 4;

/// The largest change in any unknown in one Newton step.
const MAX_NEWTON_STEP: f64 = 0.5;

/// Wrap an angle to `[-π, π]`.
pub(crate) fn wrap(th: f64) -> f64 {
    th - 2.0 * PI * (th / (2.0 * PI)).round()
}

/// The S9 pole axis, an offset of the direction of best alignment, given
/// the angle of the tangent at the other end of a segment.
fn pole_axis(beta: f64) -> f64 {
    const K: f64 = 0.3;
    let b2 = 2.0 * beta;
    0.5 * ((1.0 + K) / (2.0 * K) * (K * b2.sin() / (1.0 + K * b2.cos())).atan()).sinh()
}

/// How well the tangent at one end of a segment aligns with the chord,
/// given the angles at both ends.
fn alignment(alpha: f64, beta: f64) -> f64 {
    const T: f64 = 0.9;
    (T * (alpha - pole_axis(beta)).cos()).tanh() / T.tanh()
}

/// The S9 weights at the start and end of a segment, in `(0, 1]`, given the
/// tangent angles at the start and end, relative to the chord.
///
/// Both angles are measured in the same rotational sense from the chord,
/// with `beta` the angle from the end tangent to the chord.
fn s9_weights(alpha: f64, beta: f64) -> (f64, f64) {
    let aw = |x: f64| x.abs().powf(2.8).max(1.7e-10);
    let s = aw(alignment(alpha, beta));
    let e = aw(alignment(beta, alpha));
    let mid = 2.0 - s * e;
    (s / mid, e / mid)
}

/// The tension at an end of a segment, as the value of its denominator in
/// the gauge where the middle Bernstein coefficient is 1, given the S9
/// weight there.
///
/// This tends to 1 (an Euler spiral) for well aligned tangents, and toward
/// 0 (a cusp) for poorly aligned ones.
fn tension(w: f64) -> f64 {
    (TENSION_GAIN * w).tanh() / TENSION_GAIN.tanh()
}

/// A solved segment, in the frame of its chord.
#[derive(Clone, Copy)]
pub(crate) struct Segment {
    pub(crate) params: HyperbezParams,
    /// Curvature at the start and end, for a chord of unit length.
    k0: f64,
    k1: f64,
}

/// The rule for the value of the denominator at one end of a segment, in
/// the normalized gauge.
#[derive(Clone, Copy)]
enum Tension {
    /// From the S9 rules.
    S9,
    /// The S9 value, scaled by a factor.
    Scaled(f64),
    /// A fixed value.
    Fixed(f64),
}

impl Tension {
    /// Move toward the S9 value (for a scaled tension) or 1 (for a fixed
    /// one), in log space, keeping the fraction `f` of the difference.
    fn relax(self, f: f64) -> Self {
        match self {
            Tension::S9 => Tension::S9,
            Tension::Scaled(s) => Tension::Scaled(s.powf(f)),
            Tension::Fixed(q) => Tension::Fixed(q.powf(f)),
        }
    }

    fn apply(self, s9: f64) -> f64 {
        match self {
            Tension::S9 => s9,
            Tension::Scaled(f) => s9 * f,
            Tension::Fixed(q) => q,
        }
    }
}

impl Segment {
    /// Solve the segment with tangent angles `alpha` at the start and `beta`
    /// at the end, as for [`s9_weights`], and the given rules for the values
    /// of the denominator there, optionally starting from a nearby solution.
    ///
    /// If `check` is set, segments that wind around or are very long for
    /// their chord are rejected, which keeps the solve for the knot angles
    /// to well shaped curves.
    fn solve(
        alpha: f64,
        beta: f64,
        q0: Tension,
        q1: Tension,
        near: Option<&Segment>,
        check: bool,
    ) -> Option<Self> {
        let (q0, q1) = match (q0, q1) {
            (Tension::Fixed(q0), Tension::Fixed(q1)) => (q0, q1),
            _ => {
                let (w0, w1) = s9_weights(alpha, beta);
                let denom = HyperbezParams::from_bernstein(tension(w0), 1.0, tension(w1), 0.0, 0.0);
                (q0.apply(denom.q0()), q1.apply(denom.q1()))
            }
        };
        let (params, chord) =
            HyperbezParams::solve_angles(q0, q1, alpha, -beta, near.map(|s| &s.params))?;
        // The ratio of chord to arc length.
        let ratio = chord.hypot();
        // Reject segments that wind around, with the tangent more than a
        // half turn from the chord, or that are very long for their chord.
        if check {
            if ratio <= 0.3 {
                return None;
            }
            if let Some(si) = params.inflection() {
                if (alpha + params.theta(si)).abs() > PI {
                    return None;
                }
            }
        }
        Some(Segment {
            params,
            k0: params.curvature(0.0) * ratio,
            k1: params.curvature(1.0) * ratio,
        })
    }

    /// Solve a segment whose angles are all set, without the checks of
    /// [`solve`](Self::solve). Where the tensions given have no solution,
    /// bring them toward their S9 values or an Euler spiral until there is
    /// one.
    fn solve_relaxed(alpha: f64, beta: f64, q0: Tension, q1: Tension) -> Option<Self> {
        [1.0, 0.75, 0.5, 0.25, 0.0]
            .iter()
            .find_map(|&f| Segment::solve(alpha, beta, q0.relax(f), q1.relax(f), None, false))
            .or_else(|| {
                let euler = Tension::Fixed(1.0);
                Segment::solve(alpha, beta, euler, euler, None, false)
            })
    }
}

/// An interpolating spline.
#[derive(Clone, Debug)]
pub struct Spline {
    knots: Vec<Point>,
    closed: bool,
    /// Tangent angles at the knots, kept as a starting point for the next
    /// solve.
    angles: Vec<f64>,
    segments: Vec<Hyperbezier>,
    residual: f64,
}

impl Spline {
    /// Create a spline through the given knots.
    ///
    /// A closed spline has a segment from the last knot back to the first.
    /// With fewer than three knots, it's treated as open. Call [`solve`](Self::solve) to compute
    /// the curve.
    pub fn new(knots: Vec<Point>, closed: bool) -> Self {
        Spline {
            knots,
            closed,
            angles: vec![],
            segments: vec![],
            residual: f64::INFINITY,
        }
    }

    /// The knots.
    pub fn knots(&self) -> &[Point] {
        &self.knots
    }

    /// Move a knot.
    ///
    /// The next solve starts from the current solution, which is usually
    /// faster when the knot moves only a little, as when dragging it.
    pub fn set_knot(&mut self, i: usize, p: Point) {
        self.knots[i] = p;
    }

    /// Replace the knots.
    pub fn set_knots(&mut self, knots: Vec<Point>) {
        if knots.len() != self.knots.len() {
            self.angles.clear();
        }
        self.knots = knots;
    }

    /// Whether the spline is closed.
    pub fn is_closed(&self) -> bool {
        self.closed
    }

    /// The segments of the last solve, from each knot to the next.
    ///
    /// This is empty if the last solve failed.
    pub fn segments(&self) -> &[Hyperbezier] {
        &self.segments
    }

    /// The tangent angles at the knots, from the last solve.
    pub fn angles(&self) -> &[f64] {
        &self.angles
    }

    /// The largest relative jump in curvature at a knot, from the last solve.
    ///
    /// Each jump is relative to the sum of the magnitudes of the curvatures
    /// on either side, plus the inverse of the shorter adjacent chord.
    pub fn residual(&self) -> f64 {
        self.residual
    }

    /// Solve for the curve through the knots.
    ///
    /// Returns `false` if some segment couldn't be solved, as when two
    /// adjacent knots coincide. Starting from the previous solution can
    /// occasionally stall where starting afresh would not, so this retries
    /// from scratch when that happens.
    pub fn solve(&mut self) -> bool {
        let warm = self.angles.len() == self.knots.len();
        if self.solve_from_current() && self.residual <= 1e-6 || !warm {
            return !self.segments.is_empty();
        }
        let (angles, segments, residual) =
            (self.angles.clone(), self.segments.clone(), self.residual);
        self.angles.clear();
        if self.solve_from_current() && self.residual < residual {
            return true;
        }
        if !segments.is_empty() {
            (self.angles, self.segments, self.residual) = (angles, segments, residual);
        }
        !self.segments.is_empty()
    }

    fn solve_from_current(&mut self) -> bool {
        self.segments.clear();
        self.residual = f64::INFINITY;
        let n = self.knots.len();
        let closed = self.closed && n >= 3;
        let n_seg = if closed { n } else { n.saturating_sub(1) };
        let specs = (0..n_seg)
            .map(|j| {
                let start = if closed || j > 0 {
                    End::Knot
                } else {
                    End::Free
                };
                let end = if closed || j + 1 < n_seg {
                    End::Knot
                } else {
                    End::Free
                };
                SegSpec::Curve(start, end)
            })
            .collect();
        let Some(mut solver) = Solver::new(&self.knots, closed, specs) else {
            self.angles.clear();
            return false;
        };
        let warm = self.angles.len() == n;
        solver.solve(warm.then_some(&self.angles[..]));
        self.angles = (0..n).map(|i| solver.knot_angle(i)).collect();
        let Some(segments) = solver.segments.iter().copied().collect::<Option<Vec<_>>>() else {
            return false;
        };
        if solver.inexact() {
            return false;
        }
        self.residual = solver.residual();
        self.segments = segments
            .iter()
            .enumerate()
            .map(|(j, s)| {
                Hyperbezier::from_points_params(s.params, self.knots[j], self.knots[(j + 1) % n])
            })
            .collect();
        true
    }

    /// Render the spline to a Bézier path, to the given accuracy.
    pub fn render(&self, accuracy: f64) -> BezPath {
        let mut path = BezPath::new();
        if let Some(first) = self.segments.first() {
            path.move_to(first.start());
            for seg in &self.segments {
                seg.render_extend(accuracy, &mut path);
            }
            if self.closed && self.knots.len() >= 3 {
                path.close_path();
            }
        }
        path
    }
}

/// How the tangent angle and the tension are set at one end of a curve
/// segment.
///
/// Angles are world tangent angles, and tensions are `ln q` with `q` the
/// value of the denominator at that end, in the normalized gauge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum End {
    /// The angle is the unknown at the knot, and the tension is from the S9
    /// rules.
    Knot,
    /// A fixed angle, with the tension from the S9 rules.
    Angle(f64),
    /// A fixed angle and tension, as from a control handle.
    Handle { angle: f64, ln_q: f64 },
    /// A fixed angle, with the tension the S9 value adjusted by the unknown
    /// at the knot, which is added to `ln q`.
    Tension(f64),
    /// The angle is set from that at the other end by the S9 end rule, and
    /// the tension is from the S9 rules.
    Free,
}

impl End {
    /// Whether this end depends on the unknown at its knot.
    fn uses_unknown(self) -> bool {
        matches!(self, End::Knot | End::Tension(_))
    }
}

/// The specification of one segment for [`Solver`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum SegSpec {
    Line,
    Curve(End, End),
}

/// The kind of unknown at a knot.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Unknown {
    None,
    /// The tangent angle, with automatic ends on both sides.
    Angle,
    /// The tension of the automatic end on one side, when the angle is set
    /// by a handle on the other.
    Tension,
}

/// A straight segment.
const LINE: Segment = Segment {
    params: HyperbezParams::LINE,
    k0: 0.0,
    k1: 0.0,
};

/// The state of the solve for the unknowns at the knots.
///
/// There is at most one unknown at each knot, and the equation for it is
/// that the curvature is continuous there.
pub(crate) struct Solver {
    n: usize,
    closed: bool,
    /// Chord angle and length of each segment.
    ang: Vec<f64>,
    len: Vec<f64>,
    specs: Vec<SegSpec>,
    unknown: Vec<Unknown>,
    /// The unknown at each knot: a tangent angle or a tension. Values at
    /// knots without an unknown are unused.
    pub(crate) x: Vec<f64>,
    pub(crate) segments: Vec<Option<Segment>>,
    /// World angles of the [`End::Free`] ends of each segment, held fixed
    /// during a sweep when `frozen` is set.
    free: Vec<[f64; 2]>,
    frozen: bool,
    inexact: bool,
    /// The tension rule for curve segments with no unknown angle.
    pub(crate) fixed_tension: FixedTension,
}

/// The tension rule for the automatic ends of curve segments whose angles
/// are all fixed: those with no automatic smooth point at either end.
///
/// This is an experiment, to compare the two rules.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FixedTension {
    /// The S9 rules, as for segments whose angles are solved for.
    #[default]
    S9,
    /// The denominator is 1 at both ends, in the normalized gauge, as for
    /// an Euler spiral. A tension solved for at a smooth point next to a
    /// placed handle is an offset from 1.
    Euler,
}

impl Solver {
    /// Set up the solve, with one spec per segment: `knots.len()` of them if
    /// closed, one fewer if not.
    ///
    /// Returns `None` if two adjacent knots coincide, or a segment with both
    /// ends set by handles has no solution.
    pub(crate) fn new(knots: &[Point], closed: bool, specs: Vec<SegSpec>) -> Option<Self> {
        let n = knots.len();
        let n_seg = specs.len();
        if n < 2 || n_seg != if closed { n } else { n - 1 } {
            return None;
        }
        let mut ang = Vec::with_capacity(n_seg);
        let mut len = Vec::with_capacity(n_seg);
        for j in 0..n_seg {
            let d: Vec2 = knots[(j + 1) % n] - knots[j];
            if d.hypot() <= 1e-9 || !d.hypot().is_finite() {
                return None;
            }
            ang.push(d.atan2());
            len.push(d.hypot());
        }
        let mut solver = Solver {
            n,
            closed,
            ang,
            len,
            specs,
            unknown: vec![Unknown::None; n],
            x: vec![0.0; n],
            segments: vec![None; n_seg],
            free: vec![[0.0; 2]; n_seg],
            frozen: false,
            inexact: false,
            fixed_tension: FixedTension::S9,
        };
        for i in 0..n {
            let (Some(jp), Some(jn)) = (solver.seg_before(i), solver.seg_after(i)) else {
                continue;
            };
            let (SegSpec::Curve(_, before), SegSpec::Curve(after, _)) =
                (solver.specs[jp], solver.specs[jn])
            else {
                continue;
            };
            solver.unknown[i] = match (before, after) {
                (End::Knot, End::Knot) => Unknown::Angle,
                (End::Tension(_), _) | (_, End::Tension(_)) => Unknown::Tension,
                _ => Unknown::None,
            };
        }
        for j in 0..n_seg {
            match solver.specs[j] {
                SegSpec::Line => solver.segments[j] = Some(LINE),
                SegSpec::Curve(End::Handle { .. }, End::Handle { .. }) => {
                    // Fixed by its handles.
                    let (alpha, beta, q0, q1) = solver.end_params(j);
                    solver.segments[j] = Some(Segment::solve_relaxed(alpha, beta, q0, q1)?);
                }
                _ => (),
            }
        }
        Some(solver)
    }

    fn n_seg(&self) -> usize {
        self.ang.len()
    }

    /// The segment ending at knot `i`, if any.
    fn seg_before(&self, i: usize) -> Option<usize> {
        (self.closed || i > 0).then(|| (i + self.n_seg() - 1) % self.n_seg())
    }

    /// The segment starting at knot `i`, if any.
    fn seg_after(&self, i: usize) -> Option<usize> {
        (i < self.n_seg()).then_some(i)
    }

    /// The kinds of unknowns at the knots.
    pub(crate) fn unknowns(&self) -> &[Unknown] {
        &self.unknown
    }

    /// The tangent angles of curve segment `j`, relative to the chord, as for
    /// [`s9_weights`], and the rules for the values of the denominator at its
    /// ends.
    fn end_params(&self, j: usize) -> (f64, f64, Tension, Tension) {
        let k = (j + 1) % self.n;
        let SegSpec::Curve(start, end) = self.specs[j] else {
            return (0.0, 0.0, Tension::S9, Tension::S9);
        };
        let angle = |e: End, i: usize, side: usize| match e {
            End::Knot => Some(self.x[i]),
            End::Angle(a) | End::Handle { angle: a, .. } | End::Tension(a) => Some(a),
            End::Free => self.frozen.then(|| self.free[j][side]),
        };
        let euler =
            self.fixed_tension == FixedTension::Euler && start != End::Knot && end != End::Knot;
        let q = |e: End, i: usize| match e {
            End::Handle { ln_q, .. } => Tension::Fixed(ln_q.exp()),
            End::Tension(_) if euler => Tension::Fixed(self.x[i].exp()),
            End::Tension(_) => Tension::Scaled(self.x[i].exp()),
            _ if euler => Tension::Fixed(1.0),
            _ => Tension::S9,
        };
        let alpha = angle(start, j, 0).map(|a| wrap(a - self.ang[j]));
        let beta = angle(end, k, 1).map(|a| wrap(self.ang[j] - a));
        let (alpha, beta) = match (alpha, beta) {
            (Some(a), Some(b)) => (a, b),
            (Some(a), None) => (a, 0.5 * (2.0 * a).sin()),
            (None, Some(b)) => (0.5 * (2.0 * b).sin(), b),
            (None, None) => (0.0, 0.0),
        };
        (alpha, beta, q(start, j), q(end, k))
    }

    /// Solve segment `j` for the current unknowns.
    fn solve_segment(&self, j: usize) -> Option<Segment> {
        match self.specs[j] {
            SegSpec::Line => Some(LINE),
            SegSpec::Curve(End::Handle { .. }, End::Handle { .. }) => self.segments[j],
            SegSpec::Curve(start, end) => {
                let (alpha, beta, q0, q1) = self.end_params(j);
                let near = self.segments[j].as_ref();
                if start == End::Knot || end == End::Knot {
                    Segment::solve(alpha, beta, q0, q1, near, true)
                } else {
                    // The angles are all set, so there's no search to steer.
                    Segment::solve(alpha, beta, q0, q1, near, false)
                        .or_else(|| Segment::solve_relaxed(alpha, beta, q0, q1))
                }
            }
        }
    }

    /// The world tangent angle at knot `i`, for the current unknowns.
    pub(crate) fn knot_angle(&self, i: usize) -> f64 {
        match self.seg_after(i) {
            Some(j) => self.ang[j] + self.end_params(j).0,
            None => {
                let j = self.n_seg() - 1;
                self.ang[j] - self.end_params(j).1
            }
        }
    }

    /// Set the held angles of the free ends from the current unknowns.
    fn update_free(&mut self) {
        self.frozen = false;
        for j in 0..self.n_seg() {
            let (alpha, beta, _, _) = self.end_params(j);
            self.free[j] = [self.ang[j] + alpha, self.ang[j] - beta];
        }
    }

    /// Solve for the unknowns, starting from the given values, or afresh.
    pub(crate) fn solve(&mut self, warm: Option<&[f64]>) {
        if warm.is_some() || !self.unknown.contains(&Unknown::Tension) {
            self.solve_from(warm);
            return;
        }
        // Afresh, first solve the angles with the tensions at their S9
        // values, which gives a good start for solving all the unknowns.
        let unknown = self.unknown.clone();
        for u in &mut self.unknown {
            if *u == Unknown::Tension {
                *u = Unknown::None;
            }
        }
        self.solve_from(None);
        self.unknown = unknown;
        let (x, resid) = (self.x.clone(), self.consistent_residual());
        self.solve_from(Some(&x));
        if self.consistent_residual() > resid {
            self.x = x;
            self.finish_segments();
        }
    }

    fn solve_from(&mut self, warm: Option<&[f64]>) {
        let n = self.n;
        match warm {
            Some(x) => self.x.copy_from_slice(x),
            None => {
                // Bisect the chord angles at each knot.
                for i in 0..n {
                    if self.unknown[i] == Unknown::Angle {
                        let a = self.ang[self.seg_before(i).unwrap()];
                        self.x[i] = a + 0.5 * wrap(self.ang[i % self.n_seg()] - a);
                    }
                }
                // Start tensions at the S9 values.
                for i in 0..n {
                    if self.unknown[i] == Unknown::Tension {
                        self.x[i] = 0.0;
                    }
                }
            }
        }
        // Newton iteration converges much faster, but from a poor start it
        // can head for an unintended solution, so in that case fall back to
        // adjusting the knots one at a time until close.
        if self.solve_newton() {
            return;
        }
        // The sweeps hold the angles of free ends fixed, updating them only
        // after each sweep, as in S9.
        let mut newton_tries = 0;
        // Where the curvature can't be continuous everywhere, the sweeps may
        // not settle, so keep the best state seen.
        let mut best: Option<(f64, Vec<f64>)> = None;
        let mut since_best = 0;
        for _ in 0..MAX_SWEEPS {
            self.update_free();
            self.frozen = true;
            let mut change: f64 = 0.0;
            for i in 0..n {
                if self.unknown[i] != Unknown::None {
                    change = change.max(self.solve_knot(i));
                }
            }
            self.frozen = false;
            if change < CONVERGED {
                best = None;
                break;
            }
            if change < NEWTON_HANDOFF && newton_tries < MAX_NEWTON_TRIES {
                newton_tries += 1;
                if self.solve_newton() {
                    return;
                }
            }
            let resid = self.consistent_residual();
            if best.as_ref().is_none_or(|(r, _)| resid < *r) {
                best = Some((resid, self.x.clone()));
                since_best = 0;
            } else {
                since_best += 1;
                if since_best >= MAX_STALLED_SWEEPS {
                    break;
                }
            }
        }
        if let Some((resid, x)) = best {
            if resid < self.consistent_residual() {
                self.x = x;
            }
        }
        self.finish_segments();
    }

    /// Make the segments consistent with the final unknowns. A segment with
    /// no acceptable solution there is solved without the checks. Failing
    /// that, it keeps an earlier solution if it has one, or is straight, and
    /// the solve is marked as inexact.
    fn finish_segments(&mut self) {
        self.inexact = false;
        for j in 0..self.n_seg() {
            let (alpha, beta, q0, q1) = self.end_params(j);
            let seg = self
                .solve_segment(j)
                .or_else(|| Segment::solve_relaxed(alpha, beta, q0, q1));
            self.inexact |= seg.is_none();
            self.segments[j] = Some(seg.or(self.segments[j]).unwrap_or(LINE));
        }
    }

    /// Whether some segment had no solution for the final unknowns, so that
    /// it doesn't meet the tangents at its ends.
    pub(crate) fn inexact(&self) -> bool {
        self.inexact
    }

    /// The residual after solving all the segments for the current
    /// unknowns, or infinity if some segment has no solution.
    fn consistent_residual(&mut self) -> f64 {
        match self.knot_errors() {
            Some(_) => self.residual(),
            None => f64::INFINITY,
        }
    }

    /// The range of the unknown at knot `i`, as a center and the ends.
    ///
    /// For an angle, this is the range for which both adjacent segments stay
    /// well aligned, given the angles at their other ends.
    fn range(&self, i: usize) -> Option<(f64, f64, f64)> {
        match self.unknown[i] {
            Unknown::None => None,
            Unknown::Tension => Some((0.5 * (TENSION_LO + TENSION_HI), TENSION_LO, TENSION_HI)),
            Unknown::Angle => {
                let (jp, jn) = (self.seg_before(i)?, self.seg_after(i)?);
                let lo_axis = self.ang[jp] - pole_axis(self.end_params(jp).0);
                let hi_axis = self.ang[jn] + pole_axis(self.end_params(jn).1);
                let diff = wrap(hi_axis - lo_axis);
                let axis = lo_axis + 0.5 * diff;
                let half = 0.5 * (PI - diff.abs());
                (half >= 2.0 * ANGLE_MARGIN).then_some((
                    axis,
                    axis - half + ANGLE_MARGIN,
                    axis + half - ANGLE_MARGIN,
                ))
            }
        }
    }

    /// Bring a value of the unknown at knot `i` into its range, wrapping
    /// angles to the turn around the center.
    fn clamp(&self, i: usize, x: f64, (axis, lo, hi): (f64, f64, f64)) -> f64 {
        match self.unknown[i] {
            Unknown::Angle => (axis + wrap(x - axis)).clamp(lo, hi),
            _ => x.clamp(lo, hi),
        }
    }

    /// If the unknown at knot `i` is a tension at an end of its range, which
    /// end, as -1 or 1.
    fn at_bound(&self, i: usize) -> Option<f64> {
        (self.unknown[i] == Unknown::Tension
            && (self.x[i] <= TENSION_LO || self.x[i] >= TENSION_HI))
            .then(|| if self.x[i] <= TENSION_LO { -1.0 } else { 1.0 })
    }

    /// The jump in curvature at knot `i`, for the current segments, and its
    /// scale as in [`Spline::residual`].
    fn jump(&self, i: usize) -> Option<(f64, f64)> {
        let (jp, jn) = (self.seg_before(i)?, self.seg_after(i)?);
        let (sp, sn) = (self.segments[jp]?, self.segments[jn]?);
        let (ka, kb) = (sn.k0 / self.len[jn], sp.k1 / self.len[jp]);
        let scale = ka.abs() + kb.abs() + 1.0 / self.len[jn].min(self.len[jp]);
        Some((ka - kb, scale))
    }

    /// Adjust the unknown at knot `i` so the curvature is continuous there,
    /// returning the change in it.
    fn solve_knot(&mut self, i: usize) -> f64 {
        let (Some(jp), Some(jn)) = (self.seg_before(i), self.seg_after(i)) else {
            return 0.0;
        };
        let Some(range) = self.range(i) else {
            return 0.0;
        };
        let (axis, lo, hi) = range;
        let old = self.x[i];
        let f = |s: &mut Self, x: f64| -> Option<(f64, Segment, Segment)> {
            s.x[i] = x;
            let sp = s.solve_segment(jp)?;
            let sn = s.solve_segment(jn)?;
            Some((sn.k0 / s.len[jn] - sp.k1 / s.len[jp], sp, sn))
        };
        let mut a = self.clamp(i, old, range);
        let mut fa = f(self, a);
        if fa.is_none() {
            match self.unknown[i] {
                Unknown::Angle => {
                    a = axis;
                    fa = f(self, a);
                }
                _ => {
                    // Back off toward the S9 value, which usually has a
                    // solution.
                    for _ in 0..6 {
                        a *= 0.5;
                        fa = f(self, a);
                        if fa.is_some() {
                            break;
                        }
                    }
                    if fa.is_none() {
                        a = 0.0;
                        fa = f(self, a);
                    }
                }
            }
        }
        let Some((mut fa, sp, sn)) = fa else {
            self.x[i] = old;
            return 0.0;
        };
        // The jump decreases with the angle. For a tension, estimate the
        // direction from a nearby value.
        let slope = match self.unknown[i] {
            Unknown::Angle => -1.0,
            _ => {
                let h = if a + 1e-4 <= hi { 1e-4 } else { -1e-4 };
                match f(self, a + h) {
                    Some((fh, ..)) => (fh - fa) * h.signum(),
                    None => -1.0,
                }
            }
        };
        let mut best = (a, fa, sp, sn);
        let mut keep = |x: f64, (fx, sp, sn): (f64, Segment, Segment)| {
            if fx.abs() < best.1.abs() {
                best = (x, fx, sp, sn);
            }
        };
        if fa.abs() > 1e-12 {
            // Bracket outward from the current value, with growing steps.
            let dir = -fa.signum() * slope.signum();
            let mut step = 1e-3;
            let mut bracket = None;
            for _ in 0..14 {
                let x = (a + dir * step).clamp(lo, hi);
                let at_end = x == lo || x == hi;
                let Some(r) = f(self, x) else {
                    step *= 0.5;
                    if step < 1e-7 {
                        break;
                    }
                    continue;
                };
                keep(x, r);
                if r.0 * fa <= 0.0 {
                    bracket = Some((x, r.0));
                    break;
                }
                (a, fa) = (x, r.0);
                step *= 4.0;
                if at_end {
                    break;
                }
            }
            // Refine by the Illinois method.
            if let Some((mut b, mut fb)) = bracket {
                for _ in 0..40 {
                    if (b - a).abs() <= 1e-12 {
                        break;
                    }
                    let mut x = (a * fb - b * fa) / (fb - fa);
                    if !(x > a.min(b) && x < a.max(b)) {
                        x = 0.5 * (a + b);
                    }
                    let r = match f(self, x) {
                        Some(r) => r,
                        None => {
                            x = 0.5 * (a + b);
                            match f(self, x) {
                                Some(r) => r,
                                None => break,
                            }
                        }
                    };
                    keep(x, r);
                    let fx = r.0;
                    if fx.abs() < 1e-11 {
                        break;
                    }
                    if fx * fb < 0.0 {
                        (a, fa) = (b, fb);
                    } else {
                        fa *= 0.5;
                    }
                    (b, fb) = (x, fx);
                }
            }
        }
        let (x, _, sp, sn) = best;
        if self.unknown[i] == Unknown::Tension {
            // A tension is often strongly coupled to the angle at the other
            // end of its segment, so damp its changes, which keeps the sweeps
            // from oscillating.
            let x = old.clamp(lo, hi) + TENSION_DAMPING * (x - old.clamp(lo, hi));
            self.x[i] = x;
            self.segments[jp] = self.solve_segment(jp).or(Some(sp));
            self.segments[jn] = self.solve_segment(jn).or(Some(sn));
            return (x - old).abs();
        }
        self.x[i] = x;
        self.segments[jp] = Some(sp);
        self.segments[jn] = Some(sn);
        wrap(x - old).abs()
    }

    /// Solve all the segments for the current unknowns, and return the jump
    /// in curvature at each knot, with its scale, as `(0, 1)` at knots
    /// without an unknown.
    fn knot_errors(&mut self) -> Option<Vec<(f64, f64)>> {
        for j in 0..self.n_seg() {
            self.segments[j] = Some(self.solve_segment(j)?);
        }
        (0..self.n)
            .map(|i| match self.unknown[i] {
                Unknown::None => Some((0.0, 1.0)),
                _ => self.jump(i),
            })
            .collect()
    }

    /// Try to solve for all the unknowns at once, by Newton iteration.
    ///
    /// The jump in curvature at each knot depends only on the unknowns there
    /// and at the two neighboring knots, so the Jacobian is tridiagonal
    /// (cyclic for a closed spline). It's estimated by finite differences.
    ///
    /// Returns `false`, restoring the starting state, if this doesn't converge
    /// to a solution with every angle within its range.
    fn solve_newton(&mut self) -> bool {
        if self.unknown.iter().all(|u| *u == Unknown::None) {
            return self.knot_errors().is_some();
        }
        let (x0, segments0) = (self.x.clone(), self.segments.clone());
        let converged = self.newton_iterate() && self.in_ranges();
        if !converged {
            (self.x, self.segments) = (x0, segments0);
        }
        converged
    }

    /// Whether every angle is within its range.
    fn in_ranges(&self) -> bool {
        (0..self.n).all(|i| {
            self.unknown[i] != Unknown::Angle
                || self.range(i).is_some_and(|(axis, lo, hi)| {
                    (lo..=hi).contains(&(axis + wrap(self.x[i] - axis)))
                })
        })
    }

    fn newton_iterate(&mut self) -> bool {
        const H: f64 = 1e-7;
        let n = self.n;
        let Some(mut err) = self.knot_errors() else {
            return false;
        };
        // The error, leaving out tensions held at the ends of their ranges.
        let norm = |e: &[(f64, f64)], held: &[bool]| {
            e.iter().zip(held).fold(
                0.0f64,
                |a, ((x, sc), h)| if *h { a } else { a.max(x.abs() / sc) },
            )
        };
        for _ in 0..MAX_NEWTON {
            // Derivatives of the end curvatures of each segment, with respect
            // to the unknowns at its start and end knots.
            let mut d = Vec::with_capacity(self.n_seg());
            for j in 0..self.n_seg() {
                let base = self.segments[j].unwrap();
                let (i0, i1) = (j, (j + 1) % n);
                let mut dk = [0.0; 4];
                if let SegSpec::Curve(start, end) = self.specs[j] {
                    let inv = 1.0 / (H * self.len[j]);
                    for (side, (end, i)) in [(start, i0), (end, i1)].into_iter().enumerate() {
                        if !end.uses_unknown() {
                            continue;
                        }
                        let old = self.x[i];
                        self.x[i] = old + H;
                        let s = self.solve_segment(j);
                        self.x[i] = old;
                        let s = match s {
                            Some(s) => s,
                            None => return false,
                        };
                        dk[2 * side] = (s.k0 - base.k0) * inv;
                        dk[2 * side + 1] = (s.k1 - base.k1) * inv;
                    }
                }
                d.push(dk);
            }
            // The rows of the Jacobian: below, on and above the diagonal.
            // Rows are scaled to the errors' scales, to keep them comparable.
            let (mut sub, mut diag, mut sup) = (vec![0.0; n], vec![1.0; n], vec![0.0; n]);
            let mut rhs = vec![0.0; n];
            let mut held = vec![false; n];
            for i in 0..n {
                if self.unknown[i] == Unknown::None {
                    held[i] = true;
                    continue;
                }
                let (jp, jn) = (self.seg_before(i).unwrap(), i % self.n_seg());
                let sc = 1.0 / err[i].1;
                let [_, dk1_start, _, dk1_end] = d[jp];
                let [dk0_start, _, dk0_end, _] = d[jn];
                let dg = (dk0_start - dk1_end) * sc;
                // A tension at the end of its range stays there if Newton
                // would take it further out.
                if let Some(side) = self.at_bound(i) {
                    if -err[i].0 * sc / dg * side >= 0.0 {
                        held[i] = true;
                        continue;
                    }
                }
                sub[i] = -dk1_start * sc;
                diag[i] = dg;
                sup[i] = dk0_end * sc;
                rhs[i] = -err[i].0 * sc;
            }
            let e_norm = norm(&err, &held);
            if e_norm < NEWTON_CONVERGED {
                return true;
            }
            let step = if !self.closed {
                solve_tridiagonal(&sub, &diag, &sup, &rhs)
            } else if n >= 3 {
                solve_cyclic(&sub, &diag, &sup, &rhs)
            } else {
                // Two knots, each the neighbor of the other on both sides.
                let (a, b) = (diag[0], sub[0] + sup[0]);
                let (c, dd) = (sub[1] + sup[1], diag[1]);
                let det = a * dd - b * c;
                (det.abs() > 1e-300).then(|| {
                    vec![
                        (rhs[0] * dd - b * rhs[1]) / det,
                        (a * rhs[1] - c * rhs[0]) / det,
                    ]
                })
            };
            let Some(mut step) = step.filter(|s| s.iter().all(|v| v.is_finite())) else {
                return false;
            };
            let max_step = step.iter().fold(0.0f64, |a, x| a.max(x.abs()));
            if max_step > MAX_NEWTON_STEP {
                step.iter_mut()
                    .for_each(|x| *x *= MAX_NEWTON_STEP / max_step);
            }
            // Backtrack until the error decreases.
            let x_base = self.x.clone();
            let mut lambda = 1.0;
            loop {
                for i in 0..n {
                    if self.unknown[i] != Unknown::None {
                        self.x[i] = x_base[i] + lambda * step[i];
                        if self.unknown[i] == Unknown::Tension {
                            self.x[i] = self.x[i].clamp(TENSION_LO, TENSION_HI);
                        }
                    }
                }
                if let Some(e) = self.knot_errors() {
                    if norm(&e, &held) < e_norm {
                        err = e;
                        break;
                    }
                }
                lambda *= 0.5;
                if lambda < 1e-3 {
                    // Stalled, which is expected at the limit of precision.
                    self.x = x_base;
                    let _ = self.knot_errors();
                    return e_norm < NEWTON_STALLED;
                }
            }
            // Leaving the ranges means heading for an unintended solution.
            if !self.in_ranges() {
                return false;
            }
        }
        false
    }

    /// The largest relative jump in curvature at a knot with an unknown,
    /// leaving out tensions at the ends of their ranges.
    pub(crate) fn residual(&self) -> f64 {
        let mut resid: f64 = 0.0;
        for i in 0..self.n {
            if self.unknown[i] == Unknown::None || self.at_bound(i).is_some() {
                continue;
            }
            match self.jump(i) {
                Some((jump, scale)) => resid = resid.max(jump.abs() / scale),
                None => return f64::INFINITY,
            }
        }
        resid
    }
}

/// Solve a tridiagonal system, with `sub[0]` and `sup[m - 1]` unused.
fn solve_tridiagonal(sub: &[f64], diag: &[f64], sup: &[f64], rhs: &[f64]) -> Option<Vec<f64>> {
    let m = diag.len();
    let mut c = vec![0.0; m];
    let mut x = vec![0.0; m];
    let mut prev_c = 0.0;
    let mut prev_x = 0.0;
    for k in 0..m {
        let a = if k > 0 { sub[k] } else { 0.0 };
        let den = diag[k] - a * prev_c;
        if den.abs() <= 1e-300 || den.is_nan() {
            return None;
        }
        c[k] = sup[k] / den;
        x[k] = (rhs[k] - a * prev_x) / den;
        (prev_c, prev_x) = (c[k], x[k]);
    }
    for k in (0..m.saturating_sub(1)).rev() {
        x[k] -= c[k] * x[k + 1];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// Solve a cyclic tridiagonal system, where `sub[0]` is the entry in the
/// last column of the first row, and `sup[m - 1]` that in the first column
/// of the last row. Needs `m >= 3`.
fn solve_cyclic(sub: &[f64], diag: &[f64], sup: &[f64], rhs: &[f64]) -> Option<Vec<f64>> {
    // Sherman-Morrison: remove the corners, as a rank one update.
    let m = diag.len();
    let (beta, alpha) = (sub[0], sup[m - 1]);
    let gamma = -diag[0];
    let mut d = diag.to_vec();
    d[0] -= gamma;
    d[m - 1] -= alpha * beta / gamma;
    let x = solve_tridiagonal(sub, &d, sup, rhs)?;
    let mut u = vec![0.0; m];
    u[0] = gamma;
    u[m - 1] = alpha;
    let z = solve_tridiagonal(sub, &d, sup, &u)?;
    let fact = (x[0] + beta * x[m - 1] / gamma) / (1.0 + z[0] + beta * z[m - 1] / gamma);
    let x: Vec<f64> = x.iter().zip(&z).map(|(x, z)| x - fact * z).collect();
    x.iter().all(|v| v.is_finite()).then_some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ring(n: usize, r: impl Fn(usize) -> f64) -> Vec<Point> {
        (0..n)
            .map(|i| {
                let a = -0.5 * PI + 2.0 * PI * i as f64 / n as f64;
                Point::new(400.0, 250.0) + r(i) * 180.0 * Vec2::from_angle(a)
            })
            .collect()
    }

    /// The spline through the vertices of a square is close to the circle
    /// through them; the README of the reference reports 0.2%.
    #[test]
    fn square_is_nearly_circle() {
        let mut spline = Spline::new(ring(4, |_| 1.0), true);
        assert!(spline.solve());
        assert!(spline.residual() < 1e-9);
        let mut worst: f64 = 0.0;
        for seg in spline.segments() {
            for i in 0..=20 {
                let r = (seg.eval(i as f64 / 20.0) - Point::new(400.0, 250.0)).hypot();
                worst = worst.max((r / 180.0 - 1.0).abs());
            }
        }
        assert!(worst < 0.0025, "{worst}");
    }

    fn demo_knots() -> Vec<Point> {
        [
            (40., 229.),
            (98., 208.),
            (64., 76.),
            (52., 163.),
            (184., 171.),
            (225., 40.),
            (169., 107.),
            (277., 185.),
            (381., 95.),
            (298., 123.),
            (348., 245.),
        ]
        .into_iter()
        .map(Point::from)
        .collect()
    }

    /// The knot angles agree with the JavaScript reference, for the knots of
    /// the S9 demo.
    #[test]
    fn matches_reference() {
        let reference = [
            0.05031650412219585,
            -0.8072236671903776,
            -3.2761900832429975,
            0.8671627607947245,
            -0.5787997133202787,
            -2.6810587756541326,
            1.439950427082868,
            -0.020721508039193287,
            -2.1251616377939677,
            1.9535364112599258,
            0.6820271577168417,
        ];
        let mut spline = Spline::new(demo_knots(), false);
        assert!(spline.solve());
        for (a, b) in spline.angles().iter().zip(reference) {
            assert!(wrap(a - b).abs() < 1e-8, "{a} vs {b}");
        }
    }

    /// Random knots, which often need the fallback from Newton iteration.
    #[test]
    fn random_knots() {
        use crate::hyperbezier::tests::Rng;
        let mut rng = Rng::new(3);
        for _ in 0..40 {
            let n = 4 + (rng.range(0.0, 8.0) as usize);
            let closed = rng.range(0.0, 1.0) < 0.3;
            let knots = (0..n)
                .map(|_| Point::new(rng.range(50., 750.), rng.range(50., 450.)))
                .collect();
            let mut spline = Spline::new(knots, closed);
            assert!(spline.solve());
            assert!(spline.residual() < 1e-9, "{}", spline.residual());
        }
    }

    #[test]
    fn open_spline_continuity() {
        let knots = demo_knots();
        let mut spline = Spline::new(knots.clone(), false);
        assert!(spline.solve());
        assert!(spline.residual() < 1e-8, "{}", spline.residual());
        let segs = spline.segments();
        assert_eq!(segs.len(), knots.len() - 1);
        for (j, w) in segs.windows(2).enumerate() {
            assert!((w[0].end() - knots[j + 1]).hypot() < 1e-12);
            let dth = wrap(w[1].tangent_angle(0.0) - w[0].tangent_angle(1.0));
            assert!(dth.abs() < 1e-9, "tangent jump {dth} at {}", j + 1);
        }
    }

    #[test]
    fn two_knots_straight() {
        let mut spline = Spline::new(vec![Point::new(0., 0.), Point::new(3., 4.)], false);
        assert!(spline.solve());
        assert_eq!(spline.segments().len(), 1);
        assert!(spline.segments()[0].curvature(0.5).abs() < 1e-12);
    }

    #[test]
    fn coincident_knots_fail() {
        let mut spline = Spline::new(
            vec![Point::new(0., 0.), Point::new(0., 0.), Point::new(1., 0.)],
            false,
        );
        assert!(!spline.solve());
        assert!(spline.segments().is_empty());
    }
}
