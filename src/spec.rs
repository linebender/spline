//! A spline with explicit control, in the style of a Bézier pen tool.

use kurbo::{BezPath, ParamCurve, Point, Vec2};
#[cfg(feature = "serde")]
use serde_::{Deserialize, Serialize};

use crate::handles::arm_to_ln_q;
use crate::spline::{wrap, End, FixedTension, SegSpec, Solver, Unknown};
use crate::{HyperbezParams, Hyperbezier};

/// An imperative description of a spline path.
#[derive(Copy, Clone, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(crate = "serde_")
)]
pub enum Element {
    /// The start of a spline path.
    MoveTo(Point),
    /// A line to a point.
    ///
    /// The `bool` is whether the point is smooth, so that the curves on
    /// either side of it join smoothly.
    LineTo(Point, bool),
    /// A curve to a point.
    ///
    /// The first two points are the control handles, as for a cubic Bézier;
    /// those that are `None` are automatic. The `bool` is whether the end
    /// point is smooth, as for [`LineTo`](Element::LineTo).
    SplineTo(Option<Point>, Option<Point>, Point, bool),
}

impl Element {
    /// The end point of the element.
    pub fn endpoint(&self) -> Point {
        match self {
            Element::MoveTo(p) | Element::LineTo(p, _) | Element::SplineTo(_, _, p, _) => *p,
        }
    }

    fn is_smooth(&self) -> bool {
        match self {
            Element::MoveTo(_) => false,
            Element::LineTo(_, smooth) | Element::SplineTo(_, _, _, smooth) => *smooth,
        }
    }
}

/// The specification of a spline path, with explicit control, in the style
/// of a Bézier pen tool.
///
/// This is a single subpath: a [`MoveTo`](Element::MoveTo) followed by
/// lines and curves. A closed path has a segment from the last point back
/// to the first, which is the last element. Its end point should be the
/// start point, and is taken to be; its flag sets whether the start point is
/// smooth.
///
/// Each curve has a control handle at each end, either placed or automatic.
/// Placed handles set both the tangent angle and the tension, as in
/// [`HyperbezParams::from_handles`]. Automatic handles are solved so that
/// the path is smooth through smooth points:
///
/// - Where both sides of a smooth point are automatic, the tangent angle is
///   chosen so the curvature is continuous, as in [`Spline`](crate::Spline).
/// - Where the other side is a placed handle, the tangent follows it, and
///   the tension of the automatic end is adjusted from its automatic value
///   so the curvature is continuous, where that's possible within a range.
/// - Where the other side is a line, the tangent follows the line. The
///   curvature generally can't be zero there, so it isn't continuous.
/// - At a corner, the end of the curve is free, with its angle set by the
///   S9 end rule. A curve with automatic handles between two corners is
///   straight.
///
/// A smooth point between two placed handles, or a placed handle and a
/// line, is left as given, so keeping those aligned is up to the editor.
#[derive(Clone, Debug, Default)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(crate = "serde_")
)]
pub struct SplineSpec {
    elements: Vec<Element>,
    is_closed: bool,
    #[cfg_attr(feature = "serde", serde(skip))]
    fixed_tension: FixedTension,
    #[cfg_attr(feature = "serde", serde(skip))]
    state: State,
}

/// The result of the last solve, and the starting point for the next.
#[derive(Clone, Debug, Default)]
struct State {
    solved: bool,
    ok: bool,
    unknowns: Vec<Unknown>,
    x: Vec<f64>,
    /// The tangent angle at each knot.
    angles: Vec<f64>,
    segments: Vec<Hyperbezier>,
    residual: f64,
}

impl SplineSpec {
    /// Start a new spline path.
    pub fn new() -> SplineSpec {
        SplineSpec::default()
    }

    /// Start the path at a point.
    pub fn move_to(&mut self, p: Point) {
        debug_assert!(self.elements.is_empty());
        self.elements.push(Element::MoveTo(p));
        self.state.solved = false;
    }

    /// Add a line to a point.
    pub fn line_to(&mut self, p: Point, is_smooth: bool) {
        debug_assert!(!self.elements.is_empty());
        self.elements.push(Element::LineTo(p, is_smooth));
        self.state.solved = false;
    }

    /// Add a curve to a point, with optional control handles.
    pub fn spline_to(&mut self, p1: Option<Point>, p2: Option<Point>, p3: Point, is_smooth: bool) {
        debug_assert!(!self.elements.is_empty());
        self.elements.push(Element::SplineTo(p1, p2, p3, is_smooth));
        self.state.solved = false;
    }

    /// Close the path, with the last element as the closing segment.
    pub fn close(&mut self) {
        debug_assert!(self.elements.len() > 1);
        self.is_closed = true;
        self.state.solved = false;
    }

    /// The elements of the path.
    pub fn elements(&self) -> &[Element] {
        &self.elements
    }

    /// Mutable access to the elements, for editing in place.
    ///
    /// The next solve starts from the current solution while the structure
    /// stays the same, which is usually faster when points move only a
    /// little, as when dragging them.
    ///
    /// The elements should remain a single [`MoveTo`](Element::MoveTo)
    /// followed by lines and curves.
    pub fn elements_mut(&mut self) -> &mut Vec<Element> {
        self.state.solved = false;
        &mut self.elements
    }

    /// Whether the path is closed.
    pub fn is_closed(&self) -> bool {
        self.is_closed
    }

    /// Set whether the path is closed.
    pub fn set_closed(&mut self, closed: bool) {
        self.is_closed = closed;
        self.state.solved = false;
    }

    /// The tension rule for curve segments whose angles are all fixed.
    pub fn fixed_tension(&self) -> FixedTension {
        self.fixed_tension
    }

    /// Set the tension rule for curve segments whose angles are all fixed.
    pub fn set_fixed_tension(&mut self, rule: FixedTension) {
        self.fixed_tension = rule;
        self.state.solved = false;
    }

    /// The segments of the last solve, one for each element after the
    /// [`MoveTo`](Element::MoveTo).
    ///
    /// Lines are segments with zero curvature. The control polygons of the
    /// segments (see [`Hyperbezier::control_polygon`]) give the positions
    /// of the automatic handles. This is empty if two adjacent points
    /// coincide.
    pub fn segments(&self) -> &[Hyperbezier] {
        &self.state.segments
    }

    /// The largest relative jump in curvature at a smooth point where it's
    /// solved for, from the last solve, as for
    /// [`Spline::residual`](crate::Spline::residual).
    ///
    /// Points where the tension is at the end of its range are left out.
    pub fn residual(&self) -> f64 {
        self.state.residual
    }

    /// Solve for the automatic handles, if anything changed since the last
    /// solve.
    ///
    /// Returns `false` if some segment couldn't be solved. If two adjacent
    /// points coincide there are no segments. Otherwise a segment with no
    /// solution, as when placed handles call for a loop, keeps an earlier
    /// shape from the solve or is straight, so it doesn't meet the tangents
    /// at its ends.
    pub fn solve(&mut self) -> bool {
        if self.state.solved {
            return self.state.ok;
        }
        self.state.solved = true;
        let Some((knots, specs)) = self.problem() else {
            self.state.ok = false;
            self.state.segments.clear();
            return false;
        };
        let closed = self.is_closed;
        let attempt = |warm: bool| {
            let mut solver = Solver::new(&knots, closed, specs.clone())?;
            solver.fixed_tension = self.fixed_tension;
            // Start from the last solution where the knots still match, even
            // if what's solved for at them has changed.
            let warm = warm && self.state.angles.len() == knots.len();
            let x: Option<Vec<f64>> = warm.then(|| {
                let old = &self.state;
                (0..knots.len())
                    .map(|i| match solver.unknowns()[i] {
                        Unknown::Angle => old.angles[i],
                        Unknown::Tension if old.unknowns[i] == Unknown::Tension => old.x[i],
                        _ => 0.0,
                    })
                    .collect()
            });
            solver.solve(x.as_deref());
            let result = finish(&solver, &knots);
            Some((solver, result, warm))
        };
        let Some((mut solver, mut result, warm)) = attempt(true) else {
            self.state.ok = false;
            self.state.segments.clear();
            return false;
        };
        // Starting from the previous solution can occasionally stall where
        // starting afresh would not. Where the curvature can't be continuous
        // everywhere, the residual stays large, so retry only when it's much
        // worse than before.
        let limit = (10.0 * self.state.residual).max(1e-6);
        if warm && (!result.2 || result.1 > limit) {
            if let Some((s, r, _)) = attempt(false) {
                if (r.2, -r.1) > (result.2, -result.1) {
                    (solver, result) = (s, r);
                }
            }
        }
        self.state.unknowns = solver.unknowns().to_vec();
        self.state.x = solver.x.clone();
        self.state.angles = (0..knots.len()).map(|i| solver.knot_angle(i)).collect();
        (self.state.segments, self.state.residual, self.state.ok) = result;
        self.state.ok
    }

    /// Render the spline to a Bézier path, to the given accuracy.
    ///
    /// This uses the last solve; call [`solve`](Self::solve) first.
    pub fn render(&self, accuracy: f64) -> BezPath {
        let mut path = BezPath::new();
        self.render_extend(accuracy, &mut path);
        path
    }

    /// Render the spline, appending to the given path.
    pub fn render_extend(&self, accuracy: f64, path: &mut BezPath) {
        let Some(first) = self.state.segments.first() else {
            return;
        };
        path.move_to(first.start());
        for (seg, el) in self.state.segments.iter().zip(&self.elements[1..]) {
            match el {
                Element::LineTo(..) => path.line_to(seg.end()),
                _ => seg.render_extend(accuracy, path),
            }
        }
        if self.is_closed {
            path.close_path();
        }
    }

    /// The knots and segment specs for the solver.
    fn problem(&self) -> Option<(Vec<Point>, Vec<SegSpec>)> {
        let els = self.elements.get(1..).filter(|e| !e.is_empty())?;
        let Element::MoveTo(start) = self.elements[0] else {
            return None;
        };
        let closed = self.is_closed;
        let n_seg = els.len();
        let mut knots = vec![start];
        knots.extend(els.iter().map(Element::endpoint));
        let n = if closed { n_seg } else { n_seg + 1 };
        knots.truncate(n);
        // Whether each knot is smooth.
        let smooth: Vec<bool> = (0..n)
            .map(|i| match i {
                0 => closed && els[n_seg - 1].is_smooth(),
                _ => (closed || i < n - 1) && els[i - 1].is_smooth(),
            })
            .collect();
        let knot = |i: usize| knots[i % n];
        // The placed handles at the start and end of each segment, leaving
        // out those of zero length, which are treated as automatic.
        let handle = |j: usize, at_start: bool| -> Option<Point> {
            let Element::SplineTo(h0, h1, ..) = els[j] else {
                return None;
            };
            let (h, k) = if at_start {
                (h0, knot(j))
            } else {
                (h1, knot(j + 1))
            };
            h.filter(|h| (*h - k).hypot() > 1e-9 * (knot(j + 1) - knot(j)).hypot())
        };
        let chord = |j: usize| knot(j + 1) - knot(j);
        let specs = (0..n_seg)
            .map(|j| {
                if let Element::LineTo(..) = els[j] {
                    return SegSpec::Line;
                }
                let ch = chord(j);
                let ch_angle = ch.atan2();
                let end = |at_start: bool| {
                    let i = if at_start { j } else { (j + 1) % n };
                    if let Some(h) = handle(j, at_start) {
                        let arm: Vec2 = if at_start { h - knot(i) } else { knot(i) - h };
                        let angle = arm.atan2();
                        let th = wrap(angle - ch_angle);
                        let ln_q = arm_to_ln_q(arm.hypot() / ch.hypot(), th);
                        return End::Handle { angle, ln_q };
                    }
                    if !smooth[i] {
                        return End::Free;
                    }
                    // The segment on the other side of the knot.
                    let other = if at_start {
                        (j + n_seg - 1) % n_seg
                    } else {
                        (j + 1) % n_seg
                    };
                    match els[other] {
                        Element::LineTo(..) => End::Angle(chord(other).atan2()),
                        _ => match handle(other, !at_start) {
                            Some(h) => {
                                let arm = if at_start { knot(i) - h } else { h - knot(i) };
                                End::Tension(arm.atan2())
                            }
                            None => End::Knot,
                        },
                    }
                };
                SegSpec::Curve(end(true), end(false))
            })
            .collect();
        Some((knots, specs))
    }
}

/// The world segments of a solve, its residual, and whether every segment
/// was solved.
fn finish(solver: &Solver, knots: &[Point]) -> (Vec<Hyperbezier>, f64, bool) {
    let n = knots.len();
    let segments = solver
        .segments
        .iter()
        .enumerate()
        .map(|(j, s)| {
            let params = s.map_or(HyperbezParams::LINE, |s| s.params);
            Hyperbezier::from_points_params(params, knots[j], knots[(j + 1) % n])
        })
        .collect();
    let ok = !solver.inexact() && solver.segments.iter().all(Option::is_some);
    (segments, solver.residual(), ok)
}

#[cfg(test)]
mod tests {
    use kurbo::CubicBez;

    use super::*;
    use crate::hyperbezier::tests::Rng;
    use crate::spline::Spline;

    fn auto_spec(knots: &[Point], closed: bool) -> SplineSpec {
        let mut spec = SplineSpec::new();
        spec.move_to(knots[0]);
        let n_seg = if closed { knots.len() } else { knots.len() - 1 };
        for j in 0..n_seg {
            spec.spline_to(None, None, knots[(j + 1) % knots.len()], true);
        }
        if closed {
            spec.close();
        }
        spec
    }

    fn max_distance(a: &[Hyperbezier], b: &[Hyperbezier]) -> f64 {
        assert_eq!(a.len(), b.len());
        let mut d: f64 = 0.0;
        for (a, b) in a.iter().zip(b) {
            for i in 0..=16 {
                let t = i as f64 / 16.0;
                d = d.max((a.eval(t) - b.eval(t)).hypot());
            }
        }
        d
    }

    /// The tangent jump at each join between consecutive segments.
    fn tangent_jumps(spec: &SplineSpec) -> Vec<f64> {
        let segs = spec.segments();
        let m = segs.len();
        let joins = if spec.is_closed() { m } else { m - 1 };
        (0..joins)
            .map(|j| wrap(segs[(j + 1) % m].tangent_angle(0.0) - segs[j].tangent_angle(1.0)))
            .collect()
    }

    fn random_knots(rng: &mut Rng, n: usize) -> Vec<Point> {
        (0..n)
            .map(|_| Point::new(rng.range(50., 750.), rng.range(50., 450.)))
            .collect()
    }

    /// With every handle automatic and every point smooth, this is the
    /// interpolating spline.
    #[test]
    fn all_auto_matches_spline() {
        let mut rng = Rng::new(4);
        for k in 0..20 {
            let knots = random_knots(&mut rng, 4 + k % 6);
            let closed = k % 2 == 1;
            let mut spline = Spline::new(knots.clone(), closed);
            let mut spec = auto_spec(&knots, closed);
            assert_eq!(spline.solve(), spec.solve());
            assert!(max_distance(spline.segments(), spec.segments()) < 1e-9);
        }
    }

    /// Lines and curves join smoothly at smooth points, and curvature is
    /// continuous where both sides are automatic.
    #[test]
    fn lines_and_curves() {
        let mut spec = SplineSpec::new();
        spec.move_to(Point::new(50., 50.));
        spec.line_to(Point::new(50., 225.), true);
        spec.spline_to(None, None, Point::new(200., 400.), true);
        spec.spline_to(None, None, Point::new(350., 225.), true);
        spec.line_to(Point::new(350., 50.), false);
        assert!(spec.solve());
        assert!(spec.residual() < 1e-9, "{}", spec.residual());
        for jump in tangent_jumps(&spec) {
            assert!(jump.abs() < 1e-9, "{jump}");
        }
        let segs = spec.segments();
        let (ka, kb) = (segs[2].curvature(0.0), segs[1].curvature(1.0));
        assert!((ka - kb).abs() < 1e-9 * ka.abs(), "{ka} vs {kb}");
        // Rendering keeps the lines as lines.
        let path = spec.render(0.1);
        assert!(matches!(path.elements()[1], kurbo::PathEl::LineTo(_)));
    }

    /// Placing the automatic handles where they were solved leaves the curve
    /// as it was, with the curvature still continuous at the placed handles.
    #[test]
    fn placing_auto_handles_keeps_curve() {
        let mut rng = Rng::new(8);
        for k in 0..20 {
            let knots = random_knots(&mut rng, 4 + k % 6);
            let closed = k % 2 == 0;
            let mut spec = auto_spec(&knots, closed);
            if !spec.solve() || spec.residual() > 1e-8 {
                continue;
            }
            let before = spec.segments().to_vec();
            for j in 0..before.len() {
                let c = before[j].control_polygon();
                let h0 = (rng.range(0.0, 1.0) < 0.3).then_some(c.p1);
                let h1 = (rng.range(0.0, 1.0) < 0.3).then_some(c.p2);
                let p = knots[(j + 1) % knots.len()];
                spec.elements_mut()[j + 1] = Element::SplineTo(h0, h1, p, true);
            }
            assert!(spec.solve());
            assert!(spec.residual() < 1e-8, "{}", spec.residual());
            assert!(max_distance(&before, spec.segments()) < 1e-6);
        }
    }

    /// A segment with both handles placed is the hyperbezier for that control
    /// polygon.
    #[test]
    fn placed_handles_match_control_polygon() {
        let c = CubicBez::new((100., 100.), (150., 200.), (300., 220.), (400., 120.));
        let mut spec = SplineSpec::new();
        spec.move_to(c.p0);
        spec.spline_to(Some(c.p1), Some(c.p2), c.p3, false);
        assert!(spec.solve());
        let expected = Hyperbezier::from_control_polygon(c).unwrap();
        assert!(max_distance(&[expected], spec.segments()) < 1e-9);
    }

    /// A curve between two corners with automatic handles is straight.
    #[test]
    fn auto_between_corners_is_straight() {
        let mut spec = SplineSpec::new();
        spec.move_to(Point::new(0., 0.));
        spec.line_to(Point::new(100., 0.), false);
        spec.spline_to(None, None, Point::new(150., 80.), false);
        spec.line_to(Point::new(0., 100.), false);
        assert!(spec.solve());
        let seg = &spec.segments()[1];
        assert!(seg.curvature(0.0).abs() < 1e-12 && seg.curvature(1.0).abs() < 1e-12);
    }

    /// Random paths mixing lines, placed and automatic handles, and smooth
    /// and corner points, all solve, with tangents continuous at smooth
    /// points wherever an automatic handle is involved.
    #[test]
    fn random_paths() {
        let mut rng = Rng::new(11);
        for _ in 0..100 {
            let n = 3 + (rng.range(0.0, 10.0) as usize);
            let closed = rng.range(0.0, 1.0) < 0.5;
            let c = Point::new(400., 250.);
            let pts: Vec<Point> = (0..n)
                .map(|i| {
                    let a = std::f64::consts::TAU * (i as f64 + rng.range(-0.3, 0.3)) / n as f64;
                    c + rng.range(100., 220.) * Vec2::from_angle(a)
                })
                .collect();
            let mut spec = SplineSpec::new();
            spec.move_to(pts[0]);
            let m = if closed { n } else { n - 1 };
            for j in 0..m {
                let (p0, p1) = (pts[j], pts[(j + 1) % n]);
                let smooth = rng.range(0.0, 1.0) < 0.75;
                if rng.range(0.0, 1.0) < 0.2 {
                    spec.line_to(p1, smooth);
                } else {
                    let mut handle = |p: Point, q: Point| {
                        (rng.range(0.0, 1.0) < 0.35).then(|| {
                            let d = q - p;
                            let angle = d.atan2() + rng.range(-0.6, 0.6);
                            p + Vec2::from_angle(angle) * d.hypot() * rng.range(0.2, 0.5)
                        })
                    };
                    let h0 = handle(p0, p1);
                    let h1 = handle(p1, p0);
                    spec.spline_to(h0, h1, p1, smooth);
                }
            }
            if closed {
                spec.close();
            }
            assert!(spec.solve());
            let els = &spec.elements()[1..];
            let placed = |e: &Element, at_start: bool| match e {
                Element::SplineTo(h0, h1, ..) => {
                    if at_start {
                        h0.is_some()
                    } else {
                        h1.is_some()
                    }
                }
                _ => true,
            };
            for (j, jump) in tangent_jumps(&spec).into_iter().enumerate() {
                let next = &els[(j + 1) % els.len()];
                if els[j].is_smooth() && !(placed(&els[j], false) && placed(next, true)) {
                    assert!(jump.abs() < 1e-9, "{jump}");
                }
            }
        }
    }

    #[test]
    fn degenerate() {
        assert!(!SplineSpec::new().solve());
        let mut spec = SplineSpec::new();
        spec.move_to(Point::new(1., 2.));
        assert!(!spec.solve());
        spec.spline_to(None, None, Point::new(1., 2.), true);
        assert!(!spec.solve());
        assert!(spec.segments().is_empty());
    }
}
