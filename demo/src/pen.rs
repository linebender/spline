//! A pen tool for a spline with explicit control: lines and curves, corner
//! and smooth points, and placed or automatic handles.
//!
//! The interaction follows Colin Rofls's hyperbezier pen tool demo.

use kurbo::{ParamCurve, Point, Vec2};
use serde_json::{json, Value};
use spline::{Element as El, FixedTension, SplineSpec};
use xilem_web::core::one_of::Either;
use xilem_web::elements::html::{button, div, span};
use xilem_web::elements::svg::{g, svg};
use xilem_web::interfaces::*;
use xilem_web::DomView;

use crate::draw::{self, HEIGHT, HIT_RADIUS, WIDTH};

/// Moves shorter than this from the press are clicks, not drags.
const DRAG_THRESHOLD: f64 = 2.0;

/// The prefix of the URL fragment holding the drawing.
const HASH_PREFIX: &str = "#pen=";

#[derive(Clone, Copy, PartialEq)]
enum Tool {
    Pen,
    Select,
}

#[derive(Clone, Copy)]
struct Pt {
    p: Point,
    smooth: bool,
}

/// A segment, from one point to the next: a line, or a curve with optional
/// placed handles at its start and end.
#[derive(Clone, Copy, PartialEq)]
enum Seg {
    Line,
    Curve(Option<Point>, Option<Point>),
}

/// Something under the pointer.
#[derive(Clone, Copy, PartialEq)]
enum Hit {
    Point(usize),
    /// The handle at the start (`true`) or end of a curve segment.
    Handle(usize, bool),
    Segment(usize, f64),
}

#[derive(Clone, Copy)]
enum Drag {
    /// Moving point `i`, from `orig`.
    Point {
        i: usize,
        orig: Point,
    },
    Handle {
        j: usize,
        at_start: bool,
    },
    /// Dragging out the handle of a point just placed with the pen.
    NewPoint {
        i: usize,
    },
}

pub struct PenState {
    pts: Vec<Pt>,
    segs: Vec<Seg>,
    closed: bool,
    spec: SplineSpec,
    tool: Tool,
    selected: Option<Hit>,
    drag: Option<Drag>,
    /// Where the current press started, and whether it has moved far enough
    /// to be a drag.
    press: Point,
    dragging: bool,
    /// Whether the pen is adding to the end of the path.
    drawing: bool,
    /// The handle dragged out of the last point, shown until the next point
    /// is placed. The segment to that point is a curve, with an automatic
    /// handle there.
    trailing: Option<Point>,
    /// Whether to show the filled path alone.
    preview: bool,
    ok: bool,
    ms: f64,
}

impl Default for PenState {
    fn default() -> Self {
        let mut state = PenState {
            pts: vec![],
            segs: vec![],
            closed: false,
            spec: SplineSpec::new(),
            tool: Tool::Select,
            selected: None,
            drag: None,
            press: Point::ZERO,
            dragging: false,
            drawing: false,
            trailing: None,
            preview: false,
            ok: true,
            ms: 0.0,
        };
        if !state.load_from_url() {
            state.load_sample();
        }
        state
    }
}

impl PenState {
    /// A "D" with corners, lines joining curves smoothly, automatic handles
    /// and a placed handle at the extreme right.
    fn load_sample(&mut self) {
        let pt = |x, y, smooth| Pt {
            p: Point::new(x, y),
            smooth,
        };
        let pts = vec![
            pt(250., 100., false),
            pt(250., 540., false),
            pt(450., 540., true),
            pt(700., 320., true),
            pt(450., 100., true),
        ];
        let segs = vec![
            Seg::Line,
            Seg::Line,
            Seg::Curve(None, None),
            Seg::Curve(Some(Point::new(700., 210.)), None),
            Seg::Line,
        ];
        self.load(pts, segs, true);
    }

    /// Two lines joined by curves with automatic handles: segments whose
    /// angles are all fixed by the lines.
    fn load_stadium(&mut self) {
        let pt = |x, y| Pt {
            p: Point::new(x, y),
            smooth: true,
        };
        let pts = vec![
            pt(300., 150.),
            pt(700., 150.),
            pt(700., 490.),
            pt(300., 490.),
        ];
        let segs = vec![
            Seg::Line,
            Seg::Curve(None, None),
            Seg::Line,
            Seg::Curve(None, None),
        ];
        self.load(pts, segs, true);
    }

    fn clear(&mut self) {
        self.load(vec![], vec![], false);
        self.tool = Tool::Pen;
    }

    fn load(&mut self, pts: Vec<Pt>, segs: Vec<Seg>, closed: bool) {
        self.pts = pts;
        self.segs = segs;
        self.closed = closed;
        self.drawing = false;
        self.trailing = None;
        self.selected = None;
        self.drag = None;
        self.sync();
    }

    fn set_fixed_tension(&mut self, rule: FixedTension) {
        self.spec.set_fixed_tension(rule);
        self.sync();
    }

    /// Update the spec from the points and segments, and solve it. Outside
    /// a drag, also save the drawing.
    fn sync(&mut self) {
        self.constrain();
        let n = self.pts.len();
        let mut els = Vec::with_capacity(n + 1);
        if let Some(first) = self.pts.first() {
            els.push(El::MoveTo(first.p));
        }
        for (j, seg) in self.segs.iter().enumerate() {
            let Pt { p, smooth } = self.pts[(j + 1) % n];
            els.push(match *seg {
                Seg::Line => El::LineTo(p, smooth),
                Seg::Curve(h0, h1) => El::SplineTo(h0, h1, p, smooth),
            });
        }
        *self.spec.elements_mut() = els;
        self.spec.set_closed(self.closed);
        let t = draw::now();
        self.ok = self.spec.solve();
        self.ms = draw::now() - t;
        if self.drag.is_none() {
            self.save_to_url();
        }
    }

    /// Keep placed handles at smooth points tangent continuous, keeping their
    /// lengths: in line with a line on the other side, or with a placed
    /// handle there.
    fn constrain(&mut self) {
        let dir = |v: Vec2| (v.hypot() > 1e-9).then(|| v.normalize());
        for i in 0..self.pts.len() {
            let (Some(jp), Some(jn)) = (self.seg_before(i), self.seg_after(i)) else {
                continue;
            };
            if !self.pts[i].smooth || jp == jn {
                continue;
            }
            let k = self.pts[i].p;
            match (self.segs[jp], self.segs[jn]) {
                (Seg::Line, Seg::Curve(Some(h0), h1)) => {
                    let far = self.pts[jp].p;
                    if let Some(d) = dir(k - far) {
                        let h0 = k + d * (h0 - k).hypot();
                        self.segs[jn] = Seg::Curve(Some(h0), h1);
                    }
                }
                (Seg::Curve(h0, Some(h1)), Seg::Line) => {
                    let far = self.pts[self.seg_point(jn, false)].p;
                    if let Some(d) = dir(k - far) {
                        let h1 = k + d * (h1 - k).hypot();
                        self.segs[jp] = Seg::Curve(h0, Some(h1));
                    }
                }
                (Seg::Curve(a0, Some(h1)), Seg::Curve(Some(h0), b1)) => {
                    // Turn both to the direction between them.
                    let (Some(d0), Some(d1)) = (dir(h0 - k), dir(h1 - k)) else {
                        continue;
                    };
                    if let Some(d) = dir(d0 - d1) {
                        self.segs[jp] = Seg::Curve(a0, Some(k - d * (h1 - k).hypot()));
                        self.segs[jn] = Seg::Curve(Some(k + d * (h0 - k).hypot()), b1);
                    }
                }
                _ => (),
            }
        }
    }

    /// The segment ending at point `i`, if any.
    fn seg_before(&self, i: usize) -> Option<usize> {
        if i > 0 {
            Some(i - 1)
        } else if self.closed {
            Some(self.segs.len() - 1)
        } else {
            None
        }
    }

    /// The segment starting at point `i`, if any.
    fn seg_after(&self, i: usize) -> Option<usize> {
        (i < self.segs.len()).then_some(i)
    }

    /// The point at the start or end of segment `j`.
    fn seg_point(&self, j: usize, at_start: bool) -> usize {
        if at_start {
            j
        } else {
            (j + 1) % self.pts.len()
        }
    }

    /// The position of the handle at the start or end of curve segment `j`,
    /// and whether it's placed.
    fn handle(&self, j: usize, at_start: bool) -> Option<(Point, bool)> {
        let Seg::Curve(h0, h1) = self.segs[j] else {
            return None;
        };
        let placed = if at_start { h0 } else { h1 };
        if let Some(h) = placed {
            return Some((h, true));
        }
        let c = self.spec.segments().get(j)?.control_polygon();
        Some((if at_start { c.p1 } else { c.p2 }, false))
    }

    /// The point or handle under `p`, else the segment.
    ///
    /// The nearest point or handle wins, but points are favoured, so that
    /// handles of nearly zero length don't hide them, and the selection is
    /// penalized, so that clicking again cycles through overlapping ones.
    fn hit_test(&self, p: Point) -> Option<Hit> {
        const POINT_BIAS: f64 = 2.0;
        const SELECTED_PENALTY: f64 = HIT_RADIUS / 2.0;
        let points = (0..self.pts.len()).map(|i| (Hit::Point(i), self.pts[i].p));
        let handles = (0..self.segs.len()).flat_map(|j| {
            [true, false].into_iter().filter_map(move |at_start| {
                let (h, _) = self.handle(j, at_start)?;
                Some((Hit::Handle(j, at_start), h))
            })
        });
        let nearest = points
            .chain(handles)
            .filter(|(_, q)| (*q - p).hypot() < HIT_RADIUS)
            .map(|(hit, q)| {
                let mut score = (q - p).hypot();
                if matches!(hit, Hit::Point(_)) {
                    score -= POINT_BIAS;
                }
                if self.selected == Some(hit) {
                    score += SELECTED_PENALTY;
                }
                (hit, score)
            })
            .fold(None, |best: Option<(Hit, f64)>, c| match best {
                Some(b) if b.1 <= c.1 => Some(b),
                _ => Some(c),
            });
        if let Some((hit, _)) = nearest {
            return Some(hit);
        }
        let (j, t, d) = self
            .spec
            .segments()
            .iter()
            .enumerate()
            .map(|(j, seg)| {
                let (t, d) = draw::nearest(seg, p);
                (j, t, d)
            })
            .min_by(|a, b| a.2.total_cmp(&b.2))?;
        (d < HIT_RADIUS * 0.75).then_some(Hit::Segment(j, t))
    }

    fn pointer_down(&mut self, e: &web_sys::PointerEvent) {
        let p = draw::canvas_pos(e);
        draw::capture(e);
        self.press = p;
        self.dragging = false;
        let hit = self.hit_test(p);
        match self.tool {
            Tool::Pen => self.pen_down(p, hit, e.alt_key(), e.shift_key()),
            Tool::Select => {
                self.selected = hit;
                self.start_drag(hit);
            }
        }
    }

    /// Start dragging a point or handle, if that's what was hit.
    fn start_drag(&mut self, hit: Option<Hit>) {
        self.drag = match hit {
            Some(Hit::Point(i)) => Some(Drag::Point {
                i,
                orig: self.pts[i].p,
            }),
            Some(Hit::Handle(j, at_start)) => Some(Drag::Handle { j, at_start }),
            _ => None,
        };
    }

    fn pen_down(&mut self, mut p: Point, hit: Option<Hit>, alt: bool, shift: bool) {
        let n = self.pts.len();
        let closing = self.drawing && n >= 2 && hit == Some(Hit::Point(0));
        match hit {
            Some(Hit::Point(i)) if alt && !closing => {
                // Toggle smooth and corner.
                self.pts[i].smooth = !self.pts[i].smooth;
                self.selected = hit;
                self.sync();
                return;
            }
            // Existing points and handles drag as with the select tool.
            Some(Hit::Point(i)) if !closing => {
                if !self.closed && !self.drawing && i == n - 1 {
                    // Continue the path from its end.
                    self.drawing = true;
                }
                self.selected = hit;
                self.start_drag(hit);
                return;
            }
            Some(Hit::Handle(..)) => {
                self.selected = hit;
                self.start_drag(hit);
                return;
            }
            _ => (),
        }
        if n == 0 {
            self.pts.push(Pt { p, smooth: false });
            self.drawing = true;
            self.trailing = None;
            self.selected = Some(Hit::Point(0));
            self.drag = Some(Drag::NewPoint { i: 0 });
            self.sync();
            return;
        }
        if !self.drawing {
            if let Some(Hit::Segment(j, t)) = hit {
                self.insert(j, t);
            }
            return;
        }
        // A line, unless alt is held or a handle was dragged out of the last
        // point.
        let seg = if alt || self.trailing.is_some() {
            Seg::Curve(None, None)
        } else {
            Seg::Line
        };
        self.segs.push(seg);
        self.trailing = None;
        let i = if closing {
            self.closed = true;
            self.drawing = false;
            0
        } else {
            if shift {
                p = axis_locked(p, self.pts[n - 1].p);
                self.press = p;
            }
            self.pts.push(Pt { p, smooth: alt });
            n
        };
        self.selected = Some(Hit::Point(i));
        self.drag = Some(Drag::NewPoint { i });
        self.sync();
    }

    /// Insert a point into segment `j` at parameter `t`.
    fn insert(&mut self, j: usize, t: f64) {
        let Some(p) = self.spec.segments().get(j).map(|seg| seg.eval(t)) else {
            return;
        };
        let (a, b, smooth) = match self.segs[j] {
            Seg::Line => (Seg::Line, Seg::Line, false),
            Seg::Curve(h0, h1) => (Seg::Curve(h0, None), Seg::Curve(None, h1), true),
        };
        self.segs.splice(j..=j, [a, b]);
        self.pts.insert(j + 1, Pt { p, smooth });
        self.selected = Some(Hit::Point(j + 1));
        self.sync();
    }

    fn pointer_move(&mut self, e: &web_sys::PointerEvent) {
        let Some(drag) = self.drag else {
            return;
        };
        let mut p = draw::canvas_pos(e);
        if !self.dragging {
            if (p - self.press).hypot() < DRAG_THRESHOLD {
                return;
            }
            self.dragging = true;
        }
        let shift = e.shift_key();
        match drag {
            Drag::Point { i, orig } => {
                let mut target = orig + (p - self.press);
                if shift {
                    target = axis_locked(target, orig);
                }
                self.move_point(i, target - self.pts[i].p);
            }
            Drag::Handle { j, at_start } => {
                if shift {
                    p = axis_locked(p, self.pts[self.seg_point(j, at_start)].p);
                }
                self.move_handle(j, at_start, p);
            }
            Drag::NewPoint { i } => {
                let origin = self.pts[i].p;
                if shift {
                    p = axis_locked(p, origin);
                }
                // The drag is the outgoing handle. Place the mirrored incoming
                // one, making a smooth point; the outgoing one stays automatic.
                self.pts[i].smooth = true;
                if let Some(j) = self.seg_before(i) {
                    let h0 = match self.segs[j] {
                        Seg::Curve(h0, _) => h0,
                        Seg::Line => None,
                    };
                    self.segs[j] = Seg::Curve(h0, Some(origin - (p - origin)));
                }
                if self.drawing {
                    self.trailing = Some(p);
                }
            }
        }
        self.sync();
    }

    fn pointer_up(&mut self) {
        if self.drag.take().is_some() {
            self.save_to_url();
        }
    }

    /// Move point `i`, with its placed handles.
    fn move_point(&mut self, i: usize, d: Vec2) {
        self.pts[i].p += d;
        if let Some(j) = self.seg_before(i) {
            if let Seg::Curve(_, Some(h)) = &mut self.segs[j] {
                *h += d;
            }
        }
        if let Some(j) = self.seg_after(i) {
            if let Seg::Curve(Some(h), _) = &mut self.segs[j] {
                *h += d;
            }
        }
        if self.drawing && i + 1 == self.pts.len() {
            if let Some(h) = &mut self.trailing {
                *h += d;
            }
        }
    }

    /// Move the handle at the start or end of segment `j` to `p`, placing it.
    /// At a smooth point, the handle on the other side stays aligned.
    fn move_handle(&mut self, j: usize, at_start: bool, mut p: Point) {
        let i = self.seg_point(j, at_start);
        let k = self.pts[i].p;
        if (p - k).hypot() < 1.0 {
            return;
        }
        let other = if at_start {
            self.seg_before(i)
        } else {
            self.seg_after(i)
        };
        if let (true, Some(o)) = (self.pts[i].smooth, other) {
            match self.segs[o] {
                Seg::Line => {
                    // Keep the handle on the continuation of the line.
                    let far = self.pts[self.seg_point(o, at_start)].p;
                    if (k - far).hypot() > 0.0 {
                        let dir = (k - far).normalize();
                        p = k + dir * (p - k).dot(dir).max(1.0);
                    }
                }
                Seg::Curve(h0, h1) => {
                    let placed = if at_start { h1 } else { h0 };
                    if let Some(h) = placed {
                        let len = (h - k).hypot();
                        let h = k - (p - k).normalize() * len;
                        self.segs[o] = if at_start {
                            Seg::Curve(h0, Some(h))
                        } else {
                            Seg::Curve(Some(h), h1)
                        };
                    }
                }
            }
        }
        if let Seg::Curve(h0, h1) = self.segs[j] {
            self.segs[j] = if at_start {
                Seg::Curve(Some(p), h1)
            } else {
                Seg::Curve(h0, Some(p))
            };
        }
    }

    fn double_click(&mut self, e: &web_sys::MouseEvent) {
        if self.tool != Tool::Select {
            return;
        }
        // The press before the double click selected what's under it.
        let hit = match self.selected {
            Some(hit) => Some(hit),
            None => self.hit_test(draw::canvas_pos(e)),
        };
        match hit {
            Some(Hit::Point(i)) => self.pts[i].smooth = !self.pts[i].smooth,
            Some(Hit::Handle(j, at_start)) => {
                // Toggle placed and automatic.
                let Some((h, placed)) = self.handle(j, at_start) else {
                    return;
                };
                let h = (!placed).then_some(h);
                if let Seg::Curve(h0, h1) = self.segs[j] {
                    self.segs[j] = if at_start {
                        Seg::Curve(h, h1)
                    } else {
                        Seg::Curve(h0, h)
                    };
                }
            }
            Some(Hit::Segment(j, _)) => {
                self.segs[j] = match self.segs[j] {
                    Seg::Line => Seg::Curve(None, None),
                    Seg::Curve(..) => Seg::Line,
                };
                self.selected = None;
            }
            None => return,
        }
        self.sync();
    }

    /// Handle a key press, returning whether it was used.
    pub fn key_down(&mut self, e: &web_sys::KeyboardEvent) -> bool {
        let command = e.meta_key() || e.ctrl_key();
        match e.key().as_str() {
            "p" | "P" if !command => self.tool = Tool::Pen,
            "v" | "V" if !command => {
                self.tool = Tool::Select;
                self.drawing = false;
                self.trailing = None;
            }
            " " => self.preview = true,
            "Escape" | "Enter" => {
                self.drawing = false;
                self.trailing = None;
                self.selected = None;
            }
            "Delete" | "Backspace" => self.delete(),
            "ArrowLeft" | "ArrowRight" | "ArrowUp" | "ArrowDown" => {
                let (x, y) = match e.key().as_str() {
                    "ArrowLeft" => (-1.0, 0.0),
                    "ArrowRight" => (1.0, 0.0),
                    "ArrowUp" => (0.0, -1.0),
                    _ => (0.0, 1.0),
                };
                let step = if command {
                    100.0
                } else if e.shift_key() {
                    10.0
                } else {
                    1.0
                };
                self.nudge(Vec2::new(x, y) * step, e.alt_key());
            }
            _ => return false,
        }
        true
    }

    pub fn key_up(&mut self, e: &web_sys::KeyboardEvent) {
        if e.key() == " " {
            self.preview = false;
        }
    }

    /// Move the selection, or with `all` the whole path. Nudging an automatic
    /// handle places it.
    fn nudge(&mut self, d: Vec2, all: bool) {
        if all {
            for pt in &mut self.pts {
                pt.p += d;
            }
            for seg in &mut self.segs {
                if let Seg::Curve(h0, h1) = seg {
                    for h in [h0, h1].into_iter().flatten() {
                        *h += d;
                    }
                }
            }
            if let Some(h) = &mut self.trailing {
                *h += d;
            }
        } else {
            match self.selected {
                Some(Hit::Point(i)) => self.move_point(i, d),
                Some(Hit::Handle(j, at_start)) => {
                    let Some((h, _)) = self.handle(j, at_start) else {
                        return;
                    };
                    self.move_handle(j, at_start, h + d);
                }
                _ => return,
            }
        }
        self.sync();
    }

    /// Delete the selection. A handle's segment becomes a line. After deleting
    /// a point the last point is selected, so that deleting again while
    /// drawing takes back the points just placed.
    fn delete(&mut self) {
        match self.selected.take() {
            Some(Hit::Handle(j, _)) => self.segs[j] = Seg::Line,
            Some(Hit::Point(i)) => {
                self.delete_point(i);
                self.trailing = None;
                self.selected = self.pts.len().checked_sub(1).map(Hit::Point);
            }
            _ => return,
        }
        self.sync();
    }

    fn delete_point(&mut self, i: usize) {
        let n = self.pts.len();
        let merge = |a: Seg, b: Seg| match (a, b) {
            (Seg::Line, Seg::Line) => Seg::Line,
            (a, b) => {
                let h0 = if let Seg::Curve(h0, _) = a { h0 } else { None };
                let h1 = if let Seg::Curve(_, h1) = b { h1 } else { None };
                Seg::Curve(h0, h1)
            }
        };
        match (self.seg_before(i), self.seg_after(i)) {
            (Some(jp), Some(jn)) => {
                self.segs[jp] = merge(self.segs[jp], self.segs[jn]);
                self.segs.remove(jn);
            }
            (None, Some(jn)) => {
                self.segs.remove(jn);
            }
            (Some(jp), None) => {
                self.segs.remove(jp);
            }
            (None, None) => (),
        }
        self.pts.remove(i);
        if self.closed && n - 1 < 3 {
            self.closed = false;
            self.segs.truncate(self.pts.len().saturating_sub(1));
        }
        if self.pts.is_empty() {
            self.drawing = false;
        }
    }

    /// The drawing as compact JSON: whether it's closed, the points as
    /// `[x, y, smooth]`, and the segments as `0` for a line or the two
    /// handles, each `[x, y]` or `null`.
    fn to_json(&self) -> Value {
        let r = |v: f64| (v * 100.0).round() / 100.0;
        let h = |h: Option<Point>| h.map_or(Value::Null, |h| json!([r(h.x), r(h.y)]));
        json!({
            "c": self.closed,
            "p": self.pts.iter().map(|pt| json!([r(pt.p.x), r(pt.p.y), pt.smooth])).collect::<Vec<_>>(),
            "s": self.segs.iter().map(|seg| match *seg {
                Seg::Line => json!(0),
                Seg::Curve(h0, h1) => json!([h(h0), h(h1)]),
            }).collect::<Vec<_>>(),
        })
    }

    fn from_json(v: &Value) -> Option<(Vec<Pt>, Vec<Seg>, bool)> {
        let point = |v: &Value| Some(Point::new(v.get(0)?.as_f64()?, v.get(1)?.as_f64()?));
        let closed = v.get("c")?.as_bool()?;
        let pts = v
            .get("p")?
            .as_array()?
            .iter()
            .map(|p| {
                Some(Pt {
                    p: point(p)?,
                    smooth: p.get(2)?.as_bool()?,
                })
            })
            .collect::<Option<Vec<_>>>()?;
        let segs = v
            .get("s")?
            .as_array()?
            .iter()
            .map(|s| match s.as_array() {
                Some(h) if h.len() == 2 => Some(Seg::Curve(point(&h[0]), point(&h[1]))),
                Some(_) => None,
                None => Some(Seg::Line),
            })
            .collect::<Option<Vec<_>>>()?;
        let expected = if closed {
            pts.len()
        } else {
            pts.len().saturating_sub(1)
        };
        (segs.len() == expected && (!closed || pts.len() >= 3)).then_some((pts, segs, closed))
    }

    /// Store the drawing in the URL, so it survives a reload and can be
    /// shared.
    fn save_to_url(&self) {
        let Some(window) = web_sys::window() else {
            return;
        };
        let json = self.to_json().to_string();
        let hash = format!("{HASH_PREFIX}{}", js_sys::encode_uri_component(&json));
        if let Ok(history) = window.history() {
            let _ = history.replace_state_with_url(&wasm_bindgen::JsValue::NULL, "", Some(&hash));
        }
    }

    /// Load the drawing from the URL, returning whether there was one.
    fn load_from_url(&mut self) -> bool {
        let hash = web_sys::window().and_then(|w| w.location().hash().ok());
        let Some(encoded) = hash.as_deref().and_then(|h| h.strip_prefix(HASH_PREFIX)) else {
            return false;
        };
        let Some(json) = js_sys::decode_uri_component(encoded)
            .ok()
            .and_then(|s| s.as_string())
        else {
            return false;
        };
        let Some((pts, segs, closed)) = serde_json::from_str(&json)
            .ok()
            .and_then(|v| Self::from_json(&v))
        else {
            return false;
        };
        self.load(pts, segs, closed);
        true
    }
}

/// Lock `p` to the horizontal or vertical through `anchor`, whichever is
/// nearer.
fn axis_locked(p: Point, anchor: Point) -> Point {
    let d = p - anchor;
    if d.x.abs() > d.y.abs() {
        Point::new(p.x, anchor.y)
    } else {
        Point::new(anchor.x, p.y)
    }
}

/// A handle: a line from its point, dashed and ending in a cross if it's
/// automatic, solid and ending in a dot if it's placed.
fn handle_view(k: Point, h: Point, placed: bool, selected: bool) -> impl DomView<PenState> {
    let kind = if placed { "placed" } else { "auto" };
    let mut class = vec!["hpt", kind];
    if selected {
        class.push("sel");
    }
    let r = if selected { 4.0 } else { 3.0 };
    let marker = if placed {
        Either::A(draw::dot(h, r, class))
    } else {
        Either::B(draw::cross(h, r, class))
    };
    g((draw::segment(k, h, vec!["handle", kind]), marker))
}

pub fn view(state: &mut PenState, show_comb: bool) -> impl DomView<PenState> {
    let segments = state.spec.segments();
    let bez = state.spec.render(0.1).to_svg();
    if state.preview {
        let canvas = svg(draw::svg_path(bez, "fill"))
            .id("canvas")
            .attr("width", WIDTH)
            .attr("height", HEIGHT);
        return Either::A(div(canvas));
    }
    let curve = draw::svg_path(bez, "curve");
    let comb = show_comb.then(|| draw::svg_path(draw::comb(segments).to_svg(), "comb"));
    let sel = state.selected;
    let mut handles = vec![];
    for j in 0..state.segs.len() {
        for at_start in [true, false] {
            let Some((h, placed)) = state.handle(j, at_start) else {
                continue;
            };
            let k = state.pts[state.seg_point(j, at_start)].p;
            let selected = sel == Some(Hit::Handle(j, at_start));
            handles.push(handle_view(k, h, placed, selected));
        }
    }
    let trailing = state
        .trailing
        .and_then(|h| Some(handle_view(state.pts.last()?.p, h, false, false)));
    // The first point of an open path is a bar across the curve.
    let bar_first = !state.closed && !segments.is_empty();
    let first_bar = bar_first.then(|| {
        let p0 = state.pts[0].p;
        let normal = Vec2::from_angle(segments[0].tangent_angle(0.0)).turn_90();
        let mut class = vec!["firstbar"];
        if sel == Some(Hit::Point(0)) {
            class.push("sel");
        }
        draw::segment(p0 - 6.0 * normal, p0 + 6.0 * normal, class)
    });
    let points: Vec<_> = state
        .pts
        .iter()
        .enumerate()
        .skip(usize::from(bar_first))
        .map(|(i, pt)| {
            let kind = if pt.smooth { "smooth" } else { "corner" };
            let mut class = vec!["knot", kind];
            if sel == Some(Hit::Point(i)) {
                class.push("sel");
            }
            if pt.smooth {
                Either::A(draw::dot(pt.p, 5.0, class))
            } else {
                Either::B(draw::square(pt.p, 4.5, class))
            }
        })
        .collect();
    let tool_button = |label: &'static str, tool: Tool, active: Tool| {
        button(label)
            .class((tool == active).then_some("active"))
            .on_click(move |s: &mut PenState, _| {
                s.tool = tool;
                if tool == Tool::Select {
                    s.drawing = false;
                    s.trailing = None;
                }
            })
    };
    let rule = state.spec.fixed_tension();
    let rule_button = |label: &'static str, rule: FixedTension, active: FixedTension| {
        button(label)
            .class((rule == active).then_some("active"))
            .on_click(move |s: &mut PenState, _| s.set_fixed_tension(rule))
    };
    let toolbar = div((
        div((
            tool_button("Pen (P)", Tool::Pen, state.tool),
            tool_button("Select (V)", Tool::Select, state.tool),
        ))
        .class("group"),
        div((
            button("Clear").on_click(|s: &mut PenState, _| s.clear()),
            button("Sample").on_click(|s: &mut PenState, _| s.load_sample()),
            button("Stadium").on_click(|s: &mut PenState, _| s.load_stadium()),
        ))
        .class("group"),
        div((
            span("Fixed-angle segments:"),
            rule_button("S9", FixedTension::S9, rule),
            rule_button("Euler", FixedTension::Euler, rule),
        ))
        .class("group"),
        span(if state.pts.len() < 2 {
            String::new()
        } else {
            draw::status(state.ok, state.spec.residual(), state.ms)
        })
        .class("status"),
    ))
    .class("group");
    let help = div(match state.tool {
        Tool::Pen => {
            "Pen: click for a corner joined by a line, alt-click for a smooth point joined \
             by a curve, or drag to pull out a handle; shift locks to horizontal or \
             vertical. Click the first point to close; Esc to finish; Delete takes back \
             the last point. Drag points and handles to move them; alt-click a point to \
             toggle smooth and corner; click the end of an open path to continue it, or a \
             segment to insert a point. Hold space to see the fill."
        }
        Tool::Select => {
            "Select: drag points and handles (shift locks the axis); dragging an automatic \
             handle (dashed, ×) places it. Double-click a point to toggle smooth and \
             corner, a handle to toggle placed and automatic, or a segment to toggle line \
             and curve. Delete a handle to make its segment a line. Arrows nudge (shift \
             10, cmd 100, alt the whole path). Click again to cycle overlapping points. \
             Hold space to see the fill."
        }
    })
    .class("help");
    let canvas = svg(g((comb, curve, handles, trailing, points, first_bar)))
        .id("canvas")
        .attr("width", WIDTH)
        .attr("height", HEIGHT)
        .on_pointerdown(|s: &mut PenState, e| s.pointer_down(&e))
        .on_pointermove(|s: &mut PenState, e| s.pointer_move(&e))
        .on_pointerup(|s: &mut PenState, _| s.pointer_up())
        .on_dblclick(|s: &mut PenState, e| s.double_click(&e));
    Either::B(div((toolbar, help, canvas)))
}
