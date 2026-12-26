//! Shared drawing and input helpers.

use kurbo::{BezPath, ParamCurve, Point, Vec2};
use spline::Hyperbezier;
use wasm_bindgen::JsCast;
use xilem_web::elements::svg::{circle, line, path, rect};
use xilem_web::interfaces::*;
use xilem_web::DomView;

/// Size of the drawing area, in CSS pixels.
pub const WIDTH: f64 = 1000.0;
pub const HEIGHT: f64 = 640.0;

/// Distance within which a pointer hits a point.
pub const HIT_RADIUS: f64 = 8.0;

/// The position of a mouse event in the drawing area.
pub fn canvas_pos(e: &web_sys::MouseEvent) -> Point {
    let canvas = web_sys::window()
        .and_then(|w| w.document())
        .and_then(|d| d.get_element_by_id("canvas"));
    match canvas {
        Some(el) => {
            // Inside the border.
            let r = el.get_bounding_client_rect();
            let x = r.left() + el.client_left() as f64;
            let y = r.top() + el.client_top() as f64;
            Point::new(e.client_x() as f64 - x, e.client_y() as f64 - y)
        }
        None => Point::new(e.client_x() as f64, e.client_y() as f64),
    }
}

/// Capture the pointer to the element handling the event, so a drag keeps
/// going outside it.
pub fn capture(e: &web_sys::PointerEvent) {
    if let Some(el) = e
        .current_target()
        .and_then(|t| t.dyn_into::<web_sys::Element>().ok())
    {
        let _ = el.set_pointer_capture(e.pointer_id());
    }
    e.prevent_default();
}

/// The current time in milliseconds.
pub fn now() -> f64 {
    web_sys::window()
        .and_then(|w| w.performance())
        .map_or(0.0, |p| p.now())
}

/// A curvature comb along the segments: teeth normal to the curve, with
/// length proportional to curvature, and the curve through their tips.
pub fn comb(segments: &[Hyperbezier]) -> BezPath {
    const SCALE: f64 = 4000.0;
    const SAMPLES: usize = 32;
    let mut path = BezPath::new();
    for seg in segments {
        let mut tips = Vec::with_capacity(SAMPLES + 1);
        for i in 0..=SAMPLES {
            let t = i as f64 / SAMPLES as f64;
            let p = seg.eval(t);
            let normal = Vec2::from_angle(seg.tangent_angle(t)).turn_90();
            let tip = p - SCALE * seg.curvature(t) * normal;
            if i % 2 == 0 {
                path.move_to(p);
                path.line_to(tip);
            }
            tips.push(tip);
        }
        path.move_to(tips[0]);
        for tip in &tips[1..] {
            path.line_to(*tip);
        }
    }
    path
}

/// The parameter and distance of the point on a segment nearest to `p`, by
/// sampling.
pub fn nearest(seg: &Hyperbezier, p: Point) -> (f64, f64) {
    const SAMPLES: usize = 64;
    (0..=SAMPLES)
        .map(|i| {
            let t = i as f64 / SAMPLES as f64;
            (t, (seg.eval(t) - p).hypot())
        })
        .fold((0.0, f64::INFINITY), |a, b| if b.1 < a.1 { b } else { a })
}

/// Format a solve status line.
pub fn status(ok: bool, residual: f64, ms: f64) -> String {
    if ok {
        format!("residual {residual:.1e}, solved in {ms:.2} ms")
    } else {
        format!("some segment has no solution ({ms:.2} ms)")
    }
}

// The class lists below are set as one attribute: xilem_web 0.4's class
// modifier doesn't remove classes that drop out of a changing list.

/// An SVG path.
pub fn svg_path<S: 'static>(d: String, class: &'static str) -> impl DomView<S> {
    path(()).attr("d", d).class(class)
}

/// A line segment.
pub fn segment<S: 'static>(a: Point, b: Point, classes: Vec<&'static str>) -> impl DomView<S> {
    line(())
        .attr("x1", a.x)
        .attr("y1", a.y)
        .attr("x2", b.x)
        .attr("y2", b.y)
        .attr("class", classes.join(" "))
}

/// A dot.
pub fn dot<S: 'static>(c: Point, r: f64, classes: Vec<&'static str>) -> impl DomView<S> {
    circle(())
        .attr("cx", c.x)
        .attr("cy", c.y)
        .attr("r", r)
        .attr("class", classes.join(" "))
}

/// A square.
pub fn square<S: 'static>(c: Point, half: f64, classes: Vec<&'static str>) -> impl DomView<S> {
    rect(())
        .attr("x", c.x - half)
        .attr("y", c.y - half)
        .attr("width", 2.0 * half)
        .attr("height", 2.0 * half)
        .attr("class", classes.join(" "))
}

/// A cross, for an automatic handle.
pub fn cross<S: 'static>(c: Point, half: f64, classes: Vec<&'static str>) -> impl DomView<S> {
    let d = format!(
        "M{} {}L{} {}M{} {}L{} {}",
        c.x - half,
        c.y - half,
        c.x + half,
        c.y + half,
        c.x - half,
        c.y + half,
        c.x + half,
        c.y - half
    );
    path(()).attr("d", d).attr("class", classes.join(" "))
}
