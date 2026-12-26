//! The interpolating spline: a curve through knots, with continuous
//! curvature.

use kurbo::Point;
use spline::Spline;
use xilem_web::elements::html::{button, div, span};
use xilem_web::elements::svg::{g, svg};
use xilem_web::interfaces::*;
use xilem_web::DomView;

use crate::draw::{self, HEIGHT, HIT_RADIUS, WIDTH};

pub struct InterpState {
    spline: Spline,
    selected: Option<usize>,
    drag: Option<usize>,
    ok: bool,
    ms: f64,
}

impl Default for InterpState {
    fn default() -> Self {
        // The knots of the S9 demo, scaled up.
        let knots = [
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
        .map(|(x, y)| Point::new(2.2 * x + 60.0, 2.2 * y + 20.0))
        .collect();
        let mut state = InterpState {
            spline: Spline::new(knots, false),
            selected: None,
            drag: None,
            ok: true,
            ms: 0.0,
        };
        state.solve();
        state
    }
}

impl InterpState {
    fn solve(&mut self) {
        let t = draw::now();
        self.ok = self.spline.solve();
        self.ms = draw::now() - t;
    }

    fn set_knots(&mut self, knots: Vec<Point>, closed: bool) {
        if closed == self.spline.is_closed() {
            self.spline.set_knots(knots);
        } else {
            self.spline = Spline::new(knots, closed);
        }
        self.solve();
    }

    fn hit_knot(&self, p: Point) -> Option<usize> {
        let knots = self.spline.knots();
        (0..knots.len())
            .filter(|&i| (knots[i] - p).hypot() < HIT_RADIUS)
            .min_by(|&a, &b| (knots[a] - p).hypot().total_cmp(&(knots[b] - p).hypot()))
    }

    fn pointer_down(&mut self, e: &web_sys::PointerEvent) {
        let p = draw::canvas_pos(e);
        draw::capture(e);
        if let Some(i) = self.hit_knot(p) {
            self.selected = Some(i);
            self.drag = Some(i);
            return;
        }
        let mut knots = self.spline.knots().to_vec();
        // Insert into the nearest segment with alt or shift, else append.
        let i = match (e.alt_key() || e.shift_key())
            .then(|| self.nearest_segment(p))
            .flatten()
        {
            Some(j) => j + 1,
            None => knots.len(),
        };
        knots.insert(i, p);
        self.set_knots(knots, self.spline.is_closed());
        self.selected = Some(i);
        self.drag = Some(i);
    }

    fn nearest_segment(&self, p: Point) -> Option<usize> {
        self.spline
            .segments()
            .iter()
            .enumerate()
            .map(|(j, seg)| (j, draw::nearest(seg, p).1))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(j, _)| j)
    }

    fn pointer_move(&mut self, e: &web_sys::PointerEvent) {
        if let Some(i) = self.drag {
            self.spline.set_knot(i, draw::canvas_pos(e));
            self.solve();
        }
    }

    pub fn key(&mut self, key: &str) {
        match key {
            "Delete" | "Backspace" => {
                if let Some(i) = self.selected.take() {
                    let mut knots = self.spline.knots().to_vec();
                    knots.remove(i);
                    self.set_knots(knots, self.spline.is_closed());
                }
            }
            "Escape" => self.selected = None,
            _ => (),
        }
    }
}

pub fn view(state: &mut InterpState, show_comb: bool) -> impl DomView<InterpState> {
    let curve = draw::svg_path(state.spline.render(0.1).to_svg(), "curve");
    let comb =
        show_comb.then(|| draw::svg_path(draw::comb(state.spline.segments()).to_svg(), "comb"));
    let knots: Vec<_> = state
        .spline
        .knots()
        .iter()
        .enumerate()
        .map(|(i, k)| {
            let mut class = vec!["knot"];
            if state.selected == Some(i) {
                class.push("sel");
            }
            draw::dot(*k, 5.0, class)
        })
        .collect();
    let closed = state.spline.is_closed();
    let toolbar = div((
        div((
            button("Closed").class(closed.then_some("active")).on_click(
                |s: &mut InterpState, _| {
                    let knots = s.spline.knots().to_vec();
                    let closed = !s.spline.is_closed();
                    s.set_knots(knots, closed);
                },
            ),
            button("Clear").on_click(|s: &mut InterpState, _| {
                s.set_knots(vec![], s.spline.is_closed());
                s.selected = None;
            }),
            button("Reset").on_click(|s: &mut InterpState, _| *s = InterpState::default()),
        ))
        .class("group"),
        span(format!(
            "{} knots, {}",
            state.spline.knots().len(),
            draw::status(state.ok, state.spline.residual(), state.ms)
        ))
        .class("status"),
    ))
    .class("group");
    let help = div(
        "Click to add a knot at the end, or with alt or shift to insert it into the \
         nearest segment. Drag knots to move them. Delete removes the selected knot.",
    )
    .class("help");
    let canvas = svg(g((comb, curve, knots)))
        .id("canvas")
        .attr("width", WIDTH)
        .attr("height", HEIGHT)
        .on_pointerdown(|s: &mut InterpState, e| s.pointer_down(&e))
        .on_pointermove(|s: &mut InterpState, e| s.pointer_move(&e))
        .on_pointerup(|s: &mut InterpState, _| s.drag = None);
    div((toolbar, help, canvas))
}
