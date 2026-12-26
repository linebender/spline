//! Interactive demos of the spline crate: a pen tool for a spline with
//! explicit control, and an interpolating spline.

mod draw;
mod interp;
mod pen;

use xilem_web::core::one_of::Either;
use xilem_web::elements::html::{button, div, input, label};
use xilem_web::interfaces::*;
use xilem_web::{document_body, App, DomView};

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Pen,
    Interp,
}

struct AppState {
    mode: Mode,
    show_comb: bool,
    pen: pen::PenState,
    interp: interp::InterpState,
}

fn app_logic(state: &mut AppState) -> impl DomView<AppState> {
    let mode_button = |label: &'static str, mode: Mode, active: Mode| {
        button(label)
            .class((mode == active).then_some("active"))
            .on_click(move |s: &mut AppState, _| s.mode = mode)
    };
    let header = xilem_web::elements::html::header((
        div((
            mode_button("Pen tool", Mode::Pen, state.mode),
            mode_button("Interpolating spline", Mode::Interp, state.mode),
        ))
        .class("group"),
        label((
            input(())
                .type_("checkbox")
                .checked(state.show_comb)
                .on_click(|s: &mut AppState, _| s.show_comb = !s.show_comb),
            "Curvature comb",
        )),
    ));
    let show_comb = state.show_comb;
    let body = match state.mode {
        Mode::Pen => {
            Either::A(pen::view(&mut state.pen, show_comb).map_state(|s: &mut AppState| &mut s.pen))
        }
        Mode::Interp => Either::B(
            interp::view(&mut state.interp, show_comb).map_state(|s: &mut AppState| &mut s.interp),
        ),
    };
    div((header, body))
        .id("app")
        .attr("tabindex", 0)
        .on_keydown(|s: &mut AppState, e| {
            let used = match s.mode {
                Mode::Pen => s.pen.key_down(&e),
                Mode::Interp => {
                    s.interp.key(&e.key());
                    e.key() == "Backspace"
                }
            };
            if used {
                e.prevent_default();
            }
        })
        .on_keyup(|s: &mut AppState, e| {
            if s.mode == Mode::Pen {
                s.pen.key_up(&e);
            }
        })
}

fn main() {
    console_error_panic_hook::set_once();
    let state = AppState {
        mode: Mode::Pen,
        show_comb: false,
        pen: pen::PenState::default(),
        interp: interp::InterpState::default(),
    };
    App::new(document_body(), state, app_logic).run();
}
