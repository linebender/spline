use kurbo::{ParamCurve, Point};
use spline::{HyperbezParams, Hyperbezier};

fn main() {
    let params = HyperbezParams::from_cesaro(-10., 5., 2.0, -2.0);
    let p0 = Point::new(100., 100.);
    let p1 = Point::new(300., 200.);
    let hb = Hyperbezier::from_points_params(params, p0, p1);
    println!("{hb:?}");
    let p = hb.render(1.0);
    println!("{}", p.to_svg());
    let p = hb.subsegment(0.1..0.8).render(1.0);
    println!("{}", p.to_svg());
}
