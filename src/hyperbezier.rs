//! The math for the hyperbezier curve family.

use kurbo::common as coeffs;
use kurbo::{Affine, BezPath, PathEl, Point, Vec2};

use crate::util;

/// Parameters for a hyperbezier curve.
///
/// A hyperbezier is a curve defined by curvature as a function of arclength.
/// It is similar to the Spiro curve in this way, but for some of the parameter
/// space the function is different.
///
/// The parameter space is four dimensional. It is broken down symmetrically
/// into two parameters that predominantly affect one side of the curve, and
/// the curvature contributions are added:
///
/// k(s) = k0 * f(bias0, 1 - s) + k1 * f(bias1, s)
///
/// The "f" function takes a bias parameter, which can also be thought of as
/// tension. This value ranges from about -1 to exactly 2, with 2 representing
/// a cusp (infinitely high tension at the endpoint). For bias values less than
/// 1, it is defined thus:
///
/// f(bias, s) = s + 6 * (1 - bias) * (s^2 - s^3 - s)
///
/// For bias values greater than one, it is defined thus:
///
/// f(bias, s) = c * s / (1 + (bias - 1) * s) ^ 2
///
/// Here, c is a normalization term chosen so that the integral of f from s=0
/// to s=1 is 1.
///
/// A few observation. If both bias values are 1, then the curve is an Euler
/// spiral. If both bias values are less than 1, then curvature is a cubic
/// polynomial as a function of arclength, so it is a Spiro curve.
#[derive(Copy, Clone, Debug)]
pub struct HyperBezier {
    pub k0: f64,
    pub bias0: f64,
    pub k1: f64,
    pub bias1: f64,
}

/// An intermediate parametrization of the curve family.
///
/// Here, angles are given relative to the chord, but the bias parameters
/// are the same as for `HyperBezier`.
#[derive(Copy, Clone, Debug)]
pub struct ThetaParams {
    pub th0: f64,
    pub bias0: f64,
    pub th1: f64,
    pub bias1: f64,
}

/// Result of measuring the curve.
///
/// The `th0` and `th1` values are defined so that if they are have the
/// same sign, the curve is convex, but if they are opposite signs, it is
/// an "s" shape.
#[derive(Copy, Clone, Debug)]
pub struct HyperBezierResult {
    /// Tangent angle from the chord to the curve at the start point.
    pub th0: f64,
    /// Tangent angle from the chord to the curve at the end point.
    pub th1: f64,
    /// Length of the chord assuming total arclength = 1.
    pub chord: f64,
    pub k0: f64,
    pub k1: f64,
}

impl HyperBezier {
    /// Compute the angle for the given parameter.
    ///
    /// The argument is an arclength parametrization, ranging from 0 to 1.
    ///
    /// The returned angle is relative only, in other words there could be an
    /// arbitrary rotation of the entire curve.
    pub fn compute_theta(&self, s: f64) -> f64 {
        self.k1 * integrate_basis(self.bias1, s) - self.k0 * integrate_basis(self.bias0, 1.0 - s)
    }

    /// Compute the endpoint tangent angles and the chord length.
    pub fn compute(&self) -> HyperBezierResult {
        let b0 = BasisUnit::from_bias(self.bias0);
        let b1 = BasisUnit::from_bias(self.bias1);
        self.compute_with_units(b0, b1)
    }

    #[inline]
    fn compute_with_units(&self, b0: BasisUnit, b1: BasisUnit) -> HyperBezierResult {
        let integral = integrate_24(self.k0, b0, self.k1, b1, 0.0, 1.0);
        let th_chord = integral.atan2();
        let chord = integral.hypot();
        let th0 = th_chord - (-self.k0);
        let th1 = self.k1 - th_chord;
        let k0 = chord * self.k0 * b0.compute_k(self.bias0);
        let k1 = chord * self.k1 * b1.compute_k(self.bias1);
        HyperBezierResult {
            th0,
            th1,
            chord,
            k0,
            k1,
        }
    }

    #[allow(dead_code)]
    fn integrate(&self, t0: f64, t1: f64, order: usize) -> Vec2 {
        let b0 = BasisUnit::from_bias(self.bias0);
        let b1 = BasisUnit::from_bias(self.bias1);
        if order == 24 {
            return integrate_24(self.k0, b0, self.k1, b1, t0, t1);
        }
        let c = match order {
            3 => coeffs::GAUSS_LEGENDRE_COEFFS_3,
            5 => coeffs::GAUSS_LEGENDRE_COEFFS_5,
            7 => coeffs::GAUSS_LEGENDRE_COEFFS_7,
            9 => coeffs::GAUSS_LEGENDRE_COEFFS_9,
            11 => coeffs::GAUSS_LEGENDRE_COEFFS_11,
            _ => panic!("don't have coefficients for {}", order),
        };
        let mut result = Vec2::ZERO;
        let tm = 0.5 * (t1 + t0);
        let dt = 0.5 * (t1 - t0);
        for (wi, xi) in c {
            let t = tm + dt * xi;
            let th = self.k1 * b1.eval(t) - self.k0 * b0.eval(1.0 - t);
            result += *wi * Vec2::from_angle(th);
        }
        dt * result
    }

    /// Render to a [`BezPath`].
    pub fn render(&self, n: usize) -> BezPath {
        self.render_elements(n).collect()
    }

    /// Render to bezier elements.
    ///
    /// The current algorithm just does a fixed subdivision based on arclength,
    /// but should be adaptive in several ways; more subdivision for twistier
    /// curves, and also more sophisticated parametrization (important as tension
    /// increases).
    pub fn render_elements<'a>(&'a self, n: usize) -> impl Iterator<Item = PathEl> + 'a {
        let b0 = BasisUnit::from_bias(self.bias0);
        let b1 = BasisUnit::from_bias(self.bias1);
        let k0 = self.k0;
        let k1 = self.k1;
        let v = integrate_24(k0, b0, k1, b1, 0.0, 1.0);
        let a = Affine::new([v.x, v.y, -v.y, v.x, 0.0, 0.0]).inverse();
        let step = 1.0 / (n as f64);
        fn calc_t(bias: f64) -> f64 {
            if bias >= 1.0 {
                (2.0 - bias).sqrt() * (1.0 / 3.0)
            } else {
                // Possibly this should increase for low tension curves, but that's not
                // obvious.
                1.0 / 3.0
            }
        }
        let t1 = calc_t(self.bias0);
        let t2 = 1.0 - calc_t(self.bias1);
        let mut last_p = Point::ZERO;
        let mut last_v = step * t1 * Vec2::from_angle(-k0);
        let mut i = 0;
        let mut first = Some(PathEl::MoveTo(last_p));
        std::iter::from_fn(move || {
            if let Some(first) = first.take() {
                return Some(first);
            }
            i += 1;
            if i <= n {
                let u = (i as f64) * step;
                let um = 1.0 - u;
                let t = 3.0 * u * um * (um * t1 + u * t2) + u.powi(3);
                let p = integrate_24(k0, b0, k1, b1, 0.0, t).to_point();
                let p1 = last_p + last_v;
                let dt = um * um * t1 + 2.0 * u * um * (t2 - t1) + u * u * (1.0 - t2);
                let th = k1 * b1.eval(t) - k0 * b0.eval(1.0 - t);
                let v = step * dt * Vec2::from_angle(th);
                let p2 = p - v;
                let next = PathEl::CurveTo(a * p1, a * p2, a * p);
                last_v = v;
                last_p = p;
                Some(next)
            } else {
                None
            }
        })
    }

    /// Suggest a number of subdivisions for rendering.
    ///
    /// This is a bit of a hacky heuristic.
    pub fn render_subdivisions(&self) -> usize {
        2 + (self.k0.abs() + self.k1.abs()).floor() as usize
    }

    /// Solve for curve params, given theta params.
    pub fn solve_for_theta(params: &ThetaParams) -> HyperBezier {
        let ThetaParams {
            th0,
            bias0,
            th1,
            bias1,
        } = *params;
        let b0 = BasisUnit::from_bias(bias0);
        let b1 = BasisUnit::from_bias(bias1);
        let mut dth = 0.0;
        let mut lastxy: Option<(f64, f64)> = None;
        const N: usize = 10;
        for i in 0..N {
            let params = HyperBezier {
                k0: th0 + 0.5 * dth,
                bias0,
                k1: th1 - 0.5 * dth,
                bias1,
            };
            if i == N - 1 {
                return params;
            }
            let result = params.compute_with_units(b0, b1);
            let th_err = util::mod_tau(th0 - th1 - (result.th0 - result.th1));
            if th_err.abs() < 1e-3 {
                return params;
            }
            // Secant method
            let nextxy = (dth, th_err);
            let delta = if let Some(lastxy) = lastxy {
                (nextxy.0 - lastxy.0) / (nextxy.1 - lastxy.1)
            } else {
                -0.5
            };
            dth -= delta * th_err;
            lastxy = Some(nextxy);
        }
        unreachable!()
    }

    /// Solve for curve params, given bezier control points.
    ///
    /// The points are given relative to p0 at (0, 0) and p3 at
    /// (1, 0).
    pub fn solve(p1: Point, p2: Point) -> HyperBezier {
        let (th0, bias0) = Self::params_for_v(p1.to_vec2());
        let (th1, bias1) = Self::params_for_v(Point::new(1.0, 0.0) - p2);
        // TODO: signs feel reversed here, but it all works out in the end.
        let theta_params = ThetaParams {
            th0: -th0,
            bias0,
            th1,
            bias1,
        };
        Self::solve_for_theta(&theta_params)
    }

    /// Determine params for a control arm.
    ///
    /// Return values are theta and bias.
    pub(crate) fn params_for_v(v: Vec2) -> (f64, f64) {
        let th = v.atan2();
        // This formula ensures that bezier parameters approximating
        // a circular arc map to a bias of 1.0.
        let a = v.hypot() * 1.5 * (th.cos() + 1.0);
        let bias = if a < 1.0 {
            2.0 - a * a
        } else {
            1.0 + 2.0 * (0.5 * (1.0 - a)).tanh()
        };
        (th, bias)
    }

    /// Determine control arm position from params.
    ///
    /// This function should be the inverse of `params_for_v`
    pub(crate) fn v_for_params(th: f64, bias: f64) -> Vec2 {
        let a = if bias >= 1.0 {
            (2.0 - bias).sqrt()
        } else {
            // Bias may not be bounded from below, we probably want
            // to rethink this...
            1.0 - 2.0 * (0.5 * (bias - 1.0)).atanh()
        };
        let len = a / (1.5 * (th.cos() + 1.0));
        len * Vec2::from_angle(th)
    }
}

const MAX_A: f64 = 1.0 - 1e-4;

/// Compute integral of basis function.
///
/// The integral of the basis function can be represented as a reasonably
/// simple closed-form analytic formula.
///
/// Note: this is normalized so that f(1) - f(0) = 1.
///
/// This is oriented for the rightmost control point.
fn integrate_basis(bias: f64, s: f64) -> f64 {
    if bias <= 1.0 {
        let iy0 = 4.0 * s.powi(3) - 3.0 * s.powi(4);
        let iy1 = s.powi(2);
        iy0 + bias * (iy1 - iy0)
    } else if bias < 1.0002 {
        // This is a more numerically robust approximation to the
        // exact analytical formula in the next clause.
        let b = (bias - 1.0) * (4.0 / 3.0);
        (1.0 - b) * s.powi(2) + b * s.powi(3)
    } else {
        let a = (bias - 1.0).min(MAX_A);
        let norm = 1.0 / (1.0 - a) + (1.0 - a).ln() - 1.0;
        (1.0 / (1.0 - a * s) + (1.0 - a * s).ln() - 1.0) / norm
    }
}

/// Compute curvature at endpoint.
fn compute_k(bias: f64) -> f64 {
    if bias <= 1.0 {
        bias * 2.0
    } else if bias < 1.0007 {
        let a = bias - 1.0;
        // A few terms of the Taylors series expansion of the formula below.
        2.0 + 4.0 / 3.0 * a + 11.0 / 9.0 * a * a
    } else {
        let a = (bias - 1.0).min(MAX_A);
        // Reciprocal of integral
        let sr = (a * a) / (1.0 / (1.0 - a) + (1.0 - a).ln() - 1.0);
        sr / (1.0 - a).powi(2)
    }
}

/// Compute bias given relative endpoint curvature.
///
/// This is the inverse of compute_k.
pub(crate) fn compute_k_inv(k: f64) -> f64 {
    if k <= 2.0 {
        k * 0.5
    } else {
        // We'll solve this by bisection for now, just for simplicity.
        // I'm sure there are much better approximations.
        let mut est_lo = 2.0 - 2.0 / k;
        let mut est_hi = 2.0 - 1.0 / k;
        const N: usize = 20;
        for _ in 0..N {
            let est = 0.5 * (est_lo + est_hi);
            if compute_k(est) > k {
                est_hi = est;
            } else {
                est_lo = est;
            }
        }
        0.5 * (est_lo + est_hi)
    }
}

#[derive(Copy, Clone)]
enum BasisUnit {
    /// Polynomial basis for `bias < 1.0002`: `s^2 * (c2 + s * (c3 + s * c4))`.
    Poly { c2: f64, c3: f64, c4: f64 },
    /// Logarithmic basis for `bias >= 1.0002`: `(1 / (1 - a * s) + ln(1 - a * s) - 1) * inv_norm`.
    Log { a: f64, inv_norm: f64 },
}

impl BasisUnit {
    #[inline]
    fn from_bias(bias: f64) -> Self {
        if bias <= 1.0 {
            let one_minus_b = 1.0 - bias;
            Self::Poly {
                c2: bias,
                c3: 4.0 * one_minus_b,
                c4: -3.0 * one_minus_b,
            }
        } else if bias < 1.0002 {
            let b = (bias - 1.0) * (4.0 / 3.0);
            Self::Poly {
                c2: 1.0 - b,
                c3: b,
                c4: 0.0,
            }
        } else {
            let a = (bias - 1.0).min(MAX_A);
            let norm = 1.0 / (1.0 - a) + (1.0 - a).ln() - 1.0;
            Self::Log {
                a,
                inv_norm: 1.0 / norm,
            }
        }
    }

    #[inline]
    fn eval(self, s: f64) -> f64 {
        match self {
            Self::Poly { c2, c3, c4 } => {
                let s2 = s * s;
                s2 * (c2 + s * (c3 + s * c4))
            }
            Self::Log { a, inv_norm } => {
                let u = 1.0 - a * s;
                (1.0 / u + u.ln() - 1.0) * inv_norm
            }
        }
    }

    #[inline]
    fn compute_k(self, bias: f64) -> f64 {
        if bias >= 1.0007 {
            if let Self::Log { a, inv_norm } = self {
                let one_minus_a = 1.0 - a;
                let sr = (a * a) * inv_norm;
                return sr / (one_minus_a * one_minus_a);
            }
        }
        compute_k(bias)
    }
}

#[inline]
fn integrate_24_scalar(k0: f64, b0: BasisUnit, k1: f64, b1: BasisUnit, t0: f64, t1: f64) -> Vec2 {
    let mut rx = 0.0;
    let mut ry = 0.0;
    let tm = 0.5 * (t1 + t0);
    let dt = 0.5 * (t1 - t0);
    for &(wi, xi) in coeffs::GAUSS_LEGENDRE_COEFFS_24 {
        let t = tm + dt * xi;
        let th = k1 * b1.eval(t) - k0 * b0.eval(1.0 - t);
        let (sin, cos) = th.sin_cos();
        rx += wi * cos;
        ry += wi * sin;
    }
    Vec2::new(dt * rx, dt * ry)
}

#[inline]
fn integrate_24(k0: f64, b0: BasisUnit, k1: f64, b1: BasisUnit, t0: f64, t1: f64) -> Vec2 {
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma")
        {
            // SAFETY: AVX2 and FMA support verified at runtime above.
            return unsafe { avx2_quad::integrate_24_avx2_fma(k0, b0, k1, b1, t0, t1) };
        }
    }
    integrate_24_scalar(k0, b0, k1, b1, t0, t1)
}

#[cfg(target_arch = "x86_64")]
mod avx2_quad {
    use std::arch::x86_64::*;

    use kurbo::common as coeffs;
    use kurbo::Vec2;

    use super::BasisUnit;

    #[inline(always)]
    unsafe fn splat_bits(bits: u64) -> __m256d {
        _mm256_castsi256_pd(_mm256_set1_epi64x(bits as i64))
    }

    /// 4-wide binary64 natural logarithm (sqrt(2)/2-centered mantissa reduction,
    /// compensated `u = (m - 1)/(m + 1)`, degree-19 Estrin FMA polynomial, TwoSum).
    #[target_feature(enable = "avx2,fma")]
    #[inline]
    unsafe fn log_f64x4(x: __m256d) -> __m256d {
        let vshift = _mm256_set1_epi64x(0x7ff0_0000_0000_0000u64 as i64);
        let vlim = _mm256_set1_epi64x(-0x0020_0000_0000_0000i64);
        let u = _mm256_castpd_si256(x);
        let shifted = _mm256_add_epi64(u, vshift);
        let ok = _mm256_cmpgt_epi64(vlim, shifted);
        if _mm256_movemask_pd(_mm256_castsi256_pd(ok)) != 0xf {
            let mut arr = [0.0f64; 4];
            _mm256_storeu_pd(arr.as_mut_ptr(), x);
            for v in &mut arr {
                *v = v.ln();
            }
            return _mm256_loadu_pd(arr.as_ptr());
        }

        let u_adj = _mm256_add_epi64(u, _mm256_set1_epi64x(0x0009_5f61_9980_c433u64 as i64));
        let e_u = _mm256_srli_epi64(u_adj, 52);
        let e_bits = _mm256_add_epi64(e_u, _mm256_set1_epi64x(0x4337_ffff_ffff_fc01u64 as i64));
        let e = _mm256_sub_pd(
            _mm256_castsi256_pd(e_bits),
            splat_bits(0x4338_0000_0000_0000),
        );
        let m_bits = _mm256_add_epi64(
            _mm256_and_si256(u_adj, _mm256_set1_epi64x(0x000f_ffff_ffff_ffffu64 as i64)),
            _mm256_set1_epi64x(0x3fe6_a09e_667f_3bcdu64 as i64),
        );
        let m = _mm256_castsi256_pd(m_bits);

        let one = _mm256_set1_pd(1.0);
        let two = _mm256_set1_pd(2.0);
        let f = _mm256_sub_pd(m, one);
        let d = _mm256_add_pd(two, f);
        let d_lo = _mm256_sub_pd(f, _mm256_sub_pd(d, two));
        let inv_d = _mm256_div_pd(one, d);
        let u_f = _mm256_mul_pd(f, inv_d);
        let nu = _mm256_xor_pd(u_f, splat_bits(0x8000_0000_0000_0000));
        let u_lo = _mm256_mul_pd(_mm256_fmadd_pd(nu, d_lo, _mm256_fmadd_pd(nu, d, f)), inv_d);

        let u2 = _mm256_mul_pd(u_f, u_f);
        let u4 = _mm256_mul_pd(u2, u2);
        let u8 = _mm256_mul_pd(u4, u4);
        let u16 = _mm256_mul_pd(u8, u8);
        let p0 = _mm256_fmadd_pd(
            u2,
            splat_bits(0x3fd9_9999_9999_999a),
            splat_bits(0x3fe5_5555_5555_5555),
        );
        let p1 = _mm256_fmadd_pd(
            u2,
            splat_bits(0x3fcc_71c7_1c71_c71c),
            splat_bits(0x3fd2_4924_9249_2492),
        );
        let p2 = _mm256_fmadd_pd(
            u2,
            splat_bits(0x3fc3_b13b_13b1_3b14),
            splat_bits(0x3fc7_45d1_745d_1746),
        );
        let p3 = _mm256_fmadd_pd(
            u2,
            splat_bits(0x3fbe_1e1e_1e1e_1e1e),
            splat_bits(0x3fc1_1111_1111_1111),
        );
        let p4 = _mm256_fmadd_pd(
            u2,
            splat_bits(0x3fb8_6186_1861_8618),
            splat_bits(0x3fba_f286_bca1_af28),
        );
        let q0 = _mm256_fmadd_pd(u4, p1, p0);
        let q1 = _mm256_fmadd_pd(u4, p3, p2);
        let p = _mm256_fmadd_pd(u16, p4, _mm256_fmadd_pd(u8, q1, q0));

        let two_u = _mm256_add_pd(u_f, u_f);
        let poly_lo = _mm256_fmadd_pd(_mm256_mul_pd(u_f, u2), p, _mm256_add_pd(u_lo, u_lo));

        let e_hi = _mm256_mul_pd(e, splat_bits(0x3fe6_2e42_fefa_0000));
        let s = _mm256_add_pd(e_hi, two_u);
        let v = _mm256_sub_pd(s, e_hi);
        let s_err = _mm256_add_pd(
            _mm256_sub_pd(e_hi, _mm256_sub_pd(s, v)),
            _mm256_sub_pd(two_u, v),
        );
        _mm256_add_pd(
            s,
            _mm256_fmadd_pd(
                e,
                splat_bits(0x3d7c_f79a_bc9e_3b3a),
                _mm256_add_pd(poly_lo, s_err),
            ),
        )
    }

    /// 4-wide binary64 `(sin(x), cos(x))` using 3-part Cody-Waite reduction by pi/2
    /// and degree-15/16 Estrin FMA Taylor polynomials on `[-pi/4, pi/4]`.
    #[target_feature(enable = "avx2,fma")]
    #[inline]
    unsafe fn sin_cos_f64x4(x: __m256d) -> (__m256d, __m256d) {
        let abs_mask = _mm256_set1_epi64x(0x7fff_ffff_ffff_ffffu64 as i64);
        let abs_x = _mm256_and_si256(_mm256_castpd_si256(x), abs_mask);
        let lim = _mm256_set1_epi64x(0x412e_8480_0000_0000u64 as i64); // 1e6
        let over = _mm256_cmpgt_epi64(abs_x, lim);
        if _mm256_testz_si256(over, over) == 0 {
            let mut xa = [0.0f64; 4];
            let mut sa = [0.0f64; 4];
            let mut ca = [0.0f64; 4];
            _mm256_storeu_pd(xa.as_mut_ptr(), x);
            for i in 0..4 {
                let (s, c) = xa[i].sin_cos();
                sa[i] = s;
                ca[i] = c;
            }
            return (_mm256_loadu_pd(sa.as_ptr()), _mm256_loadu_pd(ca.as_ptr()));
        }

        let magic = splat_bits(0x4338_0000_0000_0000);
        let inv_pio2 = _mm256_set1_pd(std::f64::consts::FRAC_2_PI);
        let qm = _mm256_fmadd_pd(x, inv_pio2, magic);
        let qf = _mm256_sub_pd(qm, magic);
        let qi = _mm256_castpd_si256(qm);

        // 3-part pi/2 Cody-Waite constants (> 100 bits accuracy)
        let r = _mm256_fnmadd_pd(qf, splat_bits(0x3ff9_21fb_5440_0000), x);
        let r = _mm256_fnmadd_pd(qf, splat_bits(0x3dd0_b461_1a60_0000), r);
        let r = _mm256_fnmadd_pd(qf, splat_bits(0x3ba3_198a_2e03_7073), r);

        let r2 = _mm256_mul_pd(r, r);
        let r4 = _mm256_mul_pd(r2, r2);
        let r8 = _mm256_mul_pd(r4, r4);

        // sin(r) = r + r^3 * (s1 + s2*r^2 + ... + s7*r^12)
        let sp0 = _mm256_fmadd_pd(r2, _mm256_set1_pd(1.0 / 120.0), _mm256_set1_pd(-1.0 / 6.0));
        let sp1 = _mm256_fmadd_pd(
            r2,
            _mm256_set1_pd(1.0 / 362_880.0),
            _mm256_set1_pd(-1.0 / 5_040.0),
        );
        let sp2 = _mm256_fmadd_pd(
            r2,
            _mm256_set1_pd(1.0 / 6_227_020_800.0),
            _mm256_set1_pd(-1.0 / 39_916_800.0),
        );
        let sq0 = _mm256_fmadd_pd(r4, sp1, sp0);
        let sq1 = _mm256_fmadd_pd(r4, _mm256_set1_pd(-1.0 / 1_307_674_368_000.0), sp2);
        let sp = _mm256_fmadd_pd(r8, sq1, sq0);
        let s = _mm256_fmadd_pd(_mm256_mul_pd(r, r2), sp, r);

        // cos(r) = 1 - 0.5*r^2 + r^4 * (c2 + c3*r^2 + ... + c8*r^12)
        let cp0 = _mm256_fmadd_pd(r2, _mm256_set1_pd(-1.0 / 720.0), _mm256_set1_pd(1.0 / 24.0));
        let cp1 = _mm256_fmadd_pd(
            r2,
            _mm256_set1_pd(-1.0 / 3_628_800.0),
            _mm256_set1_pd(1.0 / 40_320.0),
        );
        let cp2 = _mm256_fmadd_pd(
            r2,
            _mm256_set1_pd(-1.0 / 87_178_291_200.0),
            _mm256_set1_pd(1.0 / 479_001_600.0),
        );
        let cq0 = _mm256_fmadd_pd(r4, cp1, cp0);
        let cq1 = _mm256_fmadd_pd(r4, _mm256_set1_pd(1.0 / 20_922_789_888_000.0), cp2);
        let cp = _mm256_fmadd_pd(r8, cq1, cq0);
        let c = _mm256_fmadd_pd(
            r4,
            cp,
            _mm256_fmadd_pd(_mm256_set1_pd(-0.5), r2, _mm256_set1_pd(1.0)),
        );

        let one_i = _mm256_set1_epi64x(1);
        let swap_mask = _mm256_castsi256_pd(_mm256_slli_epi64(qi, 63));
        let sin_sign = _mm256_castsi256_pd(_mm256_slli_epi64(qi, 62));
        let cos_sign = _mm256_castsi256_pd(_mm256_slli_epi64(_mm256_add_epi64(qi, one_i), 62));
        let sign_bit = splat_bits(0x8000_0000_0000_0000);

        let sin_base = _mm256_blendv_pd(s, c, swap_mask);
        let cos_base = _mm256_blendv_pd(c, s, swap_mask);
        let sin_out = _mm256_xor_pd(sin_base, _mm256_and_pd(sin_sign, sign_bit));
        let cos_out = _mm256_xor_pd(cos_base, _mm256_and_pd(cos_sign, sign_bit));
        (sin_out, cos_out)
    }

    #[target_feature(enable = "avx2,fma")]
    #[inline]
    unsafe fn eval_basis_f64x4(unit: BasisUnit, s: __m256d) -> __m256d {
        match unit {
            BasisUnit::Poly { c2, c3, c4 } => {
                let s2 = _mm256_mul_pd(s, s);
                let inner = _mm256_fmadd_pd(s, _mm256_set1_pd(c4), _mm256_set1_pd(c3));
                let poly = _mm256_fmadd_pd(s, inner, _mm256_set1_pd(c2));
                _mm256_mul_pd(s2, poly)
            }
            BasisUnit::Log { a, inv_norm } => {
                let one = _mm256_set1_pd(1.0);
                let u = _mm256_fnmadd_pd(_mm256_set1_pd(a), s, one);
                let term = _mm256_sub_pd(_mm256_add_pd(_mm256_div_pd(one, u), log_f64x4(u)), one);
                _mm256_mul_pd(term, _mm256_set1_pd(inv_norm))
            }
        }
    }

    #[target_feature(enable = "avx2,fma")]
    #[inline]
    unsafe fn hsum_f64x4(v: __m256d) -> f64 {
        let hi = _mm256_extractf128_pd(v, 1);
        let lo = _mm256_castpd256_pd128(v);
        let sum2 = _mm_add_pd(lo, hi);
        let shuf = _mm_unpackhi_pd(sum2, sum2);
        _mm_cvtsd_f64(_mm_add_sd(sum2, shuf))
    }

    #[target_feature(enable = "avx2,fma")]
    pub(super) unsafe fn integrate_24_avx2_fma(
        k0: f64,
        b0: BasisUnit,
        k1: f64,
        b1: BasisUnit,
        t0: f64,
        t1: f64,
    ) -> Vec2 {
        let tm = _mm256_set1_pd(0.5 * (t1 + t0));
        let dt_s = 0.5 * (t1 - t0);
        let dt = _mm256_set1_pd(dt_s);
        let one = _mm256_set1_pd(1.0);
        let vk0 = _mm256_set1_pd(k0);
        let vk1 = _mm256_set1_pd(k1);
        let mut acc_x = _mm256_setzero_pd();
        let mut acc_y = _mm256_setzero_pd();

        let c = coeffs::GAUSS_LEGENDRE_COEFFS_24;
        let mut idx = 0;
        while idx < 24 {
            let w = _mm256_set_pd(c[idx + 3].0, c[idx + 2].0, c[idx + 1].0, c[idx].0);
            let xi = _mm256_set_pd(c[idx + 3].1, c[idx + 2].1, c[idx + 1].1, c[idx].1);
            let t = _mm256_fmadd_pd(dt, xi, tm);
            let one_minus_t = _mm256_sub_pd(one, t);
            let th = _mm256_fnmadd_pd(
                vk0,
                eval_basis_f64x4(b0, one_minus_t),
                _mm256_mul_pd(vk1, eval_basis_f64x4(b1, t)),
            );
            let (sin_th, cos_th) = sin_cos_f64x4(th);
            acc_x = _mm256_fmadd_pd(w, cos_th, acc_x);
            acc_y = _mm256_fmadd_pd(w, sin_th, acc_y);
            idx += 4;
        }
        Vec2::new(dt_s * hsum_f64x4(acc_x), dt_s * hsum_f64x4(acc_y))
    }
}

#[test]
fn test_k() {
    for k in &[0.0, 1.0, 2.0, 2.000001, 3.0, 5.0, 10.0, 20.0] {
        let bias = compute_k_inv(*k);
        let actual_k = compute_k(bias);
        assert!((k - actual_k).abs() < 1e-5);
        //println!("{}, {}, {}", k, bias, actual_k);
    }
}

#[test]
fn test_integrate_24_parity() {
    let cases = [
        HyperBezier {
            k0: 0.7,
            bias0: 0.6,
            k1: -0.9,
            bias1: 0.85,
        },
        HyperBezier {
            k0: 0.5,
            bias0: 1.0,
            k1: 0.4,
            bias1: 1.0,
        },
        HyperBezier {
            k0: -1.2,
            bias0: 1.0001,
            k1: 0.8,
            bias1: 1.0005,
        },
        HyperBezier {
            k0: 0.9,
            bias0: 1.55,
            k1: -1.1,
            bias1: 1.72,
        },
        HyperBezier {
            k0: 3.2,
            bias0: 1.9999,
            k1: -2.8,
            bias1: -0.5,
        },
    ];
    for hb in &cases {
        let b0 = BasisUnit::from_bias(hb.bias0);
        let b1 = BasisUnit::from_bias(hb.bias1);
        for &(t0, t1) in &[(0.0, 1.0), (0.0, 0.37), (0.2, 0.85)] {
            let fast = integrate_24(hb.k0, b0, hb.k1, b1, t0, t1);
            let scalar = integrate_24_scalar(hb.k0, b0, hb.k1, b1, t0, t1);
            assert!(
                (fast.x - scalar.x).abs() < 1e-14 && (fast.y - scalar.y).abs() < 1e-14,
                "mismatch for {:?} [{}, {}]: fast={:?}, scalar={:?}",
                hb,
                t0,
                t1,
                fast,
                scalar
            );
        }
    }
}
