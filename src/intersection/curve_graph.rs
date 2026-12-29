//! Exact bounded cubic-curve / quadratic-extruded-graph intersection.
//! Integer dyadic height coefficients and exact rational polynomial identities
//! prove one double root and one distinct simple root before independent
//! original native geometric evaluations. No general NURBS root isolation claim.
use super::dot;
use crate::{
    cross, norm,
    nurbs::{IsoCurve, Surface},
    Error, Point,
};

const GRID: i128 = 1 << 20;
const MAX_HEIGHT_MM: f64 = 1e6;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveGraphEventKind {
    IsolatedDoubleTangency,
    Transverse,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurveGraphEvent {
    pub kind: CurveGraphEventKind,
    pub exact_normalized_rational: [i128; 2],
    pub normalized_curve_parameter: f64,
    pub curve_parameter: f64,
    pub surface_uv: [f64; 2],
    pub curve_point_mm: Point,
    pub surface_point_mm: Point,
    pub original_position_gap_mm: f64,
    /// Acute angle of the original curve tangent to the surface tangent plane.
    pub tangent_plane_angle_deg: f64,
    /// Derivatives of the exact height difference with respect to normalized
    /// curve parameter, in mm (not derivatives of a re-fitted curve).
    pub normalized_height_first_derivative_mm: f64,
    pub normalized_height_second_derivative_mm: f64,
    pub independent_first_derivative_gap_mm: f64,
    pub independent_second_derivative_gap_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct CurveGraphIntersection {
    /// Integral coefficients of 3*GRID*(curve Z - composed graph Z)
    /// in ascending powers of normalized original curve parameter.
    pub exact_power_coefficients: [i128; 4],
    pub events: [CurveGraphEvent; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub enum CurveGraphError {
    InvalidInput,
    UnsupportedProfile {
        feature: &'static str,
        residual: f64,
    },
    UnresolvedMultiplicity {
        candidate: Option<f64>,
    },
    ExactArithmeticBudget,
    Geometry(Error),
    Residual {
        event: usize,
        position_gap_mm: f64,
        first_derivative_gap_mm: f64,
        second_derivative_gap_mm: f64,
    },
    CrossingAngle {
        event: usize,
        angle_deg: f64,
        target_deg: f64,
    },
}
impl From<Error> for CurveGraphError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
fn unsupported(feature: &'static str, residual: f64) -> CurveGraphError {
    CurveGraphError::UnsupportedProfile { feature, residual }
}
fn integral_height(x: f64) -> Result<i128, CurveGraphError> {
    if !x.is_finite() || x.abs() > MAX_HEIGHT_MM {
        return Err(unsupported("bounded dyadic height", x));
    }
    let q = x * GRID as f64;
    if q.fract() != 0. {
        return Err(unsupported(
            "height not on exact dyadic grid",
            (q - q.round()).abs() / GRID as f64,
        ));
    }
    Ok(q as i128)
}
fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a.max(1)
}
#[derive(Clone, Copy)]
struct Root {
    n: i128,
    d: i128,
}
impl Root {
    fn new(mut n: i128, mut d: i128) -> Result<Self, CurveGraphError> {
        if d == 0 {
            return Err(CurveGraphError::UnresolvedMultiplicity { candidate: None });
        }
        if d < 0 {
            n = -n;
            d = -d;
        }
        let g = gcd(n, d);
        n /= g;
        d /= g;
        let candidate = n as f64 / d as f64;
        if !(0 < n && n < d) || d > GRID || d & (d - 1) != 0 {
            return Err(CurveGraphError::UnresolvedMultiplicity {
                candidate: Some(candidate),
            });
        }
        Ok(Self { n, d })
    }
    fn value(self) -> f64 {
        self.n as f64 / self.d as f64
    }
}
/// The height and root budgets bound every integer product here below
/// i128 capacity (coefficient magnitude <= 2^47, d<=2^20).
fn exact_value(p: [i128; 4], r: Root) -> i128 {
    let Root { n, d } = r;
    p[0] * d * d * d + p[1] * n * d * d + p[2] * n * n * d + p[3] * n * n * n
}
fn exact_first(p: [i128; 4], r: Root) -> i128 {
    let Root { n, d } = r;
    p[1] * d * d + 2 * p[2] * n * d + 3 * p[3] * n * n
}
fn exact_second(p: [i128; 4], r: Root) -> i128 {
    2 * p[2] * r.d + 6 * p[3] * r.n
}
fn exact_roots(p: [i128; 4]) -> Result<(Root, Root), CurveGraphError> {
    let [d, c, b, a] = p;
    if a == 0 {
        return Err(CurveGraphError::UnresolvedMultiplicity { candidate: None });
    }
    // If a cubic has a nontriple repeated root r, the eliminated
    // polynomial/derivative equations yield r=(9ad-bc)/(2(b²-3ac)).
    // This is only a candidate: exact integer identities prove it.
    let disc0 = b * b - 3 * a * c;
    if disc0 == 0 {
        return Err(CurveGraphError::UnresolvedMultiplicity { candidate: None });
    }
    let repeated = Root::new(9 * a * d - b * c, 2 * disc0)?;
    if exact_value(p, repeated) != 0
        || exact_first(p, repeated) != 0
        || exact_second(p, repeated) == 0
    {
        return Err(CurveGraphError::UnresolvedMultiplicity {
            candidate: Some(repeated.value()),
        });
    }
    // Vieta's sum for the remaining root, then independent exact checks.
    let simple = Root::new(-b * repeated.d - 2 * a * repeated.n, a * repeated.d)?;
    if simple.n * repeated.d == repeated.n * simple.d
        || exact_value(p, simple) != 0
        || exact_first(p, simple) == 0
    {
        return Err(CurveGraphError::UnresolvedMultiplicity {
            candidate: Some(simple.value()),
        });
    }
    Ok((repeated, simple))
}
fn frac([a, b]: [f64; 2], t: f64) -> f64 {
    a + (b - a) * t
}
/// Discover a proved isolated double tangency and distinct transverse root
/// for a unit-weight cubic curve and unit-weight single-span quadratic U,
/// linear V graph surface. Both use the same affine X projection over their
/// full normalized U interval; curve Y is a fixed interior graph coordinate.
/// Surface Z is V-independent. Z coefficients must lie exactly on the
/// documented dyadic grid; admissible roots are interior dyadic fractions.
/// All returned points and derivative comparisons are evaluated on the
/// original source curve/surface in their own native domains.
pub fn intersect_cubic_curve_quadratic_graph(
    curve: &IsoCurve,
    surface: &Surface,
    tolerance_mm: f64,
    min_transverse_angle_deg: f64,
) -> Result<CurveGraphIntersection, CurveGraphError> {
    if !(0. < tolerance_mm && tolerance_mm <= 1e-8)
        || !(0.001..=90.).contains(&min_transverse_angle_deg)
    {
        return Err(CurveGraphError::InvalidInput);
    }
    let (u, v) = surface.axes();
    if curve.axis().degree() != 3
        || curve.poles().len() != 4
        || u.degree() != 2
        || u.pole_count() != 3
        || v.degree() != 1
        || v.pole_count() != 2
        || curve
            .weights()
            .iter()
            .chain(surface.weights())
            .any(|&w| w != 1.)
    {
        return Err(unsupported(
            "single-span unit-weight cubic curve and quadratic graph",
            curve.axis().degree() as f64,
        ));
    }
    let [x0, y0, _] = surface.poles()[0];
    let lu = surface.poles()[2][0] - x0;
    let lv = surface.poles()[3][1] - y0;
    if !lu.is_finite() || !lv.is_finite() || lu <= 1e-8 || lv <= 1e-8 {
        return Err(unsupported("positive graph XY extent", lu.min(lv)));
    }
    let y = curve.poles()[0][1];
    let vf = (y - y0) / lv;
    if !(0. < vf && vf < 1.) || y0 + lv * vf != y {
        return Err(unsupported("exact fixed interior graph Y", vf));
    }
    let mut mismatch = 0.0_f64;
    for j in 0..2 {
        for i in 0..3 {
            let p = surface.poles()[j * 3 + i];
            mismatch = mismatch
                .max((p[0] - (x0 + lu * (i as f64 / 2.))).abs())
                .max((p[1] - (y0 + lv * j as f64)).abs())
                .max((p[2] - surface.poles()[i][2]).abs());
        }
    }
    for (i, p) in curve.poles().iter().enumerate() {
        mismatch = mismatch
            .max((p[0] - (x0 + lu * (i as f64 / 3.))).abs())
            .max((p[1] - y).abs());
    }
    if mismatch != 0. {
        return Err(unsupported(
            "exact shared affine X and fixed Y coefficients",
            mismatch,
        ));
    }
    let h = [
        integral_height(surface.poles()[0][2])?,
        integral_height(surface.poles()[1][2])?,
        integral_height(surface.poles()[2][2])?,
    ];
    let z = [
        integral_height(curve.poles()[0][2])?,
        integral_height(curve.poles()[1][2])?,
        integral_height(curve.poles()[2][2])?,
        integral_height(curve.poles()[3][2])?,
    ];
    // Degree-elevated graph's Bernstein heights multiplied by 3, so no
    // floating division by 3 or approximate polynomial coefficients.
    let he = [3 * h[0], h[0] + 2 * h[1], 2 * h[1] + h[2], 3 * h[2]];
    let b: [i128; 4] = std::array::from_fn(|i| 3 * z[i] - he[i]);
    let p = [
        b[0],
        3 * (b[1] - b[0]),
        3 * (b[2] - 2 * b[1] + b[0]),
        b[3] - 3 * b[2] + 3 * b[1] - b[0],
    ];
    if p.iter().any(|x| x.abs() > 1i128 << 47) {
        return Err(CurveGraphError::ExactArithmeticBudget);
    }
    let (repeated, simple) = exact_roots(p)?;
    let mut roots = [
        (repeated, CurveGraphEventKind::IsolatedDoubleTangency),
        (simple, CurveGraphEventKind::Transverse),
    ];
    roots.sort_by(|a, b| a.0.value().total_cmp(&b.0.value()));
    let ct = curve.axis().domain();
    let ud = u.domain();
    let vd = v.domain();
    let cscale = ct[1] - ct[0];
    let uscale = ud[1] - ud[0];
    let unit = 3. * GRID as f64;
    let mut events = Vec::new();
    for (event, (root, kind)) in roots.into_iter().enumerate() {
        let f = root.value();
        let t = frac(ct, f);
        let uv = [frac(ud, f), frac(vd, vf)];
        let a = curve.jet_ordered(t, 2)?;
        let b = surface.jet_ordered(uv[0], uv[1], 2)?;
        let gap = norm(std::array::from_fn(|i| a[0][i] - b[0][0][i]));
        let first = exact_first(p, root) as f64 / (root.d as f64).powi(2) / unit;
        let second = exact_second(p, root) as f64 / root.d as f64 / unit;
        let df = norm(std::array::from_fn(|i| {
            a[1][i] * cscale - b[1][0][i] * uscale - if i == 2 { first } else { 0. }
        }));
        let ds = norm(std::array::from_fn(|i| {
            a[2][i] * cscale.powi(2)
                - b[2][0][i] * uscale.powi(2)
                - if i == 2 { second } else { 0. }
        }));
        if !gap.is_finite()
            || !df.is_finite()
            || !ds.is_finite()
            || gap > tolerance_mm
            || df > 1e-7
            || ds > 1e-7
        {
            return Err(CurveGraphError::Residual {
                event,
                position_gap_mm: gap,
                first_derivative_gap_mm: df,
                second_derivative_gap_mm: ds,
            });
        }
        let n = cross(b[1][0], b[0][1]);
        let nl = norm(n);
        let tl = norm(a[1]);
        if !nl.is_finite() || !tl.is_finite() || nl <= 0. || tl <= 0. {
            return Err(Error::Singular.into());
        }
        let angle = (dot(n, a[1]).abs() / (nl * tl))
            .clamp(0., 1.)
            .asin()
            .to_degrees();
        let bad = match kind {
            CurveGraphEventKind::IsolatedDoubleTangency => angle > 1e-6,
            CurveGraphEventKind::Transverse => angle < min_transverse_angle_deg,
        };
        if !angle.is_finite() || bad {
            return Err(CurveGraphError::CrossingAngle {
                event,
                angle_deg: angle,
                target_deg: if kind == CurveGraphEventKind::Transverse {
                    min_transverse_angle_deg
                } else {
                    1e-6
                },
            });
        }
        events.push(CurveGraphEvent {
            kind,
            exact_normalized_rational: [root.n, root.d],
            normalized_curve_parameter: f,
            curve_parameter: t,
            surface_uv: uv,
            curve_point_mm: a[0],
            surface_point_mm: b[0][0],
            original_position_gap_mm: gap,
            tangent_plane_angle_deg: angle,
            normalized_height_first_derivative_mm: first,
            normalized_height_second_derivative_mm: second,
            independent_first_derivative_gap_mm: df,
            independent_second_derivative_gap_mm: ds,
        });
    }
    Ok(CurveGraphIntersection {
        exact_power_coefficients: p,
        events: events
            .try_into()
            .map_err(|_| CurveGraphError::InvalidInput)?,
    })
}
