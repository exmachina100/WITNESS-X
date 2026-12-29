//! Native variable circular-section radius blend along an actual curved
//! cylinder/plane rim. Trimmed original surfaces retained; not a global
//! variable rolling-ball envelope or a closed solid edit.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    Positive,
};
use crate::{
    cross,
    differential::{compare_ordered, NormalAlignment},
    distance,
    intersection::{validate_paired_pcurves, PcurveError, PcurveEvidence},
    norm,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VariableCurvedRimSpec {
    pub start_radius_fraction: f64,
    pub end_radius_fraction: f64,
    pub position_tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum VariableCurvedRimError {
    InvalidInput,
    UnsupportedOriginalRim,
    IncompatibleRadius,
    InexactArithmetic,
    Geometry(Error),
    Paired(PcurveError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for VariableCurvedRimError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<PcurveError> for VariableCurvedRimError {
    fn from(e: PcurveError) -> Self {
        Self::Paired(e)
    }
}
impl std::fmt::Display for VariableCurvedRimError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native variable curved rim: {self:?}")
    }
}
impl std::error::Error for VariableCurvedRimError {}
type R<T> = Result<T, VariableCurvedRimError>;
#[derive(Clone, Debug, PartialEq)]
pub struct NativeVariableCurvedRimBlend {
    pub original_cylinder: Surface,
    pub original_plane: Surface,
    pub original_rim: UvCurve,
    pub retained_cylinder: FreeTrimRegion,
    pub retained_plane: FreeTrimRegion,
    pub transition: FreeTrimRegion,
    pub source_cylinder_shoulder: UvCurve,
    pub source_plane_shoulder: UvCurve,
    pub shoulder_paired_evidence: PcurveEvidence,
    pub cap_paired_evidence: PcurveEvidence,
    pub width_endpoints_mm: [f64; 2],
    pub whole_jacobian_lower_mm2_per_native_uv: f64,
    pub independent_patch_stations: usize,
    pub independent_source_seam_stations: usize,
    pub max_patch_position_gap_mm: f64,
    pub max_source_seam_gap_mm: f64,
    pub max_source_g1_normal_deg: f64,
}
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(VariableCurvedRimError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(VariableCurvedRimError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(VariableCurvedRimError::InexactArithmetic)
}
fn div(a: f64, b: f64) -> R<f64> {
    let v = a / b;
    if !v.is_finite() || exact_mul(v, b) != Some(a) {
        Err(VariableCurvedRimError::InexactArithmetic)
    } else {
        Ok(v)
    }
}
fn axis(d: usize, [lo, hi]: [f64; 2]) -> R<Axis> {
    Ok(Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat())?)
}
fn line(a: [f64; 2], b: [f64; 2], d: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(axis(1, d)?, vec![a, b], vec![1.; 2])?)
}
fn polygon(sf: Surface, p: &[[f64; 2]]) -> R<FreeTrimRegion> {
    let arcs = (0..p.len())
        .map(|j| line(p[j], p[(j + 1) % p.len()], [0., 1.]))
        .collect::<R<Vec<_>>>()?;
    Ok(FreeTrimRegion::new(sf, arcs, vec![])?)
}
fn product(a: [f64; 3], b: [f64; 2]) -> R<[f64; 4]> {
    Ok([
        mul(a[0], b[0])?,
        div(add(mul(a[0], b[1])?, mul(mul(2., a[1])?, b[0])?)?, 3.)?,
        div(add(mul(mul(2., a[1])?, b[1])?, mul(a[2], b[0])?)?, 3.)?,
        mul(a[2], b[1])?,
    ])
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        Err(VariableCurvedRimError::Residual {
            metric,
            value,
            target,
        })
    } else {
        Ok(())
    }
}
/// Admitted actual native analytic source: XY circular sector (rational
/// arc tan-half-angle chart with tau=3t/(16-12t)), positive Z cylinder
/// and affine XY terminal plane. Variable radius f(t)=R*((1-t)g0+t g1).
/// Each transverse section is a genuine circular quarter, with angle
/// derivative along actual curved rim. This is not a variable rolling ball:
/// endpoint G1 to original source guaranteed; no G2 or arbitrary corner.
pub fn blend_native_variable_curved_rim(
    cylinder: &Surface,
    plane: &Surface,
    rim: &UvCurve,
    s: VariableCurvedRimSpec,
) -> R<NativeVariableCurvedRimBlend> {
    use VariableCurvedRimError::*;
    if [s.position_tolerance_mm, s.normal_tolerance_deg]
        .iter()
        .any(|x| !x.is_finite() || *x <= 0. || *x > 0.01)
    {
        return Err(InvalidInput);
    }
    let g = [s.start_radius_fraction, s.end_radius_fraction];
    if g.iter().any(|&x| !x.is_finite() || x <= 0. || x >= 1.) || g[0] == g[1] {
        return Err(IncompatibleRadius);
    }
    let w = [1., 0.25, 25. / 256.];
    if rim.axis().degree() != 2 || rim.axis().pole_count() != 3 || rim.weights() != w {
        return Err(UnsupportedOriginalRim);
    }
    let r = rim.poles()[0][0];
    let domain = rim.axis().domain();
    if r <= 0.
        || rim.poles()
            != [
                [r, 0.],
                [r, mul(r, 0.75)?],
                [mul(div(r, 25.)?, 7.)?, mul(div(r, 25.)?, 24.)?],
            ]
    {
        return Err(UnsupportedOriginalRim);
    }
    let height = cylinder.axes().1.domain()[1];
    if cylinder.axes().0 != rim.axis()
        || cylinder.axes().1 != &axis(1, [0., height])?
        || cylinder.weights() != [w, w].concat()
        || height <= 0.
        || cylinder.poles()
            != [0., height]
                .into_iter()
                .flat_map(|z| rim.poles().iter().map(move |p| [p[0], p[1], z]))
                .collect::<Vec<_>>()
        || plane.axes().0 != &axis(1, [0., r])?
        || plane.axes().1 != &axis(1, [0., r])?
        || plane.weights() != [1.; 4]
        || plane.poles()
            != [
                [0., 0., height],
                [r, 0., height],
                [0., r, height],
                [r, r, height],
            ]
    {
        return Err(UnsupportedOriginalRim);
    }
    let f = [mul(r, g[0])?, mul(r, g[1])?];
    if f[0].max(f[1]) >= height {
        return Err(IncompatibleRadius);
    }
    let zlow = [sub(height, f[0])?, sub(height, f[1])?];
    let wg = product(w, [1., 1.])?;
    let hx = [
        mul(rim.poles()[0][0], w[0])?,
        mul(rim.poles()[1][0], w[1])?,
        mul(rim.poles()[2][0], w[2])?,
    ];
    let hy = [
        mul(rim.poles()[0][1], w[0])?,
        mul(rim.poles()[1][1], w[1])?,
        mul(rim.poles()[2][1], w[2])?,
    ];
    let scale = [sub(1., g[0])?, sub(1., g[1])?];
    let mut poles = vec![];
    let mut weights = vec![];
    let mut cappoles = vec![];
    for j in 0..3 {
        let x = product(hx, if j == 2 { scale } else { [1., 1.] })?;
        let y = product(hy, if j == 2 { scale } else { [1., 1.] })?;
        let z = product(w, if j == 0 { zlow } else { [height, height] })?;
        for i in 0..4 {
            let p = [div(x[i], wg[i])?, div(y[i], wg[i])?, div(z[i], wg[i])?];
            poles.push(p);
            weights.push(mul(wg[i], if j == 2 { 1. } else { 0.5 })?);
            if j == 2 {
                cappoles.push([p[0], p[1]]);
            }
        }
    }
    let surface = Surface::new(axis(3, domain)?, axis(2, [0., 1.])?, poles, weights.clone())?;
    if surface.weights() != weights {
        return Err(InexactArithmetic);
    }
    let shoulder = line([domain[0], zlow[0]], [domain[1], zlow[1]], domain)?;
    let cap = UvCurve::new(axis(3, domain)?, cappoles, wg.to_vec())?;
    let retained_cylinder = polygon(
        cylinder.clone(),
        &[
            [domain[0], 0.],
            [domain[1], 0.],
            [domain[1], zlow[1]],
            [domain[0], zlow[0]],
        ],
    )?;
    let first = cap.poles()[0];
    let last = *cap.poles().last().ok_or(InexactArithmetic)?;
    let retained_plane = FreeTrimRegion::new(
        plane.clone(),
        vec![
            line([0., 0.], first, [0., 1.])?,
            cap.clone(),
            line(last, [0., 0.], [0., 1.])?,
        ],
        vec![],
    )?;
    let transition = polygon(
        surface,
        &[
            [domain[0], 0.],
            [domain[1], 0.],
            [domain[1], 1.],
            [domain[0], 1.],
        ],
    )?;
    let ta = line([domain[0], 0.], [domain[1], 0.], domain)?;
    let tb = line([domain[0], 1.], [domain[1], 1.], domain)?;
    let ea = validate_paired_pcurves(
        cylinder,
        transition.surface(),
        &shoulder,
        &ta,
        s.position_tolerance_mm,
    )?;
    let eb = validate_paired_pcurves(
        plane,
        transition.surface(),
        &cap,
        &tb,
        s.position_tolerance_mm,
    )?;
    // θ'=2*(3/16)/(positive homogeneous denominator <=1); φ'>=1.
    // Angular component is orthogonal to transverse meridian derivatives.
    let minrho = sub(r, f[0].max(f[1]))?;
    let jac = Positive::exact(minrho)
        .mul(Positive::exact(f[0].min(f[1])))
        .div_exact(4.)
        .div_exact(Positive::difference(domain[1], domain[0]).hi)
        .lo;
    if jac <= 0. || !jac.is_finite() {
        return Err(InexactArithmetic);
    }
    let mut out = NativeVariableCurvedRimBlend {
        original_cylinder: cylinder.clone(),
        original_plane: plane.clone(),
        original_rim: rim.clone(),
        retained_cylinder,
        retained_plane,
        transition,
        source_cylinder_shoulder: shoulder,
        source_plane_shoulder: cap,
        shoulder_paired_evidence: ea,
        cap_paired_evidence: eb,
        width_endpoints_mm: f,
        whole_jacobian_lower_mm2_per_native_uv: jac,
        independent_patch_stations: 0,
        independent_source_seam_stations: 0,
        max_patch_position_gap_mm: 0.,
        max_source_seam_gap_mm: 0.,
        max_source_g1_normal_deg: 0.,
    };
    for i in 0..=24 {
        let t = if i == 0 {
            0.
        } else if i == 24 {
            1.
        } else {
            (i as f64 - 0.291) / 24.
        };
        let u = domain[0] + (domain[1] - domain[0]) * t;
        let dir = rim.jet(u)?[0].map(|x| x / r);
        let f = f[0] + (f[1] - f[0]) * t;
        for j in 0..=16 {
            let v = if j == 0 {
                0.
            } else if j == 16 {
                1.
            } else {
                (j as f64 - 0.317) / 16.
            };
            let d = 1. + v * v;
            let rr = r - f + f * (1. - v * v) / d;
            let expected: Point = [rr * dir[0], rr * dir[1], height - f + f * 2. * v / d];
            let p = out.transition.surface().jet_ordered(u, v, 2)?;
            let gap = distance(p[0][0], expected);
            gate(
                "variable_curved_patch_position",
                gap,
                s.position_tolerance_mm,
            )?;
            if norm(cross(p[1][0], p[0][1])) < jac {
                return Err(InexactArithmetic);
            }
            out.independent_patch_stations += 1;
            out.max_patch_position_gap_mm = out.max_patch_position_gap_mm.max(gap);
            if j == 0 || j == 16 {
                let (sf, uv) = if j == 0 {
                    (cylinder, out.source_cylinder_shoulder.jet(u)?[0])
                } else {
                    (plane, out.source_plane_shoulder.jet(u)?[0])
                };
                let q = sf.jet_ordered(uv[0], uv[1], 2)?;
                let gap = distance(p[0][0], q[0][0]);
                gate("actual_original_seam", gap, s.position_tolerance_mm)?;
                let cmp = compare_ordered(&p, &q, NormalAlignment::Same, 1)?;
                let angle = cmp.normal_angle_deg.ok_or(InexactArithmetic)?;
                gate("actual_original_g1", angle, s.normal_tolerance_deg)?;
                out.independent_source_seam_stations += 1;
                out.max_source_seam_gap_mm = out.max_source_seam_gap_mm.max(gap);
                out.max_source_g1_normal_deg = out.max_source_g1_normal_deg.max(angle);
            }
        }
    }
    Ok(out)
}
