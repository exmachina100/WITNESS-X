//! Bounded true variable cross-sectional radius blend between actual
//! orthogonal affine faces. Not a variable rolling-ball sphere fillet:
//! radius is measured in sections normal to the straight common edge.
use super::slab_partial::exact_add;
use crate::{
    cross, distance,
    intersection::{validate_paired_pcurves, PairedPcurveSegment, PcurveError},
    norm,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VariableEdgeBlendSpec {
    /// First face lateral axis, second face lateral axis, shared edge axis.
    pub axes: [usize; 3],
    /// World directions for the three increasing native coordinates.
    pub signs: [i8; 3],
    /// Radius at the original seam endpoints; strictly positive, distinct.
    pub radius_mm: [f64; 2],
    pub tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum VariableEdgeBlendError {
    InvalidInput,
    UnsupportedSource {
        face: usize,
    },
    NoncoincidentSourceEdge,
    Overlap {
        radius_mm: f64,
        face_width_mm: f64,
    },
    InexactArithmetic,
    Geometry(Error),
    PairedTrim(PcurveError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for VariableEdgeBlendError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<PcurveError> for VariableEdgeBlendError {
    fn from(e: PcurveError) -> Self {
        Self::PairedTrim(e)
    }
}
impl std::fmt::Display for VariableEdgeBlendError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "variable circular edge blend: {self:?}")
    }
}
impl std::error::Error for VariableEdgeBlendError {}
type R<T> = Result<T, VariableEdgeBlendError>;

#[derive(Clone, Debug, PartialEq)]
pub struct VariableEdgeBlendCertificate {
    pub radius_range_mm: [f64; 2],
    pub original_face_widths_mm: [f64; 2],
    pub seam_length_mm: f64,
    /// In [0,1] normalized cross-section t and original physical seam v.
    pub jacobian_area_lower_bound_mm2_per_native_uv: f64,
    /// Exact quarter-circle factorization, strict axial monotonicity, and
    /// positive lateral separation prove injectivity of every admitted strip.
    pub exact_quarter_circle_sections: bool,
    pub exact_g1_both_original_planes: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct VariableEdgeBlendEvidence {
    pub section_stations: usize,
    pub original_seam_stations: usize,
    pub max_circle_radius_error_mm: f64,
    pub max_original_seam_gap_mm: f64,
    pub max_original_normal_angle_deg: f64,
    pub min_sample_jacobian_area_mm2_per_native_uv: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct VariableEdgeBlend {
    /// Actual immutable original supports retained behind exact native UV trims.
    pub retained: [FreeTrimRegion; 2],
    /// Entire actual rational blend strip, including native edge pcurves.
    pub blend: FreeTrimRegion,
    /// Source face index corresponds to the first (a) curve, blend to b.
    /// Same increasing physical seam parameter on both original curves.
    pub seams: [PairedPcurveSegment; 2],
    /// Arc indices in the actual retained source outer rings and blend
    /// outer ring. Paired curves run V increasing; flags denote whether
    /// their direction agrees with the corresponding ring arc.
    pub retained_ring_arc: [usize; 2],
    pub blend_ring_arc: [usize; 2],
    pub retained_ring_forward: [bool; 2],
    pub blend_ring_forward: [bool; 2],
    pub certificate: VariableEdgeBlendCertificate,
    pub evidence: VariableEdgeBlendEvidence,
}

pub(super) fn translated(
    origin: Point,
    axes: [usize; 3],
    signs: [i8; 3],
    local: Point,
) -> R<Point> {
    let mut p = origin;
    for i in 0..3 {
        p[axes[i]] = exact_add(origin[axes[i]], f64::from(signs[i]) * local[i])
            .ok_or(VariableEdgeBlendError::InexactArithmetic)?;
    }
    Ok(p)
}
fn linear_axis(axis: &Axis) -> bool {
    axis.degree() == 1 && axis.pole_count() == 2
}
fn line(a: [f64; 2], b: [f64; 2], domain: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(
        Axis::new(1, vec![domain[0], domain[0], domain[1], domain[1]])?,
        vec![a, b],
        vec![1.; 2],
    )?)
}
fn polygon(s: &Surface, pts: [[f64; 2]; 4]) -> R<FreeTrimRegion> {
    let ring = (0..4)
        .map(|k| line(pts[k], pts[(k + 1) % 4], [0., 1.]))
        .collect::<R<Vec<_>>>()?;
    Ok(FreeTrimRegion::new(s.clone(), ring, vec![])?)
}
fn reject_metric(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(VariableEdgeBlendError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn normal_angle(a: Point, b: Point) -> R<f64> {
    let an = norm(a);
    let bn = norm(b);
    if !an.is_finite() || !bn.is_finite() || an <= 0. || bn <= 0. {
        return Err(VariableEdgeBlendError::InexactArithmetic);
    }
    let a = a.map(|v| v / an);
    let b = b.map(|v| v / bn);
    let dot = a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    Ok(norm(cross(a, b)).atan2(dot.abs()).to_degrees())
}

/// Shared exact planar corner admission. The two radii in the internal
/// spec may alternatively represent a noncircular transition half-width.
pub(super) struct PreparedPlanarCorner {
    pub origin: Point,
    pub widths: [f64; 2],
    pub along: [f64; 2],
}
pub(super) fn prepare_planar_corner(
    originals: [&Surface; 2],
    spec: VariableEdgeBlendSpec,
) -> R<PreparedPlanarCorner> {
    use VariableEdgeBlendError::*;
    let mut sorted = spec.axes;
    sorted.sort_unstable();
    let [r0, r1] = spec.radius_mm;
    if sorted != [0, 1, 2]
        || spec.signs.iter().any(|&s| s != 1 && s != -1)
        || !r0.is_finite()
        || !r1.is_finite()
        || r0 <= 0.
        || r1 <= 0.
        || r0 == r1
        || !(spec.tolerance_mm.is_finite() && spec.tolerance_mm > 0. && spec.tolerance_mm <= 0.01)
        || !(spec.normal_tolerance_deg.is_finite()
            && spec.normal_tolerance_deg > 0.
            && spec.normal_tolerance_deg <= 0.1)
    {
        return Err(InvalidInput);
    }
    let origin = originals[0].poles()[0];
    let mut widths = [0.; 2];
    let [v0, v1] = originals[0].axes().1.domain();
    if v0 != 0. || v1 <= 0. || !v1.is_finite() {
        return Err(UnsupportedSource { face: 0 });
    }
    let along = [0., v1];
    for (i, s) in originals.iter().enumerate() {
        let (u, v) = s.axes();
        let [lo, w] = u.domain();
        if !linear_axis(u)
            || !linear_axis(v)
            || lo != 0.
            || w <= 0.
            || v.domain() != along
            || s.weights() != [1.; 4]
        {
            return Err(UnsupportedSource { face: i });
        }
        if s.poles()[0] != origin {
            return Err(NoncoincidentSourceEdge);
        }
        widths[i] = w;
        if r0.max(r1) >= w {
            return Err(Overlap {
                radius_mm: r0.max(r1),
                face_width_mm: w,
            });
        }
        for (j, &v) in along.iter().enumerate() {
            for k in 0..2 {
                let mut local = [0.; 3];
                local[i] = if k == 0 { 0. } else { w };
                local[2] = v;
                if s.poles()[j * 2 + k] != translated(origin, spec.axes, spec.signs, local)? {
                    return Err(UnsupportedSource { face: i });
                }
            }
        }
    }
    Ok(PreparedPlanarCorner {
        origin,
        widths,
        along,
    })
}

pub(super) struct PlanarCornerRegions {
    pub retained: [FreeTrimRegion; 2],
    pub blend: FreeTrimRegion,
    pub seams: [PairedPcurveSegment; 2],
}
pub(super) fn planar_corner_regions(
    originals: [&Surface; 2],
    surface: &Surface,
    corner: &PreparedPlanarCorner,
    widths_at_ends: [f64; 2],
    tolerance_mm: f64,
) -> R<PlanarCornerRegions> {
    use VariableEdgeBlendError::*;
    let widths = corner.widths;
    let along = corner.along;
    let v1 = along[1];
    let [r0, r1] = widths_at_ends;
    let retained = [
        polygon(
            originals[0],
            [[r0, 0.], [widths[0], 0.], [widths[0], v1], [r1, v1]],
        )?,
        polygon(
            originals[1],
            [[r0, 0.], [widths[1], 0.], [widths[1], v1], [r1, v1]],
        )?,
    ];
    let blend = polygon(surface, [[0., 0.], [1., 0.], [1., v1], [0., v1]])?;
    let mut seam_vec = Vec::with_capacity(2);
    for (i, s) in originals.iter().enumerate() {
        let a = line([r0, 0.], [r1, v1], along)?;
        let b = line([i as f64, 0.], [i as f64, v1], along)?;
        let evidence = validate_paired_pcurves(s, surface, &a, &b, tolerance_mm)?;
        seam_vec.push(PairedPcurveSegment { a, b, evidence });
    }
    let seams: [PairedPcurveSegment; 2] = seam_vec.try_into().map_err(|_| InvalidInput)?;
    Ok(PlanarCornerRegions {
        retained,
        blend,
        seams,
    })
}

/// Supports the exact axis-aligned orthogonal affine single-cell source
/// rectangle profile, each U increasing physically away from common seam
/// [u=0], both V identical physical seam parameter [0,L]. Signed axis
/// permutation admits all right-angle world coordinate orientations.
/// Radius r(v) changes linearly, 0 < r(v) < both widths. For cross-section
/// t in [0,1], local coordinates relative to seam are
/// x=r(1-t)^2/(1+t²), y=2rt²/(1+t²), z=v.
/// Thus center=(r,r,v), radius exactly r and angular speed 2/(1+t²)>=1.
/// Both boundary tangent planes match original source planes exactly:
/// y=dy/dt=dy/dv=0 at t=0; x=dx/dt=dx/dv=0 at t=1.
/// V is an independently injective axial gauge and |dS/dt|>=r;
/// cross(dS/dt,dS/dv) norm >= r because dz/dv=1. Source and blend UV
/// trims are actual native curves, not sampled 3D proxy lines.
/// Does not assert rolling-ball envelope, G2, corner network or watertight
/// solid formation. Returns genuine three-face trimmed surface assembly.
pub fn blend_variable_circular_edge(
    originals: [&Surface; 2],
    spec: VariableEdgeBlendSpec,
) -> R<VariableEdgeBlend> {
    use VariableEdgeBlendError::*;
    let corner = prepare_planar_corner(originals, spec)?;
    let [r0, r1] = spec.radius_mm;
    let origin = corner.origin;
    let widths = corner.widths;
    let along = corner.along;
    let v1 = along[1];
    let lower_bound = (r0.min(r1) * 0.5).next_down();
    if !lower_bound.is_finite() || lower_bound <= 0. {
        return Err(InexactArithmetic);
    }
    let mut poles = Vec::with_capacity(6);
    for (j, r) in [r0, r1].into_iter().enumerate() {
        for q in [[r, 0., along[j]], [0., 0., along[j]], [0., r, along[j]]] {
            poles.push(translated(origin, spec.axes, spec.signs, q)?);
        }
    }
    // Actual normalized dyadic rational weights, constant along v. Thus
    // tensor product factorizes into linear section radius and exact arc.
    let surface = Surface::new(
        Axis::new(2, vec![0., 0., 0., 1., 1., 1.])?,
        originals[0].axes().1.clone(),
        poles,
        vec![0.5, 0.5, 1., 0.5, 0.5, 1.],
    )?;
    let PlanarCornerRegions {
        retained,
        blend,
        seams,
    } = planar_corner_regions(
        originals,
        &surface,
        &corner,
        spec.radius_mm,
        spec.tolerance_mm,
    )?;
    let mut e = VariableEdgeBlendEvidence {
        section_stations: 0,
        original_seam_stations: 0,
        max_circle_radius_error_mm: 0.,
        max_original_seam_gap_mm: 0.,
        max_original_normal_angle_deg: 0.,
        min_sample_jacobian_area_mm2_per_native_uv: f64::INFINITY,
    };
    for j in 0..=16 {
        // Endpoint-inclusive independently parameterized section stations.
        let f = match j {
            0 => 0.,
            16 => 1.,
            _ => (j as f64 - 0.347) / 16.,
        };
        let v = f * v1;
        let radius = r0 * (1. - f) + r1 * f;
        for k in 0..=12 {
            let t = match k {
                0 => 0.,
                12 => 1.,
                _ => (k as f64 - 0.193) / 12.,
            };
            let b = surface.jet_ordered(t, v, 1)?;
            let q = b[0][0];
            let x = (q[spec.axes[0]] - origin[spec.axes[0]]) * f64::from(spec.signs[0]);
            let y = (q[spec.axes[1]] - origin[spec.axes[1]]) * f64::from(spec.signs[1]);
            let radius_error = ((x - radius).hypot(y - radius) - radius).abs();
            reject_metric("section_radius_mm", radius_error, spec.tolerance_mm)?;
            e.max_circle_radius_error_mm = e.max_circle_radius_error_mm.max(radius_error);
            let n = cross(b[1][0], b[0][1]);
            let area = norm(n);
            if !area.is_finite() || area < lower_bound {
                return Err(InexactArithmetic);
            }
            e.min_sample_jacobian_area_mm2_per_native_uv =
                e.min_sample_jacobian_area_mm2_per_native_uv.min(area);
            e.section_stations += 1;
            if k == 0 || k == 12 {
                let index = usize::from(k == 12);
                let uv = seams[index].a.jet(v)?[0];
                let a = originals[index].jet_ordered(uv[0], uv[1], 1)?;
                let seam_gap = distance(a[0][0], q);
                reject_metric("original_seam_gap_mm", seam_gap, spec.tolerance_mm)?;
                e.max_original_seam_gap_mm = e.max_original_seam_gap_mm.max(seam_gap);
                let an = cross(a[1][0], a[0][1]);
                let angle = normal_angle(an, n)?;
                reject_metric(
                    "original_normal_angle_deg",
                    angle,
                    spec.normal_tolerance_deg,
                )?;
                e.max_original_normal_angle_deg = e.max_original_normal_angle_deg.max(angle);
                e.original_seam_stations += 1;
            }
        }
    }
    reject_metric(
        "section_radius_mm",
        e.max_circle_radius_error_mm,
        spec.tolerance_mm,
    )?;
    reject_metric(
        "original_seam_gap_mm",
        e.max_original_seam_gap_mm,
        spec.tolerance_mm,
    )?;
    reject_metric(
        "original_normal_angle_deg",
        e.max_original_normal_angle_deg,
        spec.normal_tolerance_deg,
    )?;
    if !e.min_sample_jacobian_area_mm2_per_native_uv.is_finite()
        || e.min_sample_jacobian_area_mm2_per_native_uv < lower_bound
    {
        return Err(InexactArithmetic);
    }
    Ok(VariableEdgeBlend {
        retained,
        blend,
        seams,
        retained_ring_arc: [3, 3],
        blend_ring_arc: [3, 1],
        retained_ring_forward: [false, false],
        blend_ring_forward: [false, true],
        evidence: e,
        certificate: VariableEdgeBlendCertificate {
            radius_range_mm: [r0.min(r1), r0.max(r1)],
            original_face_widths_mm: widths,
            seam_length_mm: v1,
            jacobian_area_lower_bound_mm2_per_native_uv: lower_bound,
            exact_quarter_circle_sections: true,
            exact_g1_both_original_planes: true,
        },
    })
}
