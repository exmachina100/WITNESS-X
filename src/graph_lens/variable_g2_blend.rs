//! Exact noncircular G2 transition with linearly varying lateral width.
//! Shares only original-plane admission and native trim construction with
//! circular G1 blend; actual quintic geometry is independent.
use super::{
    slab_partial::exact_mul,
    variable_edge_blend::{
        planar_corner_regions, prepare_planar_corner, translated, PlanarCornerRegions,
    },
    VariableEdgeBlendError, VariableEdgeBlendSpec,
};
use crate::{
    cross,
    differential::{compare_ordered, NormalAlignment},
    intersection::PairedPcurveSegment,
    norm,
    nurbs::{Axis, Surface},
    trim::FreeTrimRegion,
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VariableWidthG2BlendSpec {
    pub axes: [usize; 3],
    pub signs: [i8; 3],
    /// Physical lateral width along either original source at each seam end.
    pub width_mm: [f64; 2],
    pub tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
    pub shape_tolerance_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum VariableWidthG2BlendError {
    InvalidInput,
    /// The admitted original source must have zero normal curvature
    /// in all tangent directions. No conversion of curved sources.
    IncompatibleOriginalSource {
        face: usize,
    },
    WidthOverlap {
        width_mm: f64,
        face_width_mm: f64,
    },
    Admission(VariableEdgeBlendError),
    InexactArithmetic,
    Geometry(Error),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for VariableWidthG2BlendError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<VariableEdgeBlendError> for VariableWidthG2BlendError {
    fn from(e: VariableEdgeBlendError) -> Self {
        match e {
            VariableEdgeBlendError::UnsupportedSource { face } => {
                Self::IncompatibleOriginalSource { face }
            }
            VariableEdgeBlendError::Overlap {
                radius_mm,
                face_width_mm,
            } => Self::WidthOverlap {
                width_mm: radius_mm,
                face_width_mm,
            },
            VariableEdgeBlendError::InvalidInput => Self::InvalidInput,
            VariableEdgeBlendError::InexactArithmetic => Self::InexactArithmetic,
            e => Self::Admission(e),
        }
    }
}
impl std::fmt::Display for VariableWidthG2BlendError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "variable width G2 blend: {self:?}")
    }
}
impl std::error::Error for VariableWidthG2BlendError {}
type R<T> = Result<T, VariableWidthG2BlendError>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VariableWidthG2Certificate {
    pub width_range_mm: [f64; 2],
    pub seam_length_mm: f64,
    pub original_face_widths_mm: [f64; 2],
    /// Strict positive bound on derivative of local y-x along native t.
    pub transverse_monotonic_derivative_lower_mm_per_native_t: f64,
    pub jacobian_area_lower_mm2_per_native_uv: f64,
    /// Three zero normal rows imply normal component of every through-order-2
    /// derivative is exactly zero there; matches actual affine source planes.
    pub exact_zero_normal_rows_per_boundary: usize,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VariableWidthG2Evidence {
    pub native_stations: usize,
    pub original_seam_stations: usize,
    pub max_seam_position_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_original_shape_operator_gap_per_mm: f64,
    pub min_native_jacobian_area_mm2_per_native_uv: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct VariableWidthG2Blend {
    pub retained: [FreeTrimRegion; 2],
    pub blend: FreeTrimRegion,
    pub seams: [PairedPcurveSegment; 2],
    pub retained_ring_arc: [usize; 2],
    pub blend_ring_arc: [usize; 2],
    pub retained_ring_forward: [bool; 2],
    pub blend_ring_forward: [bool; 2],
    pub certificate: VariableWidthG2Certificate,
    pub evidence: VariableWidthG2Evidence,
}

fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(VariableWidthG2BlendError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}

/// Exact polynomial degree-(5,1) transition, constant weights, between
/// the same bounded orthogonal planar source profile as the circular
/// blend, but a separate noncircular geometry. Each seam station has
/// variable width w(v)>0, and cross-section controls
/// (w,0),(3w/4,0),(w/2,0),(0,w/2),(0,3w/4),(0,w).
/// Three zero normal ordinate controls at each respective end establish
/// through-order-2 normal jet vanishing over the entire native seam.
/// Thus both exact affine original planes match tangent and curvature
/// tensor, G2 (not constant radius or G3). Derivative of y-x has Bernstein
/// coefficients 5w*[1/4,1/4,1,1/4,1/4], positive everywhere. With axial
/// gauge dz/dv=1, this gives strict positive Jacobian and injectivity.
/// Original supports are immutable; actual trim rings follow w(v).
pub fn blend_variable_width_g2_edge(
    originals: [&Surface; 2],
    spec: VariableWidthG2BlendSpec,
) -> R<VariableWidthG2Blend> {
    use VariableWidthG2BlendError::*;
    if !spec.shape_tolerance_per_mm.is_finite()
        || spec.shape_tolerance_per_mm <= 0.
        || spec.shape_tolerance_per_mm > 0.01
    {
        return Err(InvalidInput);
    }
    let corner = prepare_planar_corner(
        originals,
        VariableEdgeBlendSpec {
            axes: spec.axes,
            signs: spec.signs,
            radius_mm: spec.width_mm,
            tolerance_mm: spec.tolerance_mm,
            normal_tolerance_deg: spec.normal_tolerance_deg,
        },
    )?;
    let [w0, w1] = spec.width_mm;
    let seam_length = corner.along[1];
    let wmin = w0.min(w1);
    // Exact lower bound 5*wmin/4 for d(y-x)/dt; conservative
    // reported bounds reduce that and round down.
    let monotonic = wmin.next_down();
    let area = (0.5 * wmin).next_down();
    if !monotonic.is_finite() || monotonic <= 0. || !area.is_finite() || area <= 0. {
        return Err(InexactArithmetic);
    }
    let mut poles = Vec::with_capacity(12);
    for (j, w) in [w0, w1].into_iter().enumerate() {
        let a = exact_mul(w, 0.75).ok_or(InexactArithmetic)?;
        let b = exact_mul(w, 0.5).ok_or(InexactArithmetic)?;
        let v = corner.along[j];
        for q in [
            [w, 0., v],
            [a, 0., v],
            [b, 0., v],
            [0., b, v],
            [0., a, v],
            [0., w, v],
        ] {
            poles.push(translated(corner.origin, spec.axes, spec.signs, q)?);
        }
    }
    let surface = Surface::new(
        Axis::new(5, [vec![0.; 6], vec![1.; 6]].concat())?,
        originals[0].axes().1.clone(),
        poles,
        vec![1.; 12],
    )?;
    let PlanarCornerRegions {
        retained,
        blend,
        seams,
    } = planar_corner_regions(
        originals,
        &surface,
        &corner,
        spec.width_mm,
        spec.tolerance_mm,
    )?;
    let mut e = VariableWidthG2Evidence {
        native_stations: 0,
        original_seam_stations: 0,
        max_seam_position_gap_mm: 0.,
        max_normal_angle_deg: 0.,
        max_original_shape_operator_gap_per_mm: 0.,
        min_native_jacobian_area_mm2_per_native_uv: f64::INFINITY,
    };
    for j in 0..=20 {
        let f = match j {
            0 => 0.,
            20 => 1.,
            _ => (j as f64 - 0.281) / 20.,
        };
        let v = f * seam_length;
        for i in 0..=14 {
            let t = match i {
                0 => 0.,
                14 => 1.,
                _ => (i as f64 - 0.317) / 14.,
            };
            let b = surface.jet_ordered(t, v, 2)?;
            let n = cross(b[1][0], b[0][1]);
            let observed = norm(n);
            let dx = b[1][0][spec.axes[0]] * f64::from(spec.signs[0]);
            let dy = b[1][0][spec.axes[1]] * f64::from(spec.signs[1]);
            if !observed.is_finite()
                || observed < area
                || !(dy - dx).is_finite()
                || dy - dx < monotonic
            {
                return Err(InexactArithmetic);
            }
            e.min_native_jacobian_area_mm2_per_native_uv =
                e.min_native_jacobian_area_mm2_per_native_uv.min(observed);
            e.native_stations += 1;
            if i == 0 || i == 14 {
                let k = usize::from(i == 14);
                let uv = seams[k].a.jet(v)?[0];
                let a = originals[k].jet_ordered(uv[0], uv[1], 2)?;
                let an = cross(a[1][0], a[0][1]);
                let alignment = if an.iter().zip(n).map(|(a, b)| a * b).sum::<f64>() >= 0. {
                    NormalAlignment::Same
                } else {
                    NormalAlignment::Opposite
                };
                let r = compare_ordered(&a, &b, alignment, 2)?;
                let angle = r.normal_angle_deg.ok_or(InexactArithmetic)?;
                let shape = r.shape_operator_gap.ok_or(InexactArithmetic)?;
                gate("original_seam_mm", r.position_gap_mm, spec.tolerance_mm)?;
                gate("original_normal_deg", angle, spec.normal_tolerance_deg)?;
                gate("original_shape_per_mm", shape, spec.shape_tolerance_per_mm)?;
                e.max_seam_position_gap_mm = e.max_seam_position_gap_mm.max(r.position_gap_mm);
                e.max_normal_angle_deg = e.max_normal_angle_deg.max(angle);
                e.max_original_shape_operator_gap_per_mm =
                    e.max_original_shape_operator_gap_per_mm.max(shape);
                e.original_seam_stations += 1;
            }
        }
    }
    Ok(VariableWidthG2Blend {
        retained,
        blend,
        seams,
        retained_ring_arc: [3, 3],
        blend_ring_arc: [3, 1],
        retained_ring_forward: [false, false],
        blend_ring_forward: [false, true],
        certificate: VariableWidthG2Certificate {
            width_range_mm: [wmin, w0.max(w1)],
            seam_length_mm: seam_length,
            original_face_widths_mm: corner.widths,
            transverse_monotonic_derivative_lower_mm_per_native_t: monotonic,
            jacobian_area_lower_mm2_per_native_uv: area,
            exact_zero_normal_rows_per_boundary: 3,
        },
        evidence: e,
    })
}
