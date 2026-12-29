//! Joint G1 smoothing of actual diagonal seams in an admitted concave
//! spatial closure. Preserve its projected partition and G2 trim-cap joins.
use super::{
    fill_concave_spatial_boundary_curves, BoundaryPatch, ConcaveSpatialClosure,
    ConcaveSpatialFillError, PlaneFrame, SpatialRegionEdge,
};
use crate::{
    differential::{certify_rational_surface_normal, compare_ordered, NormalAlignment},
    network::{Edge, EdgeRef, Edit, NetworkError, Seam},
    nurbs::{IsoCurve, Surface},
    refine::{elevate_degree, Direction},
    spline_network::{SplineNetwork, TransverseMap},
    Error, Point,
};

const GAP_MM: f64 = 1e-8;
const ANGLE_DEG: f64 = 0.1;
const SHAPE_GAP: f64 = 1e-7;
const STATIONS: usize = 33;
const MAX_REGIONS: usize = 8;

#[derive(Clone, Debug, PartialEq)]
pub enum ConcaveSmoothError {
    Closure(ConcaveSpatialFillError),
    Unsupported {
        reason: &'static str,
    },
    Geometry(Error),
    DiagonalMap {
        diagonal: usize,
        scale: [f64; 2],
        shear: [f64; 2],
    },
    Network {
        cause: NetworkError,
        max_input_diagonal_angle_deg: f64,
    },
    Residual {
        region: Option<usize>,
        diagonal: Option<usize>,
        gap_mm: f64,
        angle_deg: f64,
        shape_operator_gap: f64,
    },
}
impl From<Error> for ConcaveSmoothError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<ConcaveSpatialFillError> for ConcaveSmoothError {
    fn from(e: ConcaveSpatialFillError) -> Self {
        Self::Closure(e)
    }
}
impl std::fmt::Display for ConcaveSmoothError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "concave spatial diagonal smoothing: {self:?}")
    }
}
impl std::error::Error for ConcaveSmoothError {}

#[derive(Clone, Debug, PartialEq)]
pub struct ConcaveDiagonalG1Report {
    pub vertices: [usize; 2],
    pub sides: [[usize; 2]; 2],
    pub max_input_angle_deg: f64,
    pub max_output_angle_deg: f64,
    pub max_gap_mm: f64,
    pub stations: usize,
    pub order: usize,
    pub max_input_shape_operator_gap: Option<f64>,
    pub max_output_shape_operator_gap: Option<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct SmoothedConcaveSpatialClosure {
    pub closure: ConcaveSpatialClosure,
    pub diagonals: Vec<ConcaveDiagonalG1Report>,
    pub max_original_boundary_gap_mm: f64,
    /// Independent native-grid projection audit against the original
    /// radial strips; the elevated projected pole components are
    /// retained bit-for-bit by the canonical constrained solve.
    pub max_projected_gap_mm: f64,
    pub max_cap_normal_angle_deg: f64,
    pub max_cap_shape_operator_gap: f64,
}
pub(super) fn unsupported(reason: &'static str) -> ConcaveSmoothError {
    ConcaveSmoothError::Unsupported { reason }
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn param([a, b]: [f64; 2], f: f64) -> f64 {
    if f == 0. {
        a
    } else if f == 1. {
        b
    } else {
        a + (b - a) * f
    }
}
fn axes(frame: PlaneFrame) -> Result<[usize; 2], ConcaveSmoothError> {
    let axis =
        |v: Point| (0..3).find(|&k| v[k].abs() == 1. && (0..3).all(|j| j == k || v[j] == 0.));
    let a = axis(frame.u_direction).ok_or(unsupported("coordinate-aligned projection required"))?;
    let b = axis(frame.v_direction).ok_or(unsupported("coordinate-aligned projection required"))?;
    if a == b {
        return Err(unsupported("distinct projection axes"));
    }
    Ok([a, b])
}
pub(super) fn project(p: Point, indices: [usize; 2]) -> Point {
    std::array::from_fn(|k| if indices.contains(&k) { p[k] } else { 0. })
}
fn identity() -> TransverseMap {
    TransverseMap {
        scale: 1.,
        acceleration: 0.,
        jerk: 0.,
    }
}
pub(super) fn outer_jet(s: &Surface, t: f64, order: usize) -> Result<crate::Jet, Error> {
    s.jet_ordered(param(s.axes().0.domain(), t), s.axes().1.domain()[0], order)
}
pub(super) fn diagonal_map(
    a: &Surface,
    b: &Surface,
    indices: [usize; 2],
    normal: Point,
    width: f64,
    index: usize,
) -> Result<(TransverseMap, [f64; 2]), ConcaveSmoothError> {
    let mut scale = [0.; 2];
    let mut shear = [0.; 2];
    let extent = |s: &Surface, k: usize| {
        let r = if k == 0 {
            s.axes().0.domain()
        } else {
            s.axes().1.domain()
        };
        r[1] - r[0]
    };
    for k in 0..2 {
        let ja = outer_jet(a, k as f64, 1)?;
        let jb = outer_jet(b, 1. - k as f64, 1)?;
        let t = project(ja[1][0].map(|x| x * extent(a, 0)), indices);
        let other = project(jb[1][0].map(|x| -x * extent(b, 0)), indices);
        let x = project(ja[0][1].map(|x| x * extent(a, 1) / width), indices);
        let y = project(jb[0][1].map(|x| x * extent(b, 1) / width), indices);
        let sx = dot(crate::cross(t, x), normal);
        let sy = dot(crate::cross(t, y), normal);
        if crate::distance(t, other) > GAP_MM
            || !sx.is_finite()
            || !sy.is_finite()
            || sx.abs() <= 1e-10
            || sy.abs() <= 1e-10
        {
            return Err(ConcaveSmoothError::DiagonalMap {
                diagonal: index,
                scale,
                shear,
            });
        }
        scale[k] = -sx / sy;
        let r = std::array::from_fn(|j| x[j] + scale[k] * y[j]);
        shear[k] = dot(r, t) / dot(t, t);
        if !(1e-3..=1e3).contains(&scale[k])
            || !(-1.0..=1.0).contains(&shear[k])
            || crate::distance(r, t.map(|v| v * shear[k])) > GAP_MM
        {
            return Err(ConcaveSmoothError::DiagonalMap {
                diagonal: index,
                scale,
                shear,
            });
        }
    }
    if (scale[0] - scale[1]).abs() > 1e-8 * scale[0].abs().max(scale[1].abs()).max(1.) {
        return Err(ConcaveSmoothError::DiagonalMap {
            diagonal: index,
            scale,
            shear,
        });
    }
    Ok((
        TransverseMap {
            scale: (scale[0] + scale[1]) * 0.5,
            acceleration: 0.,
            jerk: 0.,
        },
        shear,
    ))
}
fn diagonal_audit(a: &Surface, b: &Surface, order: usize) -> Result<(f64, f64, f64), Error> {
    let mut shape = 0.0_f64;
    let mut gap = 0.0_f64;
    let mut angle = 0.0_f64;
    for k in 0..STATIONS {
        let t = k as f64 / (STATIONS - 1) as f64;
        let a = outer_jet(a, t, order)?;
        let b = outer_jet(b, 1. - t, order)?;
        let r = compare_ordered(&a, &b, NormalAlignment::Same, order)?;
        gap = gap.max(r.position_gap_mm);
        angle = angle.max(r.normal_angle_deg.ok_or(Error::Singular)?);
        if order == 2 {
            shape = shape.max(r.shape_operator_gap.ok_or(Error::Singular)?);
        }
    }
    Ok((gap, angle, shape))
}
fn reject(
    region: Option<usize>,
    diagonal: Option<usize>,
    gap_mm: f64,
    angle_deg: f64,
    shape_operator_gap: f64,
) -> Result<(), ConcaveSmoothError> {
    if gap_mm > GAP_MM || angle_deg > ANGLE_DEG || shape_operator_gap > SHAPE_GAP {
        return Err(ConcaveSmoothError::Residual {
            region,
            diagonal,
            gap_mm,
            angle_deg,
            shape_operator_gap,
        });
    }
    Ok(())
}

/// Same joint G1 diagonal operation for one closed native input curve.
pub fn fill_smooth_concave_spatial_closed_curve(
    curve: &IsoCurve,
    frame: PlaneFrame,
    inner_scale: f64,
) -> Result<SmoothedConcaveSpatialClosure, ConcaveSmoothError> {
    fill_smooth_concave_spatial_boundary_curves(std::slice::from_ref(curve), frame, inner_scale)
}

/// Create the actual certified concave spatial closure, then jointly
/// smooth its internal diagonal seams in the bounded polynomial profile.
/// One unsplit ring per local edge, coordinate-aligned projection, unit
/// weights and 2–8 ear regions. Preserve exterior and diagonal positions
/// and both projected coordinates exactly in the elevated control net;
/// lock the final three transverse rows at each original trim-cap join.
/// Connect every radial spoke G0 and every inter-region diagonal G1 in
/// one canonical reduced hard-constraint solve. No cap replacement,
/// sequential patch drift, silent downgrade or arbitrary G2 diagonal
/// continuity is claimed.
pub fn fill_smooth_concave_spatial_boundary_curves(
    curves: &[IsoCurve],
    frame: PlaneFrame,
    inner_scale: f64,
) -> Result<SmoothedConcaveSpatialClosure, ConcaveSmoothError> {
    fill_smooth_order(curves, frame, inner_scale, 1)
}
/// G2 diagonal variant within the same bounded single-span polynomial
/// profile. A degree-six radial height solve retains the exact projection,
/// outer boundaries and last three cap rows, imposes G0 radial spokes,
/// and matches first and second physical chart jets across every diagonal.
/// No claim of G2 radial spokes or arbitrary rational outlines.
pub fn fill_g2_concave_spatial_boundary_curves(
    curves: &[IsoCurve],
    frame: PlaneFrame,
    inner_scale: f64,
) -> Result<SmoothedConcaveSpatialClosure, ConcaveSmoothError> {
    fill_smooth_order(curves, frame, inner_scale, 2)
}
/// G2 diagonal closure for one closed native curve represented by admitted spans.
pub fn fill_g2_concave_spatial_closed_curve(
    curve: &IsoCurve,
    frame: PlaneFrame,
    inner_scale: f64,
) -> Result<SmoothedConcaveSpatialClosure, ConcaveSmoothError> {
    fill_g2_concave_spatial_boundary_curves(std::slice::from_ref(curve), frame, inner_scale)
}
fn fill_smooth_order(
    curves: &[IsoCurve],
    frame: PlaneFrame,
    inner_scale: f64,
    order: usize,
) -> Result<SmoothedConcaveSpatialClosure, ConcaveSmoothError> {
    let indices = axes(frame)?;
    if curves.iter().any(|c| c.weights().iter().any(|&w| w != 1.)) {
        return Err(unsupported("unit-weight polynomial profile required"));
    }
    let normal = crate::cross(frame.u_direction, frame.v_direction);
    let mut closure = fill_concave_spatial_boundary_curves(curves, frame, inner_scale)?;
    let n = closure.regions.len();
    if !(2..=MAX_REGIONS).contains(&n) {
        return Err(unsupported("two to eight ear regions required"));
    }
    let old = closure.clone();
    let mut surfaces = Vec::new();
    let mut width = 1.0_f64;
    let mut directions = Vec::new();
    for region in &closure.regions {
        if region.closure.ring.len() != 3 {
            return Err(unsupported("unsplit ring for each region edge required"));
        }
        for (e, r) in region.closure.ring.iter().enumerate() {
            let s = &r.patch.surface;
            if r.source_curve_index != e
                || s.weights().iter().any(|&w| w != 1.)
                || s.axes().0.pole_count() != s.axes().0.degree() + 1
                || s.axes().1.degree() != 3
                || s.axes().1.pole_count() != 4
            {
                return Err(unsupported("single-span polynomial radial strips required"));
            }
            let j = outer_jet(s, 0.5, 1)?;
            let sign = dot(crate::cross(j[1][0], j[0][1]), normal).signum();
            if !sign.is_finite() || sign == 0. {
                return Err(unsupported("oriented regular strip required"));
            }
            let d = normal.map(|x| x * sign);
            if directions.first().is_some_and(|p| *p != d) {
                return Err(unsupported("consistent loop orientation required"));
            }
            directions.push(d);
            for &p in s.poles() {
                width = width.max(crate::distance(p, s.poles()[0]));
            }
            let mut elevated = elevate_degree(&elevate_degree(s, Direction::V)?, Direction::V)?;
            if order == 2 {
                elevated = elevate_degree(&elevated, Direction::V)?;
            }
            surfaces.push(elevated);
        }
    }
    if !width.is_finite() || width > 1e3 {
        return Err(unsupported("width budget"));
    }
    let mut seams = Vec::new();
    let mut maps = Vec::new();
    let mut shears = Vec::new();
    for r in 0..n {
        for i in 0..3 {
            seams.push(Seam {
                a: EdgeRef {
                    patch: 3 * r + i,
                    edge: Edge::UMax,
                },
                b: EdgeRef {
                    patch: 3 * r + (i + 1) % 3,
                    edge: Edge::UMin,
                },
                reverse: false,
                order: 0,
                widths: [width; 2],
            });
            maps.push(identity());
            shears.push([0.; 2]);
        }
    }
    let mut input_angles = Vec::new();
    let mut input_shapes = Vec::new();
    let mut pairs = Vec::new();
    for (i, d) in closure.diagonals.iter().enumerate() {
        let [[r, e], [s, f]] = d.sides;
        let a = 3 * r + e;
        let b = 3 * s + f;
        let x = &surfaces[a];
        let y = &surfaces[b];
        if x.axes().0.degree() != 1 || y.axes().0.degree() != 1 {
            return Err(unsupported("linear original shared diagonal required"));
        }
        let (map, shear) = diagonal_map(x, y, indices, normal, width, i)?;
        let (gap, angle, shape) = diagonal_audit(x, y, order)?;
        input_shapes.push(shape);
        pairs.push([a, b]);
        reject(None, Some(i), gap, 0., 0.)?;
        input_angles.push(angle);
        seams.push(Seam {
            a: EdgeRef {
                patch: a,
                edge: Edge::VMin,
            },
            b: EdgeRef {
                patch: b,
                edge: Edge::VMin,
            },
            reverse: true,
            order: 1,
            widths: [width; 2],
        });
        maps.push(map);
        shears.push(shear);
    }
    let max_input = input_angles.iter().copied().fold(0., f64::max);
    let network_error = |cause| ConcaveSmoothError::Network {
        cause,
        max_input_diagonal_angle_deg: max_input,
    };
    let mut locks = Vec::new();
    for (patch, s) in surfaces.iter().enumerate() {
        let nu = s.axes().0.pole_count();
        let nv = s.axes().1.pole_count();
        for v in 0..nv {
            for u in 0..nu {
                if v == 0 || v + 3 >= nv {
                    locks.push(Edit::Pole {
                        patch,
                        u,
                        v,
                        target: s.poles()[v * nu + u],
                    });
                }
            }
        }
    }
    let solved = if order == 2 {
        super::concave_g2::solve(&surfaces, &pairs, indices, normal, max_input, width)?
    } else {
        let network =
            SplineNetwork::new_variable_shear(surfaces.clone(), seams, maps, shears, true)
                .map_err(network_error)?;
        network
            .propose_fixed_poles_preserving_axes(&locks, indices)
            .map_err(network_error)?
            .surfaces
    };
    let mut max_original_boundary_gap_mm = 0.0_f64;
    let mut max_projected_gap_mm = 0.0_f64;
    let mut max_cap_normal_angle_deg = 0.0_f64;
    let mut max_cap_shape_operator_gap = 0.0_f64;
    for (i, s) in solved.iter().enumerate() {
        // Independent exact projected-coefficient invariant.
        if s.poles()
            .iter()
            .zip(surfaces[i].poles())
            .any(|(p, q)| indices.into_iter().any(|k| p[k] != q[k]))
        {
            return Err(unsupported("projected control invariant"));
        }
        let r = i / 3;
        let e = i % 3;
        let old_patch = &old.regions[r].closure.ring[e];
        let cap = &old.regions[r].closure.center;
        let mut boundary = 0.0_f64;
        let mut cap_gap = 0.0_f64;
        let mut cap_angle = 0.0_f64;
        let mut cap_shape = 0.0_f64;
        let mut spoke_gap = 0.0_f64;
        let next = &solved[3 * r + (e + 1) % 3];
        for k in 0..STATIONS {
            let f = k as f64 / (STATIONS - 1) as f64;
            let t = param(old_patch.source_range, f);
            let p = s.jet_ordered(t, 0., 0)?[0][0];
            let q = old_patch.patch.surface.jet_ordered(t, 0., 0)?[0][0];
            boundary = boundary.max(crate::distance(p, q));
            if let SpatialRegionEdge::Boundary { source_curve, .. } = old.regions[r].edges[e] {
                boundary = boundary.max(crate::distance(
                    p,
                    curves[source_curve].jet_ordered(t, 0)?[0],
                ));
            }
            let ct = param(
                old_patch.source_range,
                if old_patch.center_trim_reversed {
                    1. - f
                } else {
                    f
                },
            );
            let uv = cap.domain().curves()[old_patch.center_trim_arc].jet(ct)?[0];
            let a = s.jet_ordered(t, 1., 2)?;
            let b = cap.surface().jet_ordered(uv[0], uv[1], 2)?;
            let align = if dot(directions[i], normal) > 0. {
                NormalAlignment::Same
            } else {
                NormalAlignment::Opposite
            };
            let q = compare_ordered(&a, &b, align, 2)?;
            cap_gap = cap_gap.max(q.position_gap_mm);
            cap_angle = cap_angle.max(q.normal_angle_deg.ok_or(Error::Singular)?);
            cap_shape = cap_shape.max(q.shape_operator_gap.ok_or(Error::Singular)?);
            let a = s.jet_ordered(s.axes().0.domain()[1], f, 0)?[0][0];
            let b = next.jet_ordered(next.axes().0.domain()[0], f, 0)?[0][0];
            spoke_gap = spoke_gap.max(crate::distance(a, b));
        }
        for u in 0..=8 {
            for v in 0..=8 {
                let t = param(old_patch.source_range, u as f64 / 8.);
                let v = v as f64 / 8.;
                let a = s.jet_ordered(t, v, 0)?[0][0];
                let b = old_patch.patch.surface.jet_ordered(t, v, 0)?[0][0];
                max_projected_gap_mm = max_projected_gap_mm
                    .max(crate::distance(project(a, indices), project(b, indices)));
            }
        }
        reject(
            Some(r),
            None,
            boundary
                .max(cap_gap)
                .max(spoke_gap)
                .max(max_projected_gap_mm),
            cap_angle,
            cap_shape,
        )?;
        let c = certify_rational_surface_normal(s, directions[i])?;
        let updated = &mut closure.regions[r].closure;
        updated.ring[e].patch = BoundaryPatch {
            surface: s.clone(),
            projected_normal_lower_bound: c.lower_bound,
        };
        if e == 0 {
            updated.max_boundary_gap_mm = 0.;
            updated.max_internal_gap_mm = 0.;
            updated.max_center_normal_angle_deg = 0.;
            updated.max_center_shape_operator_gap = 0.;
        }
        updated.max_boundary_gap_mm = updated.max_boundary_gap_mm.max(boundary);
        updated.max_internal_gap_mm = updated.max_internal_gap_mm.max(cap_gap).max(spoke_gap);
        updated.max_center_normal_angle_deg = updated.max_center_normal_angle_deg.max(cap_angle);
        updated.max_center_shape_operator_gap =
            updated.max_center_shape_operator_gap.max(cap_shape);
        max_original_boundary_gap_mm = max_original_boundary_gap_mm.max(boundary);
        max_cap_normal_angle_deg = max_cap_normal_angle_deg.max(cap_angle);
        max_cap_shape_operator_gap = max_cap_shape_operator_gap.max(cap_shape);
    }
    let mut diagonals = Vec::new();
    let mut max_diagonal_gap = 0.0_f64;
    for (i, d) in closure.diagonals.iter_mut().enumerate() {
        let [[r, e], [s, f]] = d.sides;
        let (gap, angle, shape) = diagonal_audit(&solved[3 * r + e], &solved[3 * s + f], order)?;
        reject(None, Some(i), gap, angle, shape)?;
        d.max_gap_mm = gap;
        max_diagonal_gap = max_diagonal_gap.max(gap);
        diagonals.push(ConcaveDiagonalG1Report {
            vertices: d.vertices,
            sides: d.sides,
            max_input_angle_deg: input_angles[i],
            max_output_angle_deg: angle,
            max_gap_mm: gap,
            stations: STATIONS,
            order,
            max_input_shape_operator_gap: (order == 2).then_some(input_shapes[i]),
            max_output_shape_operator_gap: (order == 2).then_some(shape),
        });
    }
    closure.max_boundary_gap_mm = max_original_boundary_gap_mm;
    closure.max_diagonal_gap_mm = max_diagonal_gap;
    Ok(SmoothedConcaveSpatialClosure {
        closure,
        diagonals,
        max_original_boundary_gap_mm,
        max_projected_gap_mm,
        max_cap_normal_angle_deg,
        max_cap_shape_operator_gap,
    })
}
