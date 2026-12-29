//! Smooth admitted N-sided corner fans using the canonical hard-constraint
//! solver, not a separate mesh or approximate seam deformation procedure.
use super::*;
use crate::{
    differential::{compare_ordered, NormalAlignment},
    network::{Edge, EdgeRef, Edit, NetworkError, Seam},
    refine::{elevate_degree, Direction},
    spline_network::{SplineNetwork, TransverseMap},
};

#[derive(Clone, Debug, PartialEq)]
pub struct SmoothFan {
    pub patches: Vec<BoundaryPatch>,
    pub max_boundary_gap_mm: f64,
    pub max_normal_angle_deg: f64,
    pub max_shape_operator_gap: Option<f64>,
    pub max_seam_position_gap_mm: f64,
    pub worst_input_normal_angle_deg: f64,
}

fn geometry(e: Error) -> NetworkError {
    NetworkError::Geometry(e)
}
fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}
fn cross(a: Point, b: Point) -> Point {
    crate::cross(a, b)
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn add(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] + b[i])
}
fn projected(p: Point, n: Point) -> Point {
    let d = dot(p, n);
    std::array::from_fn(|i| p[i] - d * n[i])
}
fn side_frame(
    s: &Surface,
    edge: Edge,
    t: f64,
    width: f64,
) -> Result<(crate::Jet, Point, Point), NetworkError> {
    let (u, v) = s.axes();
    let [a, b] = u.domain();
    let [c, d] = v.domain();
    let (uv, in_u, in_v, along_u) = match edge {
        Edge::UMax => ([b, c + (d - c) * t], -(b - a) / width, 0., false),
        Edge::VMax => ([a + (b - a) * t, d], 0., -(d - c) / width, true),
        _ => return Err(NetworkError::InvalidInput),
    };
    let j = s.jet_ordered(uv[0], uv[1], 1).map_err(geometry)?;
    let inward = std::array::from_fn(|i| in_u * j[1][0][i] + in_v * j[0][1][i]);
    let along = if along_u {
        j[1][0].map(|x| x * (b - a))
    } else {
        j[0][1].map(|x| x * (d - c))
    };
    Ok((j, inward, along))
}
pub(super) fn seam_map(
    a: &Surface,
    b: &Surface,
    n: Point,
    width: f64,
) -> Result<(TransverseMap, [f64; 2]), NetworkError> {
    let mut scales = [0.; 2];
    let mut shears = [0.; 2];
    for i in 0..2 {
        let (_, x, t) = side_frame(a, Edge::UMax, i as f64, width)?;
        let (_, y, q) = side_frame(b, Edge::VMax, i as f64, width)?;
        let t = projected(t, n);
        let q = projected(q, n);
        if crate::norm(sub(t, q)) > 1e-8 {
            return Err(NetworkError::Unsupported);
        }
        let x = projected(x, n);
        let y = projected(y, n);
        let sx = dot(cross(t, x), n);
        let sy = dot(cross(t, y), n);
        if !sx.is_finite() || !sy.is_finite() || sx.abs() <= 1e-10 || sy.abs() <= 1e-10 {
            return Err(NetworkError::Unsupported);
        }
        let scale = -sx / sy;
        if !scale.is_finite() || !(1e-3..=1e3).contains(&scale) {
            return Err(NetworkError::Unsupported);
        }
        let residual = add(x, y.map(|v| v * scale));
        let shear = dot(residual, t) / dot(t, t);
        if !shear.is_finite() || !(-1.0..=1.0).contains(&shear) {
            return Err(NetworkError::Unsupported);
        }
        if crate::norm(sub(residual, t.map(|q| q * shear))) > 1e-8 {
            return Err(NetworkError::Unsupported);
        }
        scales[i] = scale;
        shears[i] = shear;
    }
    if (scales[0] - scales[1]).abs() > 1e-8 * scales[0].abs().max(scales[1].abs()).max(1.) {
        return Err(NetworkError::Unsupported);
    }
    Ok((
        TransverseMap {
            scale: (scales[0] + scales[1]) * 0.5,
            acceleration: 0.,
            jerk: 0.,
        },
        shears,
    ))
}
fn audit(
    a: &Surface,
    b: &Surface,
    t: f64,
    order: usize,
) -> Result<crate::differential::OrderedSeamReport, NetworkError> {
    let (u, v) = a.axes();
    let u1 = u.domain()[1];
    let [v0, v1] = v.domain();
    let (u, v) = b.axes();
    let [u0, u1b] = u.domain();
    let v1b = v.domain()[1];
    let x = a
        .jet_ordered(u1, v0 + (v1 - v0) * t, order)
        .map_err(geometry)?;
    let y = b
        .jet_ordered(u0 + (u1b - u0) * t, v1b, order)
        .map_err(geometry)?;
    let alignment = if dot(cross(x[1][0], x[0][1]), cross(y[1][0], y[0][1])) >= 0. {
        NormalAlignment::Same
    } else {
        NormalAlignment::Opposite
    };
    compare_ordered(&x, &y, alignment, order).map_err(geometry)
}

/// Jointly solve G1/G2 on a bounded polynomial corner fan with compatible
/// planar projected seam maps. The ordinary canonical spline network
/// solver preserves all outer control rows and the original center.
/// Each patch is degree-elevated exactly before solving. Rational fans,
/// nonconstant transverse scale maps and infeasible junctions reject
/// rather than silently dropping continuity or changing locked geometry.
pub fn smooth_corner_fan(
    fill: &NSidedFill,
    order: usize,
    normal: Point,
) -> Result<SmoothFan, NetworkError> {
    let count = fill.patches.len();
    let len = crate::norm(normal);
    if !(3..=MAX_FILL_EDGES).contains(&count)
        || !(1..=2).contains(&order)
        || !len.is_finite()
        || len <= 0.
    {
        return Err(NetworkError::InvalidInput);
    }
    let n = normal.map(|x| x / len);
    let mut surfaces = Vec::with_capacity(count);
    let mut width = 1.0_f64;
    for p in &fill.patches {
        let s = &p.surface;
        if s.weights().iter().any(|&w| w != 1.) {
            return Err(NetworkError::Unsupported);
        }
        let mut s = s.clone();
        for direction in [Direction::U, Direction::V] {
            loop {
                let axis = match direction {
                    Direction::U => s.axes().0,
                    Direction::V => s.axes().1,
                };
                if axis.degree() >= 5 {
                    break;
                }
                s = elevate_degree(&s, direction).map_err(geometry)?;
            }
        }
        for p in s.poles() {
            width = width.max(crate::norm(sub(*p, fill.center_mm)));
        }
        surfaces.push(s);
    }
    if !width.is_finite() || width > 1e3 {
        return Err(NetworkError::Unsupported);
    }
    let mut seams = Vec::with_capacity(count);
    let mut maps = Vec::with_capacity(count);
    let mut shears = Vec::with_capacity(count);
    let mut worst_input = 0.0_f64;
    for i in 0..count {
        let j = (i + 1) % count;
        let (map, shear) = seam_map(&surfaces[i], &surfaces[j], n, width)?;
        seams.push(Seam {
            a: EdgeRef {
                patch: i,
                edge: Edge::UMax,
            },
            b: EdgeRef {
                patch: j,
                edge: Edge::VMax,
            },
            reverse: false,
            order,
            widths: [width; 2],
        });
        maps.push(map);
        shears.push(shear);
        for k in 0..=20 {
            let q = audit(&surfaces[i], &surfaces[j], k as f64 / 20., 1)?;
            worst_input = worst_input.max(q.normal_angle_deg.ok_or(NetworkError::Validation)?);
        }
    }
    let mut locked = Vec::new();
    for (patch, s) in surfaces.iter().enumerate() {
        let nu = s.axes().0.pole_count();
        let nv = s.axes().1.pole_count();
        for v in 0..nv {
            for u in 0..nu {
                if u == 0 || v == 0 || (u + 1 == nu && v + 1 == nv) {
                    locked.push(Edit::Pole {
                        patch,
                        u,
                        v,
                        target: s.poles()[v * nu + u],
                    });
                }
            }
        }
    }
    let network = SplineNetwork::new_variable_shear(surfaces, seams, maps, shears, true)?
        .with_projected_normals(vec![n; count])?;
    let proposal = network.propose(&locked)?;
    let mut patches = Vec::with_capacity(count);
    let mut boundary = 0.0_f64;
    for (old, s) in fill.patches.iter().zip(&proposal.surfaces) {
        let [a, b] = s.axes().0.domain();
        let [c, d] = s.axes().1.domain();
        for k in 0..=32 {
            let t = k as f64 / 32.;
            for [u, v] in [[a + (b - a) * t, c], [a, c + (d - c) * t]] {
                let p = s.jet_ordered(u, v, 0).map_err(geometry)?[0][0];
                let q = old.surface.jet_ordered(u, v, 0).map_err(geometry)?[0][0];
                boundary = boundary.max(crate::norm(sub(p, q)));
            }
        }
        let cert = certify_rational_surface_normal(s, n).map_err(geometry)?;
        patches.push(BoundaryPatch {
            surface: s.clone(),
            projected_normal_lower_bound: cert.lower_bound,
        });
    }
    let mut gap = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut curvature = 0.0_f64;
    for i in 0..count {
        let j = (i + 1) % count;
        for k in 0..=32 {
            let r = audit(
                &patches[i].surface,
                &patches[j].surface,
                k as f64 / 32.,
                order,
            )?;
            gap = gap.max(r.position_gap_mm);
            angle = angle.max(r.normal_angle_deg.ok_or(NetworkError::Validation)?);
            if order == 2 {
                curvature = curvature.max(r.shape_operator_gap.ok_or(NetworkError::Validation)?);
            }
        }
    }
    if boundary > 1e-8 || gap > 1e-8 || angle > 0.1 || curvature > 1e-7 {
        return Err(NetworkError::Validation);
    }
    Ok(SmoothFan {
        patches,
        max_boundary_gap_mm: boundary,
        max_normal_angle_deg: angle,
        max_shape_operator_gap: (order == 2).then_some(curvature),
        max_seam_position_gap_mm: gap,
        worst_input_normal_angle_deg: worst_input,
    })
}
