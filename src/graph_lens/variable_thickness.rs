//! True material layer with variable signed normal displacement from an
//! actual original native circular cylinder. Closed source-trim topology.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    EmbeddedNativePlanarExtrusion, Positive,
};
use crate::{
    cross, distance, norm,
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_circular_annulus_shell, NativeHoledTrimShell, NativeSewArc,
        NativeSewError, NativeSewFace,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeVariableThicknessSpec {
    pub base_thickness_mm: f64,
    pub terminal_thickness_mm: f64,
    pub position_tolerance_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativeVariableThicknessError {
    InvalidInput,
    UnsupportedOriginalCylinder,
    IncompatibleThickness,
    InexactArithmetic,
    Geometry(Error),
    Sewing(NativeSewError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for NativeVariableThicknessError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for NativeVariableThicknessError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl std::fmt::Display for NativeVariableThicknessError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native variable thickness: {self:?}")
    }
}
impl std::error::Error for NativeVariableThicknessError {}
type R<T> = Result<T, NativeVariableThicknessError>;
#[derive(Clone, Debug, PartialEq)]
pub struct NativeVariableThicknessLayer {
    pub original: EmbeddedNativePlanarExtrusion,
    pub shell: NativeHoledTrimShell,
    pub original_inner_face_ids: [u64; 4],
    pub new_outer_face_ids: [u64; 4],
    pub min_thickness_mm: f64,
    pub max_thickness_mm: f64,
    pub whole_side_jacobian_lower_mm2_per_native_uv: f64,
    pub independent_original_stations: usize,
    pub max_true_signed_normal_gap_mm: f64,
    pub max_thickness_gap_mm: f64,
    pub max_paired_lift_bound_mm: f64,
    pub volume_bounds_mm3: [f64; 2],
}
const Q: [[f64; 2]; 9] = [
    [1., 0.],
    [1., 1.],
    [0., 1.],
    [-1., 1.],
    [-1., 0.],
    [-1., -1.],
    [0., -1.],
    [1., -1.],
    [1., 0.],
];
const W: [f64; 9] = [0.5, 0.5, 1., 0.5, 0.5, 0.5, 1., 0.5, 0.5];
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(NativeVariableThicknessError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(NativeVariableThicknessError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(NativeVariableThicknessError::InexactArithmetic)
}
fn point(center: [f64; 2], r: f64, i: usize) -> R<[f64; 2]> {
    Ok([
        add(center[0], mul(r, Q[i][0])?)?,
        add(center[1], mul(r, Q[i][1])?)?,
    ])
}
fn axis(d: usize, lo: f64, hi: f64) -> R<Axis> {
    Ok(Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat())?)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(axis(1, 0., 1.)?, vec![a, b], vec![1.; 2])?)
}
fn rectangle(sf: Surface, u: [f64; 2], v: [f64; 2]) -> R<FreeTrimRegion> {
    let p = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    Ok(FreeTrimRegion::new(
        sf,
        (0..4)
            .map(|i| line(p[i], p[(i + 1) % 4]))
            .collect::<R<Vec<_>>>()?,
        vec![],
    )?)
}
fn vertex(outer: bool, upper: bool, i: usize) -> u64 {
    1 + (8 * outer as usize + 4 * upper as usize + i % 4) as u64
}
fn circular_edge(outer: bool, upper: bool, i: usize) -> u64 {
    vertex(outer, upper, i)
}
fn axial_edge(outer: bool, i: usize) -> u64 {
    17 + (4 * outer as usize + i % 4) as u64
}
fn arcs(ids: [u64; 4], v: [u64; 4]) -> Vec<NativeSewArc> {
    (0..4)
        .map(|i| NativeSewArc {
            edge_id: ids[i],
            vertices: [v[i], v[(i + 1) % 4]],
        })
        .collect()
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        Err(NativeVariableThicknessError::Residual {
            metric,
            value,
            target,
        })
    } else {
        Ok(())
    }
}
/// Actual original circular G20 cylinder, identity XY planar supports,
/// positive Z extrusion. Original inner wall native supports and original
/// cap support identities retained, outer wall is exact rational
/// conical frustum at original native parameters. Signed displacement is
/// along original outward normal with linear physical axial thickness.
/// Actual genus1 10-face annular solid; variable width is not a parallel
/// constant normal offset, no arbitrary curved shell claim.
pub fn thicken_native_cylinder_variable_normal(
    original: &EmbeddedNativePlanarExtrusion,
    s: NativeVariableThicknessSpec,
) -> R<NativeVariableThicknessLayer> {
    use NativeVariableThicknessError::*;
    let d = [s.base_thickness_mm, s.terminal_thickness_mm];
    if !s.position_tolerance_mm.is_finite()
        || s.position_tolerance_mm <= 0.
        || s.position_tolerance_mm > 0.01
    {
        return Err(InvalidInput);
    }
    if d.iter().any(|x| !x.is_finite() || *x <= 0.) || d[0] == d[1] {
        return Err(IncompatibleThickness);
    }
    let os = original.spec();
    let l = os.signed_distance_mm;
    if os.axes != [0, 1, 2]
        || os.uv_signs != [1, 1]
        || l <= 0.
        || original.shell().faces().len() != 6
    {
        return Err(UnsupportedOriginalCylinder);
    }
    let [ring] = original.source().loops() else {
        return Err(UnsupportedOriginalCylinder);
    };
    if ring.len() != 4 {
        return Err(UnsupportedOriginalCylinder);
    }
    let center = os.interior_witness_uv;
    let r = sub(ring[0].poles()[0][0], center[0])?;
    if r <= 0. {
        return Err(UnsupportedOriginalCylinder);
    }
    for (i, c) in ring.iter().enumerate() {
        if c.axis().degree() != 2
            || c.weights() != &W[2 * i..=2 * i + 2]
            || c.poles()
                != (0..3)
                    .map(|j| point(center, r, 2 * i + j))
                    .collect::<R<Vec<_>>>()?
        {
            return Err(UnsupportedOriginalCylinder);
        }
    }
    let source_faces = original.shell().faces();
    for face in &source_faces[..2] {
        let p = face.region.surface();
        let [u0, u1] = p.axes().0.domain();
        let [v0, v1] = p.axes().1.domain();
        let z = p.poles()[0][2];
        if p.axes().0.degree() != 1
            || p.axes().1.degree() != 1
            || p.weights() != [1.; 4]
            || p.poles() != [[u0, v0, z], [u1, v0, z], [u0, v1, z], [u1, v1, z]]
        {
            return Err(UnsupportedOriginalCylinder);
        }
    }
    let rr = [add(r, d[0])?, add(r, d[1])?];
    let mut faces = vec![];
    for (k, upper) in [false, true].into_iter().enumerate() {
        let surface = source_faces[k].region.surface().clone();
        let [u0, u1] = surface.axes().0.domain();
        let [v0, v1] = surface.axes().1.domain();
        if !(u0 < sub(center[0], rr[k])?
            && add(center[0], rr[k])? < u1
            && v0 < sub(center[1], rr[k])?
            && add(center[1], rr[k])? < v1)
        {
            return Err(IncompatibleThickness);
        }
        let outer = (0..4)
            .map(|i| {
                Ok(UvCurve::new(
                    ring[i].axis().clone(),
                    (0..3)
                        .map(|j| point(center, rr[k], 2 * i + j))
                        .collect::<R<Vec<_>>>()?,
                    ring[i].weights().to_vec(),
                )?)
            })
            .collect::<R<Vec<_>>>()?;
        let inner = (0..4)
            .rev()
            .map(|i| Ok(ring[i].reversed_bezier()?))
            .collect::<R<Vec<_>>>()?;
        let region = FreeTrimRegion::new(surface, outer, vec![inner])?;
        let mut uses = (0..4)
            .map(|i| NativeSewArc {
                edge_id: circular_edge(true, upper, i),
                vertices: [vertex(true, upper, i), vertex(true, upper, i + 1)],
            })
            .collect::<Vec<_>>();
        uses.extend((0..4).rev().map(|i| NativeSewArc {
            edge_id: circular_edge(false, upper, i),
            vertices: [vertex(false, upper, i + 1), vertex(false, upper, i)],
        }));
        faces.push(NativeSewFace {
            id: 1 + k as u64,
            region,
            reversed: source_faces[k].reversed,
            arcs: uses,
        });
    }
    let z0 = source_faces[0].region.surface().poles()[0][2];
    let z1 = source_faces[1].region.surface().poles()[0][2];
    for (i, c) in ring.iter().enumerate() {
        let source = &source_faces[2 + i];
        let u = c.axis().domain();
        let make_arcs = |outer| {
            arcs(
                [
                    circular_edge(outer, false, i),
                    axial_edge(outer, i + 1),
                    circular_edge(outer, true, i),
                    axial_edge(outer, i),
                ],
                [
                    vertex(outer, false, i),
                    vertex(outer, false, i + 1),
                    vertex(outer, true, i + 1),
                    vertex(outer, true, i),
                ],
            )
        };
        faces.push(NativeSewFace {
            id: 3 + i as u64,
            region: source.region.clone(),
            reversed: !source.reversed,
            arcs: make_arcs(false),
        });
        let mut p = vec![];
        for (k, &radius) in rr.iter().enumerate() {
            for j in 0..3 {
                let xy = point(center, radius, 2 * i + j)?;
                p.push([xy[0], xy[1], if k == 0 { z0 } else { z1 }]);
            }
        }
        let sf = Surface::new(
            c.axis().clone(),
            axis(1, 0., l)?,
            p,
            [c.weights(), c.weights()].concat(),
        )?;
        faces.push(NativeSewFace {
            id: 7 + i as u64,
            region: rectangle(sf, u, [0., l])?,
            reversed: source.reversed,
            arcs: make_arcs(true),
        });
    }
    let shell = sew_closed_native_circular_annulus_shell(&faces, s.position_tolerance_mm)?;
    if shell.faces().len() != 10
        || shell.edges().len() != 24
        || shell.vertex_count() != 16
        || shell.euler_characteristic() != 0
        || shell.genus() != 1
    {
        return Err(InexactArithmetic);
    }
    let maxspan = ring
        .iter()
        .map(|c| {
            let [a, b] = c.axis().domain();
            Positive::difference(b, a).hi
        })
        .fold(0., f64::max);
    let jac = Positive::exact(r).div_exact(maxspan).div_exact(2.).lo;
    if jac <= 0. || !jac.is_finite() {
        return Err(InexactArithmetic);
    }
    let a = Positive::exact(d[0]);
    let b = Positive::exact(d[1]);
    let pi = Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    };
    let vol = pi.mul(Positive::exact(l)).mul(
        Positive::exact(r)
            .mul(a.add(b))
            .add(a.mul(a).add(a.mul(b)).add(b.mul(b)).div_exact(3.)),
    );
    if vol.lo <= 0. || !vol.hi.is_finite() {
        return Err(InexactArithmetic);
    }
    let mut result = NativeVariableThicknessLayer {
        original: original.clone(),
        shell,
        original_inner_face_ids: [3, 4, 5, 6],
        new_outer_face_ids: [7, 8, 9, 10],
        min_thickness_mm: d[0].min(d[1]),
        max_thickness_mm: d[0].max(d[1]),
        whole_side_jacobian_lower_mm2_per_native_uv: jac,
        independent_original_stations: 0,
        max_true_signed_normal_gap_mm: 0.,
        max_thickness_gap_mm: 0.,
        max_paired_lift_bound_mm: 0.,
        volume_bounds_mm3: [vol.lo, vol.hi],
    };
    for (i, c) in ring.iter().enumerate() {
        let [lo, hi] = c.axis().domain();
        let src = source_faces[2 + i].region.surface();
        let dst = result.shell.faces()[6 + i].region.surface();
        for j in 0..=16 {
            let u = if j == 16 {
                hi
            } else if j == 0 {
                lo
            } else {
                lo + (hi - lo) * (j as f64 - 0.217) / 16.
            };
            for k in 0..=12 {
                let t = if k == 12 {
                    1.
                } else if k == 0 {
                    0.
                } else {
                    (k as f64 - 0.319) / 12.
                };
                let v = l * t;
                let p = src.jet_ordered(u, v, 1)?;
                let q = dst.jet_ordered(u, v, 1)?;
                let n = cross(p[1][0], p[0][1]);
                let len = norm(n);
                if len <= 0. {
                    return Err(InexactArithmetic);
                }
                let n = n.map(|x| x / len);
                let d = d[0] + (d[1] - d[0]) * t;
                let expected: Point = std::array::from_fn(|i| p[0][0][i] + d * n[i]);
                let gap = distance(expected, q[0][0]);
                let thickness = (distance(p[0][0], q[0][0]) - d).abs();
                gate(
                    "actual_original_normal_displacement",
                    gap,
                    s.position_tolerance_mm,
                )?;
                gate(
                    "actual_material_thickness",
                    thickness,
                    s.position_tolerance_mm,
                )?;
                if norm(cross(q[1][0], q[0][1])) < jac || len < jac {
                    return Err(InexactArithmetic);
                }
                result.independent_original_stations += 1;
                result.max_true_signed_normal_gap_mm =
                    result.max_true_signed_normal_gap_mm.max(gap);
                result.max_thickness_gap_mm = result.max_thickness_gap_mm.max(thickness);
            }
        }
    }
    for e in result.shell.edges() {
        result.max_paired_lift_bound_mm = result
            .max_paired_lift_bound_mm
            .max(e.evidence.lift_gap_bound_mm);
    }
    Ok(result)
}
