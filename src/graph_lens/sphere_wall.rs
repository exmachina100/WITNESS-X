//! Certified concentric normal layer of the original regular spherical
//! octants. Two separate material-boundary shells form a closed cavity.
use super::{
    build_native_regular_sphere,
    slab_partial::{exact_add, exact_mul, exact_sub},
    EmbeddedNativeSphere, NativeSphereError, Positive,
};
use crate::{
    cross, distance, norm,
    sewing::{sew_closed_native_trim_shell, NativeSewError, NativeTrimShell},
    Error, Point,
};

#[derive(Clone, Debug, PartialEq)]
pub enum SphereWallError {
    InvalidInput,
    SourceMismatch,
    Collapse,
    InexactArithmetic,
    Source(NativeSphereError),
    Sewing(NativeSewError),
    Geometry(Error),
    Residual,
}
impl From<NativeSphereError> for SphereWallError {
    fn from(e: NativeSphereError) -> Self {
        Self::Source(e)
    }
}
impl From<NativeSewError> for SphereWallError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl From<Error> for SphereWallError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
type R<T> = Result<T, SphereWallError>;
#[derive(Clone, Debug, PartialEq)]
pub struct NativeSphereWall {
    original: EmbeddedNativeSphere,
    outer: EmbeddedNativeSphere,
    inner_material: NativeTrimShell,
    pub inner_radius_mm: f64,
    pub outer_radius_mm: f64,
    pub signed_normal_distances_mm: [f64; 2],
    pub stations: usize,
    pub max_true_normal_gap_mm: f64,
    pub max_thickness_gap_mm: f64,
    pub max_material_normal_angle_deg: f64,
    volume_bounds_mm3: [f64; 2],
    area_bounds_mm2: [f64; 2],
}
impl NativeSphereWall {
    pub fn original(&self) -> &EmbeddedNativeSphere {
        &self.original
    }
    pub fn outer_material_shell(&self) -> &NativeTrimShell {
        self.outer.shell()
    }
    pub fn inner_material_shell(&self) -> &NativeTrimShell {
        &self.inner_material
    }
    pub fn boundary_component_count(&self) -> usize {
        2
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume_bounds_mm3
    }
    pub fn area_bounds_mm2(&self) -> [f64; 2] {
        self.area_bounds_mm2
    }
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(SphereWallError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(SphereWallError::InexactArithmetic)
}
fn unit(a: Point) -> R<Point> {
    let l = norm(a);
    if !l.is_finite() || l <= 0. {
        return Err(SphereWallError::Residual);
    }
    Ok(a.map(|x| x / l))
}
fn oriented_unit(j: crate::Jet, reversed: bool) -> R<Point> {
    let n = cross(j[1][0], j[0][1]);
    unit(if reversed { n.map(|x| -x) } else { n })
}
fn angle(a: Point, b: Point) -> f64 {
    norm(cross(a, b))
        .atan2(a.into_iter().zip(b).map(|(x, y)| x * y).sum::<f64>())
        .to_degrees()
}
fn verify_homothety(original: &EmbeddedNativeSphere, candidate: &EmbeddedNativeSphere) -> R<()> {
    use SphereWallError::*;
    let a = original.spec;
    let b = candidate.spec;
    if a.center_mm != b.center_mm
        || a.axes != b.axes
        || original.octant_face_signs != candidate.octant_face_signs
        || original.pole_vertex_ids != candidate.pole_vertex_ids
    {
        return Err(SourceMismatch);
    }
    for (f, g) in original
        .shell()
        .faces()
        .iter()
        .zip(candidate.shell().faces())
    {
        let x = f.region.surface();
        let y = g.region.surface();
        if f.id != g.id
            || f.arcs != g.arcs
            || f.reversed != g.reversed
            || f.region.loops() != g.region.loops()
            || x.axes() != y.axes()
            || x.weights() != y.weights()
        {
            return Err(SourceMismatch);
        }
        for (p, q) in x.poles().iter().zip(y.poles()) {
            for k in 0..3 {
                // Cross-multiply exact local coefficient homothety; avoid an
                // approximate division by original radius.
                let lhs = mul(a.radius_mm, sub(q[k], a.center_mm[k])?)?;
                let rhs = mul(b.radius_mm, sub(p[k], a.center_mm[k])?)?;
                if lhs != rhs {
                    return Err(SourceMismatch);
                }
            }
        }
    }
    Ok(())
}
/// Both stored radii are exact sums of the verified original radius and
/// requested signed normal distances. Positive strict radius ordering proves
/// global radial nesting (including actual source poles). The material region
/// is the annulus in radius, bounded by two independently sewn regular
/// spherical octant shells; no nonexistent single connected boundary.
pub fn thicken_native_sphere_normal(
    original: &EmbeddedNativeSphere,
    offsets: [f64; 2],
) -> R<NativeSphereWall> {
    use SphereWallError::*;
    let s = original.spec;
    let [a, b] = offsets;
    if !a.is_finite() || !b.is_finite() || a >= b {
        return Err(InvalidInput);
    }
    if build_native_regular_sphere(s)? != *original {
        return Err(SourceMismatch);
    }
    let ri = exact_add(s.radius_mm, a).ok_or(InexactArithmetic)?;
    let ro = exact_add(s.radius_mm, b).ok_or(InexactArithmetic)?;
    let thickness = sub(ro, ri)?;
    if ri <= 8. * s.position_tolerance_mm || thickness <= 8. * s.position_tolerance_mm {
        return Err(Collapse);
    }
    let build = |r| {
        if r == s.radius_mm {
            Ok(original.clone())
        } else {
            build_native_regular_sphere(super::NativeSphereSpec { radius_mm: r, ..s })
        }
    };
    let inner = build(ri)?;
    let outer = build(ro)?;
    verify_homothety(original, &inner)?;
    verify_homothety(original, &outer)?;
    let mut inner_faces = inner.shell().faces().to_vec();
    inner_faces
        .iter_mut()
        .for_each(|f| f.reversed = !f.reversed);
    let inner_material = sew_closed_native_trim_shell(&inner_faces, s.position_tolerance_mm)?;
    if (
        inner_material.faces().len(),
        inner_material.edges().len(),
        inner_material.vertex_count(),
        inner_material.genus(),
    ) != (8, 20, 14, 0)
    {
        return Err(Residual);
    }
    let mut stations = 0;
    let mut max_true_normal_gap_mm = 0.0_f64;
    let mut max_thickness_gap_mm = 0.0_f64;
    let mut max_material_normal_angle_deg = 0.0_f64;
    for ((src, inside), outside) in original
        .shell()
        .faces()
        .iter()
        .zip(inner_material.faces())
        .zip(outer.shell().faces())
    {
        let x = src.region.surface();
        let [u0, u1] = x.axes().0.domain();
        let [v0, v1] = x.axes().1.domain();
        let mut points = Vec::new();
        for j in 0..=16 {
            for k in 0..=16 {
                let u = j as f64 / 16.;
                let v = k as f64 / 16.;
                if u * u + v * v <= 1. {
                    points.push([u0 + (u1 - u0) * u, v0 + (v1 - v0) * v]);
                }
            }
        }
        for arc in &src.region.loops()[0] {
            let [lo, hi] = arc.axis().domain();
            for i in 0..=16 {
                points.push(arc.jet(lo + (hi - lo) * i as f64 / 16.)?[0]);
            }
        }
        for uv in points {
            let sj = x.jet_ordered(uv[0], uv[1], 1)?;
            let outward = oriented_unit(sj, src.reversed)?;
            let ji = inside.region.surface().jet_ordered(uv[0], uv[1], 1)?;
            let jo = outside.region.surface().jet_ordered(uv[0], uv[1], 1)?;
            let ni = oriented_unit(ji, inside.reversed)?;
            let no = oriented_unit(jo, outside.reversed)?;
            for (q, d) in [ji[0][0], jo[0][0]].into_iter().zip(offsets) {
                let expected = std::array::from_fn(|k| sj[0][0][k] + d * outward[k]);
                max_true_normal_gap_mm = max_true_normal_gap_mm.max(distance(q, expected));
            }
            max_thickness_gap_mm =
                max_thickness_gap_mm.max((distance(ji[0][0], jo[0][0]) - thickness).abs());
            max_material_normal_angle_deg = max_material_normal_angle_deg
                .max(angle(ni, outward.map(|x| -x)))
                .max(angle(no, outward));
            stations += 1;
        }
    }
    if max_true_normal_gap_mm > s.position_tolerance_mm
        || max_thickness_gap_mm > s.position_tolerance_mm
        || max_material_normal_angle_deg > s.normal_tolerance_deg
        || stations == 0
    {
        return Err(Residual);
    }
    let pi = Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    };
    let scale = Positive::exact(4.).mul(pi);
    let x = Positive::exact(ri);
    let y = Positive::exact(ro);
    let squares = x.mul(x).add(y.mul(y));
    let volume = scale
        .mul(Positive::exact(thickness))
        .mul(squares.add(x.mul(y)))
        .div_exact(3.);
    let area = scale.mul(squares);
    if volume.lo <= 0. || !volume.hi.is_finite() || area.lo <= 0. || !area.hi.is_finite() {
        return Err(InexactArithmetic);
    }
    Ok(NativeSphereWall {
        original: original.clone(),
        outer,
        inner_material,
        inner_radius_mm: ri,
        outer_radius_mm: ro,
        signed_normal_distances_mm: offsets,
        stations,
        max_true_normal_gap_mm,
        max_thickness_gap_mm,
        max_material_normal_angle_deg,
        volume_bounds_mm3: [volume.lo, volume.hi],
        area_bounds_mm2: [area.lo, area.hi],
    })
}
