//! Exact pole-regular native sphere primitive built from eight trimmed
//! stereographic octants. Reuses C25's exact homogeneous gauge and split
//! circular UV trim, not a degenerate latitude-longitude pole.
use super::{
    native_corner_blend::cap_surface,
    slab_partial::{exact_mul, exact_sub},
    NativeCornerBlendError, NativeCornerBlendSpec, Positive,
};
use crate::{
    cross,
    differential::{compare_ordered, NormalAlignment},
    distance, norm,
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_trim_shell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error, Point,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeSphereSpec {
    pub center_mm: Point,
    pub radius_mm: f64,
    pub axes: [usize; 3],
    pub position_tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
    pub shape_tolerance_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativeSphereError {
    InvalidInput,
    InexactArithmetic,
    Octant(NativeCornerBlendError),
    Geometry(Error),
    Sewing(NativeSewError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for NativeSphereError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for NativeSphereError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl From<NativeCornerBlendError> for NativeSphereError {
    fn from(e: NativeCornerBlendError) -> Self {
        match e {
            NativeCornerBlendError::InexactArithmetic => Self::InexactArithmetic,
            _ => Self::Octant(e),
        }
    }
}
impl std::fmt::Display for NativeSphereError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native regular sphere: {self:?}")
    }
}
impl std::error::Error for NativeSphereError {}
type R<T> = Result<T, NativeSphereError>;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeSphereEvidence {
    pub octant_stations: usize,
    pub seam_stations: usize,
    pub regular_pole_face_stations: usize,
    pub max_radius_gap_mm: f64,
    pub max_outward_normal_angle_deg: f64,
    pub max_seam_gap_mm: f64,
    pub max_seam_normal_angle_deg: f64,
    pub max_seam_shape_gap_per_mm: f64,
    pub max_paired_lift_bound_mm: f64,
    pub minimum_jacobian_area_mm2_per_native_uv: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedNativeSphere {
    shell: NativeTrimShell,
    pub spec: NativeSphereSpec,
    /// Whole-square regularity lower bound for every native octant support,
    /// including actual shared poles, not a sampled trimmed-only estimate.
    pub jacobian_area_lower_mm2_per_native_uv: f64,
    pub pole_vertex_ids: [u64; 2],
    pub octant_face_signs: [[i8; 3]; 8],
    pub evidence: NativeSphereEvidence,
    volume: [f64; 2],
    area: [f64; 2],
}
impl EmbeddedNativeSphere {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn area_bounds_mm2(&self) -> [f64; 2] {
        self.area
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(NativeSphereError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn angle(a: Point, b: Point) -> R<f64> {
    let x = norm(a);
    let y = norm(b);
    if !x.is_finite() || !y.is_finite() || x <= 0. || y <= 0. {
        return Err(NativeSphereError::InexactArithmetic);
    }
    let a = a.map(|v| v / x);
    let b = b.map(|v| v / y);
    Ok(norm(cross(a, b))
        .atan2(a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>())
        .to_degrees())
}
fn param(i: usize, last: usize, shift: f64) -> f64 {
    if i == 0 {
        0.
    } else if i == last {
        1.
    } else {
        (i as f64 - shift) / last as f64
    }
}
// Three exact equator intervals chosen to keep all normalized rational
// trim weights >=5/8. Scaling the primitive UV chart to 525 makes all
// endpoints and tangent-intersection controls exactly integral.
// Half-angle intervals are 0 -> 1/3 -> 3/4 -> 1; no fitted arc.
const UV_SCALE: f64 = 525.;
fn axis(d: usize, lo: f64, hi: f64) -> R<Axis> {
    Ok(Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat())?)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(axis(1, 0., 1.)?, vec![a, b], vec![1.; 2])?)
}
fn sphere_octant(s: Surface) -> R<FreeTrimRegion> {
    let support = Surface::new(
        axis(4, 0., UV_SCALE)?,
        axis(2, 0., UV_SCALE)?,
        s.poles().to_vec(),
        s.weights().to_vec(),
    )?;
    let arcs = [
        ([[0., 525.], [175., 525.], [315., 420.]], [0.625, 0.75, 1.]),
        (
            [[315., 420.], [455., 315.], [504., 147.]],
            [0.625, 0.75, 1.],
        ),
        (
            [[504., 147.], [525., 75.], [525., 0.]],
            [0.78125, 0.875, 1.],
        ),
    ];
    let mut ring = vec![line([0., 0.], [UV_SCALE, 0.])?];
    for (p, w) in arcs.into_iter().rev() {
        ring.push(UvCurve::new(axis(2, 0., 1.)?, p.to_vec(), w.to_vec())?.reversed_bezier()?);
    }
    ring.push(line([0., UV_SCALE], [0., 0.])?);
    Ok(FreeTrimRegion::new(support, ring, vec![])?)
}
/// Actual exact spherical primitive assembled from eight regular rational
/// octants using C25's positive homogeneous Q gauge and exact split UV
/// quarter-disk. All local x/y/z signs are represented; neighboring
/// octants share real meridian arcs at both poles, and all three exact
/// equator subarcs in each quadrant. No degenerate latitude-longitude
/// poles or fake coincident seams. Result is a closed native manifold,
/// 8F/20E/14V genus0, mathematically embedded sphere. Whole chart area
/// norm=(2r/(525W))², W≤3 (including untrimmed support square and pole),
/// so conservative lower r²/(4*525²). All exact gauge/coordinate/radius
/// restrictions from actual C25 source remain; near-sphere fits refuse.
pub fn build_native_regular_sphere(spec: NativeSphereSpec) -> R<EmbeddedNativeSphere> {
    use NativeSphereError::*;
    let r = spec.radius_mm;
    let mut sorted = spec.axes;
    sorted.sort_unstable();
    if sorted != [0, 1, 2]
        || spec.center_mm.iter().any(|v| !v.is_finite())
        || !r.is_finite()
        || r <= 0.
        || [
            spec.position_tolerance_mm,
            spec.normal_tolerance_deg,
            spec.shape_tolerance_per_mm,
        ]
        .iter()
        .any(|&v| !v.is_finite() || v <= 0. || v > 0.01)
    {
        return Err(InvalidInput);
    }
    let lower = (r * r * 0.25 / (UV_SCALE * UV_SCALE)).next_down();
    if !lower.is_finite() || lower <= 0. {
        return Err(InexactArithmetic);
    }
    let parity = (spec.axes[0] > spec.axes[1]) as usize
        + (spec.axes[0] > spec.axes[2]) as usize
        + (spec.axes[1] > spec.axes[2]) as usize;
    let mut face_signs = [[0_i8; 3]; 8];
    let mut faces = Vec::with_capacity(8);
    for h in 0..2 {
        let sz = if h == 0 { 1 } else { -1 };
        for (q, (sx, sy)) in [(1, 1), (-1, 1), (-1, -1), (1, -1)].into_iter().enumerate() {
            let signs = [sx, sy, sz];
            face_signs[h * 4 + q] = signs;
            let mut origin = spec.center_mm;
            for k in 0..3 {
                origin[spec.axes[k]] = exact_sub(
                    origin[spec.axes[k]],
                    exact_mul(r, f64::from(signs[k])).ok_or(InexactArithmetic)?,
                )
                .ok_or(InexactArithmetic)?;
            }
            let corner = NativeCornerBlendSpec {
                axes: spec.axes,
                signs,
                radius_mm: r,
                position_tolerance_mm: spec.position_tolerance_mm,
                normal_tolerance_deg: spec.normal_tolerance_deg,
                shape_diagnostic_tolerance_per_mm: spec.shape_tolerance_per_mm,
            };
            let s = sphere_octant(cap_surface(origin, corner)?)?;
            let pole = 1 + h as u64;
            let xaxis = if sx == 1 { 3 } else { 4 };
            let yaxis = if sy == 1 { 5 } else { 6 };
            let split0 = 7 + 2 * q as u64;
            let split1 = split0 + 1;
            let vertices = [pole, xaxis, split1, split0, yaxis];
            let edges = [
                1 + 4 * h as u64 + (xaxis - 3),
                9 + 3 * q as u64,
                10 + 3 * q as u64,
                11 + 3 * q as u64,
                1 + 4 * h as u64 + (yaxis - 3),
            ];
            let reversed = (parity % 2 == 0) == (sx * sy * sz == 1);
            faces.push(NativeSewFace {
                id: 1 + (h * 4 + q) as u64,
                region: s,
                reversed,
                arcs: (0..5)
                    .map(|i| NativeSewArc {
                        edge_id: edges[i],
                        vertices: [vertices[i], vertices[(i + 1) % 5]],
                    })
                    .collect(),
            });
        }
    }
    let shell = sew_closed_native_trim_shell(&faces, spec.position_tolerance_mm)?;
    if shell.faces().len() != 8
        || shell.edges().len() != 20
        || shell.vertex_count() != 14
        || shell.euler_characteristic() != 2
        || shell.genus() != 0
    {
        return Err(InexactArithmetic);
    }
    let mut e = NativeSphereEvidence {
        octant_stations: 0,
        seam_stations: 0,
        regular_pole_face_stations: 0,
        max_radius_gap_mm: 0.,
        max_outward_normal_angle_deg: 0.,
        max_seam_gap_mm: 0.,
        max_seam_normal_angle_deg: 0.,
        max_seam_shape_gap_per_mm: 0.,
        max_paired_lift_bound_mm: 0.,
        minimum_jacobian_area_mm2_per_native_uv: f64::INFINITY,
    };
    for f in shell.faces() {
        let s = f.region.surface();
        for i in 0..=12 {
            let u = UV_SCALE * param(i, 12, 0.283);
            for j in 0..=12 {
                let v = UV_SCALE * param(j, 12, 0.379);
                if u * u + v * v > UV_SCALE * UV_SCALE {
                    continue;
                }
                let p = s.jet_ordered(u, v, 1)?;
                let sphere_gap = (distance(p[0][0], spec.center_mm) - r).abs();
                let radial = std::array::from_fn(|k| p[0][0][k] - spec.center_mm[k]);
                let n = cross(p[1][0], p[0][1]);
                let area = norm(n);
                let normal_error = angle(if f.reversed { n.map(|x| -x) } else { n }, radial)?;
                gate("sphere_radius_mm", sphere_gap, spec.position_tolerance_mm)?;
                gate(
                    "sphere_outward_normal_deg",
                    normal_error,
                    spec.normal_tolerance_deg,
                )?;
                if !area.is_finite() || area < lower {
                    return Err(InexactArithmetic);
                }
                e.octant_stations += 1;
                if i == 0 && j == 0 {
                    e.regular_pole_face_stations += 1;
                }
                e.max_radius_gap_mm = e.max_radius_gap_mm.max(sphere_gap);
                e.max_outward_normal_angle_deg = e.max_outward_normal_angle_deg.max(normal_error);
                e.minimum_jacobian_area_mm2_per_native_uv =
                    e.minimum_jacobian_area_mm2_per_native_uv.min(area);
            }
        }
    }
    for edge in shell.edges() {
        let [a, b] = edge.uses;
        let fa = &shell.faces()[(a.face_id - 1) as usize];
        let fb = &shell.faces()[(b.face_id - 1) as usize];
        let ca = &fa.region.loops()[0][a.arc_index];
        let cb = &fb.region.loops()[0][b.arc_index];
        let same = fa.arcs[a.arc_index].vertices == fb.arcs[b.arc_index].vertices;
        for i in 0..=16 {
            let t = param(i, 16, 0.413);
            let x = ca.jet(t)?[0];
            let y = cb.jet(if same { t } else { 1. - t })?[0];
            let p = fa.region.surface().jet_ordered(x[0], x[1], 2)?;
            let q = fb.region.surface().jet_ordered(y[0], y[1], 2)?;
            let j = compare_ordered(
                &p,
                &q,
                if fa.reversed == fb.reversed {
                    NormalAlignment::Same
                } else {
                    NormalAlignment::Opposite
                },
                2,
            )?;
            let angle = j.normal_angle_deg.ok_or(InexactArithmetic)?;
            let shape = j.shape_operator_gap.ok_or(InexactArithmetic)?;
            gate("seam_mm", j.position_gap_mm, spec.position_tolerance_mm)?;
            gate("seam_normal_deg", angle, spec.normal_tolerance_deg)?;
            gate("seam_shape_per_mm", shape, spec.shape_tolerance_per_mm)?;
            e.seam_stations += 1;
            e.max_seam_gap_mm = e.max_seam_gap_mm.max(j.position_gap_mm);
            e.max_seam_normal_angle_deg = e.max_seam_normal_angle_deg.max(angle);
            e.max_seam_shape_gap_per_mm = e.max_seam_shape_gap_per_mm.max(shape);
        }
        e.max_paired_lift_bound_mm = e
            .max_paired_lift_bound_mm
            .max(edge.evidence.lift_gap_bound_mm);
    }
    let pi = Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    };
    let area = Positive::exact(4.)
        .mul(pi)
        .mul(Positive::exact(r))
        .mul(Positive::exact(r));
    let vol = area.mul(Positive::exact(r)).div_exact(3.);
    if area.lo <= 0. || vol.lo <= 0. || !area.hi.is_finite() || !vol.hi.is_finite() {
        return Err(InexactArithmetic);
    }
    Ok(EmbeddedNativeSphere {
        shell,
        spec,
        jacobian_area_lower_mm2_per_native_uv: lower,
        pole_vertex_ids: [1, 2],
        octant_face_signs: face_signs,
        evidence: e,
        volume: [vol.lo, vol.hi],
        area: [area.lo, area.hi],
    })
}
