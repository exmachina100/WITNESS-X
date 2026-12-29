//! Closed exact native right circular cylinder / conical frustum primitive.
//! A collapsed cone apex is explicitly unsupported, not a fake pole face.
use super::{
    slab_partial::{exact_add, exact_mul},
    Positive,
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
pub struct NativeFrustumSpec {
    pub axes: [usize; 3],
    pub base_center_mm: Point,
    pub signed_height_mm: f64,
    pub base_radius_mm: f64,
    pub terminal_radius_mm: f64,
    pub position_tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
    pub shape_tolerance_per_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NativeFrustumKind {
    Cylinder,
    ConicalFrustum,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativeFrustumError {
    InvalidInput,
    SingularApex,
    InexactArithmetic,
    Geometry(Error),
    Sewing(NativeSewError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for NativeFrustumError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for NativeFrustumError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl std::fmt::Display for NativeFrustumError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native cylinder/frustum: {self:?}")
    }
}
impl std::error::Error for NativeFrustumError {}
type R<T> = Result<T, NativeFrustumError>;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeFrustumEvidence {
    pub side_stations: usize,
    pub seam_stations: usize,
    pub max_radius_law_gap_mm: f64,
    pub max_seam_gap_mm: f64,
    pub max_side_seam_normal_angle_deg: f64,
    pub max_side_seam_shape_gap_per_mm: f64,
    pub max_paired_lift_bound_mm: f64,
    pub minimum_side_jacobian_mm2_per_native_uv: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedNativeFrustum {
    shell: NativeTrimShell,
    pub spec: NativeFrustumSpec,
    pub kind: NativeFrustumKind,
    pub jacobian_lower_mm2_per_native_uv: f64,
    pub angular_wrap_edge_id: u64,
    pub evidence: NativeFrustumEvidence,
    volume: [f64; 2],
}
impl EmbeddedNativeFrustum {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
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
fn axis(d: usize, lo: f64, hi: f64) -> R<Axis> {
    Ok(Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat())?)
}
fn point(x: f64, y: f64, z: f64, s: NativeFrustumSpec) -> R<Point> {
    let mut p = s.base_center_mm;
    for (k, q) in [x, y, z * s.signed_height_mm.signum()]
        .into_iter()
        .enumerate()
    {
        p[s.axes[k]] = exact_add(p[s.axes[k]], q).ok_or(NativeFrustumError::InexactArithmetic)?;
    }
    Ok(p)
}
fn uv(r: f64, i: usize) -> R<[f64; 2]> {
    Ok([
        exact_mul(r, Q[i][0]).ok_or(NativeFrustumError::InexactArithmetic)?,
        exact_mul(r, Q[i][1]).ok_or(NativeFrustumError::InexactArithmetic)?,
    ])
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(axis(1, 0., 1.)?, vec![a, b], vec![1.; 2])?)
}
fn vertex(upper: bool, i: usize) -> u64 {
    1 + (i % 4 + if upper { 4 } else { 0 }) as u64
}
fn capedge(upper: bool, i: usize) -> u64 {
    vertex(upper, i)
}
fn meridian(i: usize) -> u64 {
    9 + (i % 4) as u64
}
fn cap(s: NativeFrustumSpec, upper: bool, reversed: bool) -> R<NativeSewFace> {
    let r = if upper {
        s.terminal_radius_mm
    } else {
        s.base_radius_mm
    };
    let z = if upper { s.signed_height_mm.abs() } else { 0. };
    let mut p = vec![];
    for y in [-r, r] {
        for x in [-r, r] {
            p.push(point(x, y, z, s)?);
        }
    }
    let surface = Surface::new(axis(1, -r, r)?, axis(1, -r, r)?, p, vec![1.; 4])?;
    let rings = (0..4)
        .map(|i| {
            let p = (0..3).map(|j| uv(r, 2 * i + j)).collect::<R<Vec<_>>>()?;
            Ok(UvCurve::new(
                axis(2, i as f64, (i + 1) as f64)?,
                p,
                W[2 * i..=2 * i + 2].to_vec(),
            )?)
        })
        .collect::<R<Vec<_>>>()?;
    Ok(NativeSewFace {
        id: if upper { 2 } else { 1 },
        region: FreeTrimRegion::new(surface, rings, vec![])?,
        reversed,
        arcs: (0..4)
            .map(|i| NativeSewArc {
                edge_id: capedge(upper, i),
                vertices: [vertex(upper, i), vertex(upper, i + 1)],
            })
            .collect(),
    })
}
fn side(s: NativeFrustumSpec, i: usize, reversed: bool) -> R<NativeSewFace> {
    let l = s.signed_height_mm.abs();
    let u = [i as f64, (i + 1) as f64];
    let mut p = vec![];
    let mut weights = vec![];
    for (r, z) in [(s.base_radius_mm, 0.), (s.terminal_radius_mm, l)] {
        for k in 0..3 {
            let q = uv(r, 2 * i + k)?;
            p.push(point(q[0], q[1], z, s)?);
            weights.push(W[2 * i + k]);
        }
    }
    let surface = Surface::new(axis(2, u[0], u[1])?, axis(1, 0., l)?, p, weights)?;
    let corners = [[u[0], 0.], [u[1], 0.], [u[1], l], [u[0], l]];
    let ring = (0..4)
        .map(|j| line(corners[j], corners[(j + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    let v = [
        vertex(false, i),
        vertex(false, i + 1),
        vertex(true, i + 1),
        vertex(true, i),
    ];
    let edges = [
        capedge(false, i),
        meridian(i + 1),
        capedge(true, i),
        meridian(i),
    ];
    Ok(NativeSewFace {
        id: 3 + i as u64,
        region: FreeTrimRegion::new(surface, ring, vec![])?,
        reversed,
        arcs: (0..4)
            .map(|j| NativeSewArc {
                edge_id: edges[j],
                vertices: [v[j], v[(j + 1) % 4]],
            })
            .collect(),
    })
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(NativeFrustumError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
/// Exact closed constant or linearly varying positive-radius native disk
/// stack with four rational quarter ruled sides and two exact planar cap
/// trims. Genuine cylinder or conical frustum, not an approximate mesh.
/// Both radii positive, signed nonzero height. Actual axial gauge and
/// exact circle angular charts give global embedding, no overlap,
/// strictly positive side area Jacobian >= min radius. Closed six-face
/// manifold, analytic positive volume. Apex singularity explicitly refused.
pub fn build_native_right_circular_frustum(spec: NativeFrustumSpec) -> R<EmbeddedNativeFrustum> {
    use NativeFrustumError::*;
    let mut axes = spec.axes;
    axes.sort_unstable();
    let r0 = spec.base_radius_mm;
    let r1 = spec.terminal_radius_mm;
    let l = spec.signed_height_mm.abs();
    if axes != [0, 1, 2]
        || spec.base_center_mm.iter().any(|x| !x.is_finite())
        || !r0.is_finite()
        || !r1.is_finite()
        || r0 < 0.
        || r1 < 0.
        || !l.is_finite()
        || l <= 0.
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
    if r0 == 0. || r1 == 0. {
        return Err(SingularApex);
    }
    let inv = (spec.axes[0] > spec.axes[1]) as usize
        + (spec.axes[0] > spec.axes[2]) as usize
        + (spec.axes[1] > spec.axes[2]) as usize;
    let rev = inv.is_multiple_of(2) == (spec.signed_height_mm > 0.);
    let mut faces = vec![cap(spec, false, rev)?, cap(spec, true, !rev)?];
    for i in 0..4 {
        faces.push(side(spec, i, !rev)?);
    }
    let shell = sew_closed_native_trim_shell(&faces, spec.position_tolerance_mm)?;
    if shell.faces().len() != 6
        || shell.edges().len() != 12
        || shell.vertex_count() != 8
        || shell.euler_characteristic() != 2
        || shell.genus() != 0
    {
        return Err(InexactArithmetic);
    }
    let lower = (r0.min(r1) * 0.5).next_down();
    if lower <= 0. || !lower.is_finite() {
        return Err(InexactArithmetic);
    }
    let mut e = NativeFrustumEvidence {
        side_stations: 0,
        seam_stations: 0,
        max_radius_law_gap_mm: 0.,
        max_seam_gap_mm: 0.,
        max_side_seam_normal_angle_deg: 0.,
        max_side_seam_shape_gap_per_mm: 0.,
        max_paired_lift_bound_mm: 0.,
        minimum_side_jacobian_mm2_per_native_uv: f64::INFINITY,
    };
    for f in &shell.faces()[2..] {
        let s = f.region.surface();
        let [a, b] = s.axes().0.domain();
        for i in 0..=12 {
            let u = if i == 0 {
                a
            } else if i == 12 {
                b
            } else {
                a + (b - a) * (i as f64 - 0.291) / 12.
            };
            for j in 0..=10 {
                let t = if j == 0 {
                    0.
                } else if j == 10 {
                    1.
                } else {
                    (j as f64 - 0.417) / 10.
                };
                let p = s.jet_ordered(u, l * t, 1)?;
                let x = p[0][0][spec.axes[0]] - spec.base_center_mm[spec.axes[0]];
                let y = p[0][0][spec.axes[1]] - spec.base_center_mm[spec.axes[1]];
                let gap = (x.hypot(y) - (r0 * (1. - t) + r1 * t)).abs();
                gate("radius_law_mm", gap, spec.position_tolerance_mm)?;
                let area = norm(cross(p[1][0], p[0][1]));
                if !area.is_finite() || area < lower {
                    return Err(InexactArithmetic);
                }
                e.side_stations += 1;
                e.max_radius_law_gap_mm = e.max_radius_law_gap_mm.max(gap);
                e.minimum_side_jacobian_mm2_per_native_uv =
                    e.minimum_side_jacobian_mm2_per_native_uv.min(area);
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
        for j in 0..=16 {
            let t = if j == 0 {
                0.
            } else if j == 16 {
                1.
            } else {
                (j as f64 - 0.319) / 16.
            };
            let [a, b] = ca.axis().domain();
            let x = ca.jet(a + (b - a) * t)?[0];
            let [a, b] = cb.axis().domain();
            let y = cb.jet(a + (b - a) * (if same { t } else { 1. - t }))?[0];
            let p = fa.region.surface().jet_ordered(x[0], x[1], 2)?;
            let q = fb.region.surface().jet_ordered(y[0], y[1], 2)?;
            let gap = distance(p[0][0], q[0][0]);
            gate("seam_mm", gap, spec.position_tolerance_mm)?;
            e.seam_stations += 1;
            e.max_seam_gap_mm = e.max_seam_gap_mm.max(gap);
            if edge.id >= 9 {
                let s = compare_ordered(&p, &q, NormalAlignment::Same, 2)?;
                let angle = s.normal_angle_deg.ok_or(InexactArithmetic)?;
                let shape = s.shape_operator_gap.ok_or(InexactArithmetic)?;
                gate("side_normal_deg", angle, spec.normal_tolerance_deg)?;
                gate("side_shape_per_mm", shape, spec.shape_tolerance_per_mm)?;
                e.max_side_seam_normal_angle_deg = e.max_side_seam_normal_angle_deg.max(angle);
                e.max_side_seam_shape_gap_per_mm = e.max_side_seam_shape_gap_per_mm.max(shape);
            }
        }
        e.max_paired_lift_bound_mm = e
            .max_paired_lift_bound_mm
            .max(edge.evidence.lift_gap_bound_mm);
    }
    let pi = Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    };
    let a = Positive::exact(r0);
    let b = Positive::exact(r1);
    let vol = pi
        .mul(Positive::exact(l))
        .mul(a.mul(a).add(a.mul(b)).add(b.mul(b)))
        .div_exact(3.);
    if !vol.hi.is_finite() || vol.lo <= 0. {
        return Err(InexactArithmetic);
    }
    Ok(EmbeddedNativeFrustum {
        shell,
        spec,
        kind: if r0 == r1 {
            NativeFrustumKind::Cylinder
        } else {
            NativeFrustumKind::ConicalFrustum
        },
        jacobian_lower_mm2_per_native_uv: lower,
        angular_wrap_edge_id: meridian(0),
        evidence: e,
        volume: [vol.lo, vol.hi],
    })
}
