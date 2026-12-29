//! Direct closed B-rep circular terminal-rim fillet/chamfer on an
//! actual certified native circular extrusion, original supports retained.
use super::{
    slab_partial::{exact_add, exact_mul, exact_sub},
    EmbeddedNativePlanarExtrusion, NativePlanarExtrusionSpec, Positive,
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
pub enum CircularRimOperation {
    /// True constant-radius rolling-ball round of a cylinder/plane rim.
    ConstantRadiusFillet { radius_mm: f64 },
    /// Noncircular quintic transition matching cylinder and plane G2.
    CurvatureMatchedBlend {
        radial_setback_mm: f64,
        axial_setback_mm: f64,
    },
    /// Actual conical band with independent radial and axial setbacks.
    Chamfer {
        radial_setback_mm: f64,
        axial_setback_mm: f64,
    },
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CircularRimEditSpec {
    pub selected_terminal_rim_edges: [u64; 4],
    pub operation: CircularRimOperation,
    pub position_tolerance_mm: f64,
    pub normal_tolerance_deg: f64,
    pub shape_tolerance_per_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub enum CircularRimEditError {
    InvalidInput,
    IncompatibleSelectedRim,
    UnsupportedCircularSource,
    IncompatibleDimensions {
        radial_setback_mm: f64,
        axial_setback_mm: f64,
        source_radius_mm: f64,
        source_length_mm: f64,
    },
    InexactArithmetic,
    Geometry(Error),
    Sewing(NativeSewError),
    Residual {
        metric: &'static str,
        value: f64,
        target: f64,
    },
}
impl From<Error> for CircularRimEditError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl From<NativeSewError> for CircularRimEditError {
    fn from(e: NativeSewError) -> Self {
        Self::Sewing(e)
    }
}
impl std::fmt::Display for CircularRimEditError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "native circular rim edit: {self:?}")
    }
}
impl std::error::Error for CircularRimEditError {}
type R<T> = Result<T, CircularRimEditError>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CircularRimCertificate {
    pub source_radius_mm: f64,
    pub source_length_mm: f64,
    pub retained_terminal_radius_mm: f64,
    pub retained_cylinder_length_mm: f64,
    pub radial_setback_mm: f64,
    pub axial_setback_mm: f64,
    pub toroidal_rolling_ball: bool,
    pub exact_source_tangency_g1: bool,
    pub exact_source_curvature_g2: bool,
    pub expected_shoulder_normal_angle_deg: f64,
    pub expected_cap_normal_angle_deg: f64,
    pub new_patch_jacobian_lower_mm2_per_native_uv: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CircularRimEvidence {
    pub new_patch_stations: usize,
    pub seam_stations: usize,
    pub edited_rim_seam_stations: usize,
    pub max_new_patch_position_gap_mm: f64,
    pub max_seam_gap_mm: f64,
    pub max_edited_rim_normal_angle_deg: f64,
    pub max_edited_rim_angle_error_deg: f64,
    /// Only measured/required for the smooth toroidal fillet, not chamfer.
    pub max_fillet_shape_jump_error_per_mm: Option<f64>,
    pub max_g2_blend_shape_gap_per_mm: Option<f64>,
    pub max_patch_meridian_normal_angle_deg: f64,
    pub max_patch_meridian_shape_gap_per_mm: f64,
    pub max_paired_lift_bound_mm: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedCircularRimEdit {
    original: EmbeddedNativePlanarExtrusion,
    shell: NativeTrimShell,
    volume: [f64; 2],
    pub operation: CircularRimOperation,
    /// Original face IDs 1–6 retained with exact same native support.
    pub retained_original_faces: [u64; 6],
    pub removed_original_terminal_rim_edges: [u64; 4],
    pub cylinder_shoulder_edges: [u64; 4],
    pub new_terminal_rim_edges: [u64; 4],
    pub new_transition_face_ids: [u64; 4],
    pub certificate: CircularRimCertificate,
    pub evidence: CircularRimEvidence,
}
impl EmbeddedCircularRimEdit {
    pub fn original(&self) -> &EmbeddedNativePlanarExtrusion {
        &self.original
    }
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
}
const CIRCLE: [[f64; 2]; 9] = [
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
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(CircularRimEditError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(CircularRimEditError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(CircularRimEditError::InexactArithmetic)
}
fn axis(d: usize, lo: f64, hi: f64) -> R<Axis> {
    Ok(Axis::new(d, [vec![lo; d + 1], vec![hi; d + 1]].concat())?)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    Ok(UvCurve::new(axis(1, 0., 1.)?, vec![a, b], vec![1.; 2])?)
}
fn rectangle(s: Surface, u: [f64; 2], v: [f64; 2]) -> R<FreeTrimRegion> {
    let p = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let ring = (0..4)
        .map(|i| line(p[i], p[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    Ok(FreeTrimRegion::new(s, ring, vec![])?)
}
fn local_circle(center: [f64; 2], r: f64, i: usize) -> R<[f64; 2]> {
    Ok([
        add(center[0], mul(r, CIRCLE[i][0])?)?,
        add(center[1], mul(r, CIRCLE[i][1])?)?,
    ])
}
fn world(base: &Surface, uv: [f64; 2], z: f64, spec: NativePlanarExtrusionSpec) -> R<Point> {
    let mut p = base.poles()[0];
    let d = [base.axes().0.domain()[0], base.axes().1.domain()[0]];
    for i in 0..2 {
        p[spec.axes[i]] = add(
            p[spec.axes[i]],
            mul(f64::from(spec.uv_signs[i]), sub(uv[i], d[i])?)?,
        )?;
    }
    p[spec.axes[2]] = add(p[spec.axes[2]], mul(spec.signed_distance_mm.signum(), z)?)?;
    Ok(p)
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        return Err(CircularRimEditError::Residual {
            metric,
            value,
            target,
        });
    }
    Ok(())
}
fn verified_circle(original: &EmbeddedNativePlanarExtrusion, center: [f64; 2]) -> R<f64> {
    use CircularRimEditError::*;
    let [ring] = original.source().loops() else {
        return Err(UnsupportedCircularSource);
    };
    if ring.len() != 4
        || original.shell().faces().len() != 6
        || original.shell().edges().len() != 12
        || original.shell().vertex_count() != 8
    {
        return Err(UnsupportedCircularSource);
    }
    let r = sub(ring[0].poles()[0][0], center[0])?;
    if r <= 0. {
        return Err(UnsupportedCircularSource);
    }
    for (i, c) in ring.iter().enumerate() {
        if c.axis().degree() != 2
            || c.poles().len() != 3
            || (c.weights() != [0.5, 0.5, 1.] && c.weights() != [1., 0.5, 0.5])
        {
            return Err(UnsupportedCircularSource);
        }
        for k in 0..3 {
            if c.poles()[k] != local_circle(center, r, 2 * i + k)? {
                return Err(UnsupportedCircularSource);
            }
        }
    }
    Ok(r)
}
fn arc_ids(ids: [u64; 4], vertices: [u64; 4]) -> Vec<NativeSewArc> {
    (0..4)
        .map(|k| NativeSewArc {
            edge_id: ids[k],
            vertices: [vertices[k], vertices[(k + 1) % 4]],
        })
        .collect()
}
fn vtx(level: usize, i: usize) -> u64 {
    if level == 0 {
        1 + (i % 4) as u64
    } else {
        5 + (level * 4 + i % 4) as u64
    }
}
fn bottom_edge(i: usize) -> u64 {
    1 + (i % 4) as u64
}
fn vertical(i: usize) -> u64 {
    9 + (i % 4) as u64
}
fn shoulder(i: usize) -> u64 {
    13 + (i % 4) as u64
}
fn top_edge(i: usize) -> u64 {
    17 + (i % 4) as u64
}
fn transition_vertical(i: usize) -> u64 {
    21 + (i % 4) as u64
}
fn param([lo, hi]: [f64; 2], i: usize, last: usize, shift: f64) -> f64 {
    if i == 0 {
        lo
    } else if i == last {
        hi
    } else {
        lo + (hi - lo) * (i as f64 - shift) / last as f64
    }
}
fn true_volume(r: f64, r2: f64, l: f64, h: f64, op: CircularRimOperation) -> R<[f64; 2]> {
    let pi = Positive {
        lo: std::f64::consts::PI.next_down(),
        hi: std::f64::consts::PI.next_up(),
    };
    let r = Positive::exact(r);
    let r2 = Positive::exact(r2);
    let lower = r.mul(r).mul(Positive::exact(sub(l, h)?));
    let band = match op {
        CircularRimOperation::ConstantRadiusFillet { radius_mm } => {
            let f = Positive::exact(radius_mm);
            let f2 = f.mul(f);
            r2.mul(r2)
                .mul(f)
                .add(r2.mul(pi).mul(f2).div_exact(2.))
                .add(f2.mul(f).mul(Positive::exact(2.)).div_exact(3.))
        }
        CircularRimOperation::CurvatureMatchedBlend {
            radial_setback_mm, ..
        } => {
            // Exact integration: radius=r2+a*A(t), normalized axial derivative B(t).
            // Integral B=1, integral A*B=323/336, integral A²*B=16771/18018.
            // All terms positive; outward arithmetic preserves the analytic enclosure.
            let a = Positive::exact(radial_setback_mm);
            r2.mul(r2)
                .add(r2.mul(a).mul(Positive::exact(646.)).div_exact(336.))
                .add(a.mul(a).mul(Positive::exact(16771.)).div_exact(18018.))
                .mul(Positive::exact(h))
        }
        CircularRimOperation::Chamfer { .. } => r
            .mul(r)
            .add(r.mul(r2))
            .add(r2.mul(r2))
            .mul(Positive::exact(h))
            .div_exact(3.),
    };
    let v = pi.mul(lower.add(band));
    if !v.hi.is_finite() || v.lo <= 0. {
        return Err(CircularRimEditError::InexactArithmetic);
    }
    Ok([v.lo, v.hi])
}
/// Direct top-rim edit of actual circular G20 extrusion. Original lower
/// cap unchanged, original terminal cap and four cylindrical supports
/// retained behind new exact native trims. Original selected rim removed,
/// replaced by stable shoulder/terminal rim and four analytic transition
/// patches. Exact quarter torus is genuine rolling-ball fillet at right
/// circular cylinder/plane pair (G1, nonzero normal curvature jump 1/r).
/// Chamfer is independent exact conical ruled band with explicit two
/// setbacks and intentional sharp G0 seams, not a fillet proxy. New
/// envelope is embedded decreasing positive-radius disk stack over the
/// original physical axial interval. Exact analytic volume enclosure,
/// stable native closed 10F/20E/12V genus0 sewing. Full circular rim only;
/// no arbitrary partial edge network or oblique/noncircular source claim.
pub fn edit_native_circular_terminal_rim(
    original: &EmbeddedNativePlanarExtrusion,
    spec: CircularRimEditSpec,
) -> R<EmbeddedCircularRimEdit> {
    use CircularRimEditError::*;
    if [
        spec.position_tolerance_mm,
        spec.normal_tolerance_deg,
        spec.shape_tolerance_per_mm,
    ]
    .iter()
    .any(|&v| !v.is_finite() || v <= 0. || v > 0.01)
    {
        return Err(InvalidInput);
    }
    let extrusion = original.spec();
    let center = extrusion.interior_witness_uv;
    let r = verified_circle(original, center)?;
    let l = extrusion.signed_distance_mm.abs();
    let orig_faces = original.shell().faces();
    let selected: [u64; 4] = std::array::from_fn(|i| orig_faces[1].arcs[i].edge_id);
    let mut requested = spec.selected_terminal_rim_edges;
    requested.sort_unstable();
    let mut expected = selected;
    expected.sort_unstable();
    if requested != expected {
        return Err(IncompatibleSelectedRim);
    }
    let (radial, axial, fillet, g2) = match spec.operation {
        CircularRimOperation::ConstantRadiusFillet { radius_mm } => {
            (radius_mm, radius_mm, true, false)
        }
        CircularRimOperation::Chamfer {
            radial_setback_mm,
            axial_setback_mm,
        } => (radial_setback_mm, axial_setback_mm, false, false),
        CircularRimOperation::CurvatureMatchedBlend {
            radial_setback_mm,
            axial_setback_mm,
        } => (radial_setback_mm, axial_setback_mm, false, true),
    };
    if !radial.is_finite()
        || !axial.is_finite()
        || radial <= 0.
        || axial <= 0.
        || radial >= r
        || axial >= l
    {
        return Err(IncompatibleDimensions {
            radial_setback_mm: radial,
            axial_setback_mm: axial,
            source_radius_mm: r,
            source_length_mm: l,
        });
    }
    let r2 = sub(r, radial)?;
    let h = sub(l, axial)?;
    let ring = &original.source().loops()[0];
    let base = original.source().surface();
    let max_span = ring
        .iter()
        .map(|c| {
            let [a, b] = c.axis().domain();
            sub(b, a)
        })
        .collect::<R<Vec<_>>>()?
        .into_iter()
        .fold(0., f64::max);
    let area_bound = Positive::exact(r2)
        .mul(Positive::exact(if g2 { axial.min(radial) } else { axial }))
        .div_exact(max_span)
        .div_exact(2.)
        .lo;
    if !area_bound.is_finite() || area_bound <= 0. {
        return Err(InexactArithmetic);
    }
    let new_ring = (0..4)
        .map(|i| {
            let src = &ring[i];
            let p = (0..3)
                .map(|k| local_circle(center, r2, 2 * i + k))
                .collect::<R<Vec<_>>>()?;
            Ok(UvCurve::new(src.axis().clone(), p, src.weights().to_vec())?)
        })
        .collect::<R<Vec<_>>>()?;
    let top = FreeTrimRegion::new(orig_faces[1].region.surface().clone(), new_ring, vec![])?;
    let mut faces = vec![
        orig_faces[0].clone(),
        NativeSewFace {
            id: 2,
            region: top,
            reversed: orig_faces[1].reversed,
            arcs: arc_ids(
                std::array::from_fn(top_edge),
                std::array::from_fn(|i| vtx(2, i)),
            ),
        },
    ];
    for (i, orig) in orig_faces[2..6].iter().enumerate() {
        let u = ring[i].axis().domain();
        let region = rectangle(orig.region.surface().clone(), u, [0., h])?;
        faces.push(NativeSewFace {
            id: orig.id,
            reversed: orig.reversed,
            region,
            arcs: arc_ids(
                [bottom_edge(i), vertical(i + 1), shoulder(i), vertical(i)],
                [vtx(0, i), vtx(0, i + 1), vtx(1, i + 1), vtx(1, i)],
            ),
        });
    }
    for (i, c) in ring.iter().enumerate() {
        let mut poles = vec![];
        let mut weights = vec![];
        let meridian = if fillet {
            vec![(r, h, 0.5), (r, l, 0.5), (r2, l, 1.)]
        } else if g2 {
            // First three radial controls equal, last three axial controls equal:
            // true endpoint meridian curvature zero, nonzero tangent at both.
            vec![
                (r, h, 1.),
                (r, add(h, mul(axial, 0.5)?)?, 1.),
                (r, l, 1.),
                (r, l, 1.),
                (sub(r, mul(radial, 0.5)?)?, l, 1.),
                (r2, l, 1.),
            ]
        } else {
            vec![(r, h, 1.), (r2, l, 1.)]
        };
        for (rho, z, w) in meridian {
            for (k, &cw) in c.weights().iter().enumerate() {
                poles.push(world(
                    base,
                    local_circle(center, rho, 2 * i + k)?,
                    z,
                    extrusion,
                )?);
                weights.push(mul(w, cw)?);
            }
        }
        let surface = Surface::new(
            c.axis().clone(),
            axis(
                if fillet {
                    2
                } else if g2 {
                    5
                } else {
                    1
                },
                0.,
                1.,
            )?,
            poles,
            weights.clone(),
        )?;
        if surface.weights() != weights {
            return Err(InexactArithmetic);
        }
        faces.push(NativeSewFace {
            id: 7 + i as u64,
            region: rectangle(surface, c.axis().domain(), [0., 1.])?,
            reversed: orig_faces[2 + i].reversed,
            arcs: arc_ids(
                [
                    shoulder(i),
                    transition_vertical(i + 1),
                    top_edge(i),
                    transition_vertical(i),
                ],
                [vtx(1, i), vtx(1, i + 1), vtx(2, i + 1), vtx(2, i)],
            ),
        });
    }
    let shell = sew_closed_native_trim_shell(&faces, spec.position_tolerance_mm)?;
    if shell.faces().len() != 10
        || shell.edges().len() != 20
        || shell.vertex_count() != 12
        || shell.euler_characteristic() != 2
        || shell.genus() != 0
    {
        return Err(InexactArithmetic);
    }
    let mut e = CircularRimEvidence {
        new_patch_stations: 0,
        seam_stations: 0,
        edited_rim_seam_stations: 0,
        max_new_patch_position_gap_mm: 0.,
        max_seam_gap_mm: 0.,
        max_edited_rim_normal_angle_deg: 0.,
        max_edited_rim_angle_error_deg: 0.,
        max_fillet_shape_jump_error_per_mm: fillet.then_some(0.),
        max_g2_blend_shape_gap_per_mm: g2.then_some(0.),
        max_patch_meridian_normal_angle_deg: 0.,
        max_patch_meridian_shape_gap_per_mm: 0.,
        max_paired_lift_bound_mm: 0.,
    };
    // Independent original actual circular source position and exact
    // analytic meridian evaluated on the new patch native parameters.
    for (i, c) in ring.iter().enumerate() {
        let s = shell.faces()[6 + i].region.surface();
        for j in 0..=12 {
            let u = param(c.axis().domain(), j, 12, 0.313);
            let p = c.jet(u)?[0];
            let direction = [(p[0] - center[0]) / r, (p[1] - center[1]) / r];
            for k in 0..=12 {
                let t = param([0., 1.], k, 12, 0.271);
                let (rho, z) = if fillet {
                    let d = 1. + t * t;
                    (r2 + radial * (1. - t * t) / d, h + axial * 2. * t / d)
                } else if g2 {
                    // Independently evaluate explicit polynomial Bernstein tails.
                    let v = 1. - t;
                    (
                        r - radial * (2.5 * v * t.powi(4) + t.powi(5)),
                        l - axial * (v.powi(5) + 2.5 * t * v.powi(4)),
                    )
                } else {
                    (r - radial * t, h + axial * t)
                };
                let uv = [
                    center[0] + rho * direction[0],
                    center[1] + rho * direction[1],
                ];
                let mut expected = base.poles()[0];
                let lo = [base.axes().0.domain()[0], base.axes().1.domain()[0]];
                for a in 0..2 {
                    expected[extrusion.axes[a]] +=
                        f64::from(extrusion.uv_signs[a]) * (uv[a] - lo[a]);
                }
                expected[extrusion.axes[2]] += extrusion.signed_distance_mm.signum() * z;
                let q = s.jet_ordered(u, t, 1)?;
                let gap = distance(expected, q[0][0]);
                gate("new_patch_position_mm", gap, spec.position_tolerance_mm)?;
                let area = norm(cross(q[1][0], q[0][1]));
                if !area.is_finite() || area < area_bound {
                    return Err(InexactArithmetic);
                }
                e.new_patch_stations += 1;
                e.max_new_patch_position_gap_mm = e.max_new_patch_position_gap_mm.max(gap);
            }
        }
    }
    let shoulder_angle = if fillet || g2 {
        0.
    } else {
        radial.atan2(axial).to_degrees()
    };
    let cap_angle = if fillet || g2 {
        0.
    } else {
        axial.atan2(radial).to_degrees()
    };
    for edge in shell.edges() {
        let [a, b] = edge.uses;
        let fa = &shell.faces()[(a.face_id - 1) as usize];
        let fb = &shell.faces()[(b.face_id - 1) as usize];
        let ca = &fa.region.loops()[0][a.arc_index];
        let cb = &fb.region.loops()[0][b.arc_index];
        let same = fa.arcs[a.arc_index].vertices == fb.arcs[b.arc_index].vertices;
        for j in 0..=16 {
            let f = param([0., 1.], j, 16, 0.419);
            let [lo, hi] = ca.axis().domain();
            let ax = ca.jet(if f == 0. {
                lo
            } else if f == 1. {
                hi
            } else {
                lo + (hi - lo) * f
            })?[0];
            let [lo, hi] = cb.axis().domain();
            let g = if same { f } else { 1. - f };
            let bx = cb.jet(if g == 0. {
                lo
            } else if g == 1. {
                hi
            } else {
                lo + (hi - lo) * g
            })?[0];
            let x = fa.region.surface().jet_ordered(ax[0], ax[1], 2)?;
            let y = fb.region.surface().jet_ordered(bx[0], bx[1], 2)?;
            let gap = distance(x[0][0], y[0][0]);
            gate("seam_position_mm", gap, spec.position_tolerance_mm)?;
            e.seam_stations += 1;
            e.max_seam_gap_mm = e.max_seam_gap_mm.max(gap);
            if (13..=24).contains(&edge.id) {
                let q = compare_ordered(
                    &x,
                    &y,
                    if fa.reversed == fb.reversed {
                        NormalAlignment::Same
                    } else {
                        NormalAlignment::Opposite
                    },
                    2,
                )?;
                let angle = q.normal_angle_deg.ok_or(InexactArithmetic)?;
                let shape = q.shape_operator_gap.ok_or(InexactArithmetic)?;
                if edge.id >= 21 {
                    gate(
                        "patch_meridian_normal_deg",
                        angle,
                        spec.normal_tolerance_deg,
                    )?;
                    gate(
                        "patch_meridian_shape_per_mm",
                        shape,
                        spec.shape_tolerance_per_mm,
                    )?;
                    e.max_patch_meridian_normal_angle_deg =
                        e.max_patch_meridian_normal_angle_deg.max(angle);
                    e.max_patch_meridian_shape_gap_per_mm =
                        e.max_patch_meridian_shape_gap_per_mm.max(shape);
                } else {
                    let target = if edge.id <= 16 {
                        shoulder_angle
                    } else {
                        cap_angle
                    };
                    let error = (angle - target).abs();
                    gate(
                        "rim_normal_angle_error_deg",
                        error,
                        spec.normal_tolerance_deg,
                    )?;
                    e.edited_rim_seam_stations += 1;
                    e.max_edited_rim_normal_angle_deg =
                        e.max_edited_rim_normal_angle_deg.max(angle);
                    e.max_edited_rim_angle_error_deg = e.max_edited_rim_angle_error_deg.max(error);
                    if let Some(old) = e.max_g2_blend_shape_gap_per_mm {
                        gate(
                            "g2_original_shape_per_mm",
                            shape,
                            spec.shape_tolerance_per_mm,
                        )?;
                        e.max_g2_blend_shape_gap_per_mm = Some(old.max(shape));
                    }
                    if let Some(old) = e.max_fillet_shape_jump_error_per_mm {
                        let error = (shape - 1. / radial).abs();
                        gate(
                            "fillet_shape_jump_error_per_mm",
                            error,
                            spec.shape_tolerance_per_mm,
                        )?;
                        e.max_fillet_shape_jump_error_per_mm = Some(old.max(error));
                    }
                }
            }
        }
        e.max_paired_lift_bound_mm = e
            .max_paired_lift_bound_mm
            .max(edge.evidence.lift_gap_bound_mm);
    }
    Ok(EmbeddedCircularRimEdit {
        original: original.clone(),
        shell,
        volume: true_volume(r, r2, l, axial, spec.operation)?,
        operation: spec.operation,
        retained_original_faces: [1, 2, 3, 4, 5, 6],
        removed_original_terminal_rim_edges: selected,
        cylinder_shoulder_edges: std::array::from_fn(shoulder),
        new_terminal_rim_edges: std::array::from_fn(top_edge),
        new_transition_face_ids: [7, 8, 9, 10],
        evidence: e,
        certificate: CircularRimCertificate {
            source_radius_mm: r,
            source_length_mm: l,
            retained_terminal_radius_mm: r2,
            retained_cylinder_length_mm: h,
            radial_setback_mm: radial,
            axial_setback_mm: axial,
            toroidal_rolling_ball: fillet,
            exact_source_tangency_g1: fillet || g2,
            exact_source_curvature_g2: g2,
            expected_shoulder_normal_angle_deg: shoulder_angle,
            expected_cap_normal_angle_deg: cap_angle,
            new_patch_jacobian_lower_mm2_per_native_uv: area_bound,
        },
    })
}
