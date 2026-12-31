//! Additive conversion from admitted external CAD analytic B-rep solids to
//! real editable native `NativeHoledTrimShell`s with explicit deterministic
//! source provenance.
//!
//! Supported exact families:
//! - `ExternalAnalyticSolidKind::ConvexPlanar`: 1-to-1 face, edge, and vertex
//!   identity preservation using exact degree-1x1 bilinear planar NURBS supports
//!   and linear UV trim loops.
//! - `ExternalAnalyticSolidKind::Cylinder`: 8 rational NURBS octant
//!   cylinder charts (weight `cos(pi/8)`, no fitting) plus 2 planar
//!   caps trimmed by 8 rational circular UV arcs, with explicit
//!   many-to-one / split provenance from the original periodic STEP face,
//!   closed circle edges, seam edge, and vertices.
//!
//! - `ExternalAnalyticSolidKind::ConeFrustum`: positive-radius rational
//!   ruled octants with the same explicit split provenance. Whole-chart
//!   conical support and ruled Jacobian are independently certified.
//!
//! - Regular ring torus: double-periodic rational 8×8 octants with
//!   complete implicit support and oriented Jacobian certificates.
//!
//! A pointed cone returns a typed refusal
//! (`ExternalEditableBridgeError::UnsupportedSolidKind`). No fitting, no mesh
//! approximation, and no mutation of existing STEP or Boolean behavior.

use super::external_analytic::{ExternalAnalyticSolid, ExternalAnalyticSolidKind, SolidGeometry};
use super::{Placement, StepError, StepFile};
use crate::nurbs::{Axis, Surface};
use crate::sewing::{
    sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace,
};
use crate::shell_boolean::measure_shell;
use crate::trim::{FreeTrimRegion, UvCurve};
use crate::{distance, Error, Point};
use std::collections::BTreeMap;

const SEW_TOL_MM: f64 = 1e-6;
const MASS_REL_TOL: f64 = 1e-6;
const SUPPORT_TOL_MM: f64 = 1e-6;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ExternalEditableBridgeError {
    UnsupportedSolidKind(ExternalAnalyticSolidKind),
    Step(StepError),
    Geometry(Error),
    Sewing(String),
    MassMismatch,
    SupportDeviation,
}

impl From<StepError> for ExternalEditableBridgeError {
    fn from(e: StepError) -> Self {
        Self::Step(e)
    }
}

impl From<Error> for ExternalEditableBridgeError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExternalFaceProvenance {
    Exact(u64),
    ChartSplit {
        source_face_id: u64,
        chart_index: u8,
        chart_count: u8,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExternalEdgeProvenance {
    Exact(u64),
    SplitFromEdge {
        source_edge_id: u64,
        segment_index: u8,
        segment_count: u8,
    },
    ChartSplitOnFace {
        source_face_id: u64,
        seam_index: u8,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExternalVertexProvenance {
    Exact(u64),
    ChartSplitOnEdge {
        source_edge_id: u64,
        split_index: u8,
    },
    ChartSplitOnFace {
        source_face_id: u64,
        split_index: u8,
    },
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExternalEditableProvenance {
    pub source_solid_id: u64,
    pub source_shell_id: u64,
    pub source_kind: ExternalAnalyticSolidKind,
    pub face_sources: BTreeMap<u64, ExternalFaceProvenance>,
    pub edge_sources: BTreeMap<u64, ExternalEdgeProvenance>,
    pub vertex_sources: BTreeMap<u64, ExternalVertexProvenance>,
}

impl ExternalEditableProvenance {
    /// Return all native face IDs originating from `source_face_id`.
    pub fn native_faces_for_source_face(&self, source_face_id: u64) -> Vec<u64> {
        self.face_sources
            .iter()
            .filter_map(|(&native_id, prov)| {
                let matches = match *prov {
                    ExternalFaceProvenance::Exact(id) => id == source_face_id,
                    ExternalFaceProvenance::ChartSplit {
                        source_face_id: sid,
                        ..
                    } => sid == source_face_id,
                };
                matches.then_some(native_id)
            })
            .collect()
    }

    /// Return all native edge IDs originating from `source_edge_id`.
    pub fn native_edges_for_source_edge(&self, source_edge_id: u64) -> Vec<u64> {
        self.edge_sources
            .iter()
            .filter_map(|(&native_id, prov)| {
                let matches = match *prov {
                    ExternalEdgeProvenance::Exact(id) => id == source_edge_id,
                    ExternalEdgeProvenance::SplitFromEdge {
                        source_edge_id: sid,
                        ..
                    } => sid == source_edge_id,
                    ExternalEdgeProvenance::ChartSplitOnFace { .. } => false,
                };
                matches.then_some(native_id)
            })
            .collect()
    }
}

#[derive(Clone, Debug)]
pub struct ExternalEditableSolid {
    pub shell: NativeHoledTrimShell,
    pub provenance: ExternalEditableProvenance,
    pub volume_mm3: f64,
    pub area_mm2: f64,
    pub centroid_mm: Point,
    pub max_support_deviation_mm: f64,
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}

fn to_local(p: &Placement, q: Point) -> Point {
    let d = sub(q, p.origin);
    [dot(d, p.x), dot(d, p.y), dot(d, p.z)]
}

fn uv_line(a: [f64; 2], b: [f64; 2]) -> Result<UvCurve, ExternalEditableBridgeError> {
    let ax = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0])?;
    Ok(UvCurve::new(ax, vec![a, b], vec![1.0, 1.0])?)
}

fn bilinear_plane_surface(
    plane: &Placement,
    u_min: f64,
    u_max: f64,
    v_min: f64,
    v_max: f64,
) -> Result<Surface, ExternalEditableBridgeError> {
    let u_ax = Axis::new(1, vec![u_min, u_min, u_max, u_max])?;
    let v_ax = Axis::new(1, vec![v_min, v_min, v_max, v_max])?;
    let p00 = plane.transform([u_min, v_min, 0.0])?;
    let p10 = plane.transform([u_max, v_min, 0.0])?;
    let p01 = plane.transform([u_min, v_max, 0.0])?;
    let p11 = plane.transform([u_max, v_max, 0.0])?;
    Ok(Surface::new(
        u_ax,
        v_ax,
        vec![p00, p10, p01, p11],
        vec![1.0; 4],
    )?)
}

// Small outward intervals over the *stored* finite binary64 controls. Every
// operation is rounded outward, including coefficient conversion. This lane
// only needs addition/subtraction/multiplication/division by positive bounds.
#[derive(Clone, Copy)]
struct Bounds {
    lo: f64,
    hi: f64,
}
impl Bounds {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn add(self, b: Self) -> Self {
        Self {
            lo: (self.lo + b.lo).next_down(),
            hi: (self.hi + b.hi).next_up(),
        }
    }
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
    fn sub(self, b: Self) -> Self {
        self.add(b.neg())
    }
    fn mul(self, b: Self) -> Self {
        let p = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        Self {
            lo: p.into_iter().fold(f64::INFINITY, f64::min).next_down(),
            hi: p.into_iter().fold(f64::NEG_INFINITY, f64::max).next_up(),
        }
    }
    fn abs_upper(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
    fn finite(self) -> bool {
        self.lo.is_finite() && self.hi.is_finite() && self.lo <= self.hi
    }
}
fn interval_dot(a: [Bounds; 3], b: [Bounds; 3]) -> Bounds {
    (0..3).fold(Bounds::exact(0.), |s, k| s.add(a[k].mul(b[k])))
}
fn interval_cross(a: [Bounds; 3], b: [Bounds; 3]) -> [Bounds; 3] {
    std::array::from_fn(|k| {
        a[(k + 1) % 3]
            .mul(b[(k + 2) % 3])
            .sub(a[(k + 2) % 3].mul(b[(k + 1) % 3]))
    })
}
fn plane_support_bound(
    surface: &Surface,
    plane: &Placement,
) -> Result<f64, ExternalEditableBridgeError> {
    // Positive rational weights: signed distance is inside the control hull.
    let n = plane.z.map(Bounds::exact);
    let n2 = interval_dot(n, n);
    let denom = n2.lo.sqrt().next_down();
    if !n2.finite() || denom <= 0. {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let mut bound = 0.0_f64;
    for p in surface.poles() {
        let offset =
            std::array::from_fn(|k| Bounds::exact(p[k]).sub(Bounds::exact(plane.origin[k])));
        let d = interval_dot(offset, n);
        if !d.finite() {
            return Err(ExternalEditableBridgeError::SupportDeviation);
        }
        bound = bound.max((d.abs_upper() / denom).next_up())
    }
    Ok(bound)
}
fn cylinder_support_bound(
    surface: &Surface,
    placement: &Placement,
    radius: f64,
) -> Result<f64, ExternalEditableBridgeError> {
    // For the constructed single 2×1 rational Bezier chart:
    // X = sum B_i w_i ((P_i-O)×Z), W=sum B_i w_i.
    // radial²-R² = (X·X-R²(Z·Z)W²)/((Z·Z)W²).
    // The numerator is a degree-(4,2) Bernstein polynomial. Convex-hull
    // bound all its coefficients, using exact binomial ratios with outward
    // rounding. Divide by a proved positive denominator and R, since
    // radial+R≥R. This certifies the entire stored chart, not a sample grid.
    if surface.poles().len() != 6
        || surface.weights().len() != 6
        || radius <= 0.
        || !radius.is_finite()
    {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let z = placement.z.map(Bounds::exact);
    let z2 = interval_dot(z, z);
    let wmin = surface
        .weights()
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let denom = z2
        .mul(Bounds::exact(wmin).mul(Bounds::exact(wmin)))
        .mul(Bounds::exact(radius));
    if !denom.finite() || denom.lo <= 0. || wmin <= 0. {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let x: Vec<_> = surface
        .poles()
        .iter()
        .zip(surface.weights())
        .map(|(p, w)| {
            let p = std::array::from_fn(|k| {
                Bounds::exact(p[k]).sub(Bounds::exact(placement.origin[k]))
            });
            interval_cross(p, z).map(|t| t.mul(Bounds::exact(*w)))
        })
        .collect();
    let rr = Bounds::exact(radius).mul(Bounds::exact(radius)).mul(z2);
    let c2 = [1., 2., 1.];
    let c4 = [1., 4., 6., 4., 1.];
    let mut hull = 0.0_f64;
    for (k, &ck) in c4.iter().enumerate() {
        for (l, &cl) in c2.iter().enumerate() {
            let mut c = Bounds::exact(0.);
            for i in 0..=2 {
                for j in 0..=1 {
                    if k < i || k - i > 2 || l < j || l - j > 1 {
                        continue;
                    }
                    let ii = k - i;
                    let jj = l - j;
                    let a = 3 * j + i;
                    let b = 3 * jj + ii;
                    let ratio: f64 = c2[i] * c2[ii] / (ck * cl);
                    let ratio = Bounds {
                        lo: ratio.next_down(),
                        hi: ratio.next_up(),
                    };
                    let ww = Bounds::exact(surface.weights()[a])
                        .mul(Bounds::exact(surface.weights()[b]));
                    c = c.add(interval_dot(x[a], x[b]).sub(rr.mul(ww)).mul(ratio));
                }
            }
            if !c.finite() {
                return Err(ExternalEditableBridgeError::SupportDeviation);
            }
            hull = hull.max(c.abs_upper())
        }
    }
    Ok((hull / denom.lo).next_up())
}

fn verify_and_finish(
    analytic: &ExternalAnalyticSolid,
    sew_faces: &[NativeSewFace],
    provenance: ExternalEditableProvenance,
    max_support_deviation_mm: f64,
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    if !max_support_deviation_mm.is_finite() || max_support_deviation_mm > SUPPORT_TOL_MM {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let shell = sew_closed_native_region_shell(sew_faces, SEW_TOL_MM)
        .map_err(|e| ExternalEditableBridgeError::Sewing(format!("{e:?}")))?;
    let m = measure_shell(&shell)?;
    let r = analytic.report();
    if !m.volume_mm3.is_finite()
        || m.volume_mm3 <= 0.0
        || (m.volume_mm3 - r.volume_mm3).abs() > MASS_REL_TOL * r.volume_mm3.max(1.0)
        || (m.area_mm2 - r.area_mm2).abs() > MASS_REL_TOL * r.area_mm2.max(1.0)
        || distance(m.centroid_mm, r.centroid_mm) > 1e-4
    {
        return Err(ExternalEditableBridgeError::MassMismatch);
    }
    Ok(ExternalEditableSolid {
        shell,
        provenance,
        volume_mm3: m.volume_mm3,
        area_mm2: m.area_mm2,
        centroid_mm: m.centroid_mm,
        max_support_deviation_mm,
    })
}

fn bridge_convex_planar(
    analytic: &ExternalAnalyticSolid,
    vertex_ids: &[u64],
    vertices: &[Point],
    face_ids: &[u64],
    face_edge_ids: &[Vec<u64>],
    face_polygons: &[(Placement, bool, Vec<usize>)],
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();
    let mut sew_faces = Vec::with_capacity(face_polygons.len());
    let mut max_dev = 0.0_f64;

    for &vid in vertex_ids {
        vertex_sources.insert(vid, ExternalVertexProvenance::Exact(vid));
    }

    for ((&fid, e_ids), (plane, same_sense, poly)) in
        face_ids.iter().zip(face_edge_ids).zip(face_polygons)
    {
        let uvs: Vec<[f64; 2]> = poly
            .iter()
            .map(|&vi| {
                let l = to_local(plane, vertices[vi]);
                [l[0], l[1]]
            })
            .collect();
        let mut u_min = f64::INFINITY;
        let mut u_max = f64::NEG_INFINITY;
        let mut v_min = f64::INFINITY;
        let mut v_max = f64::NEG_INFINITY;
        for &[u, v] in &uvs {
            u_min = u_min.min(u);
            u_max = u_max.max(u);
            v_min = v_min.min(v);
            v_max = v_max.max(v);
        }
        let pad_u = 0.01 * (u_max - u_min).max(1.0);
        let pad_v = 0.01 * (v_max - v_min).max(1.0);
        let surface = bilinear_plane_surface(
            plane,
            u_min - pad_u,
            u_max + pad_u,
            v_min - pad_v,
            v_max + pad_v,
        )?;

        max_dev = max_dev.max(plane_support_bound(&surface, plane)?);

        let n = poly.len();
        let mut loop_uv = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n);
        if *same_sense {
            for i in 0..n {
                let j = (i + 1) % n;
                let eid = e_ids[i];
                edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                loop_uv.push(uv_line(uvs[i], uvs[j])?);
                arcs.push(NativeSewArc {
                    edge_id: eid,
                    vertices: [vertex_ids[poly[i]], vertex_ids[poly[j]]],
                });
            }
        } else {
            // FreeTrimRegion requires CCW outer UV loop (positive signed UV area);
            // reversing the loop + setting reversed = true preserves exact outward
            // normal (-plane.z) and outward CCW topological edge traversal.
            for idx in (0..n).rev() {
                let next = (idx + 1) % n;
                let eid = e_ids[idx];
                edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                loop_uv.push(uv_line(uvs[next], uvs[idx])?);
                arcs.push(NativeSewArc {
                    edge_id: eid,
                    vertices: [vertex_ids[poly[next]], vertex_ids[poly[idx]]],
                });
            }
        }

        let region = FreeTrimRegion::new(surface, loop_uv, vec![])?;
        face_sources.insert(fid, ExternalFaceProvenance::Exact(fid));
        sew_faces.push(NativeSewFace {
            id: fid,
            region,
            reversed: !*same_sense,
            arcs,
        });
    }

    let r = analytic.report();
    let provenance = ExternalEditableProvenance {
        source_solid_id: r.solid_id,
        source_shell_id: r.shell_id,
        source_kind: r.kind,
        face_sources,
        edge_sources,
        vertex_sources,
    };
    verify_and_finish(analytic, &sew_faces, provenance, max_dev)
}

#[allow(clippy::too_many_arguments)]
fn bridge_cylinder(
    analytic: &ExternalAnalyticSolid,
    placement: &Placement,
    radius_mm: f64,
    z0_mm: f64,
    z1_mm: f64,
    cyl_face_id: u64,
    bot_face_id: u64,
    top_face_id: u64,
    bot_circle_edge_id: u64,
    top_circle_edge_id: u64,
    seam_edge_id: u64,
    bot_vertex_id: u64,
    top_vertex_id: u64,
    seam_azimuth_rad: f64,
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    // Rotate (x, y) around placement.z by seam_azimuth_rad so quarter 0 starts
    // at the exact original STEP seam edge and vertices.
    let (s_th, c_th) = seam_azimuth_rad.sin_cos();
    let e0: Point = std::array::from_fn(|k| c_th * placement.x[k] + s_th * placement.y[k]);
    let e1: Point = std::array::from_fn(|k| -s_th * placement.x[k] + c_th * placement.y[k]);
    let aligned = Placement {
        origin: placement.origin,
        x: e0,
        y: e1,
        z: placement.z,
    };

    // Allocate deterministic collision-free IDs above all original source IDs.
    let max_src = [
        analytic.report().solid_id,
        analytic.report().shell_id,
        cyl_face_id,
        bot_face_id,
        top_face_id,
        bot_circle_edge_id,
        top_circle_edge_id,
        seam_edge_id,
        bot_vertex_id,
        top_vertex_id,
    ]
    .into_iter()
    .max()
    .unwrap_or(0);
    // Every created ID is allocated above the maximum contributing
    // source topology ID. There are 14 split vertices, 16 split circle
    // edges, 7 chart seams and 8 chart faces. Refuse before arithmetic
    // if the full range is not representable; no release wrap/debug panic.
    const N: usize = 8;
    max_src
        .checked_add((6 * N - 3) as u64)
        .ok_or(ExternalEditableBridgeError::Geometry(Error::InvalidInput))?;
    let mut next_id = max_src;
    let mut alloc = || -> u64 {
        next_id += 1;
        next_id
    };

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();

    // 8 exact 45-degree rational circular octants (zero approximation, mid weight cos(pi/8))
    // so unmodified export_edited_shell certifies <= 1e-6 mm on industrial-scale radii.
    let delta = std::f64::consts::TAU / N as f64;
    let half = 0.5 * delta;
    let w_mid = half.cos();
    let r_corner = radius_mm / w_mid;

    let mut bot_verts = [0u64; N];
    let mut top_verts = [0u64; N];
    bot_verts[0] = bot_vertex_id;
    top_verts[0] = top_vertex_id;
    vertex_sources.insert(
        bot_vertex_id,
        ExternalVertexProvenance::Exact(bot_vertex_id),
    );
    vertex_sources.insert(
        top_vertex_id,
        ExternalVertexProvenance::Exact(top_vertex_id),
    );
    for i in 1..N {
        bot_verts[i] = alloc();
        top_verts[i] = alloc();
        vertex_sources.insert(
            bot_verts[i],
            ExternalVertexProvenance::ChartSplitOnEdge {
                source_edge_id: bot_circle_edge_id,
                split_index: i as u8,
            },
        );
        vertex_sources.insert(
            top_verts[i],
            ExternalVertexProvenance::ChartSplitOnEdge {
                source_edge_id: top_circle_edge_id,
                split_index: i as u8,
            },
        );
    }

    let mut bot_arcs = [0u64; N];
    let mut top_arcs = [0u64; N];
    let mut seam_edges = [0u64; N];
    seam_edges[0] = seam_edge_id;
    edge_sources.insert(seam_edge_id, ExternalEdgeProvenance::Exact(seam_edge_id));
    for q in 0..N {
        bot_arcs[q] = alloc();
        top_arcs[q] = alloc();
        edge_sources.insert(
            bot_arcs[q],
            ExternalEdgeProvenance::SplitFromEdge {
                source_edge_id: bot_circle_edge_id,
                segment_index: q as u8,
                segment_count: N as u8,
            },
        );
        edge_sources.insert(
            top_arcs[q],
            ExternalEdgeProvenance::SplitFromEdge {
                source_edge_id: top_circle_edge_id,
                segment_index: q as u8,
                segment_count: N as u8,
            },
        );
        if q > 0 {
            seam_edges[q] = alloc();
            edge_sources.insert(
                seam_edges[q],
                ExternalEdgeProvenance::ChartSplitOnFace {
                    source_face_id: cyl_face_id,
                    seam_index: q as u8,
                },
            );
        }
    }

    let ring_pts: [[f64; 2]; N] = std::array::from_fn(|q| {
        if q == 0 {
            [radius_mm, 0.0]
        } else {
            let (s, c) = (q as f64 * delta).sin_cos();
            [radius_mm * c, radius_mm * s]
        }
    });
    let arc_ring = |q: usize| -> [[f64; 2]; 3] {
        let thm = q as f64 * delta + half;
        let (sm, cm) = thm.sin_cos();
        [
            ring_pts[q],
            [r_corner * cm, r_corner * sm],
            ring_pts[(q + 1) % N],
        ]
    };

    let mut sew_faces = Vec::with_capacity(N + 2);
    let mut max_dev = 0.0_f64;

    // 8 exact rational quadratic-linear octant-cylinder patches.
    let u_ax = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
    let v_ax = Axis::new(1, vec![z0_mm, z0_mm, z1_mm, z1_mm])?;
    for q in 0..N {
        let qn = (q + 1) % N;
        let ring = arc_ring(q);
        let mut poles = Vec::with_capacity(6);
        for z in [z0_mm, z1_mm] {
            for pt in ring {
                poles.push(aligned.transform([pt[0], pt[1], z])?);
            }
        }
        let weights = vec![1.0, w_mid, 1.0, 1.0, w_mid, 1.0];
        let surf = Surface::new(u_ax.clone(), v_ax.clone(), poles, weights)?;

        max_dev = max_dev.max(cylinder_support_bound(&surf, placement, radius_mm)?);

        let loop_uv = vec![
            uv_line([0.0, z0_mm], [1.0, z0_mm])?,
            uv_line([1.0, z0_mm], [1.0, z1_mm])?,
            uv_line([1.0, z1_mm], [0.0, z1_mm])?,
            uv_line([0.0, z1_mm], [0.0, z0_mm])?,
        ];
        let region = FreeTrimRegion::new(surf, loop_uv, vec![])?;
        let fid = alloc();
        face_sources.insert(
            fid,
            ExternalFaceProvenance::ChartSplit {
                source_face_id: cyl_face_id,
                chart_index: q as u8,
                chart_count: N as u8,
            },
        );
        sew_faces.push(NativeSewFace {
            id: fid,
            region,
            reversed: false,
            arcs: vec![
                NativeSewArc {
                    edge_id: bot_arcs[q],
                    vertices: [bot_verts[q], bot_verts[qn]],
                },
                NativeSewArc {
                    edge_id: seam_edges[qn],
                    vertices: [bot_verts[qn], top_verts[qn]],
                },
                NativeSewArc {
                    edge_id: top_arcs[q],
                    vertices: [top_verts[qn], top_verts[q]],
                },
                NativeSewArc {
                    edge_id: seam_edges[q],
                    vertices: [top_verts[q], bot_verts[q]],
                },
            ],
        });
    }

    // Exact rational circular UV trim loop for both planar caps (CCW in local e0, e1).
    let make_cap_uv_loop = || -> Result<Vec<UvCurve>, ExternalEditableBridgeError> {
        let mut out = Vec::with_capacity(N);
        for q in 0..N {
            let ring = arc_ring(q);
            out.push(UvCurve::new(
                u_ax.clone(),
                ring.to_vec(),
                vec![1.0, w_mid, 1.0],
            )?);
        }
        Ok(out)
    };

    let cap_ext = radius_mm * 1.1;
    // Bottom cap (z = z0_mm, outward normal = -Z -> reversed = true).
    let bot_frame = Placement {
        origin: aligned.transform([0.0, 0.0, z0_mm])?,
        ..aligned
    };
    let bot_surf = bilinear_plane_surface(&bot_frame, -cap_ext, cap_ext, -cap_ext, cap_ext)?;
    let cap_plane = |id| {
        analytic
            .faces()
            .iter()
            .find_map(|face| {
                if face.id == id {
                    if let super::external_analytic::ExternalAnalyticFaceSupport::Plane(plane) =
                        face.support
                    {
                        return Some(plane);
                    }
                }
                None
            })
            .ok_or(ExternalEditableBridgeError::SupportDeviation)
    };
    max_dev = max_dev.max(plane_support_bound(&bot_surf, &cap_plane(bot_face_id)?)?);
    let bot_region = FreeTrimRegion::new(bot_surf, make_cap_uv_loop()?, vec![])?;
    face_sources.insert(bot_face_id, ExternalFaceProvenance::Exact(bot_face_id));
    sew_faces.push(NativeSewFace {
        id: bot_face_id,
        region: bot_region,
        reversed: true,
        arcs: (0..N)
            .map(|q| NativeSewArc {
                edge_id: bot_arcs[q],
                vertices: [bot_verts[q], bot_verts[(q + 1) % N]],
            })
            .collect(),
    });

    // Top cap (z = z1_mm, outward normal = +Z -> reversed = false).
    let top_frame = Placement {
        origin: aligned.transform([0.0, 0.0, z1_mm])?,
        ..aligned
    };
    let top_surf = bilinear_plane_surface(&top_frame, -cap_ext, cap_ext, -cap_ext, cap_ext)?;
    max_dev = max_dev.max(plane_support_bound(&top_surf, &cap_plane(top_face_id)?)?);
    let top_region = FreeTrimRegion::new(top_surf, make_cap_uv_loop()?, vec![])?;
    face_sources.insert(top_face_id, ExternalFaceProvenance::Exact(top_face_id));
    sew_faces.push(NativeSewFace {
        id: top_face_id,
        region: top_region,
        reversed: false,
        arcs: (0..N)
            .map(|q| NativeSewArc {
                edge_id: top_arcs[q],
                vertices: [top_verts[q], top_verts[(q + 1) % N]],
            })
            .collect(),
    });

    let r = analytic.report();
    let provenance = ExternalEditableProvenance {
        source_solid_id: r.solid_id,
        source_shell_id: r.shell_id,
        source_kind: r.kind,
        face_sources,
        edge_sources,
        vertex_sources,
    };
    verify_and_finish(analytic, &sew_faces, provenance, max_dev)
}

fn positive_div(a: Bounds, b: Bounds) -> Result<Bounds, ExternalEditableBridgeError> {
    if !a.finite() || !b.finite() || b.lo <= 0.0 {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    Ok(a.mul(Bounds {
        lo: (1.0 / b.hi).next_down(),
        hi: (1.0 / b.lo).next_up(),
    }))
}

// The stored source half-angle denotes its actual real value; do not treat
// libm tan() as a correctly rounded proof. The existing analytic admission
// permits only angles in (-pi/2,pi/2). On |angle|<1.6, alternating Taylor
// tails after 14 terms are bounded by the first omitted term.
fn tangent_enclosure(angle: f64) -> Result<Bounds, ExternalEditableBridgeError> {
    if !angle.is_finite() || angle.abs() >= 1.6 {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let x = Bounds::exact(angle);
    let minus_x2 = x.mul(x).neg();
    let series = |odd: bool| {
        let mut term = if odd { x } else { Bounds::exact(1.) };
        let mut sum = term;
        for k in 1..=14 {
            let n = (2 * k + usize::from(odd)) as f64;
            let r = 1.0 / (n * (n - 1.));
            term = term.mul(minus_x2).mul(Bounds {
                lo: r.next_down(),
                hi: r.next_up(),
            });
            sum = sum.add(term);
        }
        let n = (30 + usize::from(odd)) as f64;
        let r = 1.0 / (n * (n - 1.));
        let rem = term
            .mul(minus_x2)
            .mul(Bounds {
                lo: r.next_down(),
                hi: r.next_up(),
            })
            .abs_upper();
        sum.add(Bounds { lo: -rem, hi: rem })
    };
    positive_div(series(true), series(false))
}

fn ruled_profile(surface: &Surface) -> bool {
    let (u, v) = surface.axes();
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    u.degree() == 2
        && v.degree() == 1
        && u1 > u0
        && v1 > v0
        && u.knots() == [u0, u0, u0, u1, u1, u1]
        && v.knots() == [v0, v0, v1, v1]
        && surface.poles().len() == 6
        && surface.weights().len() == 6
        && surface.weights()[..3] == surface.weights()[3..]
        && surface.weights().iter().all(|w| w.is_finite() && *w > 0.)
}
fn frustum_support_bound(
    surface: &Surface,
    placement: &Placement,
    radius: f64,
    semi_angle: f64,
) -> Result<f64, ExternalEditableBridgeError> {
    // Let W be the positive rational denominator, X the weighted
    // cross product (P-O)xZ, Q=w*(R|Z|+tan(a)(P-O)·Z).
    // In the admitted positive-radius chart, the source ruled radius law
    // is r(z)=R+z tan(a), z=(P-O)·Z/|Z|. Thus:
    // radial²−r(z)²=(X·X−Q²)/((Z·Z)W²).
    // Bound its degree-(4,2) Bernstein numerator from the actual stored
    // binary64 controls, and divide by a positive lower radius bound.
    if !ruled_profile(surface) || !radius.is_finite() {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let z = placement.z.map(Bounds::exact);
    let z2 = interval_dot(z, z);
    if !z2.finite() || z2.lo <= 0. {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let axis = Bounds {
        lo: z2.lo.sqrt().next_down(),
        hi: z2.hi.sqrt().next_up(),
    };
    let slope = tangent_enclosure(semi_angle)?;
    let mut radius_lo = f64::INFINITY;
    let mut wmin = f64::INFINITY;
    let mut axial_bound = 0.0_f64;
    let native_v = surface.axes().1.domain();
    let mut x = Vec::with_capacity(6);
    let mut q = Vec::with_capacity(6);
    for (i, (p, &w)) in surface.poles().iter().zip(surface.weights()).enumerate() {
        if !w.is_finite() || w <= 0. {
            return Err(ExternalEditableBridgeError::SupportDeviation);
        }
        wmin = wmin.min(w);
        let p =
            std::array::from_fn(|k| Bounds::exact(p[k]).sub(Bounds::exact(placement.origin[k])));
        let axial = positive_div(interval_dot(p, z), axis)?;
        // Identical row weights make native v the exact convex affine
        // blend of the two row parameters. Bound stored physical axial
        // lift from each control's corresponding row parameter.
        axial_bound = axial_bound.max(axial.sub(Bounds::exact(native_v[i / 3])).abs_upper());
        let law = Bounds::exact(radius)
            .mul(axis)
            .add(slope.mul(interval_dot(p, z)));
        // This affine law is a positive rational convex combination of
        // control values; its minimum bounds the entire ruled chart.
        let rl = positive_div(law, axis)?;
        radius_lo = radius_lo.min(rl.lo);
        x.push(interval_cross(p, z).map(|t| t.mul(Bounds::exact(w))));
        q.push(law.mul(Bounds::exact(w)));
    }
    if radius_lo <= 0. || !radius_lo.is_finite() {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let denominator = z2
        .mul(Bounds::exact(wmin).mul(Bounds::exact(wmin)))
        .mul(Bounds::exact(radius_lo));
    if !denominator.finite() || denominator.lo <= 0. {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let c2 = [1., 2., 1.];
    let c4 = [1., 4., 6., 4., 1.];
    let mut hull = 0.0_f64;
    for (k, &ck) in c4.iter().enumerate() {
        for (l, &cl) in c2.iter().enumerate() {
            let mut c = Bounds::exact(0.);
            for i in 0..=2 {
                for j in 0..=1 {
                    if k < i || k - i > 2 || l < j || l - j > 1 {
                        continue;
                    }
                    let ii = k - i;
                    let jj = l - j;
                    let a = 3 * j + i;
                    let b = 3 * jj + ii;
                    let ratio: f64 = c2[i] * c2[ii] / (ck * cl);
                    let ratio = Bounds {
                        lo: ratio.next_down(),
                        hi: ratio.next_up(),
                    };
                    c = c.add(interval_dot(x[a], x[b]).sub(q[a].mul(q[b])).mul(ratio));
                }
            }
            if !c.finite() {
                return Err(ExternalEditableBridgeError::SupportDeviation);
            }
            hull = hull.max(c.abs_upper());
        }
    }
    Ok((hull / denominator.lo).next_up().max(axial_bound))
}

type IntervalPoint = [Bounds; 3];
fn binomial(n: usize, k: usize) -> f64 {
    // All degrees here are <=5; integer intermediates are exactly representable.
    let mut r = 1usize;
    for i in 0..k.min(n - k) {
        r = r * (n - i) / (i + 1)
    }
    r as f64
}
fn bernstein_ratio(n: usize, i: usize, m: usize, j: usize) -> Bounds {
    let q = binomial(n, i) * binomial(m, j) / binomial(n + m, i + j);
    Bounds {
        lo: q.next_down(),
        hi: q.next_up(),
    }
}
fn vector_scalar_product(a: &[IntervalPoint], b: &[Bounds]) -> Vec<IntervalPoint> {
    let n = a.len() - 1;
    let m = b.len() - 1;
    let mut out = vec![[Bounds::exact(0.); 3]; n + m + 1];
    for (i, p) in a.iter().enumerate() {
        for (j, &q) in b.iter().enumerate() {
            let factor = q.mul(bernstein_ratio(n, i, m, j));
            out[i + j] = std::array::from_fn(|k| out[i + j][k].add(p[k].mul(factor)));
        }
    }
    out
}
fn certify_ruled_jacobian(
    surface: &Surface,
    origin: Point,
    outward: Point,
) -> Result<(), ExternalEditableBridgeError> {
    // Identical positive angular weights in the two rows make W=W(u).
    // Write homogeneous row vectors P0,P1 and D=P1-P0. For either row,
    // (P'_row W−P_row W')×D is the oriented Jacobian numerator
    // (positive denominator W³, positive native v-span ignored).
    // Its mid-radial dot product is a degree-5 Bernstein polynomial;
    // positive coefficient intervals for *both* rows certify the whole
    // v-linear ruled chart, including all boundaries, without samples.
    let weights = surface.weights();
    if !ruled_profile(surface) {
        return Err(ExternalEditableBridgeError::Geometry(Error::Singular));
    }
    let w: Vec<_> = weights[..3].iter().copied().map(Bounds::exact).collect();
    let dw: Vec<_> = w
        .windows(2)
        .map(|p| p[1].sub(p[0]).mul(Bounds::exact(2.)))
        .collect();
    let p: Vec<IntervalPoint> = surface
        .poles()
        .iter()
        .zip(weights)
        .map(|(p, &w)| {
            std::array::from_fn(|k| {
                Bounds::exact(p[k])
                    .sub(Bounds::exact(origin[k]))
                    .mul(Bounds::exact(w))
            })
        })
        .collect();
    let delta: Vec<IntervalPoint> = (0..3)
        .map(|i| std::array::from_fn(|k| p[i + 3][k].sub(p[i][k])))
        .collect();
    let n = outward.map(Bounds::exact);
    for row in p.as_chunks::<3>().0 {
        let dp: Vec<IntervalPoint> = row
            .windows(2)
            .map(|q| std::array::from_fn(|k| q[1][k].sub(q[0][k]).mul(Bounds::exact(2.))))
            .collect();
        let a = vector_scalar_product(&dp, &w);
        let b = vector_scalar_product(row, &dw);
        let du: Vec<IntervalPoint> = a
            .iter()
            .zip(&b)
            .map(|(a, b)| std::array::from_fn(|k| a[k].sub(b[k])))
            .collect();
        let mut coeff = [Bounds::exact(0.); 6];
        for (i, a) in du.iter().enumerate() {
            for (j, b) in delta.iter().enumerate() {
                coeff[i + j] = coeff[i + j]
                    .add(interval_dot(interval_cross(*a, *b), n).mul(bernstein_ratio(3, i, 2, j)));
            }
        }
        if coeff.iter().any(|b| !b.finite() || b.lo <= 0.) {
            return Err(ExternalEditableBridgeError::Geometry(Error::Singular));
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn bridge_cone_frustum(
    analytic: &ExternalAnalyticSolid,
    placement: &Placement,
    radius0_mm: f64,
    semi_angle_rad: f64,
    z0_mm: f64,
    z1_mm: f64,
    cone_face_id: u64,
    bot_face_id: u64,
    top_face_id: u64,
    bot_circle_edge_id: u64,
    top_circle_edge_id: u64,
    seam_edge_id: u64,
    bot_vertex_id: u64,
    top_vertex_id: u64,
    seam_azimuth_rad: f64,
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    let slope = semi_angle_rad.tan();
    let ca = semi_angle_rad.cos();
    let r_bot_mm = radius0_mm + z0_mm * slope;
    let r_top_mm = radius0_mm + z1_mm * slope;
    if !r_bot_mm.is_finite()
        || !r_top_mm.is_finite()
        || !slope.is_finite()
        || !ca.is_finite()
        || ca <= 1e-6
        || r_bot_mm <= 1e-6
        || r_top_mm <= 1e-6
        || !(z1_mm - z0_mm).is_finite()
        || (z1_mm - z0_mm) <= 1e-6
    {
        return Err(Error::InvalidInput.into());
    }

    // Align local frame e0 to the external seam azimuth so chart 0 begins directly
    // at seam_edge_id and bot_vertex_id / top_vertex_id.
    let (s_th, c_th) = seam_azimuth_rad.sin_cos();
    let e0: Point = std::array::from_fn(|k| c_th * placement.x[k] + s_th * placement.y[k]);
    let e1: Point = std::array::from_fn(|k| -s_th * placement.x[k] + c_th * placement.y[k]);
    let aligned = Placement {
        origin: placement.origin,
        x: e0,
        y: e1,
        z: placement.z,
    };

    // Allocate deterministic collision-free IDs above all original source IDs.
    let max_src = [
        analytic.report().solid_id,
        analytic.report().shell_id,
        cone_face_id,
        bot_face_id,
        top_face_id,
        bot_circle_edge_id,
        top_circle_edge_id,
        seam_edge_id,
        bot_vertex_id,
        top_vertex_id,
    ]
    .into_iter()
    .max()
    .unwrap_or(0);
    const N: usize = 8;
    max_src
        .checked_add((6 * N - 3) as u64)
        .ok_or(ExternalEditableBridgeError::Geometry(Error::InvalidInput))?;
    let mut next_id = max_src;
    let mut alloc = || -> u64 {
        next_id += 1;
        next_id
    };

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();

    // 8 exact 45-degree rational ruled conical octants (zero fitting/approximation;
    // mid weight cos(pi/8) shared by bottom & top circle arcs cancels identically in v).
    let delta = std::f64::consts::TAU / N as f64;
    let half = 0.5 * delta;
    let w_mid = half.cos();

    let mut bot_verts = [0u64; N];
    let mut top_verts = [0u64; N];
    bot_verts[0] = bot_vertex_id;
    top_verts[0] = top_vertex_id;
    vertex_sources.insert(
        bot_vertex_id,
        ExternalVertexProvenance::Exact(bot_vertex_id),
    );
    vertex_sources.insert(
        top_vertex_id,
        ExternalVertexProvenance::Exact(top_vertex_id),
    );
    for i in 1..N {
        bot_verts[i] = alloc();
        top_verts[i] = alloc();
        vertex_sources.insert(
            bot_verts[i],
            ExternalVertexProvenance::ChartSplitOnEdge {
                source_edge_id: bot_circle_edge_id,
                split_index: i as u8,
            },
        );
        vertex_sources.insert(
            top_verts[i],
            ExternalVertexProvenance::ChartSplitOnEdge {
                source_edge_id: top_circle_edge_id,
                split_index: i as u8,
            },
        );
    }

    let mut bot_arcs = [0u64; N];
    let mut top_arcs = [0u64; N];
    let mut seam_edges = [0u64; N];
    seam_edges[0] = seam_edge_id;
    edge_sources.insert(seam_edge_id, ExternalEdgeProvenance::Exact(seam_edge_id));
    for q in 0..N {
        bot_arcs[q] = alloc();
        top_arcs[q] = alloc();
        edge_sources.insert(
            bot_arcs[q],
            ExternalEdgeProvenance::SplitFromEdge {
                source_edge_id: bot_circle_edge_id,
                segment_index: q as u8,
                segment_count: N as u8,
            },
        );
        edge_sources.insert(
            top_arcs[q],
            ExternalEdgeProvenance::SplitFromEdge {
                source_edge_id: top_circle_edge_id,
                segment_index: q as u8,
                segment_count: N as u8,
            },
        );
        if q > 0 {
            seam_edges[q] = alloc();
            edge_sources.insert(
                seam_edges[q],
                ExternalEdgeProvenance::ChartSplitOnFace {
                    source_face_id: cone_face_id,
                    seam_index: q as u8,
                },
            );
        }
    }

    let unit_ring_pts: [[f64; 2]; N] = std::array::from_fn(|q| {
        if q == 0 {
            [1.0, 0.0]
        } else {
            let (s, c) = (q as f64 * delta).sin_cos();
            [c, s]
        }
    });
    let arc_ring = |radius_mm: f64, q: usize| -> [[f64; 2]; 3] {
        let thm = q as f64 * delta + half;
        let (sm, cm) = thm.sin_cos();
        let r_corner = radius_mm / w_mid;
        let p0 = unit_ring_pts[q];
        let p1 = unit_ring_pts[(q + 1) % N];
        [
            [radius_mm * p0[0], radius_mm * p0[1]],
            [r_corner * cm, r_corner * sm],
            [radius_mm * p1[0], radius_mm * p1[1]],
        ]
    };

    let mut sew_faces = Vec::with_capacity(N + 2);
    let mut max_dev = 0.0_f64;

    // 8 exact rational quadratic-linear ruled octant-cone patches.
    let u_ax = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
    let v_ax = Axis::new(1, vec![z0_mm, z0_mm, z1_mm, z1_mm])?;
    for q in 0..N {
        let qn = (q + 1) % N;
        let bot_ring = arc_ring(r_bot_mm, q);
        let top_ring = arc_ring(r_top_mm, q);
        let mut poles = Vec::with_capacity(6);
        for pt in bot_ring {
            poles.push(aligned.transform([pt[0], pt[1], z0_mm])?);
        }
        for pt in top_ring {
            poles.push(aligned.transform([pt[0], pt[1], z1_mm])?);
        }
        let weights = vec![1.0, w_mid, 1.0, 1.0, w_mid, 1.0];
        let surf = Surface::new(u_ax.clone(), v_ax.clone(), poles, weights)?;

        max_dev = max_dev.max(frustum_support_bound(
            &surf,
            placement,
            radius0_mm,
            semi_angle_rad,
        )?);
        let (sn, cn) = (q as f64 * delta + half).sin_cos();
        let outward = std::array::from_fn(|k| cn * aligned.x[k] + sn * aligned.y[k]);
        certify_ruled_jacobian(&surf, placement.origin, outward)?;

        let loop_uv = vec![
            uv_line([0.0, z0_mm], [1.0, z0_mm])?,
            uv_line([1.0, z0_mm], [1.0, z1_mm])?,
            uv_line([1.0, z1_mm], [0.0, z1_mm])?,
            uv_line([0.0, z1_mm], [0.0, z0_mm])?,
        ];
        let region = FreeTrimRegion::new(surf, loop_uv, vec![])?;
        let fid = alloc();
        face_sources.insert(
            fid,
            ExternalFaceProvenance::ChartSplit {
                source_face_id: cone_face_id,
                chart_index: q as u8,
                chart_count: N as u8,
            },
        );
        sew_faces.push(NativeSewFace {
            id: fid,
            region,
            reversed: false,
            arcs: vec![
                NativeSewArc {
                    edge_id: bot_arcs[q],
                    vertices: [bot_verts[q], bot_verts[qn]],
                },
                NativeSewArc {
                    edge_id: seam_edges[qn],
                    vertices: [bot_verts[qn], top_verts[qn]],
                },
                NativeSewArc {
                    edge_id: top_arcs[q],
                    vertices: [top_verts[qn], top_verts[q]],
                },
                NativeSewArc {
                    edge_id: seam_edges[q],
                    vertices: [top_verts[q], bot_verts[q]],
                },
            ],
        });
    }

    // Exact rational circular UV trim loops for both planar caps (CCW in local e0, e1).
    let make_cap_uv_loop = |radius_mm: f64| -> Result<Vec<UvCurve>, ExternalEditableBridgeError> {
        let mut out = Vec::with_capacity(N);
        for q in 0..N {
            let ring = arc_ring(radius_mm, q);
            out.push(UvCurve::new(
                u_ax.clone(),
                ring.to_vec(),
                vec![1.0, w_mid, 1.0],
            )?);
        }
        Ok(out)
    };

    // Bottom cap (z = z0_mm, radius = r_bot_mm, outward normal = -Z -> reversed = true).
    let bot_ext = r_bot_mm * 1.1;
    let bot_frame = Placement {
        origin: aligned.transform([0.0, 0.0, z0_mm])?,
        ..aligned
    };
    let bot_surf = bilinear_plane_surface(&bot_frame, -bot_ext, bot_ext, -bot_ext, bot_ext)?;
    let cap_plane = |id| {
        analytic
            .faces()
            .iter()
            .find_map(|face| {
                if face.id == id {
                    if let super::external_analytic::ExternalAnalyticFaceSupport::Plane(plane) =
                        face.support
                    {
                        return Some(plane);
                    }
                }
                None
            })
            .ok_or(ExternalEditableBridgeError::SupportDeviation)
    };
    max_dev = max_dev.max(plane_support_bound(&bot_surf, &cap_plane(bot_face_id)?)?);
    let bot_region = FreeTrimRegion::new(bot_surf, make_cap_uv_loop(r_bot_mm)?, vec![])?;
    face_sources.insert(bot_face_id, ExternalFaceProvenance::Exact(bot_face_id));
    sew_faces.push(NativeSewFace {
        id: bot_face_id,
        region: bot_region,
        reversed: true,
        arcs: (0..N)
            .map(|q| NativeSewArc {
                edge_id: bot_arcs[q],
                vertices: [bot_verts[q], bot_verts[(q + 1) % N]],
            })
            .collect(),
    });

    // Top cap (z = z1_mm, radius = r_top_mm, outward normal = +Z -> reversed = false).
    let top_ext = r_top_mm * 1.1;
    let top_frame = Placement {
        origin: aligned.transform([0.0, 0.0, z1_mm])?,
        ..aligned
    };
    let top_surf = bilinear_plane_surface(&top_frame, -top_ext, top_ext, -top_ext, top_ext)?;
    max_dev = max_dev.max(plane_support_bound(&top_surf, &cap_plane(top_face_id)?)?);
    let top_region = FreeTrimRegion::new(top_surf, make_cap_uv_loop(r_top_mm)?, vec![])?;
    face_sources.insert(top_face_id, ExternalFaceProvenance::Exact(top_face_id));
    sew_faces.push(NativeSewFace {
        id: top_face_id,
        region: top_region,
        reversed: false,
        arcs: (0..N)
            .map(|q| NativeSewArc {
                edge_id: top_arcs[q],
                vertices: [top_verts[q], top_verts[(q + 1) % N]],
            })
            .collect(),
    });

    let r = analytic.report();
    let provenance = ExternalEditableProvenance {
        source_solid_id: r.solid_id,
        source_shell_id: r.shell_id,
        source_kind: r.kind,
        face_sources,
        edge_sources,
        vertex_sources,
    };
    verify_and_finish(analytic, &sew_faces, provenance, max_dev)
}

impl ExternalAnalyticSolid {
    /// Convert an admitted external analytic solid into a real editable native
    /// `NativeHoledTrimShell` with explicit deterministic source provenance.
    /// Explicitly refuses `PointedCone` due to apex C1 singularity in native sewing.
    pub fn to_editable_native_shell(
        &self,
    ) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
        match self.geometry() {
            SolidGeometry::ConvexPlanar {
                vertex_ids,
                vertices,
                face_ids,
                face_edge_ids,
                face_polygons,
                ..
            } => bridge_convex_planar(
                self,
                vertex_ids,
                vertices,
                face_ids,
                face_edge_ids,
                face_polygons,
            ),
            SolidGeometry::Cylinder {
                placement,
                radius_mm,
                z0_mm,
                z1_mm,
                cyl_face_id,
                bot_face_id,
                top_face_id,
                bot_circle_edge_id,
                top_circle_edge_id,
                seam_edge_id,
                bot_vertex_id,
                top_vertex_id,
                seam_azimuth_rad,
            } => bridge_cylinder(
                self,
                placement,
                *radius_mm,
                *z0_mm,
                *z1_mm,
                *cyl_face_id,
                *bot_face_id,
                *top_face_id,
                *bot_circle_edge_id,
                *top_circle_edge_id,
                *seam_edge_id,
                *bot_vertex_id,
                *top_vertex_id,
                *seam_azimuth_rad,
            ),
            SolidGeometry::ConeFrustum {
                placement,
                radius0_mm,
                semi_angle_rad,
                z0_mm,
                z1_mm,
                cone_face_id,
                bot_face_id,
                top_face_id,
                bot_circle_edge_id,
                top_circle_edge_id,
                seam_edge_id,
                bot_vertex_id,
                top_vertex_id,
                seam_azimuth_rad,
            } => bridge_cone_frustum(
                self,
                placement,
                *radius0_mm,
                *semi_angle_rad,
                *z0_mm,
                *z1_mm,
                *cone_face_id,
                *bot_face_id,
                *top_face_id,
                *bot_circle_edge_id,
                *top_circle_edge_id,
                *seam_edge_id,
                *bot_vertex_id,
                *top_vertex_id,
                *seam_azimuth_rad,
            ),
            SolidGeometry::PointedCone { .. } => {
                Err(ExternalEditableBridgeError::UnsupportedSolidKind(
                    ExternalAnalyticSolidKind::PointedCone,
                ))
            }
            SolidGeometry::RingTorus {
                placement,
                major_radius_mm,
                minor_radius_mm,
                torus_face_id,
                major_seam_edge_id,
                minor_seam_edge_id,
                vertex_id,
                u_seam_rad,
                v_seam_rad,
            } => bridge_ring_torus(
                self,
                placement,
                *major_radius_mm,
                *minor_radius_mm,
                *torus_face_id,
                *major_seam_edge_id,
                *minor_seam_edge_id,
                *vertex_id,
                *u_seam_rad,
                *v_seam_rad,
            ),
        }
    }
}

// Outward interval tensor-product Bernstein algebra on one clamped cell.
// The largest admitted product degree is (8,8), so binomial integers and
// their products are exact binary64; only the ratio receives rounding.
#[derive(Clone)]
struct TensorBounds {
    degree: [usize; 2],
    b: Vec<Bounds>,
}
impl TensorBounds {
    fn zip(&self, other: &Self, op: impl Fn(Bounds, Bounds) -> Bounds) -> Self {
        assert_eq!(self.degree, other.degree);
        Self {
            degree: self.degree,
            b: self
                .b
                .iter()
                .zip(&other.b)
                .map(|(&a, &b)| op(a, b))
                .collect(),
        }
    }
    fn add(&self, other: &Self) -> Self {
        self.zip(other, Bounds::add)
    }
    fn sub(&self, other: &Self) -> Self {
        self.zip(other, Bounds::sub)
    }
    fn scale(&self, x: Bounds) -> Self {
        Self {
            degree: self.degree,
            b: self.b.iter().map(|&a| a.mul(x)).collect(),
        }
    }
    fn mul(&self, other: &Self) -> Self {
        let [n, m] = self.degree;
        let [nn, mm] = other.degree;
        let degree = [n + nn, m + mm];
        let cols = degree[0] + 1;
        let mut b = vec![Bounds::exact(0.); cols * (degree[1] + 1)];
        for (j, row) in self.b.chunks(n + 1).enumerate() {
            for (i, &a) in row.iter().enumerate() {
                for (l, r) in other.b.chunks(nn + 1).enumerate() {
                    for (k, &v) in r.iter().enumerate() {
                        let q = binomial(n, i) * binomial(nn, k) * binomial(m, j) * binomial(mm, l)
                            / (binomial(n + nn, i + k) * binomial(m + mm, j + l));
                        let weight = Bounds {
                            lo: q.next_down(),
                            hi: q.next_up(),
                        };
                        let e = &mut b[(j + l) * cols + i + k];
                        *e = e.add(a.mul(v).mul(weight));
                    }
                }
            }
        }
        Self { degree, b }
    }
    fn derivative(&self, axis: usize) -> Self {
        let mut degree = self.degree;
        let n = degree[axis];
        assert!(n > 0);
        degree[axis] -= 1;
        let mut b = Vec::with_capacity((degree[0] + 1) * (degree[1] + 1));
        let cols = self.degree[0] + 1;
        for j in 0..=degree[1] {
            for i in 0..=degree[0] {
                let index = j * cols + i;
                let offset = if axis == 0 { 1 } else { cols };
                b.push(
                    self.b[index + offset]
                        .sub(self.b[index])
                        .mul(Bounds::exact(n as f64)),
                );
            }
        }
        Self { degree, b }
    }
    fn hull(&self) -> Result<f64, ExternalEditableBridgeError> {
        if self.b.iter().any(|a| !a.finite()) {
            return Err(ExternalEditableBridgeError::SupportDeviation);
        }
        Ok(self.b.iter().map(|a| a.abs_upper()).fold(0., f64::max))
    }
}
type TensorPoint = [TensorBounds; 3];
fn tensor_dot(a: &TensorPoint, b: &TensorPoint) -> TensorBounds {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}
fn tensor_cross(a: &TensorPoint, b: &TensorPoint) -> TensorPoint {
    std::array::from_fn(|k| {
        a[(k + 1) % 3]
            .mul(&b[(k + 2) % 3])
            .sub(&a[(k + 2) % 3].mul(&b[(k + 1) % 3]))
    })
}
fn torus_profile(surface: &Surface) -> bool {
    let (u, v) = surface.axes();
    let [u0, u1] = u.domain();
    let [v0, v1] = v.domain();
    u.degree() == 2
        && v.degree() == 2
        && u1 > u0
        && v1 > v0
        && u.knots() == [u0, u0, u0, u1, u1, u1]
        && v.knots() == [v0, v0, v0, v1, v1, v1]
        && surface.poles().len() == 9
        && surface.weights().len() == 9
        && surface.weights().iter().all(|w| w.is_finite() && *w > 0.)
}
fn certify_torus_patch(
    surface: &Surface,
    placement: &Placement,
    major: f64,
    minor: f64,
    radial: Point,
    outward: Point,
) -> Result<f64, ExternalEditableBridgeError> {
    if !torus_profile(surface)
        || !major.is_finite()
        || !minor.is_finite()
        || minor <= 0.
        || major <= minor
    {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let z = placement.z.map(Bounds::exact);
    let z2 = interval_dot(z, z);
    if !z2.finite() || z2.lo <= 0. {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let zn = Bounds {
        lo: z2.lo.sqrt().next_down(),
        hi: z2.hi.sqrt().next_up(),
    };
    let n = interval_cross(radial.map(Bounds::exact), z);
    let n2 = interval_dot(n, n);
    if !n2.finite() || n2.lo <= 0. {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let nn = Bounds {
        lo: n2.lo.sqrt().next_down(),
        hi: n2.hi.sqrt().next_up(),
    };
    let points: Vec<IntervalPoint> = surface
        .poles()
        .iter()
        .map(|p| {
            std::array::from_fn(|k| Bounds::exact(p[k]).sub(Bounds::exact(placement.origin[k])))
        })
        .collect();
    // The azimuthal radial projection provides a positive lower bound
    // for rho on each chart. Positive rational weights make a convex
    // combination of each stored control's signed radial projection.
    let mut rho_lo = f64::INFINITY;
    for p in &points {
        let proj = positive_div(interval_dot(interval_cross(*p, z), n), zn.mul(nn))?;
        rho_lo = rho_lo.min(proj.lo);
    }
    rho_lo = rho_lo.max(0.);
    let wmin = surface
        .weights()
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let w = TensorBounds {
        degree: [2, 2],
        b: surface
            .weights()
            .iter()
            .copied()
            .map(Bounds::exact)
            .collect(),
    };
    let h: TensorPoint = std::array::from_fn(|k| TensorBounds {
        degree: [2, 2],
        b: points
            .iter()
            .zip(surface.weights())
            .map(|(p, &w)| p[k].mul(Bounds::exact(w)))
            .collect(),
    });
    let w2 = w.mul(&w);
    let rr = Bounds::exact(major);
    let r = Bounds::exact(minor);
    // For H/W=P−O, t=distance to circular spine:
    // S=H·H+(R²−r²)W², C=H×Z,
    // F=|Z|² S²−4R²(C·C)W²
    // = |Z|²W⁴ (t²−r²) ((rho+R)²+z_ax²−r²).
    // Bound all degree-(8,8) coefficients from actual stored controls.
    let s = tensor_dot(&h, &h).add(&w2.scale(rr.sub(r).mul(rr.add(r))));
    let c: TensorPoint = std::array::from_fn(|k| {
        h[(k + 1) % 3]
            .scale(z[(k + 2) % 3])
            .sub(&h[(k + 2) % 3].scale(z[(k + 1) % 3]))
    });
    let f = s.mul(&s).scale(z2).sub(
        &tensor_dot(&c, &c)
            .mul(&w2)
            .scale(Bounds::exact(4.).mul(rr.mul(rr))),
    );
    let second = rr.add(Bounds::exact(rho_lo));
    let second = second.sub(r).mul(second.add(r));
    let loww = Bounds::exact(wmin);
    let w4 = loww.mul(loww).mul(loww.mul(loww));
    let denominator = z2.mul(w4).mul(second);
    if !denominator.finite() || denominator.lo <= 0. {
        return Err(ExternalEditableBridgeError::SupportDeviation);
    }
    let squared = (f.hull()? / denominator.lo).next_up();
    // First use t+r>=r, then tighten the positive denominator to
    // t+r>=2r−coarse. The second pass is a proof, not a sampled estimate.
    let coarse = (squared / minor).next_up();
    let factor = Bounds::exact(2.)
        .mul(r)
        .sub(Bounds::exact(coarse))
        .lo
        .max(minor);
    let bound = (squared / factor).next_up();

    // Whole chart oriented Jacobian: homogeneous derivative numerators
    // A=H_u W−H W_u, B=H_v W−H W_v. Their cross product divided by
    // positive W⁴ is the actual native Jacobian (normalized parameters).
    // Every degree-(7,7) coefficient of its projection on the outward
    // mid-chart direction must be strictly positive on the full cell.
    let wu = w.derivative(0);
    let wv = w.derivative(1);
    let a: TensorPoint = std::array::from_fn(|k| h[k].derivative(0).mul(&w).sub(&h[k].mul(&wu)));
    let b: TensorPoint = std::array::from_fn(|k| h[k].derivative(1).mul(&w).sub(&h[k].mul(&wv)));
    let cross = tensor_cross(&a, &b);
    let orientation = cross[0]
        .scale(Bounds::exact(outward[0]))
        .add(&cross[1].scale(Bounds::exact(outward[1])))
        .add(&cross[2].scale(Bounds::exact(outward[2])));
    if !bound.is_finite() || orientation.b.iter().any(|c| !c.finite() || c.lo <= 0.) {
        return Err(ExternalEditableBridgeError::Geometry(Error::Singular));
    }
    Ok(bound)
}

#[allow(clippy::too_many_arguments)]
fn bridge_ring_torus(
    analytic: &ExternalAnalyticSolid,
    placement: &Placement,
    major_radius_mm: f64,
    minor_radius_mm: f64,
    torus_face_id: u64,
    major_seam_edge_id: u64,
    minor_seam_edge_id: u64,
    vertex_id: u64,
    u_seam_rad: f64,
    v_seam_rad: f64,
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    if !major_radius_mm.is_finite()
        || !minor_radius_mm.is_finite()
        || minor_radius_mm <= 1e-6
        || major_radius_mm <= minor_radius_mm + 1e-6
    {
        return Err(Error::InvalidInput.into());
    }

    // Align local frame e0 to u_seam_rad so octant (0, 0) starts directly at vertex_id.
    let (su, cu) = u_seam_rad.sin_cos();
    let e0: Point = std::array::from_fn(|k| cu * placement.x[k] + su * placement.y[k]);
    let e1: Point = std::array::from_fn(|k| -su * placement.x[k] + cu * placement.y[k]);
    let aligned = Placement {
        origin: placement.origin,
        x: e0,
        y: e1,
        z: placement.z,
    };

    let max_src = [
        analytic.report().solid_id,
        analytic.report().shell_id,
        torus_face_id,
        major_seam_edge_id,
        minor_seam_edge_id,
        vertex_id,
    ]
    .into_iter()
    .max()
    .unwrap_or(0);
    const N: usize = 8;
    // 63 new grid vertices, 128 chart edges (including the split source
    // seams), and 64 chart faces: 255 generated source-safe identifiers.
    max_src
        .checked_add((4 * N * N - 1) as u64)
        .ok_or(ExternalEditableBridgeError::Geometry(Error::InvalidInput))?;
    let mut next_id = max_src;
    let mut alloc = || -> u64 {
        next_id += 1;
        next_id
    };

    let delta = std::f64::consts::TAU / N as f64;
    let half = 0.5 * delta;
    let w_mid = half.cos();

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();

    // Vertices: N x N grid, (0, 0) preserves exact original STEP vertex_id.
    let mut verts = [[0u64; N]; N];
    let mut interior_v_idx = 0u8;
    for iu in 0..N {
        for iv in 0..N {
            if iu == 0 && iv == 0 {
                verts[0][0] = vertex_id;
                vertex_sources.insert(vertex_id, ExternalVertexProvenance::Exact(vertex_id));
            } else {
                let vid = alloc();
                verts[iu][iv] = vid;
                if iv == 0 {
                    vertex_sources.insert(
                        vid,
                        ExternalVertexProvenance::ChartSplitOnEdge {
                            source_edge_id: major_seam_edge_id,
                            split_index: iu as u8,
                        },
                    );
                } else if iu == 0 {
                    vertex_sources.insert(
                        vid,
                        ExternalVertexProvenance::ChartSplitOnEdge {
                            source_edge_id: minor_seam_edge_id,
                            split_index: iv as u8,
                        },
                    );
                } else {
                    vertex_sources.insert(
                        vid,
                        ExternalVertexProvenance::ChartSplitOnFace {
                            source_face_id: torus_face_id,
                            split_index: interior_v_idx,
                        },
                    );
                    interior_v_idx += 1;
                }
            }
        }
    }

    // Edges: u_edges[iu][iv] runs in +u from (iu, iv) to (iu+1, iv);
    //        v_edges[iu][iv] runs in +v from (iu, iv) to (iu, iv+1).
    let mut u_edges = [[0u64; N]; N];
    let mut v_edges = [[0u64; N]; N];
    let mut interior_e_idx = 0u8;
    for iu in 0..N {
        for iv in 0..N {
            let ue = alloc();
            u_edges[iu][iv] = ue;
            if iv == 0 {
                edge_sources.insert(
                    ue,
                    ExternalEdgeProvenance::SplitFromEdge {
                        source_edge_id: major_seam_edge_id,
                        segment_index: iu as u8,
                        segment_count: N as u8,
                    },
                );
            } else {
                edge_sources.insert(
                    ue,
                    ExternalEdgeProvenance::ChartSplitOnFace {
                        source_face_id: torus_face_id,
                        seam_index: interior_e_idx,
                    },
                );
                interior_e_idx += 1;
            }
            let ve = alloc();
            v_edges[iu][iv] = ve;
            if iu == 0 {
                edge_sources.insert(
                    ve,
                    ExternalEdgeProvenance::SplitFromEdge {
                        source_edge_id: minor_seam_edge_id,
                        segment_index: iv as u8,
                        segment_count: N as u8,
                    },
                );
            } else {
                edge_sources.insert(
                    ve,
                    ExternalEdgeProvenance::ChartSplitOnFace {
                        source_face_id: torus_face_id,
                        seam_index: interior_e_idx,
                    },
                );
                interior_e_idx += 1;
            }
        }
    }

    // Precompute bitwise-identical periodic wraparound points for both u and v.
    let u_unit_pts: [[f64; 2]; N] = std::array::from_fn(|q| {
        if q == 0 {
            [1.0, 0.0]
        } else {
            let (s, c) = (q as f64 * delta).sin_cos();
            [c, s]
        }
    });
    let v_ring_pts: [[f64; 2]; N] = std::array::from_fn(|q| {
        let ang = v_seam_rad + q as f64 * delta;
        let (s, c) = ang.sin_cos();
        [major_radius_mm + minor_radius_mm * c, minor_radius_mm * s]
    });

    let u_arc = |q: usize| -> [[f64; 2]; 3] {
        let thm = q as f64 * delta + half;
        let (sm, cm) = thm.sin_cos();
        [
            u_unit_pts[q],
            [cm / w_mid, sm / w_mid],
            u_unit_pts[(q + 1) % N],
        ]
    };
    let v_arc = |q: usize| -> [[f64; 2]; 3] {
        let thm = v_seam_rad + q as f64 * delta + half;
        let (sm, cm) = thm.sin_cos();
        let r_corner = minor_radius_mm / w_mid;
        [
            v_ring_pts[q],
            [major_radius_mm + r_corner * cm, r_corner * sm],
            v_ring_pts[(q + 1) % N],
        ]
    };

    let q_ax = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
    let w1 = [1.0, w_mid, 1.0];
    let mut weights = Vec::with_capacity(9);
    for wb in w1 {
        for wa in w1 {
            weights.push(wa * wb);
        }
    }
    let rect_uv = vec![
        uv_line([0.0, 0.0], [1.0, 0.0])?,
        uv_line([1.0, 0.0], [1.0, 1.0])?,
        uv_line([1.0, 1.0], [0.0, 1.0])?,
        uv_line([0.0, 1.0], [0.0, 0.0])?,
    ];

    let mut sew_faces = Vec::with_capacity(N * N);
    let mut max_dev = 0.0_f64;
    for qu in 0..N {
        let qun = (qu + 1) % N;
        let ua = u_arc(qu);
        for qv in 0..N {
            let qvn = (qv + 1) % N;
            let va = v_arc(qv);
            let mut poles = Vec::with_capacity(9);
            for vb in va {
                for ua_pt in ua {
                    poles.push(aligned.transform([vb[0] * ua_pt[0], vb[0] * ua_pt[1], vb[1]])?);
                }
            }
            let surf = Surface::new(q_ax.clone(), q_ax.clone(), poles, weights.clone())?;

            let (sin_u, cos_u) = (qu as f64 * delta + half).sin_cos();
            let radial: Point =
                std::array::from_fn(|k| cos_u * aligned.x[k] + sin_u * aligned.y[k]);
            let (sin_v, cos_v) = (v_seam_rad + qv as f64 * delta + half).sin_cos();
            let outward: Point =
                std::array::from_fn(|k| cos_v * radial[k] + sin_v * placement.z[k]);
            max_dev = max_dev.max(certify_torus_patch(
                &surf,
                placement,
                major_radius_mm,
                minor_radius_mm,
                radial,
                outward,
            )?);

            let region = FreeTrimRegion::new(surf, rect_uv.clone(), vec![])?;
            let fid = alloc();
            face_sources.insert(
                fid,
                ExternalFaceProvenance::ChartSplit {
                    source_face_id: torus_face_id,
                    chart_index: (qu * N + qv) as u8,
                    chart_count: (N * N) as u8,
                },
            );
            sew_faces.push(NativeSewFace {
                id: fid,
                region,
                reversed: false,
                arcs: vec![
                    NativeSewArc {
                        edge_id: u_edges[qu][qv],
                        vertices: [verts[qu][qv], verts[qun][qv]],
                    },
                    NativeSewArc {
                        edge_id: v_edges[qun][qv],
                        vertices: [verts[qun][qv], verts[qun][qvn]],
                    },
                    NativeSewArc {
                        edge_id: u_edges[qu][qvn],
                        vertices: [verts[qun][qvn], verts[qu][qvn]],
                    },
                    NativeSewArc {
                        edge_id: v_edges[qu][qv],
                        vertices: [verts[qu][qvn], verts[qu][qv]],
                    },
                ],
            });
        }
    }

    let r = analytic.report();
    let provenance = ExternalEditableProvenance {
        source_solid_id: r.solid_id,
        source_shell_id: r.shell_id,
        source_kind: r.kind,
        face_sources,
        edge_sources,
        vertex_sources,
    };
    verify_and_finish(analytic, &sew_faces, provenance, max_dev)
}

impl StepFile {
    /// Admit an external CAD analytic solid and convert it into a real editable
    /// native `NativeHoledTrimShell` with explicit deterministic provenance.
    pub fn external_analytic_editable_shell(
        &self,
        solid_id: u64,
    ) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
        let analytic = self.external_analytic_solid(solid_id)?;
        analytic.to_editable_native_shell()
    }
}

#[cfg(test)]
mod support_certificate_tests {
    use super::*;
    #[test]
    fn full_support_bound_contains_dense_samples_and_detects_perturbed_control() {
        let frame = Placement {
            origin: [8., -5., 2.],
            x: [1., 0., 0.],
            y: [0., 1., 0.],
            z: [0., 0., 1.],
        };
        let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let q = 2.0_f64.sqrt() / 2.;
        let radius = 10.;
        let poles = vec![
            [18., -5., 2.],
            [18., 5., 2.],
            [8., 5., 2.],
            [18., -5., 6.],
            [18., 5., 6.],
            [8., 5., 6.],
        ];
        let weights = vec![1., q, 1., 1., q, 1.];
        let s = Surface::new(u.clone(), v.clone(), poles.clone(), weights.clone()).unwrap();
        let b = cylinder_support_bound(&s, &frame, radius).unwrap();
        assert!(b < 1e-10);
        let mut altered = poles;
        altered[4][0] += 2e-4;
        let s = Surface::new(u, v, altered, weights).unwrap();
        let b = cylinder_support_bound(&s, &frame, radius).unwrap();
        assert!(b > SUPPORT_TOL_MM);
        for i in 0..=200 {
            for j in 0..=20 {
                let p = s.jet_ordered(i as f64 / 200., j as f64 / 20., 0).unwrap()[0][0];
                let q = to_local(&frame, p);
                assert!((q[0].hypot(q[1]) - radius).abs() <= b);
            }
        }
    }
}

#[cfg(test)]
mod frustum_certificate_tests {
    use super::*;
    #[test]
    fn conic_tangent_certifies_real_angle_for_positive_negative_and_shallow_taper() {
        for angle in [-1.5f64, -0.41, -1e-12, 0., 1e-12, 0.41, 1.5] {
            let b = tangent_enclosure(angle).unwrap();
            assert!(
                b.lo <= angle.tan() && angle.tan() <= b.hi,
                "{angle}: {} {}",
                b.lo,
                b.hi
            );
            assert!(b.hi - b.lo < 1e-10);
        }
        assert!(tangent_enclosure(1.58).is_err());
    }
    #[test]
    fn ruled_conic_support_whole_chart_and_jacobian_reject_perturbation_and_apex() {
        let f = Placement {
            origin: [0., 0., 0.],
            x: [1., 0., 0.],
            y: [0., 1., 0.],
            z: [0., 0., 1.],
        };
        let u = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let v = Axis::new(1, vec![0., 0., 5., 5.]).unwrap();
        let w = 2.0_f64.sqrt() / 2.;
        let weights = vec![1., w, 1., 1., w, 1.];
        let angle = 0.5f64.atan();
        let p = vec![
            [10., 0., 0.],
            [10., 10., 0.],
            [0., 10., 0.],
            [12.5, 0., 5.],
            [12.5, 12.5, 5.],
            [0., 12.5, 5.],
        ];
        let s = Surface::new(u.clone(), v.clone(), p.clone(), weights.clone()).unwrap();
        let bound = frustum_support_bound(&s, &f, 10., angle).unwrap();
        assert!(bound < 1e-10, "{bound}");
        certify_ruled_jacobian(&s, f.origin, [1., 1., 0.]).unwrap();
        let mut changed = p.clone();
        changed[4][0] += 2e-4;
        let s = Surface::new(u.clone(), v.clone(), changed, weights.clone()).unwrap();
        let bound = frustum_support_bound(&s, &f, 10., angle).unwrap();
        assert!(bound > SUPPORT_TOL_MM);
        for i in 0..=100 {
            for j in 0..=20 {
                let p = s.jet_ordered(i as f64 / 100., j as f64 / 4., 0).unwrap()[0][0];
                assert!((p[0].hypot(p[1]) - (10. + 0.5 * p[2])).abs() <= bound)
            }
        }
        let mut collapsed = p;
        collapsed[3..].fill([0., 0., 5.]);
        let s = Surface::new(u, v, collapsed, weights).unwrap();
        assert!(certify_ruled_jacobian(&s, f.origin, [1., 1., 0.]).is_err());
    }
}

#[cfg(test)]
mod torus_certificate_tests {
    use super::*;
    #[test]
    fn torus_implicit_whole_bound_and_oriented_jacobian_detect_perturbation_and_collapse() {
        let f = Placement {
            origin: [0., 0., 0.],
            x: [1., 0., 0.],
            y: [0., 1., 0.],
            z: [0., 0., 1.],
        };
        let ax = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
        let d = std::f64::consts::PI / 4.;
        let w = (d / 2.).cos();
        let major = 40.;
        let minor = 12.;
        let mut p = Vec::new();
        let mut weights = Vec::new();
        for j in 0..3 {
            let v = j as f64 * d / 2.;
            let r = minor / if j == 1 { w } else { 1. };
            let rho = major + r * v.cos();
            for i in 0..3 {
                let u = i as f64 * d / 2.;
                let s = if i == 1 { w } else { 1. };
                p.push([rho * u.cos() / s, rho * u.sin() / s, r * v.sin()]);
                weights.push(s * if j == 1 { w } else { 1. });
            }
        }
        let mid = d / 2.;
        let radial = [mid.cos(), mid.sin(), 0.];
        let outward = [mid.cos() * mid.cos(), mid.cos() * mid.sin(), mid.sin()];
        let s = Surface::new(ax.clone(), ax.clone(), p.clone(), weights.clone()).unwrap();
        let bound = certify_torus_patch(&s, &f, major, minor, radial, outward).unwrap();
        assert!(bound < 1e-11, "whole bound {bound:.17e}");
        let mut altered = p.clone();
        altered[4][0] += 0.001;
        let s = Surface::new(ax.clone(), ax.clone(), altered, weights.clone()).unwrap();
        let bound = certify_torus_patch(&s, &f, major, minor, radial, outward).unwrap();
        assert!(bound > SUPPORT_TOL_MM);
        for i in 0..=100 {
            for j in 0..=100 {
                let p = s.jet_ordered(i as f64 / 100., j as f64 / 100., 0).unwrap()[0][0];
                let residual = ((p[0].hypot(p[1]) - major).hypot(p[2]) - minor).abs();
                assert!(residual <= bound);
            }
        }
        let collapsed = vec![[major + minor, 0., 0.]; 9];
        let s = Surface::new(ax.clone(), ax, collapsed, weights).unwrap();
        assert_eq!(
            certify_torus_patch(&s, &f, major, minor, radial, outward).unwrap_err(),
            ExternalEditableBridgeError::Geometry(Error::Singular)
        );
    }
}
