//! Additive conversion from admitted external CAD analytic B-rep solids to
//! real editable native `NativeHoledTrimShell`s with explicit deterministic
//! source provenance.
//!
//! Supported exact families:
//! - `ExternalAnalyticSolidKind::ConvexPlanar`: 1-to-1 face, edge, and vertex
//!   identity preservation using exact degree-1x1 bilinear planar NURBS supports
//!   and linear UV trim loops.
//! - `ExternalAnalyticSolidKind::Cylinder`: exact 4-quarter rational NURBS
//!   cylinder patches (weight `1/sqrt(2)`, zero approximation) plus 2 planar
//!   caps trimmed by 4 rational quarter-circle UV arcs, with explicit
//!   many-to-one / split provenance from the original periodic STEP face,
//!   closed circle edges, seam edge, and vertices.
//!
//! Unsupported families (`ConeFrustum`, `PointedCone`) return a typed refusal
//! (`ExternalEditableBridgeError::UnsupportedSolidKind`). No fitting, no mesh
//! approximation, and no mutation of existing STEP or Boolean behavior.

use super::external_analytic::{
    BlindCylPocket, CounterboreThroughHole, CylThroughHole, ExternalAnalyticSolid,
    ExternalAnalyticSolidKind, PlanarCountersunkPrismData, PlanarFaceLoops,
    PlanarSteppedPocketPrismData, SolidGeometry,
};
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

        // Independently verify exact plane support across a 5x5 UV grid.
        for iu in 0..=4 {
            let u = u_min + (u_max - u_min) * (iu as f64 / 4.0);
            for iv in 0..=4 {
                let v = v_min + (v_max - v_min) * (iv as f64 / 4.0);
                let p = surface.jet_ordered(u, v, 0)?[0][0];
                let d = dot(sub(p, plane.origin), plane.z).abs();
                max_dev = max_dev.max(d);
            }
        }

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
    let mut next_id = max_src;
    let mut alloc = || -> Result<u64, ExternalEditableBridgeError> {
        next_id = next_id.checked_add(1).ok_or(Error::InvalidInput)?;
        Ok(next_id)
    };

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();

    // 8 exact 45-degree rational circular octants (zero approximation, mid weight cos(pi/8))
    // so unmodified export_edited_shell certifies <= 1e-6 mm on industrial-scale radii.
    const N: usize = 8;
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
        bot_verts[i] = alloc()?;
        top_verts[i] = alloc()?;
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
        bot_arcs[q] = alloc()?;
        top_arcs[q] = alloc()?;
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
            seam_edges[q] = alloc()?;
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

        // Independently verify exact cylinder radius across 5x5 grid.
        for iu in 0..=4 {
            let u = iu as f64 / 4.0;
            for iv in 0..=4 {
                let v = z0_mm + (z1_mm - z0_mm) * (iv as f64 / 4.0);
                let p = surf.jet_ordered(u, v, 0)?[0][0];
                let l = to_local(&aligned, p);
                let r_err = (l[0].hypot(l[1]) - radius_mm).abs();
                max_dev = max_dev.max(r_err);
            }
        }

        let loop_uv = vec![
            uv_line([0.0, z0_mm], [1.0, z0_mm])?,
            uv_line([1.0, z0_mm], [1.0, z1_mm])?,
            uv_line([1.0, z1_mm], [0.0, z1_mm])?,
            uv_line([0.0, z1_mm], [0.0, z0_mm])?,
        ];
        let region = FreeTrimRegion::new(surf, loop_uv, vec![])?;
        let fid = alloc()?;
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
    let (sa, ca) = semi_angle_rad.sin_cos();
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
    let mut next_id = max_src;
    let mut alloc = || -> Result<u64, ExternalEditableBridgeError> {
        next_id = next_id.checked_add(1).ok_or(Error::InvalidInput)?;
        Ok(next_id)
    };

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();

    // 8 exact 45-degree rational ruled conical octants (zero fitting/approximation;
    // mid weight cos(pi/8) shared by bottom & top circle arcs cancels identically in v).
    const N: usize = 8;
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
        bot_verts[i] = alloc()?;
        top_verts[i] = alloc()?;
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
        bot_arcs[q] = alloc()?;
        top_arcs[q] = alloc()?;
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
            seam_edges[q] = alloc()?;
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

        // Independently verify exact conical surface support and outward unit normal on 5x5 grid.
        for iu in 0..=4 {
            let u = iu as f64 / 4.0;
            for iv in 0..=4 {
                let v = z0_mm + (z1_mm - z0_mm) * (iv as f64 / 4.0);
                let jet = surf.jet_ordered(u, v, 1)?;
                let p = jet[0][0];
                let l = to_local(&aligned, p);
                let r = l[0].hypot(l[1]);
                let r_expected = radius0_mm + l[2] * slope;
                let r_err = (r - r_expected).abs();
                let z_err = (l[2] - v).abs();
                max_dev = max_dev.max(r_err).max(z_err);

                let du = jet[1][0];
                let dv = jet[0][1];
                let n = [
                    du[1] * dv[2] - du[2] * dv[1],
                    du[2] * dv[0] - du[0] * dv[2],
                    du[0] * dv[1] - du[1] * dv[0],
                ];
                let n_len = dot(n, n).sqrt();
                if !n_len.is_finite() || n_len <= 0.0 || r <= 1e-12 {
                    return Err(Error::Singular.into());
                }
                let nu = [n[0] / n_len, n[1] / n_len, n[2] / n_len];
                let n_local = [dot(nu, aligned.x), dot(nu, aligned.y), dot(nu, aligned.z)];
                let expected_n = [(l[0] / r) * ca, (l[1] / r) * ca, -sa];
                if dot(n_local, expected_n) < 1.0 - 1e-9 {
                    return Err(ExternalEditableBridgeError::SupportDeviation);
                }
            }
        }

        let loop_uv = vec![
            uv_line([0.0, z0_mm], [1.0, z0_mm])?,
            uv_line([1.0, z0_mm], [1.0, z1_mm])?,
            uv_line([1.0, z1_mm], [0.0, z1_mm])?,
            uv_line([0.0, z1_mm], [0.0, z0_mm])?,
        ];
        let region = FreeTrimRegion::new(surf, loop_uv, vec![])?;
        let fid = alloc()?;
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
            SolidGeometry::Sphere {
                placement,
                radius_mm,
                sphere_face_id,
                meridian_seam_edge_id,
                south_pole_vertex_id,
                north_pole_vertex_id,
                u_seam_rad,
            } => bridge_sphere(
                self,
                placement,
                *radius_mm,
                *sphere_face_id,
                *meridian_seam_edge_id,
                *south_pole_vertex_id,
                *north_pole_vertex_id,
                *u_seam_rad,
            ),
            SolidGeometry::GeneralPlanar {
                vertex_ids,
                vertices,
                faces,
            } => bridge_general_planar(self, vertex_ids, vertices, faces),
            SolidGeometry::PlanarCylHoledPrism(data) => bridge_planar_cyl_holed_prism(
                self,
                &data.frame,
                data.height_mm,
                data.bot_face_id,
                data.top_face_id,
                &data.vertex_ids,
                &data.vertices,
                &data.bot_outer_v,
                &data.bot_outer_e,
                &data.top_outer_v,
                &data.top_outer_e,
                &data.side_walls,
                &data.holes,
            ),
            SolidGeometry::PlanarSteppedPocketPrism(data) => {
                bridge_planar_stepped_pocket_prism(self, data)
            }
            SolidGeometry::PlanarCountersunkPrism(data) => {
                bridge_planar_countersunk_prism(self, data)
            }
        }
    }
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
    let mut next_id = max_src;
    let mut alloc = || -> Result<u64, ExternalEditableBridgeError> {
        next_id = next_id.checked_add(1).ok_or(Error::InvalidInput)?;
        Ok(next_id)
    };

    const N: usize = 8;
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
                let vid = alloc()?;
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
            let ue = alloc()?;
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
            let ve = alloc()?;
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

            // Independently verify exact torus surface & outward unit normal on 3x3 grid per patch.
            for iu in 0..=2 {
                let u = iu as f64 / 2.0;
                for iv in 0..=2 {
                    let v = iv as f64 / 2.0;
                    let jet = surf.jet_ordered(u, v, 1)?;
                    let l = to_local(&aligned, jet[0][0]);
                    let rho = l[0].hypot(l[1]);
                    let dev = ((rho - major_radius_mm).hypot(l[2]) - minor_radius_mm).abs();
                    max_dev = max_dev.max(dev);

                    let du = jet[1][0];
                    let dv = jet[0][1];
                    let n = [
                        du[1] * dv[2] - du[2] * dv[1],
                        du[2] * dv[0] - du[0] * dv[2],
                        du[0] * dv[1] - du[1] * dv[0],
                    ];
                    let n_len = dot(n, n).sqrt();
                    if !n_len.is_finite() || n_len <= 0.0 || rho <= 1e-12 {
                        return Err(Error::Singular.into());
                    }
                    let nu = [n[0] / n_len, n[1] / n_len, n[2] / n_len];
                    let n_local = [dot(nu, aligned.x), dot(nu, aligned.y), dot(nu, aligned.z)];
                    let exp_raw = [
                        (rho - major_radius_mm) * (l[0] / rho),
                        (rho - major_radius_mm) * (l[1] / rho),
                        l[2],
                    ];
                    let exp_len = dot(exp_raw, exp_raw).sqrt();
                    let exp_n = [
                        exp_raw[0] / exp_len,
                        exp_raw[1] / exp_len,
                        exp_raw[2] / exp_len,
                    ];
                    if dot(n_local, exp_n) < 1.0 - 1e-9 {
                        return Err(ExternalEditableBridgeError::SupportDeviation);
                    }
                }
            }

            let region = FreeTrimRegion::new(surf, rect_uv.clone(), vec![])?;
            let fid = alloc()?;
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

#[allow(clippy::too_many_arguments)]
fn bridge_sphere(
    analytic: &ExternalAnalyticSolid,
    placement: &Placement,
    radius_mm: f64,
    sphere_face_id: u64,
    meridian_seam_edge_id: u64,
    south_pole_vertex_id: u64,
    north_pole_vertex_id: u64,
    u_seam_rad: f64,
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    if !radius_mm.is_finite() || radius_mm <= 1e-6 {
        return Err(Error::InvalidInput.into());
    }

    // Align local frame e0 to the external meridian seam azimuth u_seam_rad.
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
        sphere_face_id,
        meridian_seam_edge_id,
        south_pole_vertex_id,
        north_pole_vertex_id,
    ]
    .into_iter()
    .max()
    .unwrap_or(0);
    let mut next_id = max_src;
    let mut alloc = || -> Result<u64, ExternalEditableBridgeError> {
        next_id = next_id.checked_add(1).ok_or(Error::InvalidInput)?;
        Ok(next_id)
    };

    const N: usize = 8;
    let delta = std::f64::consts::TAU / N as f64;
    let half = 0.5 * delta;
    let w_mid = half.cos();

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();

    // 3 latitude rings x 8 vertices = 24 vertices (rings: -pi/4, 0, +pi/4).
    // Column qu == 0 lies directly on the external meridian seam edge.
    let mut lat_verts = [[0u64; N]; 3];
    let mut face_v_idx = 0u8;
    for (ring, row) in lat_verts.iter_mut().enumerate() {
        for (qu, slot) in row.iter_mut().enumerate() {
            let vid = alloc()?;
            *slot = vid;
            if qu == 0 {
                vertex_sources.insert(
                    vid,
                    ExternalVertexProvenance::ChartSplitOnEdge {
                        source_edge_id: meridian_seam_edge_id,
                        split_index: ring as u8,
                    },
                );
            } else {
                vertex_sources.insert(
                    vid,
                    ExternalVertexProvenance::ChartSplitOnFace {
                        source_face_id: sphere_face_id,
                        split_index: face_v_idx,
                    },
                );
                face_v_idx += 1;
            }
        }
    }

    // 24 latitude arcs + 16 meridian arcs = 40 edges.
    let mut lat_edges = [[0u64; N]; 3];
    let mut mer_edges = [[0u64; N]; 2];
    let mut face_e_idx = 0u8;
    for row in &mut lat_edges {
        for slot in row.iter_mut() {
            let eid = alloc()?;
            *slot = eid;
            edge_sources.insert(
                eid,
                ExternalEdgeProvenance::ChartSplitOnFace {
                    source_face_id: sphere_face_id,
                    seam_index: face_e_idx,
                },
            );
            face_e_idx += 1;
        }
    }
    for (band, row) in mer_edges.iter_mut().enumerate() {
        for (qu, slot) in row.iter_mut().enumerate() {
            let eid = alloc()?;
            *slot = eid;
            if qu == 0 {
                edge_sources.insert(
                    eid,
                    ExternalEdgeProvenance::SplitFromEdge {
                        source_edge_id: meridian_seam_edge_id,
                        segment_index: band as u8,
                        segment_count: 2,
                    },
                );
            } else {
                edge_sources.insert(
                    eid,
                    ExternalEdgeProvenance::ChartSplitOnFace {
                        source_face_id: sphere_face_id,
                        seam_index: face_e_idx,
                    },
                );
                face_e_idx += 1;
            }
        }
    }

    let u_unit_pts: [[f64; 2]; N] = std::array::from_fn(|q| {
        if q == 0 {
            [1.0, 0.0]
        } else {
            let (s, c) = (q as f64 * delta).sin_cos();
            [c, s]
        }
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

    // Exact latitude arcs for band 0 ([-pi/4, 0]) and band 1 ([0, +pi/4]).
    let c45 = std::f64::consts::FRAC_1_SQRT_2;
    let phi_pts: [[f64; 2]; 3] = [
        [radius_mm * c45, -radius_mm * c45],
        [radius_mm, 0.0],
        [radius_mm * c45, radius_mm * c45],
    ];
    let phi_arc = |band: usize| -> [[f64; 2]; 3] {
        let phm = if band == 0 { -half } else { half };
        let (sm, cm) = phm.sin_cos();
        let r_corner = radius_mm / w_mid;
        [
            phi_pts[band],
            [r_corner * cm, r_corner * sm],
            phi_pts[band + 1],
        ]
    };

    let q_ax = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
    let w1 = [1.0, w_mid, 1.0];
    let mut zone_weights = Vec::with_capacity(9);
    for wb in w1 {
        for wa in w1 {
            zone_weights.push(wa * wb);
        }
    }
    let rect_uv = vec![
        uv_line([0.0, 0.0], [1.0, 0.0])?,
        uv_line([1.0, 0.0], [1.0, 1.0])?,
        uv_line([1.0, 1.0], [0.0, 1.0])?,
        uv_line([0.0, 1.0], [0.0, 0.0])?,
    ];

    let check_sphere_surface = |surf: &Surface,
                                reversed: bool,
                                max_dev: &mut f64|
     -> Result<(), ExternalEditableBridgeError> {
        let (ua, va) = surf.axes();
        let [u0, u1] = ua.domain();
        let [v0, v1] = va.domain();
        let sign = if reversed { -1.0 } else { 1.0 };
        for iu in 0..=4 {
            let u = u0 + (u1 - u0) * (iu as f64 / 4.0);
            for iv in 0..=4 {
                let v = v0 + (v1 - v0) * (iv as f64 / 4.0);
                let jet = surf.jet_ordered(u, v, 1)?;
                let p = jet[0][0];
                let d = sub(p, aligned.origin);
                let r = dot(d, d).sqrt();
                *max_dev = (*max_dev).max((r - radius_mm).abs());

                let du = jet[1][0];
                let dv = jet[0][1];
                let n = [
                    du[1] * dv[2] - du[2] * dv[1],
                    du[2] * dv[0] - du[0] * dv[2],
                    du[0] * dv[1] - du[1] * dv[0],
                ];
                let scale = dot(du, du).sqrt() * dot(dv, dv).sqrt();
                let area = dot(n, n).sqrt();
                if !scale.is_finite()
                    || !area.is_finite()
                    || scale <= 0.0
                    || area / scale < 1.0 - 1e-9
                    || r <= 1e-12
                {
                    return Err(Error::Singular.into());
                }
                let nu = [sign * n[0] / area, sign * n[1] / area, sign * n[2] / area];
                let rad_u = [d[0] / r, d[1] / r, d[2] / r];
                if dot(nu, rad_u) < 1.0 - 1e-9 {
                    return Err(ExternalEditableBridgeError::SupportDeviation);
                }
            }
        }
        Ok(())
    };

    let mut sew_faces = Vec::with_capacity(18);
    let mut max_dev = 0.0_f64;
    let mut chart_idx = 0u8;

    // 16 exact 45x45 biquadratic rational zone patches covering phi in [-pi/4, +pi/4].
    for band in 0..2 {
        let pa = phi_arc(band);
        for qu in 0..N {
            let qun = (qu + 1) % N;
            let ua = u_arc(qu);
            let mut poles = Vec::with_capacity(9);
            for pb in pa {
                for ua_pt in ua {
                    poles.push(aligned.transform([pb[0] * ua_pt[0], pb[0] * ua_pt[1], pb[1]])?);
                }
            }
            let surf = Surface::new(q_ax.clone(), q_ax.clone(), poles, zone_weights.clone())?;
            check_sphere_surface(&surf, false, &mut max_dev)?;
            let region = FreeTrimRegion::new(surf, rect_uv.clone(), vec![])?;
            let fid = alloc()?;
            face_sources.insert(
                fid,
                ExternalFaceProvenance::ChartSplit {
                    source_face_id: sphere_face_id,
                    chart_index: chart_idx,
                    chart_count: 18,
                },
            );
            chart_idx += 1;
            sew_faces.push(NativeSewFace {
                id: fid,
                region,
                reversed: false,
                arcs: vec![
                    NativeSewArc {
                        edge_id: lat_edges[band][qu],
                        vertices: [lat_verts[band][qu], lat_verts[band][qun]],
                    },
                    NativeSewArc {
                        edge_id: mer_edges[band][qun],
                        vertices: [lat_verts[band][qun], lat_verts[band + 1][qun]],
                    },
                    NativeSewArc {
                        edge_id: lat_edges[band + 1][qu],
                        vertices: [lat_verts[band + 1][qun], lat_verts[band + 1][qu]],
                    },
                    NativeSewArc {
                        edge_id: mer_edges[band][qu],
                        vertices: [lat_verts[band + 1][qu], lat_verts[band][qu]],
                    },
                ],
            });
        }
    }

    // Exact inverse stereographic biquadratic rational NURBS polar cap on [-L, L]^2,
    // trimmed by exact circle u^2 + v^2 = (sqrt(2) - 1)^2 (latitude +-pi/4).
    // Conformal everywhere (|du x dv| / (|du| |dv|) == 1.0, including at both poles (0, 0)).
    let l_dom = 0.5_f64;
    let l2 = l_dom * l_dom;
    let cap_ax = Axis::new(2, vec![-l_dom, -l_dom, -l_dom, l_dom, l_dom, l_dom])?;
    let alpha = [-1.0_f64, 0.0, 1.0];
    let beta = [1.0_f64, -1.0, 1.0];
    let r_cap_uv = std::f64::consts::SQRT_2 - 1.0;

    let make_stereographic_cap = |z_sign: f64| -> Result<Surface, ExternalEditableBridgeError> {
        let mut poles = Vec::with_capacity(9);
        let mut weights = Vec::with_capacity(9);
        for b in 0..3 {
            for a in 0..3 {
                let w = 1.0 + l2 * (beta[a] + beta[b]);
                let x = 2.0 * radius_mm * l_dom * alpha[a] / w;
                let y = 2.0 * radius_mm * l_dom * alpha[b] / w;
                let z = z_sign * radius_mm * (1.0 - l2 * (beta[a] + beta[b])) / w;
                poles.push(aligned.transform([x, y, z])?);
                weights.push(w);
            }
        }
        Ok(Surface::new(
            cap_ax.clone(),
            cap_ax.clone(),
            poles,
            weights,
        )?)
    };

    let make_cap_trim = || -> Result<Vec<UvCurve>, ExternalEditableBridgeError> {
        let mut out = Vec::with_capacity(N);
        for q in 0..N {
            let ua = u_arc(q);
            let pts = ua
                .into_iter()
                .map(|p| [r_cap_uv * p[0], r_cap_uv * p[1]])
                .collect();
            out.push(UvCurve::new(q_ax.clone(), pts, vec![1.0, w_mid, 1.0])?);
        }
        Ok(out)
    };

    // North polar cap (z >= +R/sqrt(2), reversed = false, outward normal = +Z at (0, 0)).
    let north_surf = make_stereographic_cap(1.0)?;
    check_sphere_surface(&north_surf, false, &mut max_dev)?;
    let north_region = FreeTrimRegion::new(north_surf, make_cap_trim()?, vec![])?;
    let north_fid = alloc()?;
    face_sources.insert(
        north_fid,
        ExternalFaceProvenance::ChartSplit {
            source_face_id: sphere_face_id,
            chart_index: chart_idx,
            chart_count: 18,
        },
    );
    chart_idx += 1;
    sew_faces.push(NativeSewFace {
        id: north_fid,
        region: north_region,
        reversed: false,
        arcs: (0..N)
            .map(|q| NativeSewArc {
                edge_id: lat_edges[2][q],
                vertices: [lat_verts[2][q], lat_verts[2][(q + 1) % N]],
            })
            .collect(),
    });

    // South polar cap (z <= -R/sqrt(2), reversed = true, outward normal = -Z at (0, 0)).
    let south_surf = make_stereographic_cap(-1.0)?;
    check_sphere_surface(&south_surf, true, &mut max_dev)?;
    let south_region = FreeTrimRegion::new(south_surf, make_cap_trim()?, vec![])?;
    let south_fid = alloc()?;
    face_sources.insert(
        south_fid,
        ExternalFaceProvenance::ChartSplit {
            source_face_id: sphere_face_id,
            chart_index: chart_idx,
            chart_count: 18,
        },
    );
    sew_faces.push(NativeSewFace {
        id: south_fid,
        region: south_region,
        reversed: true,
        arcs: (0..N)
            .map(|q| NativeSewArc {
                edge_id: lat_edges[0][q],
                vertices: [lat_verts[0][q], lat_verts[0][(q + 1) % N]],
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

fn bridge_general_planar(
    analytic: &ExternalAnalyticSolid,
    vertex_ids: &[u64],
    vertices: &[Point],
    faces: &[PlanarFaceLoops],
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();
    for &vid in vertex_ids {
        vertex_sources.insert(vid, ExternalVertexProvenance::Exact(vid));
    }

    let mut sew_faces = Vec::with_capacity(faces.len());
    let mut max_dev = 0.0_f64;

    for f in faces {
        if f.vertex_loops.is_empty() || f.vertex_loops.len() != f.edge_loops.len() {
            return Err(Error::InvalidInput.into());
        }
        let mut u_min = f64::INFINITY;
        let mut u_max = f64::NEG_INFINITY;
        let mut v_min = f64::INFINITY;
        let mut v_max = f64::NEG_INFINITY;
        let mut uv_loops: Vec<Vec<[f64; 2]>> = Vec::with_capacity(f.vertex_loops.len());

        for vloop in &f.vertex_loops {
            let mut uvs = Vec::with_capacity(vloop.len());
            for &vi in vloop {
                let l = to_local(&f.plane, vertices[vi]);
                max_dev = max_dev.max(l[2].abs());
                u_min = u_min.min(l[0]);
                u_max = u_max.max(l[0]);
                v_min = v_min.min(l[1]);
                v_max = v_max.max(l[1]);
                uvs.push([l[0], l[1]]);
            }
            uv_loops.push(uvs);
        }

        // Pad bilinear planar surface UV domain slightly to avoid 1-ULP boundary overshoot
        // while keeping the exact affine plane S(u, v) = origin + u*x + v*y.
        let du_pad = ((u_max - u_min) * 0.01).max(1.0);
        let dv_pad = ((v_max - v_min) * 0.01).max(1.0);
        let surface = bilinear_plane_surface(
            &f.plane,
            u_min - du_pad,
            u_max + du_pad,
            v_min - dv_pad,
            v_max + dv_pad,
        )?;

        let reversed = !f.same_sense;
        let mut ring_curves: Vec<Vec<UvCurve>> = Vec::with_capacity(uv_loops.len());
        let mut arcs: Vec<NativeSewArc> = Vec::new();

        for (li, (uvs, (vloop, eloop))) in uv_loops
            .iter()
            .zip(f.vertex_loops.iter().zip(f.edge_loops.iter()))
            .enumerate()
        {
            let n = uvs.len();
            if n < 3 || eloop.len() != n {
                return Err(Error::InvalidInput.into());
            }
            let mut curves = Vec::with_capacity(n);
            if !reversed {
                for i in 0..n {
                    let j = (i + 1) % n;
                    curves.push(uv_line(uvs[i], uvs[j])?);
                    let eid = eloop[i];
                    edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                    arcs.push(NativeSewArc {
                        edge_id: eid,
                        vertices: [vertex_ids[vloop[i]], vertex_ids[vloop[j]]],
                    });
                }
            } else {
                // Reverse UV loop traversal so FreeTrimRegion sees CCW outer + CW holes in (u, v);
                // NativeSewFace.reversed = true flips the oriented edges and normal back to -plane.z.
                for step in 0..n {
                    let i = (n - step) % n;
                    let j = (i + n - 1) % n;
                    curves.push(uv_line(uvs[i], uvs[j])?);
                    let eid = eloop[j];
                    edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                    arcs.push(NativeSewArc {
                        edge_id: eid,
                        vertices: [vertex_ids[vloop[i]], vertex_ids[vloop[j]]],
                    });
                }
            }
            // Verify sampled edge lifts match the exact plane within tolerance.
            if li == 0 {
                for c in &curves {
                    let uv = c.jet(0.5)?[0];
                    let p = surface.jet_ordered(uv[0], uv[1], 0)?[0][0];
                    max_dev = max_dev.max(to_local(&f.plane, p)[2].abs());
                }
            }
            ring_curves.push(curves);
        }

        let outer = ring_curves.remove(0);
        let region = FreeTrimRegion::new(surface, outer, ring_curves)?;
        face_sources.insert(f.face_id, ExternalFaceProvenance::Exact(f.face_id));
        sew_faces.push(NativeSewFace {
            id: f.face_id,
            region,
            reversed,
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
fn bridge_planar_cyl_holed_prism(
    analytic: &ExternalAnalyticSolid,
    frame: &Placement,
    height_mm: f64,
    bot_face_id: u64,
    top_face_id: u64,
    vertex_ids: &[u64],
    vertices: &[Point],
    bot_outer_v: &[usize],
    bot_outer_e: &[u64],
    top_outer_v: &[usize],
    top_outer_e: &[u64],
    side_walls: &[PlanarFaceLoops],
    holes: &[CylThroughHole],
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    if !height_mm.is_finite() || height_mm <= 1e-6 || holes.is_empty() {
        return Err(Error::InvalidInput.into());
    }

    // Compute collision-free deterministic ID base above all original STEP IDs.
    let mut max_src = analytic
        .report()
        .solid_id
        .max(analytic.report().shell_id)
        .max(bot_face_id)
        .max(top_face_id);
    for &id in vertex_ids
        .iter()
        .chain(bot_outer_e.iter())
        .chain(top_outer_e.iter())
    {
        max_src = max_src.max(id);
    }
    for sw in side_walls {
        max_src = max_src.max(sw.face_id);
        for el in &sw.edge_loops {
            for &id in el {
                max_src = max_src.max(id);
            }
        }
    }
    for h in holes {
        for id in [
            h.cyl_face_id,
            h.bot_circle_edge_id,
            h.top_circle_edge_id,
            h.seam_edge_id,
            h.bot_vertex_id,
            h.top_vertex_id,
        ] {
            max_src = max_src.max(id);
        }
    }
    let mut next_id = max_src;
    let mut alloc = || -> Result<u64, ExternalEditableBridgeError> {
        next_id = next_id.checked_add(1).ok_or(Error::InvalidInput)?;
        Ok(next_id)
    };

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();
    for &vid in vertex_ids {
        vertex_sources.insert(vid, ExternalVertexProvenance::Exact(vid));
    }

    const N: usize = 8;
    let delta = std::f64::consts::TAU / N as f64;
    let half = 0.5 * delta;
    let w_mid = half.cos();
    let u_ax = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
    let v_ax = Axis::new(1, vec![0.0, 0.0, height_mm, height_mm])?;

    let mut sew_faces = Vec::with_capacity(2 + side_walls.len() + N * holes.len());
    let mut max_dev = 0.0_f64;

    // 1. Build 8 exact rational octant-cylinder patches (reversed = true -> inward hole normal)
    //    and exact CW cap-hole UV loops for every cylindrical through-hole.
    let mut bot_hole_uv_loops: Vec<Vec<UvCurve>> = Vec::with_capacity(holes.len());
    let mut bot_hole_arcs: Vec<NativeSewArc> = Vec::with_capacity(N * holes.len());
    let mut top_hole_uv_loops: Vec<Vec<UvCurve>> = Vec::with_capacity(holes.len());
    let mut top_hole_arcs: Vec<NativeSewArc> = Vec::with_capacity(N * holes.len());

    for h in holes {
        let r = h.radius_mm;
        let r_corner = r / w_mid;
        let [cx, cy] = h.center_2d;

        let mut bot_verts = [0u64; N];
        let mut top_verts = [0u64; N];
        bot_verts[0] = h.bot_vertex_id;
        top_verts[0] = h.top_vertex_id;
        vertex_sources.insert(
            h.bot_vertex_id,
            ExternalVertexProvenance::Exact(h.bot_vertex_id),
        );
        vertex_sources.insert(
            h.top_vertex_id,
            ExternalVertexProvenance::Exact(h.top_vertex_id),
        );
        for i in 1..N {
            bot_verts[i] = alloc()?;
            top_verts[i] = alloc()?;
            vertex_sources.insert(
                bot_verts[i],
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: h.bot_circle_edge_id,
                    split_index: i as u8,
                },
            );
            vertex_sources.insert(
                top_verts[i],
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: h.top_circle_edge_id,
                    split_index: i as u8,
                },
            );
        }

        let mut bot_arcs = [0u64; N];
        let mut top_arcs = [0u64; N];
        let mut seam_edges = [0u64; N];
        seam_edges[0] = h.seam_edge_id;
        edge_sources.insert(
            h.seam_edge_id,
            ExternalEdgeProvenance::Exact(h.seam_edge_id),
        );
        for q in 0..N {
            bot_arcs[q] = alloc()?;
            top_arcs[q] = alloc()?;
            edge_sources.insert(
                bot_arcs[q],
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: h.bot_circle_edge_id,
                    segment_index: q as u8,
                    segment_count: N as u8,
                },
            );
            edge_sources.insert(
                top_arcs[q],
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: h.top_circle_edge_id,
                    segment_index: q as u8,
                    segment_count: N as u8,
                },
            );
            if q > 0 {
                seam_edges[q] = alloc()?;
                edge_sources.insert(
                    seam_edges[q],
                    ExternalEdgeProvenance::ChartSplitOnFace {
                        source_face_id: h.cyl_face_id,
                        seam_index: q as u8,
                    },
                );
            }
        }

        // Bitwise-identical periodic wraparound points in frame (x, y) around (cx, cy).
        let ring_pts: [[f64; 2]; N] = std::array::from_fn(|q| {
            let ang = h.seam_azimuth_rad + q as f64 * delta;
            let (s, c) = ang.sin_cos();
            [cx + r * c, cy + r * s]
        });
        let arc_ring = |q: usize| -> [[f64; 2]; 3] {
            let thm = h.seam_azimuth_rad + q as f64 * delta + half;
            let (sm, cm) = thm.sin_cos();
            [
                ring_pts[q],
                [cx + r_corner * cm, cy + r_corner * sm],
                ring_pts[(q + 1) % N],
            ]
        };

        // 8 exact rational cylindrical octants with reversed = true (inward hole normal -r).
        for q in 0..N {
            let qn = (q + 1) % N;
            let ring = arc_ring(q);
            let mut poles = Vec::with_capacity(6);
            for z in [0.0, height_mm] {
                for pt in ring {
                    poles.push(frame.transform([pt[0], pt[1], z])?);
                }
            }
            let surf = Surface::new(
                u_ax.clone(),
                v_ax.clone(),
                poles,
                vec![1.0, w_mid, 1.0, 1.0, w_mid, 1.0],
            )?;
            for iu in 0..=4 {
                let u = iu as f64 / 4.0;
                for iv in 0..=4 {
                    let v = height_mm * (iv as f64 / 4.0);
                    let p = surf.jet_ordered(u, v, 0)?[0][0];
                    let l = to_local(frame, p);
                    let r_err = ((l[0] - cx).hypot(l[1] - cy) - r).abs();
                    max_dev = max_dev.max(r_err);
                }
            }
            let loop_uv = vec![
                uv_line([0.0, 0.0], [1.0, 0.0])?,
                uv_line([1.0, 0.0], [1.0, height_mm])?,
                uv_line([1.0, height_mm], [0.0, height_mm])?,
                uv_line([0.0, height_mm], [0.0, 0.0])?,
            ];
            let region = FreeTrimRegion::new(surf, loop_uv, vec![])?;
            let fid = alloc()?;
            face_sources.insert(
                fid,
                ExternalFaceProvenance::ChartSplit {
                    source_face_id: h.cyl_face_id,
                    chart_index: q as u8,
                    chart_count: N as u8,
                },
            );
            sew_faces.push(NativeSewFace {
                id: fid,
                region,
                reversed: true,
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

        // Exact CW circular UV hole loop in frame (x, y) for both top and bottom caps.
        let mut bot_cw = Vec::with_capacity(N);
        let mut top_cw = Vec::with_capacity(N);
        for step in 0..N {
            let q = N - 1 - step;
            let qn = (q + 1) % N;
            let ring = arc_ring(q);
            let rev_pts = vec![ring[2], ring[1], ring[0]];
            let c = UvCurve::new(u_ax.clone(), rev_pts, vec![1.0, w_mid, 1.0])?;
            bot_cw.push(c.clone());
            top_cw.push(c);
            bot_hole_arcs.push(NativeSewArc {
                edge_id: bot_arcs[q],
                vertices: [bot_verts[qn], bot_verts[q]],
            });
            top_hole_arcs.push(NativeSewArc {
                edge_id: top_arcs[q],
                vertices: [top_verts[qn], top_verts[q]],
            });
        }
        bot_hole_uv_loops.push(bot_cw);
        top_hole_uv_loops.push(top_cw);
    }

    // 2. Build both holed planar caps on exact bilinear planes aligned to `frame`.
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for &p in vertices {
        let l = to_local(frame, p);
        u_min = u_min.min(l[0]);
        u_max = u_max.max(l[0]);
        v_min = v_min.min(l[1]);
        v_max = v_max.max(l[1]);
    }
    let du_pad = ((u_max - u_min) * 0.01).max(1.0);
    let dv_pad = ((v_max - v_min) * 0.01).max(1.0);

    // Bottom cap (z = 0, reversed = true -> outward normal -frame.z).
    {
        let surf = bilinear_plane_surface(
            frame,
            u_min - du_pad,
            u_max + du_pad,
            v_min - dv_pad,
            v_max + dv_pad,
        )?;
        let n = bot_outer_v.len();
        let uvs: Vec<[f64; 2]> = bot_outer_v
            .iter()
            .map(|&vi| {
                let l = to_local(frame, vertices[vi]);
                [l[0], l[1]]
            })
            .collect();
        let mut outer_curves = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n + bot_hole_arcs.len());
        // Reverse bot_outer_v (CW around +Z) to CCW in frame (x, y); reversed = true flips arcs back.
        for step in 0..n {
            let i = (n - step) % n;
            let j = (i + n - 1) % n;
            outer_curves.push(uv_line(uvs[i], uvs[j])?);
            let eid = bot_outer_e[j];
            edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
            arcs.push(NativeSewArc {
                edge_id: eid,
                vertices: [vertex_ids[bot_outer_v[i]], vertex_ids[bot_outer_v[j]]],
            });
        }
        arcs.extend(bot_hole_arcs);
        let region = FreeTrimRegion::new(surf, outer_curves, bot_hole_uv_loops)?;
        face_sources.insert(bot_face_id, ExternalFaceProvenance::Exact(bot_face_id));
        sew_faces.push(NativeSewFace {
            id: bot_face_id,
            region,
            reversed: true,
            arcs,
        });
    }

    // Top cap (z = height_mm, reversed = false -> outward normal +frame.z).
    {
        let top_frame = Placement {
            origin: frame.transform([0.0, 0.0, height_mm])?,
            ..*frame
        };
        let surf = bilinear_plane_surface(
            &top_frame,
            u_min - du_pad,
            u_max + du_pad,
            v_min - dv_pad,
            v_max + dv_pad,
        )?;
        let n = top_outer_v.len();
        let uvs: Vec<[f64; 2]> = top_outer_v
            .iter()
            .map(|&vi| {
                let l = to_local(&top_frame, vertices[vi]);
                [l[0], l[1]]
            })
            .collect();
        let mut outer_curves = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n + top_hole_arcs.len());
        for i in 0..n {
            let j = (i + 1) % n;
            outer_curves.push(uv_line(uvs[i], uvs[j])?);
            let eid = top_outer_e[i];
            edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
            arcs.push(NativeSewArc {
                edge_id: eid,
                vertices: [vertex_ids[top_outer_v[i]], vertex_ids[top_outer_v[j]]],
            });
        }
        arcs.extend(top_hole_arcs);
        let region = FreeTrimRegion::new(surf, outer_curves, top_hole_uv_loops)?;
        face_sources.insert(top_face_id, ExternalFaceProvenance::Exact(top_face_id));
        sew_faces.push(NativeSewFace {
            id: top_face_id,
            region,
            reversed: false,
            arcs,
        });
    }

    // 3. Build all M straight planar side wall faces 1-to-1.
    for f in side_walls {
        let vloop = &f.vertex_loops[0];
        let eloop = &f.edge_loops[0];
        let n = vloop.len();
        let mut wu_min = f64::INFINITY;
        let mut wu_max = f64::NEG_INFINITY;
        let mut wv_min = f64::INFINITY;
        let mut wv_max = f64::NEG_INFINITY;
        let mut uvs = Vec::with_capacity(n);
        for &vi in vloop {
            let l = to_local(&f.plane, vertices[vi]);
            max_dev = max_dev.max(l[2].abs());
            wu_min = wu_min.min(l[0]);
            wu_max = wu_max.max(l[0]);
            wv_min = wv_min.min(l[1]);
            wv_max = wv_max.max(l[1]);
            uvs.push([l[0], l[1]]);
        }
        let wdu = ((wu_max - wu_min) * 0.01).max(1.0);
        let wdv = ((wv_max - wv_min) * 0.01).max(1.0);
        let surface = bilinear_plane_surface(
            &f.plane,
            wu_min - wdu,
            wu_max + wdu,
            wv_min - wdv,
            wv_max + wdv,
        )?;
        let reversed = !f.same_sense;
        let mut curves = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n);
        if !reversed {
            for i in 0..n {
                let j = (i + 1) % n;
                curves.push(uv_line(uvs[i], uvs[j])?);
                let eid = eloop[i];
                edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                arcs.push(NativeSewArc {
                    edge_id: eid,
                    vertices: [vertex_ids[vloop[i]], vertex_ids[vloop[j]]],
                });
            }
        } else {
            for step in 0..n {
                let i = (n - step) % n;
                let j = (i + n - 1) % n;
                curves.push(uv_line(uvs[i], uvs[j])?);
                let eid = eloop[j];
                edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                arcs.push(NativeSewArc {
                    edge_id: eid,
                    vertices: [vertex_ids[vloop[i]], vertex_ids[vloop[j]]],
                });
            }
        }
        let region = FreeTrimRegion::new(surface, curves, vec![])?;
        face_sources.insert(f.face_id, ExternalFaceProvenance::Exact(f.face_id));
        sew_faces.push(NativeSewFace {
            id: f.face_id,
            region,
            reversed,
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

fn bridge_planar_stepped_pocket_prism(
    analytic: &ExternalAnalyticSolid,
    data: &PlanarSteppedPocketPrismData,
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    let frame = &data.frame;
    let height_mm = data.height_mm;
    let pockets: &[BlindCylPocket] = &data.pockets;
    let counterbores: &[CounterboreThroughHole] = &data.counterbores;
    if !height_mm.is_finite()
        || height_mm <= 1e-6
        || (pockets.is_empty() && counterbores.is_empty())
    {
        return Err(Error::InvalidInput.into());
    }

    // Compute collision-free deterministic ID base above all original STEP IDs.
    let mut max_src = analytic
        .report()
        .solid_id
        .max(analytic.report().shell_id)
        .max(data.bot_face_id)
        .max(data.top_face_id);
    for &id in data
        .vertex_ids
        .iter()
        .chain(data.bot_outer_e.iter())
        .chain(data.top_outer_e.iter())
    {
        max_src = max_src.max(id);
    }
    for sw in &data.side_walls {
        max_src = max_src.max(sw.face_id);
        for el in &sw.edge_loops {
            for &id in el {
                max_src = max_src.max(id);
            }
        }
    }
    for pk in pockets {
        for id in [
            pk.cyl_face_id,
            pk.floor_face_id,
            pk.bot_circle_edge_id,
            pk.top_circle_edge_id,
            pk.seam_edge_id,
            pk.bot_vertex_id,
            pk.top_vertex_id,
        ] {
            max_src = max_src.max(id);
        }
    }
    for cb in counterbores {
        for id in [
            cb.bore_cyl_face_id,
            cb.pilot_cyl_face_id,
            cb.shoulder_face_id,
            cb.bore_bot_circle_edge_id,
            cb.bore_top_circle_edge_id,
            cb.bore_seam_edge_id,
            cb.bore_bot_vertex_id,
            cb.bore_top_vertex_id,
            cb.pilot_bot_circle_edge_id,
            cb.pilot_top_circle_edge_id,
            cb.pilot_seam_edge_id,
            cb.pilot_bot_vertex_id,
            cb.pilot_top_vertex_id,
        ] {
            max_src = max_src.max(id);
        }
    }
    let mut next_id = max_src;
    let mut alloc = || -> Result<u64, ExternalEditableBridgeError> {
        next_id = next_id.checked_add(1).ok_or(Error::InvalidInput)?;
        Ok(next_id)
    };

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();
    for &vid in &data.vertex_ids {
        vertex_sources.insert(vid, ExternalVertexProvenance::Exact(vid));
    }

    const N: usize = 8;
    let delta = std::f64::consts::TAU / N as f64;
    let half = 0.5 * delta;
    let w_mid = half.cos();
    let u_ax = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;

    let cyl_total = pockets.len() + 2 * counterbores.len();
    let mut sew_faces = Vec::with_capacity(
        2 + data.side_walls.len() + pockets.len() + counterbores.len() + N * cyl_total,
    );
    let mut max_dev = 0.0_f64;

    struct InternalCylBuilt {
        bot_verts: [u64; N],
        top_verts: [u64; N],
        bot_arcs: [u64; N],
        top_arcs: [u64; N],
        ring_ccw: Vec<UvCurve>,
        ring_cw: Vec<UvCurve>,
    }

    #[allow(clippy::too_many_arguments)]
    let mut build_internal_cyl = |cyl_face_id: u64,
                                  center_2d: [f64; 2],
                                  r: f64,
                                  z_lo: f64,
                                  z_hi: f64,
                                  seam_az: f64,
                                  bot_circle_edge_id: u64,
                                  top_circle_edge_id: u64,
                                  seam_edge_id: u64,
                                  bot_vertex_id: u64,
                                  top_vertex_id: u64,
                                  sew_faces: &mut Vec<NativeSewFace>,
                                  face_sources: &mut BTreeMap<u64, ExternalFaceProvenance>,
                                  max_dev: &mut f64|
     -> Result<InternalCylBuilt, ExternalEditableBridgeError> {
        let dz = z_hi - z_lo;
        let v_ax = Axis::new(1, vec![0.0, 0.0, dz, dz])?;
        let r_corner = r / w_mid;
        let [cx, cy] = center_2d;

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
            bot_verts[i] = alloc()?;
            top_verts[i] = alloc()?;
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
            bot_arcs[q] = alloc()?;
            top_arcs[q] = alloc()?;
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
                seam_edges[q] = alloc()?;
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
            let ang = seam_az + q as f64 * delta;
            let (s, c) = ang.sin_cos();
            [cx + r * c, cy + r * s]
        });
        let arc_ring = |q: usize| -> [[f64; 2]; 3] {
            let thm = seam_az + q as f64 * delta + half;
            let (sm, cm) = thm.sin_cos();
            [
                ring_pts[q],
                [cx + r_corner * cm, cy + r_corner * sm],
                ring_pts[(q + 1) % N],
            ]
        };

        let mut ring_ccw = Vec::with_capacity(N);
        let mut ring_cw = Vec::with_capacity(N);
        for q in 0..N {
            let qn = (q + 1) % N;
            let ring = arc_ring(q);
            ring_ccw.push(UvCurve::new(
                u_ax.clone(),
                vec![ring[0], ring[1], ring[2]],
                vec![1.0, w_mid, 1.0],
            )?);
            let mut poles = Vec::with_capacity(6);
            for z in [z_lo, z_hi] {
                for pt in ring {
                    poles.push(frame.transform([pt[0], pt[1], z])?);
                }
            }
            let surf = Surface::new(
                u_ax.clone(),
                v_ax.clone(),
                poles,
                vec![1.0, w_mid, 1.0, 1.0, w_mid, 1.0],
            )?;
            for iu in 0..=4 {
                let u = iu as f64 / 4.0;
                for iv in 0..=4 {
                    let v = dz * (iv as f64 / 4.0);
                    let p = surf.jet_ordered(u, v, 0)?[0][0];
                    let l = to_local(frame, p);
                    let r_err = ((l[0] - cx).hypot(l[1] - cy) - r).abs();
                    *max_dev = (*max_dev).max(r_err);
                }
            }
            let loop_uv = vec![
                uv_line([0.0, 0.0], [1.0, 0.0])?,
                uv_line([1.0, 0.0], [1.0, dz])?,
                uv_line([1.0, dz], [0.0, dz])?,
                uv_line([0.0, dz], [0.0, 0.0])?,
            ];
            let region = FreeTrimRegion::new(surf, loop_uv, vec![])?;
            let fid = alloc()?;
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
                reversed: true,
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
        for step in 0..N {
            let q = N - 1 - step;
            let ring = arc_ring(q);
            ring_cw.push(UvCurve::new(
                u_ax.clone(),
                vec![ring[2], ring[1], ring[0]],
                vec![1.0, w_mid, 1.0],
            )?);
        }
        Ok(InternalCylBuilt {
            bot_verts,
            top_verts,
            bot_arcs,
            top_arcs,
            ring_ccw,
            ring_cw,
        })
    };

    let mut bot_hole_uv_loops: Vec<Vec<UvCurve>> = Vec::new();
    let mut bot_hole_arcs: Vec<NativeSewArc> = Vec::new();
    let mut top_hole_uv_loops: Vec<Vec<UvCurve>> = Vec::new();
    let mut top_hole_arcs: Vec<NativeSewArc> = Vec::new();

    // 1. Build blind pockets: 8 octant cylinder faces + 1 exact circular floor disk face.
    for pk in pockets {
        let (z_lo, z_hi, z_fl) = if pk.from_top {
            (height_mm - pk.depth_mm, height_mm, height_mm - pk.depth_mm)
        } else {
            (0.0, pk.depth_mm, pk.depth_mm)
        };
        let built = build_internal_cyl(
            pk.cyl_face_id,
            pk.center_2d,
            pk.radius_mm,
            z_lo,
            z_hi,
            pk.seam_azimuth_rad,
            pk.bot_circle_edge_id,
            pk.top_circle_edge_id,
            pk.seam_edge_id,
            pk.bot_vertex_id,
            pk.top_vertex_id,
            &mut sew_faces,
            &mut face_sources,
            &mut max_dev,
        )?;
        let pad = (pk.radius_mm * 0.1).max(1.0);
        let fl_frame = Placement {
            origin: frame.transform([0.0, 0.0, z_fl])?,
            ..*frame
        };
        let fl_surf = bilinear_plane_surface(
            &fl_frame,
            pk.center_2d[0] - pk.radius_mm - pad,
            pk.center_2d[0] + pk.radius_mm + pad,
            pk.center_2d[1] - pk.radius_mm - pad,
            pk.center_2d[1] + pk.radius_mm + pad,
        )?;
        let fl_region = FreeTrimRegion::new(fl_surf, built.ring_ccw, vec![])?;
        let fl_arcs: Vec<NativeSewArc> = if pk.from_top {
            for step in 0..N {
                let q = N - 1 - step;
                let qn = (q + 1) % N;
                top_hole_arcs.push(NativeSewArc {
                    edge_id: built.top_arcs[q],
                    vertices: [built.top_verts[qn], built.top_verts[q]],
                });
            }
            top_hole_uv_loops.push(built.ring_cw);
            (0..N)
                .map(|q| NativeSewArc {
                    edge_id: built.bot_arcs[q],
                    vertices: [built.bot_verts[q], built.bot_verts[(q + 1) % N]],
                })
                .collect()
        } else {
            for step in 0..N {
                let q = N - 1 - step;
                let qn = (q + 1) % N;
                bot_hole_arcs.push(NativeSewArc {
                    edge_id: built.bot_arcs[q],
                    vertices: [built.bot_verts[qn], built.bot_verts[q]],
                });
            }
            bot_hole_uv_loops.push(built.ring_cw);
            (0..N)
                .map(|q| NativeSewArc {
                    edge_id: built.top_arcs[q],
                    vertices: [built.top_verts[q], built.top_verts[(q + 1) % N]],
                })
                .collect()
        };
        face_sources.insert(
            pk.floor_face_id,
            ExternalFaceProvenance::Exact(pk.floor_face_id),
        );
        sew_faces.push(NativeSewFace {
            id: pk.floor_face_id,
            region: fl_region,
            reversed: !pk.from_top,
            arcs: fl_arcs,
        });
    }

    // 2. Build counterbores: 8 bore octants + 8 pilot octants + 1 exact annular shoulder face.
    for cb in counterbores {
        let z_step = if cb.from_top {
            height_mm - cb.bore_depth_mm
        } else {
            cb.bore_depth_mm
        };
        let (zb0, zb1, zp0, zp1) = if cb.from_top {
            (z_step, height_mm, 0.0, z_step)
        } else {
            (0.0, z_step, z_step, height_mm)
        };
        let bore = build_internal_cyl(
            cb.bore_cyl_face_id,
            cb.center_2d,
            cb.r_bore_mm,
            zb0,
            zb1,
            cb.bore_seam_azimuth_rad,
            cb.bore_bot_circle_edge_id,
            cb.bore_top_circle_edge_id,
            cb.bore_seam_edge_id,
            cb.bore_bot_vertex_id,
            cb.bore_top_vertex_id,
            &mut sew_faces,
            &mut face_sources,
            &mut max_dev,
        )?;
        let pilot = build_internal_cyl(
            cb.pilot_cyl_face_id,
            cb.center_2d,
            cb.r_pilot_mm,
            zp0,
            zp1,
            cb.pilot_seam_azimuth_rad,
            cb.pilot_bot_circle_edge_id,
            cb.pilot_top_circle_edge_id,
            cb.pilot_seam_edge_id,
            cb.pilot_bot_vertex_id,
            cb.pilot_top_vertex_id,
            &mut sew_faces,
            &mut face_sources,
            &mut max_dev,
        )?;
        let pad = (cb.r_bore_mm * 0.1).max(1.0);
        let sh_frame = Placement {
            origin: frame.transform([0.0, 0.0, z_step])?,
            ..*frame
        };
        let sh_surf = bilinear_plane_surface(
            &sh_frame,
            cb.center_2d[0] - cb.r_bore_mm - pad,
            cb.center_2d[0] + cb.r_bore_mm + pad,
            cb.center_2d[1] - cb.r_bore_mm - pad,
            cb.center_2d[1] + cb.r_bore_mm + pad,
        )?;
        let mut sh_arcs = Vec::with_capacity(2 * N);
        if cb.from_top {
            for step in 0..N {
                let q = N - 1 - step;
                let qn = (q + 1) % N;
                top_hole_arcs.push(NativeSewArc {
                    edge_id: bore.top_arcs[q],
                    vertices: [bore.top_verts[qn], bore.top_verts[q]],
                });
                bot_hole_arcs.push(NativeSewArc {
                    edge_id: pilot.bot_arcs[q],
                    vertices: [pilot.bot_verts[qn], pilot.bot_verts[q]],
                });
            }
            top_hole_uv_loops.push(bore.ring_cw);
            bot_hole_uv_loops.push(pilot.ring_cw.clone());
            for q in 0..N {
                sh_arcs.push(NativeSewArc {
                    edge_id: bore.bot_arcs[q],
                    vertices: [bore.bot_verts[q], bore.bot_verts[(q + 1) % N]],
                });
            }
            for step in 0..N {
                let q = N - 1 - step;
                let qn = (q + 1) % N;
                sh_arcs.push(NativeSewArc {
                    edge_id: pilot.top_arcs[q],
                    vertices: [pilot.top_verts[qn], pilot.top_verts[q]],
                });
            }
        } else {
            for step in 0..N {
                let q = N - 1 - step;
                let qn = (q + 1) % N;
                bot_hole_arcs.push(NativeSewArc {
                    edge_id: bore.bot_arcs[q],
                    vertices: [bore.bot_verts[qn], bore.bot_verts[q]],
                });
                top_hole_arcs.push(NativeSewArc {
                    edge_id: pilot.top_arcs[q],
                    vertices: [pilot.top_verts[qn], pilot.top_verts[q]],
                });
            }
            bot_hole_uv_loops.push(bore.ring_cw);
            top_hole_uv_loops.push(pilot.ring_cw.clone());
            for q in 0..N {
                sh_arcs.push(NativeSewArc {
                    edge_id: bore.top_arcs[q],
                    vertices: [bore.top_verts[q], bore.top_verts[(q + 1) % N]],
                });
            }
            for step in 0..N {
                let q = N - 1 - step;
                let qn = (q + 1) % N;
                sh_arcs.push(NativeSewArc {
                    edge_id: pilot.bot_arcs[q],
                    vertices: [pilot.bot_verts[qn], pilot.bot_verts[q]],
                });
            }
        }
        let sh_region = FreeTrimRegion::new(sh_surf, bore.ring_ccw, vec![pilot.ring_cw])?;
        face_sources.insert(
            cb.shoulder_face_id,
            ExternalFaceProvenance::Exact(cb.shoulder_face_id),
        );
        sew_faces.push(NativeSewFace {
            id: cb.shoulder_face_id,
            region: sh_region,
            reversed: !cb.from_top,
            arcs: sh_arcs,
        });
    }

    // 3. Build bottom and top planar caps on exact bilinear planes aligned to `frame`.
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for &p in &data.vertices {
        let l = to_local(frame, p);
        u_min = u_min.min(l[0]);
        u_max = u_max.max(l[0]);
        v_min = v_min.min(l[1]);
        v_max = v_max.max(l[1]);
    }
    let du_pad = ((u_max - u_min) * 0.01).max(1.0);
    let dv_pad = ((v_max - v_min) * 0.01).max(1.0);

    // Bottom cap (z = 0, reversed = true -> outward normal -frame.z).
    {
        let surf = bilinear_plane_surface(
            frame,
            u_min - du_pad,
            u_max + du_pad,
            v_min - dv_pad,
            v_max + dv_pad,
        )?;
        let n = data.bot_outer_v.len();
        let uvs: Vec<[f64; 2]> = data
            .bot_outer_v
            .iter()
            .map(|&vi| {
                let l = to_local(frame, data.vertices[vi]);
                [l[0], l[1]]
            })
            .collect();
        let mut outer_curves = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n + bot_hole_arcs.len());
        for step in 0..n {
            let i = (n - step) % n;
            let j = (i + n - 1) % n;
            outer_curves.push(uv_line(uvs[i], uvs[j])?);
            let eid = data.bot_outer_e[j];
            edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
            arcs.push(NativeSewArc {
                edge_id: eid,
                vertices: [
                    data.vertex_ids[data.bot_outer_v[i]],
                    data.vertex_ids[data.bot_outer_v[j]],
                ],
            });
        }
        arcs.extend(bot_hole_arcs);
        let region = FreeTrimRegion::new(surf, outer_curves, bot_hole_uv_loops)?;
        face_sources.insert(
            data.bot_face_id,
            ExternalFaceProvenance::Exact(data.bot_face_id),
        );
        sew_faces.push(NativeSewFace {
            id: data.bot_face_id,
            region,
            reversed: true,
            arcs,
        });
    }

    // Top cap (z = height_mm, reversed = false -> outward normal +frame.z).
    {
        let top_frame = Placement {
            origin: frame.transform([0.0, 0.0, height_mm])?,
            ..*frame
        };
        let surf = bilinear_plane_surface(
            &top_frame,
            u_min - du_pad,
            u_max + du_pad,
            v_min - dv_pad,
            v_max + dv_pad,
        )?;
        let n = data.top_outer_v.len();
        let uvs: Vec<[f64; 2]> = data
            .top_outer_v
            .iter()
            .map(|&vi| {
                let l = to_local(&top_frame, data.vertices[vi]);
                [l[0], l[1]]
            })
            .collect();
        let mut outer_curves = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n + top_hole_arcs.len());
        for i in 0..n {
            let j = (i + 1) % n;
            outer_curves.push(uv_line(uvs[i], uvs[j])?);
            let eid = data.top_outer_e[i];
            edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
            arcs.push(NativeSewArc {
                edge_id: eid,
                vertices: [
                    data.vertex_ids[data.top_outer_v[i]],
                    data.vertex_ids[data.top_outer_v[j]],
                ],
            });
        }
        arcs.extend(top_hole_arcs);
        let region = FreeTrimRegion::new(surf, outer_curves, top_hole_uv_loops)?;
        face_sources.insert(
            data.top_face_id,
            ExternalFaceProvenance::Exact(data.top_face_id),
        );
        sew_faces.push(NativeSewFace {
            id: data.top_face_id,
            region,
            reversed: false,
            arcs,
        });
    }

    // 4. Build all M straight planar side wall faces 1-to-1.
    for f in &data.side_walls {
        let vloop = &f.vertex_loops[0];
        let eloop = &f.edge_loops[0];
        let n = vloop.len();
        let mut wu_min = f64::INFINITY;
        let mut wu_max = f64::NEG_INFINITY;
        let mut wv_min = f64::INFINITY;
        let mut wv_max = f64::NEG_INFINITY;
        let mut uvs = Vec::with_capacity(n);
        for &vi in vloop {
            let l = to_local(&f.plane, data.vertices[vi]);
            max_dev = max_dev.max(l[2].abs());
            wu_min = wu_min.min(l[0]);
            wu_max = wu_max.max(l[0]);
            wv_min = wv_min.min(l[1]);
            wv_max = wv_max.max(l[1]);
            uvs.push([l[0], l[1]]);
        }
        let wdu = ((wu_max - wu_min) * 0.01).max(1.0);
        let wdv = ((wv_max - wv_min) * 0.01).max(1.0);
        let surface = bilinear_plane_surface(
            &f.plane,
            wu_min - wdu,
            wu_max + wdu,
            wv_min - wdv,
            wv_max + wdv,
        )?;
        let reversed = !f.same_sense;
        let mut curves = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n);
        if !reversed {
            for i in 0..n {
                let j = (i + 1) % n;
                curves.push(uv_line(uvs[i], uvs[j])?);
                let eid = eloop[i];
                edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                arcs.push(NativeSewArc {
                    edge_id: eid,
                    vertices: [data.vertex_ids[vloop[i]], data.vertex_ids[vloop[j]]],
                });
            }
        } else {
            for step in 0..n {
                let i = (n - step) % n;
                let j = (i + n - 1) % n;
                curves.push(uv_line(uvs[i], uvs[j])?);
                let eid = eloop[j];
                edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                arcs.push(NativeSewArc {
                    edge_id: eid,
                    vertices: [data.vertex_ids[vloop[i]], data.vertex_ids[vloop[j]]],
                });
            }
        }
        let region = FreeTrimRegion::new(surface, curves, vec![])?;
        face_sources.insert(f.face_id, ExternalFaceProvenance::Exact(f.face_id));
        sew_faces.push(NativeSewFace {
            id: f.face_id,
            region,
            reversed,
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

fn bridge_planar_countersunk_prism(
    analytic: &ExternalAnalyticSolid,
    data: &PlanarCountersunkPrismData,
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    let frame = &data.frame;
    let height_mm = data.height_mm;
    let holes = &data.holes;
    if !height_mm.is_finite() || height_mm <= 1e-6 || holes.is_empty() {
        return Err(Error::InvalidInput.into());
    }

    // Compute collision-free deterministic ID base above all original STEP IDs.
    let mut max_src = analytic
        .report()
        .solid_id
        .max(analytic.report().shell_id)
        .max(data.bot_face_id)
        .max(data.top_face_id);
    for &id in data
        .vertex_ids
        .iter()
        .chain(data.bot_outer_e.iter())
        .chain(data.top_outer_e.iter())
    {
        max_src = max_src.max(id);
    }
    for sw in &data.side_walls {
        max_src = max_src.max(sw.face_id);
        for el in &sw.edge_loops {
            for &id in el {
                max_src = max_src.max(id);
            }
        }
    }
    for h in holes {
        for id in [
            h.cone_face_id,
            h.cyl_face_id,
            h.bot_circle_edge_id,
            h.trans_circle_edge_id,
            h.top_circle_edge_id,
            h.cone_seam_edge_id,
            h.cyl_seam_edge_id,
            h.bot_vertex_id,
            h.trans_vertex_id,
            h.top_vertex_id,
        ] {
            max_src = max_src.max(id);
        }
    }
    let mut next_id = max_src;
    let mut alloc = || -> Result<u64, ExternalEditableBridgeError> {
        next_id = next_id.checked_add(1).ok_or(Error::InvalidInput)?;
        Ok(next_id)
    };

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();
    for &vid in &data.vertex_ids {
        vertex_sources.insert(vid, ExternalVertexProvenance::Exact(vid));
    }

    const N: usize = 8;
    let delta = std::f64::consts::TAU / N as f64;
    let half = 0.5 * delta;
    let w_mid = half.cos();
    let u_ax = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;

    let mut sew_faces = Vec::with_capacity(2 + data.side_walls.len() + 2 * N * holes.len());
    let mut max_dev = 0.0_f64;

    let mut bot_hole_uv_loops: Vec<Vec<UvCurve>> = Vec::with_capacity(holes.len());
    let mut bot_hole_arcs: Vec<NativeSewArc> = Vec::with_capacity(N * holes.len());
    let mut top_hole_uv_loops: Vec<Vec<UvCurve>> = Vec::with_capacity(holes.len());
    let mut top_hole_arcs: Vec<NativeSewArc> = Vec::with_capacity(N * holes.len());

    // 1. Build exact 8-octant rational ruled conical & cylindrical hole walls + CW cap loops.
    for h in holes {
        let z_step = if h.from_top {
            height_mm - h.cs_depth_mm
        } else {
            h.cs_depth_mm
        };
        let (r_bot, r_top, lower_fid, upper_fid, lower_seam_id, upper_seam_id) = if h.from_top {
            (
                h.r_pilot_mm,
                h.r_outer_mm,
                h.cyl_face_id,
                h.cone_face_id,
                h.cyl_seam_edge_id,
                h.cone_seam_edge_id,
            )
        } else {
            (
                h.r_outer_mm,
                h.r_pilot_mm,
                h.cone_face_id,
                h.cyl_face_id,
                h.cone_seam_edge_id,
                h.cyl_seam_edge_id,
            )
        };
        let [cx, cy] = h.center_2d;

        // Verify reconstructed 3D seam vertex positions match original STEP source vertices
        // within SUPPORT_TOL_MM before issuing Exact vertex/edge provenance.
        let (s0, c0) = h.seam_azimuth_rad.sin_cos();
        let rec_bot = frame.transform([cx + r_bot * c0, cy + r_bot * s0, 0.0])?;
        let rec_trans =
            frame.transform([cx + h.r_pilot_mm * c0, cy + h.r_pilot_mm * s0, z_step])?;
        let rec_top = frame.transform([cx + r_top * c0, cy + r_top * s0, height_mm])?;
        for (rec, orig) in [
            (rec_bot, h.bot_vertex_pt),
            (rec_trans, h.trans_vertex_pt),
            (rec_top, h.top_vertex_pt),
        ] {
            let d = distance(rec, orig);
            if !d.is_finite() || d > SUPPORT_TOL_MM {
                return Err(ExternalEditableBridgeError::SupportDeviation);
            }
            max_dev = max_dev.max(d);
        }

        let mut bot_verts = [0u64; N];
        let mut trans_verts = [0u64; N];
        let mut top_verts = [0u64; N];
        bot_verts[0] = h.bot_vertex_id;
        trans_verts[0] = h.trans_vertex_id;
        top_verts[0] = h.top_vertex_id;
        vertex_sources.insert(
            h.bot_vertex_id,
            ExternalVertexProvenance::Exact(h.bot_vertex_id),
        );
        vertex_sources.insert(
            h.trans_vertex_id,
            ExternalVertexProvenance::Exact(h.trans_vertex_id),
        );
        vertex_sources.insert(
            h.top_vertex_id,
            ExternalVertexProvenance::Exact(h.top_vertex_id),
        );
        for i in 1..N {
            bot_verts[i] = alloc()?;
            trans_verts[i] = alloc()?;
            top_verts[i] = alloc()?;
            vertex_sources.insert(
                bot_verts[i],
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: h.bot_circle_edge_id,
                    split_index: i as u8,
                },
            );
            vertex_sources.insert(
                trans_verts[i],
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: h.trans_circle_edge_id,
                    split_index: i as u8,
                },
            );
            vertex_sources.insert(
                top_verts[i],
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: h.top_circle_edge_id,
                    split_index: i as u8,
                },
            );
        }

        let mut bot_arcs = [0u64; N];
        let mut trans_arcs = [0u64; N];
        let mut top_arcs = [0u64; N];
        let mut lower_seams = [0u64; N];
        let mut upper_seams = [0u64; N];
        lower_seams[0] = lower_seam_id;
        upper_seams[0] = upper_seam_id;
        edge_sources.insert(lower_seam_id, ExternalEdgeProvenance::Exact(lower_seam_id));
        edge_sources.insert(upper_seam_id, ExternalEdgeProvenance::Exact(upper_seam_id));
        for q in 0..N {
            bot_arcs[q] = alloc()?;
            trans_arcs[q] = alloc()?;
            top_arcs[q] = alloc()?;
            edge_sources.insert(
                bot_arcs[q],
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: h.bot_circle_edge_id,
                    segment_index: q as u8,
                    segment_count: N as u8,
                },
            );
            edge_sources.insert(
                trans_arcs[q],
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: h.trans_circle_edge_id,
                    segment_index: q as u8,
                    segment_count: N as u8,
                },
            );
            edge_sources.insert(
                top_arcs[q],
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: h.top_circle_edge_id,
                    segment_index: q as u8,
                    segment_count: N as u8,
                },
            );
            if q > 0 {
                lower_seams[q] = alloc()?;
                upper_seams[q] = alloc()?;
                edge_sources.insert(
                    lower_seams[q],
                    ExternalEdgeProvenance::ChartSplitOnFace {
                        source_face_id: lower_fid,
                        seam_index: q as u8,
                    },
                );
                edge_sources.insert(
                    upper_seams[q],
                    ExternalEdgeProvenance::ChartSplitOnFace {
                        source_face_id: upper_fid,
                        seam_index: q as u8,
                    },
                );
            }
        }

        let unit_pts: [[f64; 2]; N] = std::array::from_fn(|q| {
            let ang = h.seam_azimuth_rad + q as f64 * delta;
            let (s, c) = ang.sin_cos();
            [c, s]
        });
        let arc_ring = |r: f64, q: usize| -> [[f64; 2]; 3] {
            let thm = h.seam_azimuth_rad + q as f64 * delta + half;
            let (sm, cm) = thm.sin_cos();
            let r_corner = r / w_mid;
            let p0 = unit_pts[q];
            let p1 = unit_pts[(q + 1) % N];
            [
                [cx + r * p0[0], cy + r * p0[1]],
                [cx + r_corner * cm, cy + r_corner * sm],
                [cx + r * p1[0], cy + r * p1[1]],
            ]
        };

        // Helper to emit 8 exact rational ruled octants (either conical frustum or cylinder)
        // with reversed = true (inward hole normal) and 5x5 support check.
        #[allow(clippy::too_many_arguments)]
        let mut emit_ruled_band = |src_fid: u64,
                                   z_lo: f64,
                                   z_hi: f64,
                                   r_lo: f64,
                                   r_hi: f64,
                                   lo_verts: &[u64; N],
                                   hi_verts: &[u64; N],
                                   lo_arcs: &[u64; N],
                                   hi_arcs: &[u64; N],
                                   seams: &[u64; N]|
         -> Result<(), ExternalEditableBridgeError> {
            let dz = z_hi - z_lo;
            let v_ax = Axis::new(1, vec![0.0, 0.0, dz, dz])?;
            for q in 0..N {
                let qn = (q + 1) % N;
                let lo_ring = arc_ring(r_lo, q);
                let hi_ring = arc_ring(r_hi, q);
                let mut poles = Vec::with_capacity(6);
                for pt in lo_ring {
                    poles.push(frame.transform([pt[0], pt[1], z_lo])?);
                }
                for pt in hi_ring {
                    poles.push(frame.transform([pt[0], pt[1], z_hi])?);
                }
                let surf = Surface::new(
                    u_ax.clone(),
                    v_ax.clone(),
                    poles,
                    vec![1.0, w_mid, 1.0, 1.0, w_mid, 1.0],
                )?;
                for iu in 0..=4 {
                    let u = iu as f64 / 4.0;
                    for iv in 0..=4 {
                        let t = iv as f64 / 4.0;
                        let v = dz * t;
                        let p = surf.jet_ordered(u, v, 0)?[0][0];
                        let l = to_local(frame, p);
                        let r_expected = r_lo + (r_hi - r_lo) * t;
                        let r_err = ((l[0] - cx).hypot(l[1] - cy) - r_expected).abs();
                        let z_err = (l[2] - (z_lo + v)).abs();
                        max_dev = max_dev.max(r_err).max(z_err);
                    }
                }
                let loop_uv = vec![
                    uv_line([0.0, 0.0], [1.0, 0.0])?,
                    uv_line([1.0, 0.0], [1.0, dz])?,
                    uv_line([1.0, dz], [0.0, dz])?,
                    uv_line([0.0, dz], [0.0, 0.0])?,
                ];
                let region = FreeTrimRegion::new(surf, loop_uv, vec![])?;
                let fid = alloc()?;
                face_sources.insert(
                    fid,
                    ExternalFaceProvenance::ChartSplit {
                        source_face_id: src_fid,
                        chart_index: q as u8,
                        chart_count: N as u8,
                    },
                );
                sew_faces.push(NativeSewFace {
                    id: fid,
                    region,
                    reversed: true,
                    arcs: vec![
                        NativeSewArc {
                            edge_id: lo_arcs[q],
                            vertices: [lo_verts[q], lo_verts[qn]],
                        },
                        NativeSewArc {
                            edge_id: seams[qn],
                            vertices: [lo_verts[qn], hi_verts[qn]],
                        },
                        NativeSewArc {
                            edge_id: hi_arcs[q],
                            vertices: [hi_verts[qn], hi_verts[q]],
                        },
                        NativeSewArc {
                            edge_id: seams[q],
                            vertices: [hi_verts[q], lo_verts[q]],
                        },
                    ],
                });
            }
            Ok(())
        };

        // Lower band [0, z_step] (r_bot -> r_pilot)
        emit_ruled_band(
            lower_fid,
            0.0,
            z_step,
            r_bot,
            h.r_pilot_mm,
            &bot_verts,
            &trans_verts,
            &bot_arcs,
            &trans_arcs,
            &lower_seams,
        )?;
        // Upper band [z_step, height_mm] (r_pilot -> r_top)
        emit_ruled_band(
            upper_fid,
            z_step,
            height_mm,
            h.r_pilot_mm,
            r_top,
            &trans_verts,
            &top_verts,
            &trans_arcs,
            &top_arcs,
            &upper_seams,
        )?;

        // Exact CW circular UV hole loops on bottom cap (r_bot) and top cap (r_top).
        let mut bot_cw = Vec::with_capacity(N);
        let mut top_cw = Vec::with_capacity(N);
        for step in 0..N {
            let q = N - 1 - step;
            let qn = (q + 1) % N;
            let b_ring = arc_ring(r_bot, q);
            let t_ring = arc_ring(r_top, q);
            bot_cw.push(UvCurve::new(
                u_ax.clone(),
                vec![b_ring[2], b_ring[1], b_ring[0]],
                vec![1.0, w_mid, 1.0],
            )?);
            top_cw.push(UvCurve::new(
                u_ax.clone(),
                vec![t_ring[2], t_ring[1], t_ring[0]],
                vec![1.0, w_mid, 1.0],
            )?);
            bot_hole_arcs.push(NativeSewArc {
                edge_id: bot_arcs[q],
                vertices: [bot_verts[qn], bot_verts[q]],
            });
            top_hole_arcs.push(NativeSewArc {
                edge_id: top_arcs[q],
                vertices: [top_verts[qn], top_verts[q]],
            });
        }
        bot_hole_uv_loops.push(bot_cw);
        top_hole_uv_loops.push(top_cw);
    }

    // 2. Build both holed planar caps on exact bilinear planes aligned to `frame`.
    let mut u_min = f64::INFINITY;
    let mut u_max = f64::NEG_INFINITY;
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for &p in &data.vertices {
        let l = to_local(frame, p);
        u_min = u_min.min(l[0]);
        u_max = u_max.max(l[0]);
        v_min = v_min.min(l[1]);
        v_max = v_max.max(l[1]);
    }
    let du_pad = ((u_max - u_min) * 0.01).max(1.0);
    let dv_pad = ((v_max - v_min) * 0.01).max(1.0);

    // Bottom cap (z = 0, reversed = true -> outward normal -frame.z).
    {
        let surf = bilinear_plane_surface(
            frame,
            u_min - du_pad,
            u_max + du_pad,
            v_min - dv_pad,
            v_max + dv_pad,
        )?;
        let n = data.bot_outer_v.len();
        let uvs: Vec<[f64; 2]> = data
            .bot_outer_v
            .iter()
            .map(|&vi| {
                let l = to_local(frame, data.vertices[vi]);
                [l[0], l[1]]
            })
            .collect();
        let mut outer_curves = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n + bot_hole_arcs.len());
        for step in 0..n {
            let i = (n - step) % n;
            let j = (i + n - 1) % n;
            outer_curves.push(uv_line(uvs[i], uvs[j])?);
            let eid = data.bot_outer_e[j];
            edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
            arcs.push(NativeSewArc {
                edge_id: eid,
                vertices: [
                    data.vertex_ids[data.bot_outer_v[i]],
                    data.vertex_ids[data.bot_outer_v[j]],
                ],
            });
        }
        arcs.extend(bot_hole_arcs);
        let region = FreeTrimRegion::new(surf, outer_curves, bot_hole_uv_loops)?;
        face_sources.insert(
            data.bot_face_id,
            ExternalFaceProvenance::Exact(data.bot_face_id),
        );
        sew_faces.push(NativeSewFace {
            id: data.bot_face_id,
            region,
            reversed: true,
            arcs,
        });
    }

    // Top cap (z = height_mm, reversed = false -> outward normal +frame.z).
    {
        let top_frame = Placement {
            origin: frame.transform([0.0, 0.0, height_mm])?,
            ..*frame
        };
        let surf = bilinear_plane_surface(
            &top_frame,
            u_min - du_pad,
            u_max + du_pad,
            v_min - dv_pad,
            v_max + dv_pad,
        )?;
        let n = data.top_outer_v.len();
        let uvs: Vec<[f64; 2]> = data
            .top_outer_v
            .iter()
            .map(|&vi| {
                let l = to_local(&top_frame, data.vertices[vi]);
                [l[0], l[1]]
            })
            .collect();
        let mut outer_curves = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n + top_hole_arcs.len());
        for i in 0..n {
            let j = (i + 1) % n;
            outer_curves.push(uv_line(uvs[i], uvs[j])?);
            let eid = data.top_outer_e[i];
            edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
            arcs.push(NativeSewArc {
                edge_id: eid,
                vertices: [
                    data.vertex_ids[data.top_outer_v[i]],
                    data.vertex_ids[data.top_outer_v[j]],
                ],
            });
        }
        arcs.extend(top_hole_arcs);
        let region = FreeTrimRegion::new(surf, outer_curves, top_hole_uv_loops)?;
        face_sources.insert(
            data.top_face_id,
            ExternalFaceProvenance::Exact(data.top_face_id),
        );
        sew_faces.push(NativeSewFace {
            id: data.top_face_id,
            region,
            reversed: false,
            arcs,
        });
    }

    // 3. Build all M straight planar side wall faces 1-to-1.
    for f in &data.side_walls {
        let vloop = &f.vertex_loops[0];
        let eloop = &f.edge_loops[0];
        let n = vloop.len();
        let mut wu_min = f64::INFINITY;
        let mut wu_max = f64::NEG_INFINITY;
        let mut wv_min = f64::INFINITY;
        let mut wv_max = f64::NEG_INFINITY;
        let mut uvs = Vec::with_capacity(n);
        for &vi in vloop {
            let l = to_local(&f.plane, data.vertices[vi]);
            max_dev = max_dev.max(l[2].abs());
            wu_min = wu_min.min(l[0]);
            wu_max = wu_max.max(l[0]);
            wv_min = wv_min.min(l[1]);
            wv_max = wv_max.max(l[1]);
            uvs.push([l[0], l[1]]);
        }
        let wdu = ((wu_max - wu_min) * 0.01).max(1.0);
        let wdv = ((wv_max - wv_min) * 0.01).max(1.0);
        let surface = bilinear_plane_surface(
            &f.plane,
            wu_min - wdu,
            wu_max + wdu,
            wv_min - wdv,
            wv_max + wdv,
        )?;
        let reversed = !f.same_sense;
        let mut curves = Vec::with_capacity(n);
        let mut arcs = Vec::with_capacity(n);
        if !reversed {
            for i in 0..n {
                let j = (i + 1) % n;
                curves.push(uv_line(uvs[i], uvs[j])?);
                let eid = eloop[i];
                edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                arcs.push(NativeSewArc {
                    edge_id: eid,
                    vertices: [data.vertex_ids[vloop[i]], data.vertex_ids[vloop[j]]],
                });
            }
        } else {
            for step in 0..n {
                let i = (n - step) % n;
                let j = (i + n - 1) % n;
                curves.push(uv_line(uvs[i], uvs[j])?);
                let eid = eloop[j];
                edge_sources.insert(eid, ExternalEdgeProvenance::Exact(eid));
                arcs.push(NativeSewArc {
                    edge_id: eid,
                    vertices: [data.vertex_ids[vloop[i]], data.vertex_ids[vloop[j]]],
                });
            }
        }
        let region = FreeTrimRegion::new(surface, curves, vec![])?;
        face_sources.insert(f.face_id, ExternalFaceProvenance::Exact(f.face_id));
        sew_faces.push(NativeSewFace {
            id: f.face_id,
            region,
            reversed,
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
