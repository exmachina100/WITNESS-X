//! Additive conversion from admitted external CAD cylindrical through-hole
//! plate/prism B-rep solids (`ExternalAnalyticSolidKind::PlanarCylHoledPrism`)
//! to real editable native `NativeHoledTrimShell`s with explicit deterministic
//! source provenance, checked `u64` ID allocation, and exact 3D seam-vertex
//! verification before issuing `Exact` provenance.
//!
//! Other families return a typed refusal
//! (`ExternalEditableBridgeError::UnsupportedSolidKind`). No fitting, no mesh
//! approximation, and no mutation of existing STEP or Boolean behavior.

use super::external_analytic::{
    ExternalAnalyticSolid, ExternalAnalyticSolidKind, PlanarCylHoledPrismData, SolidGeometry,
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
use std::f64::consts::TAU;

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
    let p01 = plane.transform([u_min, v_max, 0.0])?;
    let p10 = plane.transform([u_max, v_min, 0.0])?;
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
    let report = analytic.report();
    let m = measure_shell(&shell)?;
    let vol_tol = MASS_REL_TOL * report.volume_mm3.max(1.0);
    let area_tol = MASS_REL_TOL * report.area_mm2.max(1.0);
    if !m.volume_mm3.is_finite()
        || !m.area_mm2.is_finite()
        || (m.volume_mm3 - report.volume_mm3).abs() > vol_tol
        || (m.area_mm2 - report.area_mm2).abs() > area_tol
        || distance(m.centroid_mm, report.centroid_mm) > SUPPORT_TOL_MM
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

fn alloc_checked_id(next_id: &mut u64) -> Result<u64, ExternalEditableBridgeError> {
    let id = *next_id;
    *next_id = next_id.checked_add(1).ok_or(Error::InvalidInput)?;
    Ok(id)
}

impl ExternalAnalyticSolid {
    /// Convert an admitted external cylindrical through-hole plate/prism into a
    /// real editable native `NativeHoledTrimShell` with exact analytic NURBS
    /// supports, checked `u64` ID allocation, and verified source provenance.
    pub fn to_editable_native_shell(
        &self,
    ) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
        match self.geometry() {
            SolidGeometry::PlanarCylHoledPrism(data) => {
                bridge_planar_cyl_holed_prism(self, data.as_ref())
            }
            _ => Err(ExternalEditableBridgeError::UnsupportedSolidKind(
                self.report().kind,
            )),
        }
    }
}

fn bridge_planar_cyl_holed_prism(
    analytic: &ExternalAnalyticSolid,
    data: &PlanarCylHoledPrismData,
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    let PlanarCylHoledPrismData {
        frame,
        height_mm,
        bot_face_id,
        top_face_id,
        vertex_ids,
        vertices,
        bot_outer_v,
        bot_outer_e,
        top_outer_v,
        top_outer_e,
        side_walls,
        holes,
        ..
    } = data;

    // Collect maximum source ID across all faces, edges, and vertices so newly
    // minted chart-split IDs never collide and overflow is checked explicitly.
    let mut max_id = analytic
        .report()
        .solid_id
        .max(analytic.report().shell_id)
        .max(*bot_face_id)
        .max(*top_face_id);
    for &id in vertex_ids {
        max_id = max_id.max(id);
    }
    for &id in bot_outer_e.iter().chain(top_outer_e.iter()) {
        max_id = max_id.max(id);
    }
    for f in side_walls {
        max_id = max_id.max(f.face_id);
        for el in &f.edge_loops {
            for &eid in el {
                max_id = max_id.max(eid);
            }
        }
    }
    for h in holes {
        max_id = max_id
            .max(h.cyl_face_id)
            .max(h.bot_circle_edge_id)
            .max(h.top_circle_edge_id)
            .max(h.seam_edge_id)
            .max(h.bot_vertex_id)
            .max(h.top_vertex_id);
    }
    let mut next_id = max_id.checked_add(1).ok_or(Error::InvalidInput)?;

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();
    let mut max_dev = 0.0_f64;

    for &vid in vertex_ids {
        vertex_sources.insert(vid, ExternalVertexProvenance::Exact(vid));
    }

    let mut sew_faces: Vec<NativeSewFace> =
        Vec::with_capacity(2 + side_walls.len() + 8 * holes.len());
    let mut bot_hole_uv_loops: Vec<Vec<UvCurve>> = Vec::with_capacity(holes.len());
    let mut top_hole_uv_loops: Vec<Vec<UvCurve>> = Vec::with_capacity(holes.len());
    let mut bot_hole_arcs: Vec<NativeSewArc> = Vec::new();
    let mut top_hole_arcs: Vec<NativeSewArc> = Vec::new();

    // 1. Build 8 exact rational cylindrical octants per through-hole (zero approximation).
    const N: usize = 8;
    let dtheta = TAU / (N as f64);
    let half = 0.5 * dtheta;
    let w_mid = half.cos();
    let u_ax = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
    let v_ax = Axis::new(1, vec![0.0, 0.0, 1.0, 1.0])?;

    for h in holes {
        let r = h.radius_mm;
        let r_corner = r / w_mid;
        let [cx, cy] = h.center_2d;
        let az0 = h.seam_azimuth_rad;

        // Verify reconstructed seam vertices match the original STEP seam
        // vertex coordinates within SUPPORT_TOL_MM before issuing Exact provenance.
        let (s0, c0) = az0.sin_cos();
        let rec_bot = frame.transform([cx + r * c0, cy + r * s0, 0.0])?;
        let rec_top = frame.transform([cx + r * c0, cy + r * s0, *height_mm])?;
        let seam_dev = distance(rec_bot, h.bot_vertex_pt).max(distance(rec_top, h.top_vertex_pt));
        if !seam_dev.is_finite() || seam_dev > SUPPORT_TOL_MM {
            return Err(ExternalEditableBridgeError::SupportDeviation);
        }
        max_dev = max_dev.max(seam_dev);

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
        for q in 1..N {
            let bv = alloc_checked_id(&mut next_id)?;
            let tv = alloc_checked_id(&mut next_id)?;
            bot_verts[q] = bv;
            top_verts[q] = tv;
            vertex_sources.insert(
                bv,
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: h.bot_circle_edge_id,
                    split_index: q as u8,
                },
            );
            vertex_sources.insert(
                tv,
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: h.top_circle_edge_id,
                    split_index: q as u8,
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
            let ba = alloc_checked_id(&mut next_id)?;
            let ta = alloc_checked_id(&mut next_id)?;
            bot_arcs[q] = ba;
            top_arcs[q] = ta;
            edge_sources.insert(
                ba,
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: h.bot_circle_edge_id,
                    segment_index: q as u8,
                    segment_count: N as u8,
                },
            );
            edge_sources.insert(
                ta,
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: h.top_circle_edge_id,
                    segment_index: q as u8,
                    segment_count: N as u8,
                },
            );
            if q > 0 {
                let se = alloc_checked_id(&mut next_id)?;
                seam_edges[q] = se;
                edge_sources.insert(
                    se,
                    ExternalEdgeProvenance::ChartSplitOnFace {
                        source_face_id: h.cyl_face_id,
                        seam_index: q as u8,
                    },
                );
            }
        }

        // Bitwise-identical periodic wraparound points in frame (x, y) around (cx, cy).
        let ring_pts: [[f64; 2]; N] = std::array::from_fn(|q| {
            let ang = az0 + (q as f64) * dtheta;
            let (s, c) = ang.sin_cos();
            [cx + r * c, cy + r * s]
        });
        let arc_ring = |q: usize| -> [[f64; 2]; 3] {
            let thm = az0 + (q as f64) * dtheta + half;
            let (sm, cm) = thm.sin_cos();
            [
                ring_pts[q],
                [cx + r_corner * cm, cy + r_corner * sm],
                ring_pts[(q + 1) % N],
            ]
        };

        for q in 0..N {
            let qn = (q + 1) % N;
            let ring = arc_ring(q);
            let mut ctrl = Vec::with_capacity(6);
            for pt2 in ring {
                ctrl.push(frame.transform([pt2[0], pt2[1], 0.0])?);
            }
            for pt2 in ring {
                ctrl.push(frame.transform([pt2[0], pt2[1], *height_mm])?);
            }
            let weights = vec![1.0, w_mid, 1.0, 1.0, w_mid, 1.0];
            let surf = Surface::new(u_ax.clone(), v_ax.clone(), ctrl, weights)?;
            // Sample exact radial support deviation on the rational cylinder patch.
            for iu in 0..=4 {
                let u = (iu as f64) / 4.0;
                for iv in 0..=2 {
                    let v = (iv as f64) / 2.0;
                    let p = surf.jet_ordered(u, v, 0)?[0][0];
                    let l = to_local(frame, p);
                    let r_dev = ((l[0] - cx).hypot(l[1] - cy) - r).abs();
                    max_dev = max_dev.max(r_dev);
                }
            }
            let outer = vec![
                uv_line([0.0, 0.0], [1.0, 0.0])?,
                uv_line([1.0, 0.0], [1.0, 1.0])?,
                uv_line([1.0, 1.0], [0.0, 1.0])?,
                uv_line([0.0, 1.0], [0.0, 0.0])?,
            ];
            let region = FreeTrimRegion::new(surf, outer, vec![])?;
            let fid = alloc_checked_id(&mut next_id)?;
            face_sources.insert(
                fid,
                ExternalFaceProvenance::ChartSplit {
                    source_face_id: h.cyl_face_id,
                    chart_index: q as u8,
                    chart_count: N as u8,
                },
            );
            // reversed = true -> inward hole normal (-r).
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
        face_sources.insert(*bot_face_id, ExternalFaceProvenance::Exact(*bot_face_id));
        sew_faces.push(NativeSewFace {
            id: *bot_face_id,
            region,
            reversed: true,
            arcs,
        });
    }

    // Top cap (z = height_mm, reversed = false -> outward normal +frame.z).
    {
        let top_frame = Placement {
            origin: frame.transform([0.0, 0.0, *height_mm])?,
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
        face_sources.insert(*top_face_id, ExternalFaceProvenance::Exact(*top_face_id));
        sew_faces.push(NativeSewFace {
            id: *top_face_id,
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

impl StepFile {
    /// Admit an external CAD cylindrical through-hole plate/prism and convert it
    /// into a real editable native `NativeHoledTrimShell` with explicit provenance.
    pub fn external_analytic_editable_shell(
        &self,
        solid_id: u64,
    ) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
        let analytic = self.external_analytic_solid(solid_id)?;
        analytic.to_editable_native_shell()
    }
}
