//! Additive conversion from admitted external CAD stepped/pocketed plate B-rep
//! solids (`ExternalAnalyticSolidKind::PlanarSteppedPocketPrism`) to real
//! editable native `NativeHoledTrimShell`s with explicit deterministic source
//! provenance, checked `u64` ID allocation, and exact 3D seam-vertex
//! verification before issuing `Exact` provenance.
//!
//! Other families return a typed refusal
//! (`ExternalEditableBridgeError::UnsupportedSolidKind`). No fitting, no mesh
//! approximation, and no mutation of existing STEP or Boolean behavior.

use super::external_analytic::{
    ExternalAnalyticSolid, ExternalAnalyticSolidKind, PlanarSteppedPocketPrismData, SolidGeometry,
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
    /// Convert an admitted external stepped/pocketed plate into a real editable
    /// native `NativeHoledTrimShell` with exact analytic NURBS supports,
    /// checked `u64` ID allocation, and verified source provenance.
    pub fn to_editable_native_shell(
        &self,
    ) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
        match self.geometry() {
            SolidGeometry::PlanarSteppedPocketPrism(data) => {
                bridge_planar_stepped_pocket_prism(self, data.as_ref())
            }
            _ => Err(ExternalEditableBridgeError::UnsupportedSolidKind(
                self.report().kind,
            )),
        }
    }
}

fn bridge_planar_stepped_pocket_prism(
    analytic: &ExternalAnalyticSolid,
    data: &PlanarSteppedPocketPrismData,
) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
    let frame = &data.frame;
    let height_mm = data.height_mm;
    if !height_mm.is_finite()
        || height_mm <= SUPPORT_TOL_MM
        || (data.pockets.is_empty() && data.counterbores.is_empty())
    {
        return Err(Error::InvalidInput.into());
    }

    let mut max_id = analytic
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
        max_id = max_id.max(id);
    }
    for sw in &data.side_walls {
        max_id = max_id.max(sw.face_id);
        for el in &sw.edge_loops {
            for &eid in el {
                max_id = max_id.max(eid);
            }
        }
    }
    for pk in &data.pockets {
        for id in [
            pk.cyl_face_id,
            pk.floor_face_id,
            pk.bot_circle_edge_id,
            pk.top_circle_edge_id,
            pk.seam_edge_id,
            pk.bot_vertex_id,
            pk.top_vertex_id,
        ] {
            max_id = max_id.max(id);
        }
    }
    for cb in &data.counterbores {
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
            max_id = max_id.max(id);
        }
    }
    let mut next_id = max_id.checked_add(1).ok_or(Error::InvalidInput)?;

    let mut face_sources = BTreeMap::new();
    let mut edge_sources = BTreeMap::new();
    let mut vertex_sources = BTreeMap::new();
    for &vid in &data.vertex_ids {
        vertex_sources.insert(vid, ExternalVertexProvenance::Exact(vid));
    }

    const N: usize = 8;
    let delta = TAU / (N as f64);
    let half = 0.5 * delta;
    let w_mid = half.cos();
    let u_ax = Axis::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;

    let mut sew_faces = Vec::with_capacity(
        2 + data.side_walls.len()
            + data.pockets.len() * (N + 1)
            + data.counterbores.len() * (2 * N + 1),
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

    struct CylBuildSpec {
        cyl_face_id: u64,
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
        bot_vertex_pt: Point,
        top_vertex_pt: Point,
    }

    let mut build_internal_cyl = |spec: CylBuildSpec,
                                  sew_faces: &mut Vec<NativeSewFace>,
                                  face_sources: &mut BTreeMap<u64, ExternalFaceProvenance>,
                                  max_dev: &mut f64|
     -> Result<InternalCylBuilt, ExternalEditableBridgeError> {
        let dz = spec.z_hi - spec.z_lo;
        let v_ax = Axis::new(1, vec![0.0, 0.0, dz, dz])?;
        let r = spec.r;
        let r_corner = r / w_mid;
        let [cx, cy] = spec.center_2d;

        // Verify reconstructed seam vertices match original STEP seam vertex
        // coordinates within SUPPORT_TOL_MM before issuing Exact provenance.
        let (s0, c0) = spec.seam_az.sin_cos();
        let rec_lo = frame.transform([cx + r * c0, cy + r * s0, spec.z_lo])?;
        let rec_hi = frame.transform([cx + r * c0, cy + r * s0, spec.z_hi])?;
        let seam_dev =
            distance(rec_lo, spec.bot_vertex_pt).max(distance(rec_hi, spec.top_vertex_pt));
        if !seam_dev.is_finite() || seam_dev > SUPPORT_TOL_MM {
            return Err(ExternalEditableBridgeError::SupportDeviation);
        }
        *max_dev = (*max_dev).max(seam_dev);

        let mut bot_verts = [0u64; N];
        let mut top_verts = [0u64; N];
        bot_verts[0] = spec.bot_vertex_id;
        top_verts[0] = spec.top_vertex_id;
        vertex_sources.insert(
            spec.bot_vertex_id,
            ExternalVertexProvenance::Exact(spec.bot_vertex_id),
        );
        vertex_sources.insert(
            spec.top_vertex_id,
            ExternalVertexProvenance::Exact(spec.top_vertex_id),
        );
        for i in 1..N {
            let bv = alloc_checked_id(&mut next_id)?;
            let tv = alloc_checked_id(&mut next_id)?;
            bot_verts[i] = bv;
            top_verts[i] = tv;
            vertex_sources.insert(
                bv,
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: spec.bot_circle_edge_id,
                    split_index: i as u8,
                },
            );
            vertex_sources.insert(
                tv,
                ExternalVertexProvenance::ChartSplitOnEdge {
                    source_edge_id: spec.top_circle_edge_id,
                    split_index: i as u8,
                },
            );
        }

        let mut bot_arcs = [0u64; N];
        let mut top_arcs = [0u64; N];
        let mut seam_edges = [0u64; N];
        seam_edges[0] = spec.seam_edge_id;
        edge_sources.insert(
            spec.seam_edge_id,
            ExternalEdgeProvenance::Exact(spec.seam_edge_id),
        );
        for q in 0..N {
            let ba = alloc_checked_id(&mut next_id)?;
            let ta = alloc_checked_id(&mut next_id)?;
            bot_arcs[q] = ba;
            top_arcs[q] = ta;
            edge_sources.insert(
                ba,
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: spec.bot_circle_edge_id,
                    segment_index: q as u8,
                    segment_count: N as u8,
                },
            );
            edge_sources.insert(
                ta,
                ExternalEdgeProvenance::SplitFromEdge {
                    source_edge_id: spec.top_circle_edge_id,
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
                        source_face_id: spec.cyl_face_id,
                        seam_index: q as u8,
                    },
                );
            }
        }

        let ring_pts: [[f64; 2]; N] = std::array::from_fn(|q| {
            let ang = spec.seam_az + (q as f64) * delta;
            let (s, c) = ang.sin_cos();
            [cx + r * c, cy + r * s]
        });
        let arc_ring = |q: usize| -> [[f64; 2]; 3] {
            let thm = spec.seam_az + (q as f64) * delta + half;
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
            for z in [spec.z_lo, spec.z_hi] {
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
                let u = (iu as f64) / 4.0;
                for iv in 0..=4 {
                    let v = dz * ((iv as f64) / 4.0);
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
            let fid = alloc_checked_id(&mut next_id)?;
            face_sources.insert(
                fid,
                ExternalFaceProvenance::ChartSplit {
                    source_face_id: spec.cyl_face_id,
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
    for pk in &data.pockets {
        let (z_lo, z_hi, z_fl) = if pk.from_top {
            (height_mm - pk.depth_mm, height_mm, height_mm - pk.depth_mm)
        } else {
            (0.0, pk.depth_mm, pk.depth_mm)
        };
        let built = build_internal_cyl(
            CylBuildSpec {
                cyl_face_id: pk.cyl_face_id,
                center_2d: pk.center_2d,
                r: pk.radius_mm,
                z_lo,
                z_hi,
                seam_az: pk.seam_azimuth_rad,
                bot_circle_edge_id: pk.bot_circle_edge_id,
                top_circle_edge_id: pk.top_circle_edge_id,
                seam_edge_id: pk.seam_edge_id,
                bot_vertex_id: pk.bot_vertex_id,
                top_vertex_id: pk.top_vertex_id,
                bot_vertex_pt: pk.bot_vertex_pt,
                top_vertex_pt: pk.top_vertex_pt,
            },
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
    for cb in &data.counterbores {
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
            CylBuildSpec {
                cyl_face_id: cb.bore_cyl_face_id,
                center_2d: cb.center_2d,
                r: cb.r_bore_mm,
                z_lo: zb0,
                z_hi: zb1,
                seam_az: cb.bore_seam_azimuth_rad,
                bot_circle_edge_id: cb.bore_bot_circle_edge_id,
                top_circle_edge_id: cb.bore_top_circle_edge_id,
                seam_edge_id: cb.bore_seam_edge_id,
                bot_vertex_id: cb.bore_bot_vertex_id,
                top_vertex_id: cb.bore_top_vertex_id,
                bot_vertex_pt: cb.bore_bot_vertex_pt,
                top_vertex_pt: cb.bore_top_vertex_pt,
            },
            &mut sew_faces,
            &mut face_sources,
            &mut max_dev,
        )?;
        let pilot = build_internal_cyl(
            CylBuildSpec {
                cyl_face_id: cb.pilot_cyl_face_id,
                center_2d: cb.center_2d,
                r: cb.r_pilot_mm,
                z_lo: zp0,
                z_hi: zp1,
                seam_az: cb.pilot_seam_azimuth_rad,
                bot_circle_edge_id: cb.pilot_bot_circle_edge_id,
                top_circle_edge_id: cb.pilot_top_circle_edge_id,
                seam_edge_id: cb.pilot_seam_edge_id,
                bot_vertex_id: cb.pilot_bot_vertex_id,
                top_vertex_id: cb.pilot_top_vertex_id,
                bot_vertex_pt: cb.pilot_bot_vertex_pt,
                top_vertex_pt: cb.pilot_top_vertex_pt,
            },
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
        let sh_region = FreeTrimRegion::new(sh_surf, bore.ring_ccw, vec![pilot.ring_cw.clone()])?;
        let mut sh_arcs = Vec::with_capacity(2 * N);
        if cb.from_top {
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
            bot_hole_uv_loops.push(pilot.ring_cw);
        } else {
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
            top_hole_uv_loops.push(pilot.ring_cw);
        }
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

    // 3. Build both planar caps (with their exact circular hole UV loops).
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

impl StepFile {
    /// Admit an external CAD stepped/pocketed plate and convert it into a real
    /// editable native `NativeHoledTrimShell` with explicit provenance.
    pub fn external_analytic_editable_shell(
        &self,
        solid_id: u64,
    ) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
        let analytic = self.external_analytic_solid(solid_id)?;
        analytic.to_editable_native_shell()
    }
}
