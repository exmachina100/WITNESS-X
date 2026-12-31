//! Bounded countersunk external STEP bridge with deterministic source provenance.
//! Only the admitted planar countersunk prism lane is converted to an editable
//! native B-rep in this staged composition. Existing analytic import and export
//! remain independent; the additive bridge returns a typed refusal for all
//! other kinds. No hidden fallback or other family admission.

use super::external_analytic::{
    ExternalAnalyticSolid, ExternalAnalyticSolidKind, PlanarCountersunkPrismData, SolidGeometry,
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

impl ExternalAnalyticSolid {
    /// Convert only an admitted planar countersunk prism to an editable
    /// native shell with explicit deterministic source provenance.
    pub fn to_editable_native_shell(
        &self,
    ) -> Result<ExternalEditableSolid, ExternalEditableBridgeError> {
        match self.geometry() {
            SolidGeometry::PlanarCountersunkPrism(data) => {
                bridge_planar_countersunk_prism(self, data)
            }
            _ => Err(ExternalEditableBridgeError::UnsupportedSolidKind(
                self.report().kind,
            )),
        }
    }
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
