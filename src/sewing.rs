//! Native disk-face sewing with explicit stable boundary identities.
//! Validates orientable closed manifold incidence and paired lift bounds;
//! does not certify embedding, outward orientation, or enclosed volume.
use crate::{
    cross, distance,
    intersection::{validate_paired_pcurves, PcurveError, PcurveEvidence},
    norm,
    trim::FreeTrimRegion,
    Point,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NativeSewArc {
    pub edge_id: u64,
    /// IDs in original pcurve start-to-end order, irrespective of face sense.
    pub vertices: [u64; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeSewFace {
    pub id: u64,
    pub region: FreeTrimRegion,
    /// Reverse the topological traversal of the original (single) ring.
    pub reversed: bool,
    /// One identity per original arc, in original ring order.
    pub arcs: Vec<NativeSewArc>,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NativeSewUse {
    pub face_id: u64,
    pub arc_index: usize,
    /// Oriented face traversal, not necessarily pcurve evaluation direction.
    pub vertices: [u64; 2],
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeSewEdge {
    pub id: u64,
    pub uses: [NativeSewUse; 2],
    pub evidence: PcurveEvidence,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeTrimShell {
    faces: Vec<NativeSewFace>,
    edges: Vec<NativeSewEdge>,
    vertex_count: usize,
    euler: isize,
    genus: usize,
}
impl NativeTrimShell {
    pub fn faces(&self) -> &[NativeSewFace] {
        &self.faces
    }
    pub fn edges(&self) -> &[NativeSewEdge] {
        &self.edges
    }
    pub fn vertex_count(&self) -> usize {
        self.vertex_count
    }
    pub fn euler_characteristic(&self) -> isize {
        self.euler
    }
    pub fn genus(&self) -> usize {
        self.genus
    }
    /// Abstract manifold topology is not an embedded solid certificate.
    pub fn enclosure_verified(&self) -> bool {
        false
    }
}
#[derive(Clone, Debug, PartialEq)]
pub enum NativeSewError {
    InvalidInput,
    InvalidFace { face_id: u64 },
    EdgeIncidence { edge_id: u64, count: usize },
    Orientation { edge_id: u64 },
    DegenerateEdge { edge_id: u64 },
    SingularBoundary { face_id: u64, arc_index: usize },
    VertexGap { vertex_id: u64, gap_mm: f64 },
    VertexLink { vertex_id: u64 },
    Seam { edge_id: u64, source: PcurveError },
    Disconnected,
    InvalidEuler,
}
fn valid_link(corners: &[(u64, u64)]) -> bool {
    let mut next = BTreeMap::new();
    let mut prev = BTreeSet::new();
    for &(a, b) in corners {
        if a == b || next.insert(a, b).is_some() || !prev.insert(b) {
            return false;
        }
    }
    let Some((&start, _)) = next.first_key_value() else {
        return false;
    };
    let mut at = start;
    while let Some(n) = next.remove(&at) {
        at = n;
    }
    at == start && next.is_empty()
}
/// The ring and support are kept verbatim. Each edge must occur exactly
/// twice with opposite directed vertex IDs, and each vertex's incident
/// face corners must form one cycle. No geometric snapping or automatic
/// seam discovery. Only one simple outer ring per face is admitted.
pub fn sew_closed_native_trim_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeTrimShell, NativeSewError> {
    if !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
        || !(2..=256).contains(&faces.len())
    {
        return Err(NativeSewError::InvalidInput);
    }
    let mut faces = faces.to_vec();
    faces.sort_by_key(|f| f.id);
    let mut uses: BTreeMap<u64, Vec<NativeSewUse>> = BTreeMap::new();
    let mut links: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();
    let mut vertices: BTreeMap<u64, Vec<Point>> = BTreeMap::new();
    let mut total = 0usize;
    for (i, f) in faces.iter().enumerate() {
        let rings = f.region.loops();
        total += f.arcs.len();
        if f.id == 0
            || (i > 0 && faces[i - 1].id == f.id)
            || faces[..i].iter().any(|p| p.region == f.region)
            || rings.len() != 1
            || rings[0].len() != f.arcs.len()
            || total > 4096
        {
            return Err(NativeSewError::InvalidFace { face_id: f.id });
        }
        let n = f.arcs.len();
        let mut ids = BTreeSet::new();
        let mut corners = BTreeSet::new();
        for (j, arc) in f.arcs.iter().enumerate() {
            let next = f.arcs[(j + 1) % n];
            if arc.edge_id == 0
                || arc.vertices.contains(&0)
                || arc.vertices[0] == arc.vertices[1]
                || !ids.insert(arc.edge_id)
                || !corners.insert(arc.vertices[0])
                || arc.vertices[1] != next.vertices[0]
            {
                return Err(NativeSewError::InvalidFace { face_id: f.id });
            }
            let curve = &rings[0][j];
            let [lo, hi] = curve.axis().domain();
            let mut endpoints = [[0.; 3]; 2];
            for k in 0..=20 {
                let t = if k == 20 {
                    hi
                } else {
                    lo + (hi - lo) * k as f64 / 20.
                };
                let uv = curve.jet(t).map_err(|_| NativeSewError::SingularBoundary {
                    face_id: f.id,
                    arc_index: j,
                })?;
                let jet = f
                    .region
                    .surface()
                    .jet_ordered(uv[0][0], uv[0][1], 1)
                    .map_err(|_| NativeSewError::SingularBoundary {
                        face_id: f.id,
                        arc_index: j,
                    })?;
                let du = jet[1][0];
                let dv = jet[0][1];
                let scale = norm(du) * norm(dv);
                let area = norm(cross(du, dv));
                let tangent = std::array::from_fn(|d| du[d] * uv[1][0] + dv[d] * uv[1][1]);
                if !scale.is_finite()
                    || !area.is_finite()
                    || area <= 1e-10 * scale
                    || !norm(tangent).is_finite()
                    || norm(tangent) <= 0.
                    || jet[0][0].iter().any(|x| !x.is_finite())
                {
                    return Err(NativeSewError::SingularBoundary {
                        face_id: f.id,
                        arc_index: j,
                    });
                }
                if k == 0 {
                    endpoints[0] = jet[0][0];
                }
                if k == 20 {
                    endpoints[1] = jet[0][0];
                }
            }
            if distance(endpoints[0], endpoints[1]) <= tolerance_mm {
                return Err(NativeSewError::DegenerateEdge {
                    edge_id: arc.edge_id,
                });
            }
            let v = vertices.entry(arc.vertices[0]).or_default();
            for &p in v.iter() {
                let gap = distance(p, endpoints[0]);
                if !gap.is_finite() || gap > tolerance_mm {
                    return Err(NativeSewError::VertexGap {
                        vertex_id: arc.vertices[0],
                        gap_mm: gap,
                    });
                }
            }
            v.push(endpoints[0]);
            let oriented = if f.reversed {
                [arc.vertices[1], arc.vertices[0]]
            } else {
                arc.vertices
            };
            uses.entry(arc.edge_id).or_default().push(NativeSewUse {
                face_id: f.id,
                arc_index: j,
                vertices: oriented,
            });
            let corner = if f.reversed {
                (next.edge_id, arc.edge_id)
            } else {
                (arc.edge_id, next.edge_id)
            };
            links.entry(arc.vertices[1]).or_default().push(corner);
        }
    }
    let mut neighbors: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    let mut edges = Vec::new();
    let face = |id| {
        &faces[faces
            .binary_search_by_key(&id, |f| f.id)
            .expect("validated face id")]
    };
    for (id, u) in uses {
        let [a, b] = u.as_slice() else {
            return Err(NativeSewError::EdgeIncidence {
                edge_id: id,
                count: u.len(),
            });
        };
        if a.face_id == b.face_id || a.vertices != [b.vertices[1], b.vertices[0]] {
            return Err(NativeSewError::Orientation { edge_id: id });
        }
        let fa = face(a.face_id);
        let fb = face(b.face_id);
        let ca = &fa.region.loops()[0][a.arc_index];
        let cb = &fb.region.loops()[0][b.arc_index];
        let a_native = fa.arcs[a.arc_index].vertices;
        let b_native = fb.arcs[b.arc_index].vertices;
        let reversed;
        let cb = if a_native == b_native {
            cb
        } else {
            reversed = cb
                .reversed_bezier()
                .map_err(|source| NativeSewError::Seam {
                    edge_id: id,
                    source: PcurveError::Geometry(source),
                })?;
            &reversed
        };
        let evidence = validate_paired_pcurves(
            fa.region.surface(),
            fb.region.surface(),
            ca,
            cb,
            tolerance_mm,
        )
        .map_err(|source| NativeSewError::Seam {
            edge_id: id,
            source,
        })?;
        neighbors.entry(a.face_id).or_default().push(b.face_id);
        neighbors.entry(b.face_id).or_default().push(a.face_id);
        edges.push(NativeSewEdge {
            id,
            uses: [*a, *b],
            evidence,
        });
    }
    for (id, corners) in links {
        if !valid_link(&corners) {
            return Err(NativeSewError::VertexLink { vertex_id: id });
        }
    }
    let mut work = vec![faces[0].id];
    let mut seen = BTreeSet::new();
    while let Some(id) = work.pop() {
        if seen.insert(id) {
            work.extend(neighbors.get(&id).into_iter().flatten());
        }
    }
    if seen.len() != faces.len() {
        return Err(NativeSewError::Disconnected);
    }
    let vertex_count = vertices.len();
    let euler = vertex_count as isize - edges.len() as isize + faces.len() as isize;
    if euler > 2 || (2 - euler) % 2 != 0 {
        return Err(NativeSewError::InvalidEuler);
    }
    let genus = ((2 - euler) / 2) as usize;
    Ok(NativeTrimShell {
        faces,
        edges,
        vertex_count,
        euler,
        genus,
    })
}
