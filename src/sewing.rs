//! Native disk-face and explicitly bounded hole-face sewing with stable boundary identities.
//! Validates orientable closed manifold incidence and paired lift bounds;
//! does not certify embedding, outward orientation, or enclosed volume.
use crate::{
    cross, distance,
    intersection::{validate_paired_pcurves, PcurveError, PcurveEvidence},
    norm,
    trim::{FreeTrimRegion, UvCurve},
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
    /// Reverse the topological traversal of the original ring(s).
    pub reversed: bool,
    /// One identity per original arc, in ring order (flattened outer then hole for the explicit holed-shell profile).
    pub arcs: Vec<NativeSewArc>,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NativeSewUse {
    pub face_id: u64,
    /// Flat original arc index; for a holed shell resolve with ring_arc.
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
/// Separate, explicitly ring-aware native manifold result. Do not expose the
/// underlying disk-shell type to consumers that assume every face is a disk.
#[derive(Clone, Debug, PartialEq)]
pub struct NativeHoledTrimShell(NativeTrimShell);
impl NativeHoledTrimShell {
    pub fn faces(&self) -> &[NativeSewFace] {
        self.0.faces()
    }
    pub fn edges(&self) -> &[NativeSewEdge] {
        self.0.edges()
    }
    pub fn vertex_count(&self) -> usize {
        self.0.vertex_count()
    }
    pub fn euler_characteristic(&self) -> isize {
        self.0.euler_characteristic()
    }
    pub fn genus(&self) -> usize {
        self.0.genus()
    }
    /// Resolve a flat use arc to the actual original ring and ring-local arc.
    pub fn ring_arc(&self, face_id: u64, arc_index: usize) -> Option<(usize, usize)> {
        ring_arc(self.faces().iter().find(|f| f.id == face_id)?, arc_index)
    }
    /// Abstract topology alone is not an embedded volume proof.
    pub fn enclosure_verified(&self) -> bool {
        false
    }
}
fn ring_arc(f: &NativeSewFace, mut flat: usize) -> Option<(usize, usize)> {
    for (i, r) in f.region.loops().iter().enumerate() {
        if flat < r.len() {
            return Some((i, flat));
        }
        flat -= r.len();
    }
    None
}
fn curve(f: &NativeSewFace, flat: usize) -> Option<&UvCurve> {
    let (r, i) = ring_arc(f, flat)?;
    f.region.loops().get(r)?.get(i)
}

// Restricted, exact-profile ring orientation check. A full CCW rectangle
// surrounds one strict CW four-quadrant rational quadratic hole. Each
// quarter lies in its corresponding quadrant control hull; replacing
// arcs by their chords does not change winding about the shared center.
fn admitted_holed_face(f: &NativeSewFace) -> bool {
    let [outer, hole] = f.region.loops() else {
        return false;
    };
    if outer.len() != 4 || hole.len() != 4 {
        return false;
    }
    let s = f.region.surface();
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    if outer.iter().enumerate().any(|(i, c)| {
        c.axis().degree() != 1
            || c.weights() != [1., 1.]
            || c.poles() != [corners[i], corners[(i + 1) % 4]]
    }) {
        return false;
    }
    if hole.iter().any(|c| {
        c.axis().degree() != 2
            || c.poles().len() != 3
            || (c.weights() != [0.5, 0.5, 1.] && c.weights() != [1., 0.5, 0.5])
            || c.poles()
                .iter()
                .any(|p| !(u0 < p[0] && p[0] < u1 && v0 < p[1] && p[1] < v1))
    }) {
        return false;
    }
    let ends: [[f64; 2]; 4] = std::array::from_fn(|i| hole[i].poles()[0]);
    let k = usize::from(ends[0][0] == ends[2][0]);
    let m = 1 - k;
    if ends[0][m] != ends[2][m] || ends[1][k] != ends[3][k] {
        return false;
    }
    let mut center = [0.; 2];
    center[k] = ends[1][k];
    center[m] = ends[0][m];
    if !(ends[0][k].min(ends[2][k]) < center[k]
        && center[k] < ends[0][k].max(ends[2][k])
        && ends[1][m].min(ends[3][m]) < center[m]
        && center[m] < ends[1][m].max(ends[3][m]))
    {
        return false;
    }
    for (i, c) in hole.iter().enumerate() {
        let a = ends[i];
        let b = ends[(i + 1) % 4];
        let expected = std::array::from_fn(|d| if a[d] == center[d] { b[d] } else { a[d] });
        if c.poles()[1] != expected || c.poles()[2] != b {
            return false;
        }
    }
    let x = (ends[1][0] - ends[0][0]) / (u1 - u0);
    let y = (ends[1][1] - ends[0][1]) / (v1 - v0);
    let z = (ends[2][0] - ends[0][0]) / (u1 - u0);
    let w = (ends[2][1] - ends[0][1]) / (v1 - v0);
    let signed = x * w - y * z;
    signed.is_finite() && signed < 0.
}
// Separate exact circular-annulus native XY-plane profile. This is
// deliberately not a relaxation of the existing rectangle-hole profile.
fn exact_circle_ring(ring: &[UvCurve], ccw: bool) -> Option<([f64; 2], f64)> {
    if ring.len() != 4
        || ring.iter().any(|c| {
            c.axis().degree() != 2
                || c.poles().len() != 3
                || (c.weights() != [1., 0.5, 0.5] && c.weights() != [0.5, 0.5, 1.])
        })
    {
        return None;
    }
    let mut coordinates = [Vec::new(), Vec::new()];
    for c in ring {
        for (k, p) in coordinates.iter_mut().enumerate() {
            p.push(c.poles()[0][k]);
        }
    }
    for p in &mut coordinates {
        p.sort_by(f64::total_cmp);
        p.dedup();
        if p.len() != 3 {
            return None;
        }
    }
    let [x, y] = [&coordinates[0], &coordinates[1]];
    let center = [x[1], y[1]];
    let exact_add = |a: f64, b: f64| {
        let s = a + b;
        let bp = s - a;
        (s.is_finite()
            && (a - (s - bp)) + (b - bp) == 0.
            && [a, b, s].iter().all(|v| *v == 0. || v.abs() >= 1e-180))
        .then_some(s)
    };
    let radius = exact_add(x[2], -x[1])?;
    if radius <= 0.
        || exact_add(x[1], -radius) != Some(x[0])
        || exact_add(y[1], radius) != Some(y[2])
        || exact_add(y[1], -radius) != Some(y[0])
    {
        return None;
    }
    let p = [[x[2], y[1]], [x[1], y[2]], [x[0], y[1]], [x[1], y[0]]];
    let mid = [[x[2], y[2]], [x[0], y[2]], [x[0], y[0]], [x[2], y[0]]];
    let start = p.iter().position(|q| *q == ring[0].poles()[0])?;
    for (j, c) in ring.iter().enumerate() {
        let i = if ccw {
            (start + j) % 4
        } else {
            (start + 4 - j) % 4
        };
        let next = if ccw { (i + 1) % 4 } else { (i + 3) % 4 };
        let corner = if ccw { mid[i] } else { mid[next] };
        if c.poles() != [p[i], corner, p[next]] {
            return None;
        }
    }
    Some((center, radius))
}
fn admitted_circle_annulus(f: &NativeSewFace) -> bool {
    let [outer, hole] = f.region.loops() else {
        return false;
    };
    let (Some((c, r)), Some((h, t))) = (
        exact_circle_ring(outer, true),
        exact_circle_ring(hole, false),
    ) else {
        return false;
    };
    if c != h || r <= t {
        return false;
    }
    let s = f.region.surface();
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let z = s.poles()[0][2];
    s.axes().0.degree() == 1
        && s.axes().1.degree() == 1
        && s.weights() == [1.; 4]
        && s.poles() == [[u0, v0, z], [u1, v0, z], [u0, v1, z], [u1, v1, z]]
}

// Exact bounded offset circular-hole cap profile: identity XY plane,
// one outer and one or two strictly nested/disjoint circular holes. L1
// containment and axis-wise separation are conservative exact proofs.
fn exact_cap_add(a: f64, b: f64) -> Option<f64> {
    let s = a + b;
    let bp = s - a;
    (s.is_finite()
        && (a - (s - bp)) + (b - bp) == 0.
        && [a, b, s].iter().all(|v| *v == 0. || v.abs() >= 1e-180))
    .then_some(s)
}
fn admitted_offset_circle_holes(f: &NativeSewFace) -> bool {
    admitted_offset_circle_holes_with_limit(f, 3)
}
fn admitted_offset_circle_holes_with_limit(f: &NativeSewFace, ring_limit: usize) -> bool {
    let rings = f.region.loops();
    if !(2..=ring_limit).contains(&rings.len()) {
        return false;
    }
    let Some((center, radius)) = exact_circle_ring(&rings[0], true) else {
        return false;
    };
    let mut holes = Vec::new();
    for ring in &rings[1..] {
        let Some((c, r)) = exact_circle_ring(ring, false) else {
            return false;
        };
        let (Some(dx), Some(dy)) = (
            exact_cap_add(c[0], -center[0]),
            exact_cap_add(c[1], -center[1]),
        ) else {
            return false;
        };
        let Some(extent) = exact_cap_add(dx.abs(), dy.abs()).and_then(|d| exact_cap_add(d, r))
        else {
            return false;
        };
        if extent >= radius {
            return false;
        }
        holes.push((c, r));
    }
    for i in 0..holes.len() {
        for j in 0..i {
            let ((a, r), (b, s)) = (holes[i], holes[j]);
            let (Some(dx), Some(dy), Some(sum)) = (
                exact_cap_add(a[0], -b[0]),
                exact_cap_add(a[1], -b[1]),
                exact_cap_add(r, s),
            ) else {
                return false;
            };
            if dx.abs().max(dy.abs()) <= sum {
                return false;
            }
        }
    }
    let s = f.region.surface();
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let z = s.poles()[0][2];
    s.axes().0.degree() == 1
        && s.axes().1.degree() == 1
        && s.weights() == [1.; 4]
        && s.poles() == [[u0, v0, z], [u1, v0, z], [u0, v1, z], [u1, v1, z]]
}

// Distinct exact planar rectangular-hole profile used by a genuine
// mixed cylinder/box union. Validate native rectangle traversal and
// original affine axis-aligned YZ support, never arbitrary holes.
fn exact_rectangle_ring(ring: &[UvCurve], ccw: bool) -> Option<[[f64; 2]; 2]> {
    if ring.len() != 4
        || ring
            .iter()
            .any(|c| c.axis().degree() != 1 || c.poles().len() != 2 || c.weights() != [1., 1.])
    {
        return None;
    }
    let x = [
        ring.iter()
            .map(|c| c.poles()[0][0])
            .fold(f64::INFINITY, f64::min),
        ring.iter()
            .map(|c| c.poles()[0][0])
            .fold(f64::NEG_INFINITY, f64::max),
    ];
    let y = [
        ring.iter()
            .map(|c| c.poles()[0][1])
            .fold(f64::INFINITY, f64::min),
        ring.iter()
            .map(|c| c.poles()[0][1])
            .fold(f64::NEG_INFINITY, f64::max),
    ];
    if x[0] >= x[1] || y[0] >= y[1] {
        return None;
    }
    let p = [[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]];
    let start = p.iter().position(|q| *q == ring[0].poles()[0])?;
    for (j, c) in ring.iter().enumerate() {
        let i = if ccw {
            (start + j) % 4
        } else {
            (start + 4 - j) % 4
        };
        let next = if ccw { (i + 1) % 4 } else { (i + 3) % 4 };
        if c.poles() != [p[i], p[next]] {
            return None;
        }
    }
    Some([x, y])
}
fn admitted_original_rectangular_hole(f: &NativeSewFace) -> bool {
    let [outer, hole] = f.region.loops() else {
        return false;
    };
    let (Some(o), Some(h)) = (
        exact_rectangle_ring(outer, true),
        exact_rectangle_ring(hole, false),
    ) else {
        return false;
    };
    let s = f.region.surface();
    if s.axes().0.degree() != 2
        || s.axes().1.degree() != 1
        || s.weights() != [1.; 6]
        || o != [s.axes().0.domain(), s.axes().1.domain()]
        || s.axes().0.domain() != [0., 1.]
        || s.axes().1.domain() != [0., 1.]
        || (0..2).any(|i| !(o[i][0] < h[i][0] && h[i][1] < o[i][1]))
    {
        return false;
    }
    let p = s.poles();
    let x = p[0][0];
    let y0 = p[0][1];
    let y1 = p[2][1];
    let z0 = p[0][2];
    let z1 = p[3][2];
    let sum = y0 + y1;
    let bp = sum - y0;
    if !sum.is_finite() || (y0 - (sum - bp)) + (y1 - bp) != 0. || y0 <= y1 || z0 >= z1 {
        return false;
    }
    let m = sum * 0.5;
    p == [
        [x, y0, z0],
        [x, m, z0],
        [x, y1, z0],
        [x, y0, z1],
        [x, m, z1],
        [x, y1, z1],
    ]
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
    sew_impl(
        faces,
        tolerance_mm,
        false,
        false,
        0,
        false,
        SewBoundaryProfile::Disk,
    )
}
/// Actual orientable multi-ring incidence for the bounded rectangle minus
/// strict rational quadrant ring profile. Exactly one holed face; all
/// other faces remain disks. Ring uses are flattened in stored order.
/// Euler uses each face's own Euler contribution 1-hole_count.
pub fn sew_closed_native_holed_trim_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    if faces.iter().filter(|f| f.region.loops().len() > 1).count() != 1 {
        return Err(NativeSewError::InvalidInput);
    }
    sew_impl(
        faces,
        tolerance_mm,
        true,
        false,
        0,
        false,
        SewBoundaryProfile::Disk,
    )
    .map(NativeHoledTrimShell)
}
/// Ring-aware native sewing of one or two certified circular annular cap faces
/// on original identity-XY planar supports. All other faces are disks.
/// This intentionally preserves the older single rectangle-hole gate.
pub fn sew_closed_native_circular_annulus_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    if !(1..=2).contains(&faces.iter().filter(|f| f.region.loops().len() > 1).count())
        || faces
            .iter()
            .any(|f| f.region.loops().len() > 1 && !admitted_circle_annulus(f))
    {
        return Err(NativeSewError::InvalidInput);
    }
    sew_impl(
        faces,
        tolerance_mm,
        false,
        true,
        0,
        false,
        SewBoundaryProfile::Disk,
    )
    .map(NativeHoledTrimShell)
}
/// Separate native circular offset hole-face profile. Exactly two
/// identity-XY cap faces, each with the same count (one or two) of
/// exact circular holes strictly nested by L1 and pairwise disjoint
/// by axis separation. The old rectangle and concentric annulus APIs
/// remain unchanged. This is native topology, not a general embedding
/// or Boolean certificate.
pub fn sew_closed_native_offset_circular_holes_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    let holes = faces
        .iter()
        .filter(|f| f.region.loops().len() > 1)
        .collect::<Vec<_>>();
    let [a, b] = holes.as_slice() else {
        return Err(NativeSewError::InvalidInput);
    };
    if a.region.loops().len() != b.region.loops().len()
        || !admitted_offset_circle_holes(a)
        || !admitted_offset_circle_holes(b)
    {
        return Err(NativeSewError::InvalidInput);
    }
    sew_impl(
        faces,
        tolerance_mm,
        false,
        false,
        3,
        false,
        SewBoundaryProfile::Disk,
    )
    .map(NativeHoledTrimShell)
}
/// One exact original affine YZ planar rectangle with a strict CW
/// rectangular native hole; other faces disks. Separate from previous
/// rational circle and rectangle/rational-hole admission profiles.
pub fn sew_closed_native_rectangular_hole_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    let holes = faces
        .iter()
        .filter(|f| f.region.loops().len() > 1)
        .collect::<Vec<_>>();
    let [f] = holes.as_slice() else {
        return Err(NativeSewError::InvalidInput);
    };
    if !admitted_original_rectangular_hole(f) {
        return Err(NativeSewError::InvalidInput);
    }
    sew_impl(
        faces,
        tolerance_mm,
        false,
        false,
        0,
        true,
        SewBoundaryProfile::Disk,
    )
    .map(NativeHoledTrimShell)
}
/// Native offset-hole topology for blind cavities: exactly one identity
/// XY holed cap, with one or two strictly nested separated exact circles.
/// This certifies paired orientation/incidence only; the caller must
/// independently prove geometric enclosure and cavity depth.
pub fn sew_closed_native_offset_blind_holes_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    let holes = faces
        .iter()
        .filter(|f| f.region.loops().len() > 1)
        .collect::<Vec<_>>();
    if holes.len() != 1 || !admitted_offset_circle_holes(holes[0]) {
        return Err(NativeSewError::InvalidInput);
    }
    sew_impl(
        faces,
        tolerance_mm,
        false,
        false,
        3,
        false,
        SewBoundaryProfile::Disk,
    )
    .map(NativeHoledTrimShell)
}
/// Separate mixed offset-hole topology: the lower identity-XY cap has
/// one exact through-hole, the upper cap the same through-hole plus
/// a second disjoint exact circular hole. The native sewing proves
/// abstract oriented manifold incidence only. A caller still must prove
/// actual embedding, through height and blind cavity depth independently.
/// Existing equal-ring-count, blind-only and annulus gates are untouched.
pub fn sew_closed_native_mixed_offset_holes_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    let holes = faces
        .iter()
        .filter(|f| f.region.loops().len() > 1)
        .collect::<Vec<_>>();
    let [a, b] = holes.as_slice() else {
        return Err(NativeSewError::InvalidInput);
    };
    let (lower, upper) = match (a.region.loops().len(), b.region.loops().len()) {
        (2, 3) => (*a, *b),
        (3, 2) => (*b, *a),
        _ => return Err(NativeSewError::InvalidInput),
    };
    if !admitted_offset_circle_holes(lower)
        || !admitted_offset_circle_holes(upper)
        || !lower.reversed
        || upper.reversed
        || lower.region.surface().poles()[0][2] >= upper.region.surface().poles()[0][2]
    {
        return Err(NativeSewError::InvalidInput);
    }
    let low_rings = lower.region.loops();
    let high_rings = upper.region.loops();
    let low_outer = exact_circle_ring(&low_rings[0], true);
    let high_outer = exact_circle_ring(&high_rings[0], true);
    let through = exact_circle_ring(&low_rings[1], false);
    if low_outer.is_none()
        || low_outer != high_outer
        || through.is_none()
        || high_rings[1..]
            .iter()
            .filter(|r| exact_circle_ring(r, false) == through)
            .count()
            != 1
    {
        return Err(NativeSewError::InvalidInput);
    }
    sew_impl(
        faces,
        tolerance_mm,
        false,
        false,
        3,
        false,
        SewBoundaryProfile::Disk,
    )
    .map(NativeHoledTrimShell)
}

/// Explicit multi-mixed cap admission for three or four bounded offset
/// cavities. The lower identity-XY cap retains one or two through
/// circles, all matched exactly in the upper three/four-hole cap,
/// whose remaining one or two circles are distinct blind sections.
/// Old equal-ring, blind-only and single-mixed gates retain their
/// original maximum three rings. This is abstract manifold sewing;
/// an embedded Boolean caller must separately prove depths and disjointness.
pub fn sew_closed_native_multi_mixed_offset_holes_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    let holes = faces
        .iter()
        .filter(|f| f.region.loops().len() > 1)
        .collect::<Vec<_>>();
    let [a, b] = holes.as_slice() else {
        return Err(NativeSewError::InvalidInput);
    };
    let (lower, upper) = if a.region.loops().len() < b.region.loops().len() {
        (*a, *b)
    } else {
        (*b, *a)
    };
    let low = lower.region.loops();
    let high = upper.region.loops();
    if !matches!((low.len(), high.len()), (2, 4) | (3, 4) | (3, 5))
        || !admitted_offset_circle_holes_with_limit(lower, 3)
        || !admitted_offset_circle_holes_with_limit(upper, 5)
        || !lower.reversed
        || upper.reversed
        || lower.region.surface().poles()[0][2] >= upper.region.surface().poles()[0][2]
    {
        return Err(NativeSewError::InvalidInput);
    }
    let outer = exact_circle_ring(&low[0], true);
    if outer.is_none()
        || outer != exact_circle_ring(&high[0], true)
        || low[1..].iter().any(|r| {
            let ring = exact_circle_ring(r, false);
            ring.is_none()
                || high[1..]
                    .iter()
                    .filter(|h| exact_circle_ring(h, false) == ring)
                    .count()
                    != 1
        })
    {
        return Err(NativeSewError::InvalidInput);
    }
    sew_impl(
        faces,
        tolerance_mm,
        false,
        false,
        5,
        false,
        SewBoundaryProfile::Disk,
    )
    .map(NativeHoledTrimShell)
}

/// Closed shell of arbitrary admitted free regions, each a disk or a face
/// with any holes its region guards accept. Ring nesting and separation are
/// already certified by the region; holes must run opposite to the outline.
/// Same exact incidence, vertex-link and whole-edge lift checks as every
/// other profile; no embedding or outward orientation is implied.
pub fn sew_closed_native_region_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    sew_impl(
        faces,
        tolerance_mm,
        false,
        false,
        0,
        false,
        SewBoundaryProfile::Region,
    )
    .map(NativeHoledTrimShell)
}

/// Retained low-degree-only region profile used by the historical C47
/// preview diagnostic. The public region sewer now independently admits
/// the bounded full native tensor boundary proof; the source-law preview
/// diagnostic retains the original strict comparison contract.
pub(crate) fn sew_closed_native_region_shell_legacy(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    sew_impl(
        faces,
        tolerance_mm,
        false,
        false,
        0,
        false,
        SewBoundaryProfile::RegionLegacy,
    )
    .map(NativeHoledTrimShell)
}

/// Private source-bound nonlinear rolling sewing. The certificate is
/// recomputed from the actual immutable nonlinear law preview, never
/// supplied by an arbitrary caller. The separately validated generic
/// tensor-boundary profile does not replace this source-law guard.
pub(crate) fn sew_closed_native_nonlinear_rolling_shell(
    preview: &crate::solid_fillet::NonlinearRollingEnvelope,
) -> Result<NativeHoledTrimShell, NativeSewError> {
    let evidence = preview.validated_contact_evidence()?;
    if evidence.len() != 4
        || evidence.iter().map(|e| e.edge_id).collect::<BTreeSet<_>>()
            != [100101, 100200, 101201, 200201].into_iter().collect()
    {
        return Err(NativeSewError::InvalidInput);
    }
    sew_impl(
        preview.faces(),
        1e-7,
        false,
        false,
        0,
        false,
        SewBoundaryProfile::NonlinearRolling(&evidence),
    )
    .map(NativeHoledTrimShell)
}
#[derive(Clone, Copy)]
enum SewBoundaryProfile<'a> {
    Disk,
    Region,
    RegionLegacy,
    MulticellRectangle,
    NonlinearRolling(&'a [crate::solid_fillet::NonlinearContactEvidence]),
}

/// Same closed manifold contract with opt-in multi-cell validation for
/// complete rectangular line boundaries. Original edge identities and
/// native pcurves remain intact; subdivisions exist only for evidence.
pub(crate) fn sew_closed_native_multicell_rectangular_shell(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
) -> Result<NativeTrimShell, NativeSewError> {
    if faces.iter().any(|f| {
        FreeTrimRegion::untrimmed(f.region.surface().clone())
            .map_or(true, |r| r.loops() != f.region.loops())
    }) {
        return Err(NativeSewError::InvalidInput);
    }
    sew_impl(
        faces,
        tolerance_mm,
        false,
        false,
        0,
        false,
        SewBoundaryProfile::MulticellRectangle,
    )
}

fn exact_midpoint(a: f64, b: f64) -> Option<f64> {
    let x = a * 0.5;
    let y = b * 0.5;
    // Avoid underflow in halving and require error-free addition.
    if x * 2. != a || y * 2. != b {
        return None;
    }
    let m = x + y;
    let z = m - x;
    (m.is_finite() && (x - (m - z)) + (y - z) == 0.).then_some(m)
}
fn split_exact_linear_pcurve(c: &UvCurve) -> Result<(UvCurve, UvCurve), PcurveError> {
    if c.axis().degree() != 1 || c.poles().len() != 2 || c.weights() != [1., 1.] {
        return Err(PcurveError::InvalidInput);
    }
    let [a, b] = c.axis().domain();
    let m = exact_midpoint(a, b).ok_or(PcurveError::InvalidInput)?;
    let p = c.poles();
    let mid = [
        exact_midpoint(p[0][0], p[1][0]).ok_or(PcurveError::InvalidInput)?,
        exact_midpoint(p[0][1], p[1][1]).ok_or(PcurveError::InvalidInput)?,
    ];
    let (left, right) = c.split_bezier(m)?;
    if left.weights() != [1., 1.]
        || right.weights() != [1., 1.]
        || left.poles() != [p[0], mid]
        || right.poles() != [mid, p[1]]
    {
        return Err(PcurveError::InvalidInput);
    }
    Ok((left, right))
}
fn validate_rectangular_multicell(
    a: &crate::nurbs::Surface,
    b: &crate::nurbs::Surface,
    ca: &UvCurve,
    cb: &UvCurve,
    tol: f64,
) -> Result<PcurveEvidence, PcurveError> {
    let mut work = vec![(ca.clone(), cb.clone(), 0)];
    let mut total = PcurveEvidence {
        lift_gap_bound_mm: 0.,
        max_sample_gap_mm: 0.,
        denominator_lower_bound: f64::INFINITY,
        floating_margin_mm: 0.,
        stations: 0,
    };
    while let Some((ca, cb, depth)) = work.pop() {
        match validate_paired_pcurves(a, b, &ca, &cb, tol) {
            Ok(e) => {
                total.lift_gap_bound_mm = total.lift_gap_bound_mm.max(e.lift_gap_bound_mm);
                total.max_sample_gap_mm = total.max_sample_gap_mm.max(e.max_sample_gap_mm);
                total.denominator_lower_bound =
                    total.denominator_lower_bound.min(e.denominator_lower_bound);
                total.floating_margin_mm = total.floating_margin_mm.max(e.floating_margin_mm);
                total.stations += e.stations;
            }
            Err(PcurveError::UnsupportedCell { .. }) if depth < 12 => {
                let (al, ar) = split_exact_linear_pcurve(&ca)?;
                let (bl, br) = split_exact_linear_pcurve(&cb)?;
                work.push((ar, br, depth + 1));
                work.push((al, bl, depth + 1));
            }
            Err(e) => return Err(e),
        }
    }
    Ok(total)
}

fn sew_impl(
    faces: &[NativeSewFace],
    tolerance_mm: f64,
    allow_hole: bool,
    allow_circle: bool,
    offset_hole_ring_limit: usize,
    allow_rectangular_hole: bool,
    boundary_profile: SewBoundaryProfile<'_>,
) -> Result<NativeTrimShell, NativeSewError> {
    let allow_any_holes = matches!(
        boundary_profile,
        SewBoundaryProfile::Region | SewBoundaryProfile::RegionLegacy
    );
    let mut used_nonlinear = 0;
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
            || (rings.len() != 1
                && !(allow_hole && admitted_holed_face(f))
                && !(allow_circle && admitted_circle_annulus(f))
                && !admitted_offset_circle_holes_with_limit(f, offset_hole_ring_limit)
                && !(allow_rectangular_hole && admitted_original_rectangular_hole(f))
                && !(allow_any_holes && f.region.rings_alternate()))
            || rings.iter().map(Vec::len).sum::<usize>() != f.arcs.len()
            || total > 4096
        {
            return Err(NativeSewError::InvalidFace { face_id: f.id });
        }
        let mut ids = BTreeSet::new();
        let mut corners = BTreeSet::new();
        let mut offset = 0;
        for ring in rings {
            for (local, curve) in ring.iter().enumerate() {
                let j = offset + local;
                let arc = f.arcs[j];
                let next = f.arcs[offset + (local + 1) % ring.len()];
                if arc.edge_id == 0
                    || arc.vertices.contains(&0)
                    || arc.vertices[0] == arc.vertices[1]
                    || !ids.insert(arc.edge_id)
                    || !corners.insert(arc.vertices[0])
                    || arc.vertices[1] != next.vertices[0]
                {
                    return Err(NativeSewError::InvalidFace { face_id: f.id });
                }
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
            offset += ring.len();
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
        let ca = curve(fa, a.arc_index).ok_or(NativeSewError::InvalidFace { face_id: fa.id })?;
        let cb = curve(fb, b.arc_index).ok_or(NativeSewError::InvalidFace { face_id: fb.id })?;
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
        let special = if let SewBoundaryProfile::NonlinearRolling(proofs) = boundary_profile {
            let p = proofs.iter().find(|p| p.edge_id == id);
            if (fa.id == 7 || fb.id == 7) != p.is_some() {
                return Err(NativeSewError::InvalidInput);
            }
            p
        } else {
            None
        };
        let evidence = if let Some(p) = special {
            let (band, source) = if a.face_id == 7 { (a, b) } else { (b, a) };
            if band.face_id != 7
                || source.face_id != p.source_face_id
                || band.arc_index != p.band_arc_index
                || source.arc_index != p.source_arc_index
                || !p.lift_gap_bound_mm.is_finite()
                || p.lift_gap_bound_mm > tolerance_mm
                || !p.max_sample_gap_mm.is_finite()
                || p.max_sample_gap_mm > p.lift_gap_bound_mm
                || !p.denominator_lower_bound.is_finite()
                || p.denominator_lower_bound <= 0.
                || !p.floating_margin_mm.is_finite()
                || p.floating_margin_mm < 0.
                || p.stations != 17
            {
                return Err(NativeSewError::InvalidInput);
            }
            used_nonlinear += 1;
            PcurveEvidence {
                lift_gap_bound_mm: p.lift_gap_bound_mm,
                max_sample_gap_mm: p.max_sample_gap_mm,
                denominator_lower_bound: p.denominator_lower_bound,
                floating_margin_mm: p.floating_margin_mm,
                stations: p.stations,
            }
        } else {
            let validator = if matches!(boundary_profile, SewBoundaryProfile::MulticellRectangle) {
                validate_rectangular_multicell
            } else {
                validate_paired_pcurves
            };
            let ev = validator(
                fa.region.surface(),
                fb.region.surface(),
                ca,
                cb,
                tolerance_mm,
            );
            match ev {
                Err(PcurveError::UnsupportedDegree)
                    if matches!(boundary_profile, SewBoundaryProfile::Region) =>
                {
                    crate::intersection::high_degree_boundary::validate_tensor_boundary_pair(
                        fa.region.surface(),
                        fb.region.surface(),
                        ca,
                        cb,
                        tolerance_mm,
                    )
                }
                other => other,
            }
            .map_err(|source| NativeSewError::Seam {
                edge_id: id,
                source,
            })?
        };
        neighbors.entry(a.face_id).or_default().push(b.face_id);
        neighbors.entry(b.face_id).or_default().push(a.face_id);
        edges.push(NativeSewEdge {
            id,
            uses: [*a, *b],
            evidence,
        });
    }
    if let SewBoundaryProfile::NonlinearRolling(proofs) = boundary_profile {
        if used_nonlinear != proofs.len() {
            return Err(NativeSewError::InvalidInput);
        }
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
    let face_euler: isize = faces
        .iter()
        .map(|f| 2 - f.region.loops().len() as isize)
        .sum();
    let euler = vertex_count as isize - edges.len() as isize + face_euler;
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
