//! Bounded genuine direct edits on the certified native cylinder family.
//! Draft builds exact rational frustum supports, cap move regenerates
//! neighboring vertical surfaces, and removal reconstructs the original
//! annular-cut target caps. Stable role identities are retained, but
//! changed supports are explicitly identified as regenerated.
use super::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CylinderDraftAnchor {
    Bottom,
    Top,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CylinderEditFaceStatus {
    Unchanged,
    Regenerated,
    Removed,
}
#[derive(Clone, Debug, PartialEq)]
pub enum CylinderEditError {
    UnsupportedSelection,
    InvalidAngle,
    Infeasible,
    SourceMismatch,
    Native(CylinderBooleanError),
}
type ER<T> = Result<T, CylinderEditError>;

#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedDraftedCylinder {
    shell: NativeTrimShell,
    original: NativeCylinderSpec,
    radii: [f64; 2],
    anchor: CylinderDraftAnchor,
    requested_angle_deg: f64,
    actual_angle_deg: f64,
    volume: [f64; 2],
}
impl EmbeddedDraftedCylinder {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn original_spec(&self) -> NativeCylinderSpec {
        self.original
    }
    pub fn radii_mm(&self) -> [f64; 2] {
        self.radii
    }
    pub fn anchor(&self) -> CylinderDraftAnchor {
        self.anchor
    }
    pub fn requested_angle_deg(&self) -> f64 {
        self.requested_angle_deg
    }
    pub fn actual_angle_deg(&self) -> f64 {
        self.actual_angle_deg
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn original_face_status(&self, id: u64) -> Option<CylinderEditFaceStatus> {
        if !(1..=6).contains(&id) {
            return None;
        }
        if id
            == match self.anchor {
                CylinderDraftAnchor::Bottom => 5,
                CylinderDraftAnchor::Top => 6,
            }
        {
            Some(CylinderEditFaceStatus::Unchanged)
        } else {
            Some(CylinderEditFaceStatus::Regenerated)
        }
    }
}
fn frustum_side(s: NativeCylinderSpec, radii: [f64; 2], i: usize) -> R<Surface> {
    let a = quarter(
        NativeCylinderSpec {
            radius_mm: radii[0],
            ..s
        },
        i,
    )?;
    let b = quarter(
        NativeCylinderSpec {
            radius_mm: radii[1],
            ..s
        },
        i,
    )?;
    let mut poles = vec![];
    for (c, z) in [(&a, s.z_mm[0]), (&b, s.z_mm[1])] {
        poles.extend(c.poles().iter().map(|p| [p[0], p[1], z]));
    }
    Surface::new(
        axis(2, 0., 1.)?,
        axis(1, 0., 1.)?,
        poles,
        [a.weights(), b.weights()].concat(),
    )
    .map_err(CylinderBooleanError::Geometry)
}
fn topology(s: &NativeTrimShell) -> ER<()> {
    if (
        s.faces().len(),
        s.edges().len(),
        s.vertex_count(),
        s.euler_characteristic(),
        s.genus(),
    ) != (6, 12, 8, 2, 0)
    {
        return Err(CylinderEditError::Native(CylinderBooleanError::Topology));
    }
    Ok(())
}
/// Draft the entire cylindrical wall family (all four exact original
/// quarter-side face IDs), keeping one actual original cap fixed.
/// One isolated quarter-face draft is not a complete compatible ring.
/// Angle is the signed radial slope away from the fixed anchor. The
/// represented radius is committed only if its measured actual angle
/// meets the explicit request tolerance; no exact transcendental
/// angle arithmetic is claimed.
pub fn draft_native_cylinder(
    source: &EmbeddedNativeCylinder,
    selected_faces: &[u64],
    anchor: CylinderDraftAnchor,
    angle_deg: f64,
    angle_tolerance_deg: f64,
    tolerance_mm: f64,
) -> ER<EmbeddedDraftedCylinder> {
    use CylinderEditError::*;
    let mut ids = selected_faces.to_vec();
    ids.sort_unstable();
    if ids != [1, 2, 3, 4] {
        return Err(UnsupportedSelection);
    }
    if !angle_deg.is_finite()
        || angle_deg.abs() > 45.
        || !angle_tolerance_deg.is_finite()
        || !(0. < angle_tolerance_deg && angle_tolerance_deg <= 0.1)
    {
        return Err(InvalidAngle);
    }
    let s = source.spec;
    validate(s, tolerance_mm).map_err(Native)?;
    let height = s.z_mm[1] - s.z_mm[0];
    let new_radius = s.radius_mm + height * angle_deg.to_radians().tan();
    let edited = NativeCylinderSpec {
        radius_mm: new_radius,
        ..s
    };
    validate(edited, tolerance_mm).map_err(|_| Infeasible)?;
    if new_radius == s.radius_mm {
        return Err(Infeasible);
    }
    let actual = ((new_radius - s.radius_mm) / height).atan().to_degrees();
    if !actual.is_finite() || (actual - angle_deg).abs() > angle_tolerance_deg {
        return Err(Infeasible);
    }
    let radii = match anchor {
        CylinderDraftAnchor::Bottom => [s.radius_mm, new_radius],
        CylinderDraftAnchor::Top => [new_radius, s.radius_mm],
    };
    let mut faces = vec![];
    for i in 0..4 {
        faces.push(NativeSewFace {
            id: 1 + i,
            region: rectangle(frustum_side(s, radii, i as usize).map_err(Native)?)
                .map_err(Native)?,
            reversed: false,
            arcs: side_arcs(i),
        });
    }
    for top in [false, true] {
        let fixed = matches!(
            (anchor, top),
            (CylinderDraftAnchor::Bottom, false) | (CylinderDraftAnchor::Top, true)
        );
        faces.push(if fixed {
            original_face(source, if top { 6 } else { 5 })
                .map_err(Native)?
                .clone()
        } else {
            cap_face(edited, top).map_err(Native)?
        });
    }
    let shell = sew_closed_native_trim_shell(&faces, tolerance_mm)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    topology(&shell)?;
    let a = P::exact(radii[0]);
    let b = P::exact(radii[1]);
    let sum = a.mul(a).add(a.mul(b)).add(b.mul(b));
    let raw = pi().mul(h(s)).mul(sum);
    let volume = P::outward(raw.lo / 3., raw.hi / 3.)
        .finish()
        .map_err(Native)?;
    Ok(EmbeddedDraftedCylinder {
        shell,
        original: s,
        radii,
        anchor,
        requested_angle_deg: angle_deg,
        actual_angle_deg: actual,
        volume,
    })
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCylinderCapMove {
    original: NativeCylinderSpec,
    selected_face: u64,
    offset_mm: f64,
    result: EmbeddedNativeCylinder,
}
impl NativeCylinderCapMove {
    pub fn result(&self) -> &EmbeddedNativeCylinder {
        &self.result
    }
    pub fn original_spec(&self) -> NativeCylinderSpec {
        self.original
    }
    pub fn selected_face(&self) -> u64 {
        self.selected_face
    }
    pub fn offset_mm(&self) -> f64 {
        self.offset_mm
    }
    pub fn original_face_status(&self, id: u64) -> Option<CylinderEditFaceStatus> {
        if !(1..=6).contains(&id) {
            None
        } else if id == 11 - self.selected_face {
            Some(CylinderEditFaceStatus::Unchanged)
        } else {
            Some(CylinderEditFaceStatus::Regenerated)
        }
    }
}
/// Move one actual original planar cylinder cap along world Z. The
/// opposite cap is retained verbatim; all neighboring side supports
/// regenerate with unchanged exact circular XY coefficients, original
/// face/edge/vertex identities, and new actual native Z extent.
pub fn move_native_cylinder_cap(
    source: &EmbeddedNativeCylinder,
    face_id: u64,
    offset_mm: f64,
    tolerance_mm: f64,
) -> ER<NativeCylinderCapMove> {
    use CylinderEditError::*;
    if ![5, 6].contains(&face_id) {
        return Err(UnsupportedSelection);
    }
    if !offset_mm.is_finite() || offset_mm == 0. {
        return Err(Infeasible);
    }
    let original = source.spec;
    let mut s = original;
    let i = (face_id - 5) as usize;
    s.z_mm[i] = add(s.z_mm[i], offset_mm).map_err(Native)?;
    validate(s, tolerance_mm).map_err(|_| Infeasible)?;
    let result = build_native_cylinder(s, tolerance_mm).map_err(Native)?;
    if original_face(source, 11 - face_id).map_err(Native)?
        != original_face(&result, 11 - face_id).map_err(Native)?
    {
        return Err(SourceMismatch);
    }
    Ok(NativeCylinderCapMove {
        original,
        selected_face: face_id,
        offset_mm,
        result,
    })
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCylinderHoleRemoval {
    result: EmbeddedNativeCylinder,
    removed_faces: Vec<u64>,
    removed_edges: Vec<u64>,
    removed_vertices: Vec<u64>,
}
impl NativeCylinderHoleRemoval {
    pub fn result(&self) -> &EmbeddedNativeCylinder {
        &self.result
    }
    pub fn removed_faces(&self) -> &[u64] {
        &self.removed_faces
    }
    pub fn removed_edges(&self) -> &[u64] {
        &self.removed_edges
    }
    pub fn removed_vertices(&self) -> &[u64] {
        &self.removed_vertices
    }
    pub fn restored_cap_ids(&self) -> [u64; 2] {
        [5, 6]
    }
}
/// Actual bounded remove-and-heal of a previously certified native
/// coaxial through-hole. The original target cylinder is required,
/// not inferred from a mesh or unresolved arbitrary hole. Check its
/// unchanged outer supports, exact outer cap rings and source IDs,
/// remove the inner wall and hole uses, then sew the original target
/// cap disks with the existing unchanged outer wall faces.
pub fn remove_native_cylindrical_hole(
    body: &EmbeddedCylinderDifference,
    target: &EmbeddedNativeCylinder,
    tolerance_mm: f64,
) -> ER<NativeCylinderHoleRemoval> {
    use CylinderEditError::*;
    if body.target_spec() != target.spec {
        return Err(SourceMismatch);
    }
    validate(target.spec, tolerance_mm).map_err(Native)?;
    let mut faces = vec![];
    for id in 1..=4 {
        let f = body
            .shell
            .faces()
            .iter()
            .find(|f| f.id == id)
            .ok_or(SourceMismatch)?;
        if f != original_face(target, id).map_err(Native)?
            || body.original_face(id)
                != Some(CylinderSourceFace {
                    operand: CylinderOperand::Target,
                    original_face_id: id,
                    retrimmed: false,
                    reversed_from_source: false,
                })
        {
            return Err(SourceMismatch);
        }
        faces.push(f.clone());
    }
    for id in [5, 6] {
        let f = body
            .shell
            .faces()
            .iter()
            .find(|f| f.id == id)
            .ok_or(SourceMismatch)?;
        let original = original_face(target, id).map_err(Native)?;
        if f.region.surface() != original.region.surface()
            || f.region.loops().len() != 2
            || f.region.loops()[0] != original.region.loops()[0]
            || f.arcs[..4] != original.arcs
            || f.reversed != original.reversed
        {
            return Err(SourceMismatch);
        }
        faces.push(original.clone());
    }
    let shell = sew_closed_native_trim_shell(&faces, tolerance_mm)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    topology(&shell)?;
    if shell.faces() != target.shell.faces() {
        return Err(SourceMismatch);
    }
    let result = EmbeddedNativeCylinder {
        spec: target.spec,
        shell,
        volume: target.volume,
    };
    let removed_faces = body
        .shell
        .faces()
        .iter()
        .filter(|f| f.id >= 1000)
        .map(|f| f.id)
        .collect();
    let removed_edges = body
        .shell
        .edges()
        .iter()
        .filter(|e| e.id >= 1000)
        .map(|e| e.id)
        .collect();
    let removed_vertices = body
        .vertices
        .keys()
        .filter(|v| **v >= 1000)
        .copied()
        .collect();
    Ok(NativeCylinderHoleRemoval {
        result,
        removed_faces,
        removed_edges,
        removed_vertices,
    })
}
