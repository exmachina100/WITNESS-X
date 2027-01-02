//! Exact regularized full-height offset cylindrical Difference admission.
//! No tolerance-aware flush dispatcher is used by this bounded lane.
use super::*;
use crate::cylinder_boolean::{
    build_native_cylinder, offset_cylinder_through_difference, EmbeddedNativeCylinder,
    NativeCylinderSpec,
};

struct CertifiedCylinder {
    cylinder: EmbeddedNativeCylinder,
    // Canonical builder face ID -> actual source face ID; actual source
    // labels may be arbitrary, but geometric regions and incidence must agree.
    faces: BTreeMap<u64, u64>,
}

/// Infer a candidate only from the cap start positions. This is not a
/// sampled fit. The exact builder and a complete oriented region/edge/
/// vertex bijection below are the admission proof, not the inference.
fn recognize(shell: &NativeHoledTrimShell, tolerance: f64) -> Option<CertifiedCylinder> {
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (6, 12, 8, 2, 0)
    {
        return None;
    }
    let mut caps = Vec::new();
    for face in shell.faces() {
        if let Some((2, z)) = plane(face) {
            caps.push((z, face));
        }
    }
    if caps.len() != 2 {
        return None;
    }
    caps.sort_by(|a, b| a.0.total_cmp(&b.0));
    let [(zlo, low), (zhi, _)] = caps.as_slice() else {
        return None;
    };
    let [ring] = low.region.loops() else {
        return None;
    };
    let [first, second, _, _] = ring.as_slice() else {
        return None;
    };
    // The canonical first quarter starts at (+r,0) and its successor
    // starts at (0,+r), in identity XY coordinates. Alternative chart
    // representations or rotated pcurve ordering are intentionally refused.
    let a = first.poles().first()?;
    let b = second.poles().first()?;
    let spec = NativeCylinderSpec {
        center_mm: [b[0], a[1]],
        radius_mm: a[0] - b[0],
        z_mm: [*zlo, *zhi],
    };
    let cylinder = build_native_cylinder(spec, tolerance).ok()?;
    let mut faces = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut used = BTreeSet::new();
    for canonical in cylinder.shell().faces() {
        // Complete exact positive rational support, native knots/weights,
        // all pcurves, region and traversal, not merely geometric points.
        let matches: Vec<_> = shell
            .faces()
            .iter()
            .filter(|f| f.region == canonical.region && f.reversed == canonical.reversed)
            .collect();
        let [actual] = matches.as_slice() else {
            return None;
        };
        if !used.insert(actual.id) || actual.arcs.len() != canonical.arcs.len() {
            return None;
        }
        for (a, c) in actual.arcs.iter().zip(&canonical.arcs) {
            bind(&mut edges, a.edge_id, c.edge_id).ok()?;
            for (av, cv) in a.vertices.into_iter().zip(c.vertices) {
                bind(&mut vertices, av, cv).ok()?;
            }
        }
        faces.insert(canonical.id, actual.id);
    }
    if faces.len() != 6 || used.len() != 6 || edges.len() != 12 || vertices.len() != 8 {
        return None;
    }
    Some(CertifiedCylinder { cylinder, faces })
}

/// A single through cylinder with the exact original axial height and
/// strict certified L1 containment inherits the existing embedded
/// native offset-cylinder enclosure proof. Returning None is only an
/// unsupported profile: the regularized caller retains its old strict
/// transverse path and all previous refusals.
pub(super) fn difference(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    tolerance: f64,
) -> R<Option<NativeSolid>> {
    let (Some(stock), Some(tool)) = (recognize(a, tolerance), recognize(b, tolerance)) else {
        return Ok(None);
    };
    let va = positive(a, 0, tolerance)?.volume_mm3;
    let vb = positive(b, 1, tolerance)?.volume_mm3;
    let Ok(cut) = offset_cylinder_through_difference(
        &stock.cylinder,
        std::slice::from_ref(&tool.cylinder),
        tolerance,
    ) else {
        // Includes unequal height, tangent/overlap and unproved containment.
        return Ok(None);
    };
    if !cut.enclosure_verified() {
        return Err(ShellBooleanError::InvalidInput);
    }
    let shell = cut.shell();
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (10, 24, 16, 0, 1)
    {
        return Err(ShellBooleanError::InvalidInput);
    }
    // Exact reconstructed source representations were proved equal above;
    // return each actual original source face identity, even when input
    // labels are reindexed. Tool side traversal is reversed by Difference.
    let mut sources = BTreeMap::new();
    for f in shell.faces() {
        let src = cut
            .original_face(f.id)
            .ok_or(ShellBooleanError::InvalidInput)?;
        let operand = src.original.operand_index;
        let (map, body) = match operand {
            0 => (&stock.faces, a),
            1 => (&tool.faces, b),
            _ => return Err(ShellBooleanError::InvalidInput),
        };
        let face_id = *map
            .get(&src.original.original_id)
            .ok_or(ShellBooleanError::InvalidInput)?;
        let original = body
            .faces()
            .iter()
            .find(|x| x.id == face_id)
            .ok_or(ShellBooleanError::InvalidInput)?;
        if f.region.surface() != original.region.surface()
            || f.reversed != (original.reversed ^ src.reversed_from_source)
            || (!src.retrimmed && f.region != original.region)
        {
            return Err(ShellBooleanError::InvalidInput);
        }
        sources.insert(f.id, NativeBooleanSourceFace { operand, face_id });
    }
    let result = NativeSolid::new(vec![(shell.clone(), sources)])?;
    let result = flush_sane(result, [va, vb], NativeBooleanOperation::Difference)?;
    let v = result.measure().volume_mm3;
    let [lo, hi] = cut.volume_bounds_mm3();
    // Same existing measure consistency scale as the regularized and
    // flush callers; geometric admission and paired lifts are exact.
    let slack = 1e-6 * va.max(vb);
    if (v - (va - vb)).abs() > slack || v < lo - slack || v > hi + slack {
        return Err(ShellBooleanError::InconsistentVolume { volume_mm3: v });
    }
    Ok(Some(result))
}
