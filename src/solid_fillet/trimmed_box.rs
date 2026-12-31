//! Selected exterior top-edge blends on an existing, trimmed box shell.
//! A strict source-chart and clearance gate keeps the original blind pocket.
//! No claim for arbitrary exterior topology or the pocket mouth itself.
use super::{directed_loop_offset, OrthogonalBoxSolid, Result, SolidFilletError, SEAM};
use crate::{
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewFace},
    shell_boolean::measure_shell,
    trim::FreeTrimRegion,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone)]
pub struct TrimmedBoxTopFillet {
    original: NativeHoledTrimShell,
    shell: NativeHoledTrimShell,
}
impl TrimmedBoxTopFillet {
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn matches_source(&self, source: &NativeHoledTrimShell) -> bool {
        self.original == *source
    }
}
fn unique_insert(map: &mut BTreeMap<u64, u64>, key: u64, value: u64) -> Result<()> {
    if map.get(&key).is_some_and(|old| *old != value)
        || map.iter().any(|(&k, &v)| k != key && v == value)
    {
        return Err(SolidFilletError::Geometry);
    }
    map.insert(key, value);
    Ok(())
}
fn mapped(map: &BTreeMap<u64, u64>, base: u64, id: u64) -> Result<u64> {
    map.get(&id)
        .copied()
        .or_else(|| base.checked_add(id))
        .ok_or(SolidFilletError::InvalidInput)
}
/// Refuses unrecognized original charts, rim selections, non-box exteriors
/// and any pocket whose full positive-weight support hull approaches a
/// selected blend band. The actual current top outer edge identities are
/// selected, not positions in an inferred body. Preserve original face
/// identities/supports, the entire pocket, and all unchanged exterior arcs.
/// The existing exact rational mitered top-chain construction is used only
/// after the six exterior source charts and their actual boundaries match.
pub fn fillet_trimmed_box_top_edges(
    source: &NativeHoledTrimShell,
    edges: &[u64],
    radius: f64,
) -> Result<TrimmedBoxTopFillet> {
    if edges.is_empty()
        || edges.len() > 4
        || edges.iter().collect::<BTreeSet<_>>().len() != edges.len()
    {
        return Err(SolidFilletError::InvalidInput);
    }
    let top: Vec<_> = source
        .faces()
        .iter()
        .filter(|f| f.region.loops().len() > 1)
        .collect();
    let [top] = top.as_slice() else {
        return Err(SolidFilletError::InvalidInput);
    };
    let p = top.region.surface().poles();
    if p.len() != 4
        || top.reversed
        || top.region.loops().len() != 2
        || top.region.loops()[0].len() != 4
    {
        return Err(SolidFilletError::InvalidInput);
    }
    let lo = [
        p[0][0],
        p[0][1],
        source
            .faces()
            .iter()
            .flat_map(|f| f.region.surface().poles())
            .map(|p| p[2])
            .fold(f64::INFINITY, f64::min),
    ];
    let hi = p[3];
    let reference = OrthogonalBoxSolid::new(lo, hi)?;
    let mut original = BTreeMap::new();
    let mut top_offset = None;
    for canonical in reference.shell().faces() {
        let matches: Vec<_> = source
            .faces()
            .iter()
            .filter(|f| f.region.surface() == canonical.region.surface())
            .collect();
        let [actual] = matches.as_slice() else {
            return Err(SolidFilletError::InvalidInput);
        };
        let offset = directed_loop_offset(&actual.region.loops()[0], &canonical.region.loops()[0])
            .ok_or(SolidFilletError::InvalidInput)?;
        if actual.reversed != canonical.reversed
            || (canonical.id != 6 && actual.region.loops().len() != 1)
            || (canonical.id == 6 && actual.id != top.id)
        {
            return Err(SolidFilletError::InvalidInput);
        }
        if canonical.id == 6 {
            top_offset = Some(offset);
        }
        original.insert(canonical.id, *actual);
    }
    let mut selected = [false; 4];
    let top_offset = top_offset.ok_or(SolidFilletError::InvalidInput)?;
    for &edge in edges {
        let i = top.arcs[..4]
            .iter()
            .position(|a| a.edge_id == edge)
            .ok_or(SolidFilletError::InvalidInput)?;
        selected[(i + top_offset) % 4] = true;
    }
    let rounded = reference.fillet_top_edges(selected, radius)?;
    let pocket: Vec<&NativeSewFace> = source
        .faces()
        .iter()
        .filter(|f| !original.values().any(|a| a.id == f.id))
        .collect();
    // Full support hull clearance, not a sampled curve or tessellation.
    // The unchanged pocket remains strictly outside every exterior cut.
    let inset_lo = [
        lo[0] + if selected[3] { radius } else { 0. },
        lo[1] + if selected[0] { radius } else { 0. },
    ];
    let inset_hi = [
        hi[0] - if selected[1] { radius } else { 0. },
        hi[1] - if selected[2] { radius } else { 0. },
    ];
    let inside =
        |p: &[f64; 3]| (0..2).all(|k| p[k] > inset_lo[k] + SEAM && p[k] < inset_hi[k] - SEAM);
    if pocket.is_empty()
        || pocket.iter().any(|f| {
            f.region
                .surface()
                .poles()
                .iter()
                .any(|p| !inside(p) || p[2] <= lo[2] + SEAM)
        })
    {
        return Err(SolidFilletError::InvalidInput);
    }
    // The hole's actual pcurve control hull must also clear the inset.
    // Its exact original affine planar chart was checked above.
    for c in &top.region.loops()[1] {
        for uv in c.poles() {
            let p = top
                .region
                .surface()
                .jet_ordered(uv[0], uv[1], 0)
                .map_err(|_| SolidFilletError::Geometry)?[0][0];
            if !inside(&p) {
                return Err(SolidFilletError::InvalidInput);
            }
        }
    }

    let face_base = source
        .faces()
        .iter()
        .map(|f| f.id)
        .max()
        .ok_or(SolidFilletError::InvalidInput)?;
    let edge_base = source
        .edges()
        .iter()
        .map(|e| e.id)
        .max()
        .ok_or(SolidFilletError::InvalidInput)?;
    let vertex_base = source
        .faces()
        .iter()
        .flat_map(|f| f.arcs.iter().flat_map(|a| a.vertices))
        .max()
        .ok_or(SolidFilletError::InvalidInput)?;
    let mut edge_map = BTreeMap::new();
    let mut vertex_map = BTreeMap::new();
    for output in rounded.shell().faces() {
        if let Some(old) = original.get(&output.id) {
            for (i, c) in output.region.loops()[0].iter().enumerate() {
                if let Some(j) = old.region.loops()[0].iter().position(|q| q == c) {
                    unique_insert(&mut edge_map, output.arcs[i].edge_id, old.arcs[j].edge_id)?;
                    for k in 0..2 {
                        unique_insert(
                            &mut vertex_map,
                            output.arcs[i].vertices[k],
                            old.arcs[j].vertices[k],
                        )?;
                    }
                }
            }
        }
    }
    // Preserve exact existing pocket pcurves, arcs, faces and IDs.
    let mut faces: Vec<_> = pocket.into_iter().cloned().collect();
    for candidate in rounded.shell().faces() {
        let mut f = candidate.clone();
        let is_top = f.id == 6;
        if let Some(old) = original.get(&f.id) {
            f.id = old.id;
        } else {
            f.id = face_base
                .checked_add(f.id)
                .ok_or(SolidFilletError::InvalidInput)?;
        }
        for a in &mut f.arcs {
            a.edge_id = mapped(&edge_map, edge_base, a.edge_id)?;
            for v in &mut a.vertices {
                *v = mapped(&vertex_map, vertex_base, *v)?;
            }
        }
        if is_top {
            f.region = FreeTrimRegion::new(
                top.region.surface().clone(),
                f.region.loops()[0].clone(),
                vec![top.region.loops()[1].clone()],
            )
            .map_err(|_| SolidFilletError::Geometry)?;
            f.arcs.extend_from_slice(&top.arcs[4..]);
        }
        faces.push(f);
    }
    // Unchanged Boolean-result seams may have been admitted at the existing
    // Boolean 1e-6 mm target. Newly introduced seams independently meet SEAM.
    let shell =
        sew_closed_native_region_shell(&faces, 1e-6).map_err(|_| SolidFilletError::Sewing)?;
    if shell.genus() != source.genus()
        || shell
            .edges()
            .iter()
            .any(|e| e.id > edge_base && e.evidence.lift_gap_bound_mm > SEAM)
    {
        return Err(SolidFilletError::Sewing);
    }
    let before = measure_shell(source)
        .map_err(|_| SolidFilletError::Measurement)?
        .volume_mm3;
    let box_before = measure_shell(reference.shell())
        .map_err(|_| SolidFilletError::Measurement)?
        .volume_mm3;
    let box_after = measure_shell(rounded.shell())
        .map_err(|_| SolidFilletError::Measurement)?
        .volume_mm3;
    let actual = measure_shell(&shell)
        .map_err(|_| SolidFilletError::Measurement)?
        .volume_mm3;
    let expected = before - (box_before - box_after);
    if actual <= 0. || !actual.is_finite() || (actual - expected).abs() > 1e-7 * expected.max(1.) {
        return Err(SolidFilletError::Measurement);
    }
    Ok(TrimmedBoxTopFillet {
        original: source.clone(),
        shell,
    })
}
