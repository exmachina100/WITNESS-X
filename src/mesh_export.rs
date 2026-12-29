//! Deterministic bounded mesh exchange (STL, OBJ and 3MF Core).
//! Serializes the actual approximate native display mesh, not its NURBS model.
use crate::{cross, display_mesh::NativeDisplayMesh, distance, norm, Point};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MeshFormat {
    StlBinary,
    Obj,
    ThreeMf,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MeshExportOptions {
    /// Maximum allowed STL f64->f32 vertex distance in millimetres.
    pub stl_quantization_mm: f64,
}
impl Default for MeshExportOptions {
    fn default() -> Self {
        Self {
            stl_quantization_mm: 1e-5,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MeshExportError {
    InvalidInput,
    InvalidTopology,
    NonRegularTriangle,
    NonPositiveVolume,
    Quantization { measured_mm: f64, limit_mm: f64 },
    QuantizationCollision,
    ComplexityLimit,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MeshExportEvidence {
    pub vertices: usize,
    pub triangles: usize,
    pub edges: usize,
    pub euler_characteristic: isize,
    pub signed_mesh_volume_mm3: f64,
    pub max_serialization_position_gap_mm: f64,
    /// OBJ groups preserve native source face and edge IDs; STL/3MF Core do not.
    pub native_id_groups: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub struct MeshExport {
    pub format: MeshFormat,
    pub bytes: Vec<u8>,
    pub evidence: MeshExportEvidence,
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn normal(p: [Point; 3]) -> Result<Point, MeshExportError> {
    let n = cross(sub(p[1], p[0]), sub(p[2], p[0]));
    let m = norm(n);
    if !m.is_finite() || m <= 0. {
        return Err(MeshExportError::NonRegularTriangle);
    }
    Ok(n.map(|x| x / m))
}
fn validate(
    mesh: &NativeDisplayMesh,
    positions: &[Point],
) -> Result<MeshExportEvidence, MeshExportError> {
    if !(4..=250_000).contains(&positions.len()) || !(4..=500_000).contains(&mesh.triangles.len()) {
        return Err(MeshExportError::ComplexityLimit);
    }
    if mesh.vertices.len() != positions.len() || positions.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(MeshExportError::InvalidInput);
    }
    let mut incidence = BTreeMap::<[usize; 2], Vec<(usize, bool)>>::new();
    let mut links = BTreeMap::<usize, Vec<[usize; 2]>>::new();
    let mut used = BTreeSet::new();
    let mut volume = 0.;
    let mut absolute = 0.;
    let origin = positions[0];
    for (idx, t) in mesh.triangles.iter().enumerate() {
        let v = t.corners.map(|c| c.vertex);
        if v.iter().any(|&k| k >= positions.len()) || v[0] == v[1] || v[1] == v[2] || v[2] == v[0] {
            return Err(MeshExportError::InvalidTopology);
        }
        used.extend(v);
        let p = v.map(|k| positions[k]);
        let n = normal(p)?;
        if t.corners.iter().any(|c| {
            c.normal.iter().any(|x| !x.is_finite())
                || (norm(c.normal) - 1.).abs() > 1e-8
                || dot(n, c.normal) <= 0.
        }) {
            return Err(MeshExportError::NonRegularTriangle);
        }
        let q = p.map(|x| sub(x, origin));
        let term = dot(q[0], cross(q[1], q[2])) / 6.;
        volume += term;
        absolute += term.abs();
        for k in 0..3 {
            let a = v[k];
            let b = v[(k + 1) % 3];
            let c = v[(k + 2) % 3];
            let uses = incidence.entry([a.min(b), a.max(b)]).or_default();
            uses.push((idx, a < b));
            if uses.len() > 2 {
                return Err(MeshExportError::InvalidTopology);
            }
            links.entry(a).or_default().push([b, c]);
        }
    }
    if used.len() != positions.len() || incidence.values().any(|v| v.len() != 2 || v[0].1 == v[1].1)
    {
        return Err(MeshExportError::InvalidTopology);
    }
    // Reject pinched/nonmanifold vertex links, not just two-use edges.
    for fan in links.values() {
        let mut next = BTreeMap::new();
        let mut prev = BTreeSet::new();
        for &[a, b] in fan {
            if next.insert(a, b).is_some() || !prev.insert(b) {
                return Err(MeshExportError::InvalidTopology);
            }
        }
        let start = *next.keys().next().ok_or(MeshExportError::InvalidTopology)?;
        let mut at = start;
        while let Some(n) = next.remove(&at) {
            at = n;
        }
        if at != start || !next.is_empty() {
            return Err(MeshExportError::InvalidTopology);
        }
    }
    let mut adjacency = vec![Vec::new(); mesh.triangles.len()];
    for v in incidence.values() {
        adjacency[v[0].0].push(v[1].0);
        adjacency[v[1].0].push(v[0].0);
    }
    let mut seen = BTreeSet::new();
    let mut pending = vec![0];
    while let Some(t) = pending.pop() {
        if seen.insert(t) {
            pending.extend_from_slice(&adjacency[t]);
        }
    }
    if seen.len() != mesh.triangles.len() {
        return Err(MeshExportError::InvalidTopology);
    }
    let euler = positions.len() as isize - incidence.len() as isize + mesh.triangles.len() as isize;
    if euler != mesh.evidence.mesh_euler {
        return Err(MeshExportError::InvalidTopology);
    }
    if !volume.is_finite() || volume <= absolute * f64::EPSILON * mesh.triangles.len() as f64 * 32.
    {
        return Err(MeshExportError::NonPositiveVolume);
    }
    let mut face_ids = BTreeSet::new();
    face_ids.extend(mesh.triangles.iter().map(|t| t.face_id));
    if face_ids.len() != mesh.evidence.native_faces
        || mesh.edges.len() != mesh.evidence.native_edges
    {
        return Err(MeshExportError::InvalidTopology);
    }
    let mut native_edges = BTreeSet::new();
    for e in &mesh.edges {
        if !native_edges.insert(e.edge_id)
            || e.samples.len() < 2
            || e.samples.iter().any(|&k| k >= positions.len())
            || e.face_ids[0] == e.face_ids[1]
            || e.face_ids.iter().any(|id| !face_ids.contains(id))
        {
            return Err(MeshExportError::InvalidTopology);
        }
        for samples in e.samples.windows(2) {
            let [a, b] = [samples[0], samples[1]];
            let uses = incidence
                .get(&[a.min(b), a.max(b)])
                .ok_or(MeshExportError::InvalidTopology)?;
            let ids = [
                mesh.triangles[uses[0].0].face_id,
                mesh.triangles[uses[1].0].face_id,
            ];
            if !e.face_ids.iter().all(|id| ids.contains(id)) {
                return Err(MeshExportError::InvalidTopology);
            }
        }
    }
    Ok(MeshExportEvidence {
        vertices: positions.len(),
        triangles: mesh.triangles.len(),
        edges: incidence.len(),
        euler_characteristic: euler,
        signed_mesh_volume_mm3: volume,
        max_serialization_position_gap_mm: 0.,
        native_id_groups: false,
    })
}
fn u16le(b: &mut Vec<u8>, v: u16) {
    b.extend(v.to_le_bytes());
}
fn u32le(b: &mut Vec<u8>, v: u32) {
    b.extend(v.to_le_bytes());
}
fn crc32(bytes: &[u8]) -> u32 {
    let mut c = 0xffff_ffffu32;
    for &b in bytes {
        c ^= u32::from(b);
        for _ in 0..8 {
            c = (c >> 1) ^ (0xedb8_8320 & (0u32.wrapping_sub(c & 1)));
        }
    }
    !c
}
/// Minimal deterministic ZIP STORE package (three OPC parts; no compression/ZIP64).
fn zip(parts: &[(&str, &[u8])]) -> Result<Vec<u8>, MeshExportError> {
    let mut out = vec![];
    let mut directory = vec![];
    for (name, data) in parts {
        let offset = u32::try_from(out.len()).map_err(|_| MeshExportError::ComplexityLimit)?;
        let size = u32::try_from(data.len()).map_err(|_| MeshExportError::ComplexityLimit)?;
        let len = u16::try_from(name.len()).map_err(|_| MeshExportError::ComplexityLimit)?;
        let crc = crc32(data);
        u32le(&mut out, 0x04034b50);
        u16le(&mut out, 20);
        u16le(&mut out, 0);
        u16le(&mut out, 0);
        u16le(&mut out, 0);
        u16le(&mut out, 33);
        u32le(&mut out, crc);
        u32le(&mut out, size);
        u32le(&mut out, size);
        u16le(&mut out, len);
        u16le(&mut out, 0);
        out.extend(name.as_bytes());
        out.extend(*data);
        u32le(&mut directory, 0x02014b50);
        u16le(&mut directory, 20);
        u16le(&mut directory, 20);
        u16le(&mut directory, 0);
        u16le(&mut directory, 0);
        u16le(&mut directory, 0);
        u16le(&mut directory, 33);
        u32le(&mut directory, crc);
        u32le(&mut directory, size);
        u32le(&mut directory, size);
        u16le(&mut directory, len);
        u16le(&mut directory, 0);
        u16le(&mut directory, 0);
        u16le(&mut directory, 0);
        u16le(&mut directory, 0);
        u32le(&mut directory, 0);
        u32le(&mut directory, offset);
        directory.extend(name.as_bytes());
    }
    let offset = u32::try_from(out.len()).map_err(|_| MeshExportError::ComplexityLimit)?;
    let size = u32::try_from(directory.len()).map_err(|_| MeshExportError::ComplexityLimit)?;
    let count = u16::try_from(parts.len()).map_err(|_| MeshExportError::ComplexityLimit)?;
    out.extend(directory);
    u32le(&mut out, 0x06054b50);
    u16le(&mut out, 0);
    u16le(&mut out, 0);
    u16le(&mut out, count);
    u16le(&mut out, count);
    u32le(&mut out, size);
    u32le(&mut out, offset);
    u16le(&mut out, 0);
    Ok(out)
}
fn three_mf(mesh: &NativeDisplayMesh, pos: &[Point]) -> Result<Vec<u8>, MeshExportError> {
    const CT: &str = r#"<?xml version="1.0" encoding="UTF-8"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>"#;
    const RELS: &str = r#"<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Target="/3D/3dmodel.model" Id="rel-1" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>"#;
    let mut model = String::from(
        r#"<?xml version="1.0" encoding="UTF-8"?><model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02"><resources><object id="1" name="Witness native mesh" type="model"><mesh><vertices>"#,
    );
    for &[x, y, z] in pos {
        write!(model, r#"<vertex x="{x:.17e}" y="{y:.17e}" z="{z:.17e}"/>"#).unwrap();
    }
    model.push_str("</vertices><triangles>");
    for t in &mesh.triangles {
        let [a, b, c] = t.corners.map(|c| c.vertex);
        write!(model, r#"<triangle v1="{a}" v2="{b}" v3="{c}"/>"#).unwrap();
    }
    model.push_str(
        r#"</triangles></mesh></object></resources><build><item objectid="1"/></build></model>"#,
    );
    zip(&[
        ("[Content_Types].xml", CT.as_bytes()),
        ("_rels/.rels", RELS.as_bytes()),
        ("3D/3dmodel.model", model.as_bytes()),
    ])
}
fn obj(mesh: &NativeDisplayMesh, pos: &[Point]) -> Vec<u8> {
    let mut text=String::from("# Witness X native display mesh; positions interpreted as millimetres\no WitnessNativeMesh\n");
    for &[x, y, z] in pos {
        writeln!(text, "v {x:.17e} {y:.17e} {z:.17e}").unwrap();
    }
    for t in &mesh.triangles {
        for c in t.corners {
            let [x, y, z] = c.normal;
            writeln!(text, "vn {x:.17e} {y:.17e} {z:.17e}").unwrap();
        }
    }
    let mut prior = None;
    for (i, t) in mesh.triangles.iter().enumerate() {
        if prior != Some(t.face_id) {
            writeln!(text, "g native_face_{}", t.face_id).unwrap();
            prior = Some(t.face_id);
        }
        text.push('f');
        for (k, c) in t.corners.iter().enumerate() {
            write!(text, " {}//{}", c.vertex + 1, 3 * i + k + 1).unwrap();
        }
        text.push('\n');
    }
    for e in &mesh.edges {
        writeln!(text, "g native_edge_{}", e.edge_id).unwrap();
        text.push('l');
        for k in &e.samples {
            write!(text, " {}", k + 1).unwrap();
        }
        text.push('\n');
    }
    text.into_bytes()
}
fn stl(mesh: &NativeDisplayMesh, pos: &[Point]) -> Result<Vec<u8>, MeshExportError> {
    let mut out = vec![0; 80];
    let header = b"Witness X native approximate millimetre mesh";
    out[..header.len()].copy_from_slice(header);
    let count =
        u32::try_from(mesh.triangles.len()).map_err(|_| MeshExportError::ComplexityLimit)?;
    u32le(&mut out, count);
    for t in &mesh.triangles {
        let p = t.corners.map(|c| pos[c.vertex]);
        let n = normal(p)?;
        for v in [n, p[0], p[1], p[2]] {
            for x in v {
                out.extend((x as f32).to_le_bytes());
            }
        }
        u16le(&mut out, 0);
    }
    Ok(out)
}
/// Native bounded export, not a certified self-intersection-free manufacturing mesh.
/// Validate topology independently, require one positive oriented connected body;
/// never silently merge different vertex identities or loosen binary precision.
pub fn export_native_display_mesh(
    mesh: &NativeDisplayMesh,
    format: MeshFormat,
    options: MeshExportOptions,
) -> Result<MeshExport, MeshExportError> {
    if !options.stl_quantization_mm.is_finite() || options.stl_quantization_mm <= 0. {
        return Err(MeshExportError::InvalidInput);
    }
    let positions: Vec<_> = mesh.vertices.iter().map(|v| v.position_mm).collect();
    let mut evidence = validate(mesh, &positions)?;
    let bytes = match format {
        MeshFormat::Obj => {
            evidence.native_id_groups = true;
            obj(mesh, &positions)
        }
        MeshFormat::ThreeMf => three_mf(mesh, &positions)?,
        MeshFormat::StlBinary => {
            let mut gap = 0.0_f64;
            let mut unique = BTreeSet::new();
            let mut rounded = Vec::with_capacity(positions.len());
            for p in &positions {
                let q = p.map(|x| x as f32);
                if q.iter().any(|x| !x.is_finite()) {
                    return Err(MeshExportError::QuantizationCollision);
                }
                let key = q.map(|x| if x == 0. { 0 } else { x.to_bits() });
                if !unique.insert(key) {
                    return Err(MeshExportError::QuantizationCollision);
                }
                let q = q.map(f64::from);
                gap = gap.max(distance(*p, q));
                rounded.push(q);
            }
            if gap > options.stl_quantization_mm {
                return Err(MeshExportError::Quantization {
                    measured_mm: gap,
                    limit_mm: options.stl_quantization_mm,
                });
            }
            let rounded_evidence = validate(mesh, &rounded)?;
            if rounded_evidence.euler_characteristic != evidence.euler_characteristic {
                return Err(MeshExportError::InvalidTopology);
            }
            evidence = rounded_evidence;
            evidence.max_serialization_position_gap_mm = gap;
            stl(mesh, &rounded)?
        }
    };
    Ok(MeshExport {
        format,
        bytes,
        evidence,
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn crc_standard_check_value() {
        assert_eq!(crc32(b"123456789"), 0xcbf4_3926);
    }
}
