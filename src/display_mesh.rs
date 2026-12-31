//! Native display tessellation for bounded disks, annuli and multi-hole faces.
//! Approximate draw geometry; original NURBS and directed shell identities stay intact.
use crate::{
    cross, distance, norm,
    open_trim_mesh::{mesh_open_trim_region, OpenTrimMeshError, OpenTrimMeshOptions},
    sewing::{NativeHoledTrimShell, NativeSewEdge, NativeSewFace, NativeTrimShell},
    trim::TrimLocation,
    Point,
};
use std::collections::BTreeMap;

type Uv = [f64; 2];

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DisplayMeshOptions {
    pub edge_divisions: usize,
    pub radial_divisions: usize,
    /// Maximum observed source/chord and source/triangle sampled deviation, not a whole-surface bound.
    pub sampled_deviation_mm: f64,
    pub seam_gap_mm: f64,
}
impl Default for DisplayMeshOptions {
    fn default() -> Self {
        Self {
            edge_divisions: 8,
            radial_divisions: 8,
            sampled_deviation_mm: 0.05,
            seam_gap_mm: 1e-8,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum DisplayVertexSource {
    NativeVertex(u64),
    /// Ordinal follows increasing native endpoint ID, independent of face traversal.
    NativeEdgeSample {
        edge_id: u64,
        ordinal: usize,
        divisions: usize,
    },
    FaceInterior {
        face_id: u64,
        ordinal: usize,
    },
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DisplayVertex {
    pub position_mm: Point,
    pub source: DisplayVertexSource,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DisplayCorner {
    pub vertex: usize,
    pub uv: Uv,
    pub normal: Point,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DisplayTriangle {
    pub face_id: u64,
    /// Per-corner UVs and oriented native normals preserve hard seams.
    pub corners: [DisplayCorner; 3],
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DisplayEdge {
    pub edge_id: u64,
    pub endpoint_ids: [u64; 2],
    pub face_ids: [u64; 2],
    /// Canonical polyline indices, including the exact endpoint vertices.
    pub samples: Vec<usize>,
}
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct DisplayMeshEvidence {
    pub max_shared_gap_mm: f64,
    pub max_boundary_chord_sample_mm: f64,
    pub max_surface_triangle_sample_mm: f64,
    pub native_faces: usize,
    pub native_edges: usize,
    pub native_vertices: usize,
    pub mesh_euler: isize,
    pub hole_faces: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeDisplayMesh {
    pub vertices: Vec<DisplayVertex>,
    pub triangles: Vec<DisplayTriangle>,
    pub edges: Vec<DisplayEdge>,
    pub evidence: DisplayMeshEvidence,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DisplayMeshError {
    InvalidOptions,
    UnsupportedFace {
        face_id: u64,
    },
    SourceEvaluation {
        face_id: u64,
    },
    NonRegularTriangle {
        face_id: u64,
    },
    SharedGap {
        source: DisplayVertexSource,
        measured_mm: f64,
        limit_mm: f64,
    },
    Tolerance {
        measured_mm: f64,
        limit_mm: f64,
    },
    InvalidIncidence,
    ComplexityLimit,
}

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn lerp(a: Uv, b: Uv, t: f64) -> Uv {
    std::array::from_fn(|k| a[k] + (b[k] - a[k]) * t)
}
fn area(a: Uv, b: Uv, c: Uv) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}
fn signed_area(p: &[Uv]) -> f64 {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum::<f64>()
        * 0.5
}
fn convex(p: &[Uv], sign: f64) -> bool {
    p.len() >= 3
        && signed_area(p) * sign > 1e-12
        && (0..p.len()).all(|i| {
            let (a, b, c) = (p[i], p[(i + 1) % p.len()], p[(i + 2) % p.len()]);
            area(a, b, c) * sign >= -1e-12
        })
}
struct Builder {
    mesh: NativeDisplayMesh,
    vertices: BTreeMap<DisplayVertexSource, usize>,
    options: DisplayMeshOptions,
}
impl Builder {
    fn vertex(
        &mut self,
        source: DisplayVertexSource,
        position: Point,
    ) -> Result<usize, DisplayMeshError> {
        if let Some(&idx) = self.vertices.get(&source) {
            let gap = distance(self.mesh.vertices[idx].position_mm, position);
            if !gap.is_finite() || gap > self.options.seam_gap_mm {
                return Err(DisplayMeshError::SharedGap {
                    source,
                    measured_mm: gap,
                    limit_mm: self.options.seam_gap_mm,
                });
            }
            self.mesh.evidence.max_shared_gap_mm = self.mesh.evidence.max_shared_gap_mm.max(gap);
            return Ok(idx);
        }
        if self.mesh.vertices.len() >= 250_000 {
            return Err(DisplayMeshError::ComplexityLimit);
        }
        let idx = self.mesh.vertices.len();
        self.mesh.vertices.push(DisplayVertex {
            position_mm: position,
            source,
        });
        self.vertices.insert(source, idx);
        Ok(idx)
    }
}
struct FaceBuilder<'a> {
    build: &'a mut Builder,
    face: &'a NativeSewFace,
    bounds: [[f64; 2]; 2],
    sign: f64,
    interior: usize,
}
impl FaceBuilder<'_> {
    fn normalized(&self, uv: Uv) -> Uv {
        std::array::from_fn(|k| {
            (uv[k] - self.bounds[k][0]) / (self.bounds[k][1] - self.bounds[k][0])
        })
    }
    fn unsupported(&self) -> DisplayMeshError {
        DisplayMeshError::UnsupportedFace {
            face_id: self.face.id,
        }
    }
    fn source_error(&self) -> DisplayMeshError {
        DisplayMeshError::SourceEvaluation {
            face_id: self.face.id,
        }
    }
    fn corner(
        &mut self,
        uv: Uv,
        source: DisplayVertexSource,
    ) -> Result<DisplayCorner, DisplayMeshError> {
        let jet = self
            .face
            .region
            .surface()
            .jet_ordered(uv[0], uv[1], 1)
            .map_err(|_| self.source_error())?;
        let n = cross(jet[1][0], jet[0][1]);
        let m = norm(n);
        let scale = norm(jet[1][0]) * norm(jet[0][1]);
        if !m.is_finite() || !scale.is_finite() || m <= 1e-10 * scale || m <= 0. {
            return Err(self.source_error());
        }
        let sign = if self.face.reversed {
            -self.sign
        } else {
            self.sign
        };
        let vertex = self.build.vertex(source, jet[0][0])?;
        Ok(DisplayCorner {
            vertex,
            uv,
            normal: n.map(|v| v * sign / m),
        })
    }
    fn interior(&mut self, uv: Uv) -> Result<DisplayCorner, DisplayMeshError> {
        if self
            .face
            .region
            .classify(uv)
            .map_err(|_| self.source_error())?
            != TrimLocation::Inside
        {
            return Err(self.unsupported());
        }
        let source = DisplayVertexSource::FaceInterior {
            face_id: self.face.id,
            ordinal: self.interior,
        };
        self.interior += 1;
        self.corner(uv, source)
    }
    fn boundary(
        &mut self,
        ring: usize,
        offset: usize,
    ) -> Result<Vec<DisplayCorner>, DisplayMeshError> {
        let mut result = vec![];
        let n = self.build.options.edge_divisions;
        for (j, curve) in self.face.region.loops()[ring].iter().enumerate() {
            let arc = self
                .face
                .arcs
                .get(offset + j)
                .ok_or_else(|| self.unsupported())?;
            let [lo, hi] = curve.axis().domain();
            let mut row = vec![];
            for k in 0..=n {
                let t = if k == n {
                    hi
                } else {
                    lo + (hi - lo) * k as f64 / n as f64
                };
                let uv = curve.jet(t).map_err(|_| self.source_error())?[0];
                let source = match k {
                    0 => DisplayVertexSource::NativeVertex(arc.vertices[0]),
                    k if k == n => DisplayVertexSource::NativeVertex(arc.vertices[1]),
                    _ => DisplayVertexSource::NativeEdgeSample {
                        edge_id: arc.edge_id,
                        ordinal: if arc.vertices[0] < arc.vertices[1] {
                            k
                        } else {
                            n - k
                        },
                        divisions: n,
                    },
                };
                row.push(self.corner(uv, source)?);
            }
            for k in 0..n {
                let a = self.build.mesh.vertices[row[k].vertex].position_mm;
                let b = self.build.mesh.vertices[row[k + 1].vertex].position_mm;
                for fraction in [0.25, 0.5, 0.75] {
                    let t = lo + (hi - lo) * (k as f64 + fraction) / n as f64;
                    let uv = curve.jet(t).map_err(|_| self.source_error())?[0];
                    let actual = self
                        .face
                        .region
                        .surface()
                        .jet_ordered(uv[0], uv[1], 0)
                        .map_err(|_| self.source_error())?[0][0];
                    let linear = std::array::from_fn(|i| a[i] + fraction * (b[i] - a[i]));
                    self.build.mesh.evidence.max_boundary_chord_sample_mm = self
                        .build
                        .mesh
                        .evidence
                        .max_boundary_chord_sample_mm
                        .max(distance(actual, linear));
                }
            }
            result.extend_from_slice(&row[..n]);
        }
        Ok(result)
    }
    fn emit(&mut self, mut c: [DisplayCorner; 3]) -> Result<(), DisplayMeshError> {
        if self.build.mesh.triangles.len() >= 500_000 {
            return Err(DisplayMeshError::ComplexityLimit);
        }
        let [a, b, d] = c.map(|v| self.normalized(v.uv));
        if area(a, b, d) * self.sign <= 1e-14 {
            return Err(DisplayMeshError::NonRegularTriangle {
                face_id: self.face.id,
            });
        }
        let centroid = std::array::from_fn(|k| (c[0].uv[k] + c[1].uv[k] + c[2].uv[k]) / 3.);
        if self
            .face
            .region
            .classify(centroid)
            .map_err(|_| self.source_error())?
            != TrimLocation::Inside
        {
            return Err(self.unsupported());
        }
        if self.face.reversed {
            c.swap(1, 2);
        }
        let p = c.map(|v| self.build.mesh.vertices[v.vertex].position_mm);
        let n = cross(sub(p[1], p[0]), sub(p[2], p[0]));
        if !norm(n).is_finite()
            || norm(n) <= 0.
            || c.iter()
                .any(|v| n.iter().zip(v.normal).map(|(a, b)| a * b).sum::<f64>() <= 0.)
        {
            return Err(DisplayMeshError::NonRegularTriangle {
                face_id: self.face.id,
            });
        }
        for weights in [[1. / 3.; 3], [0.5, 0.5, 0.], [0., 0.5, 0.5], [0.5, 0., 0.5]] {
            let uv: Uv = std::array::from_fn(|k| (0..3).map(|i| weights[i] * c[i].uv[k]).sum());
            let actual = self
                .face
                .region
                .surface()
                .jet_ordered(uv[0], uv[1], 0)
                .map_err(|_| self.source_error())?[0][0];
            let linear = std::array::from_fn(|k| (0..3).map(|i| weights[i] * p[i][k]).sum());
            self.build.mesh.evidence.max_surface_triangle_sample_mm = self
                .build
                .mesh
                .evidence
                .max_surface_triangle_sample_mm
                .max(distance(actual, linear));
        }
        self.build.mesh.triangles.push(DisplayTriangle {
            face_id: self.face.id,
            corners: c,
        });
        Ok(())
    }
    fn strip(
        &mut self,
        outer: &[DisplayCorner],
        inner: &[DisplayCorner],
    ) -> Result<(), DisplayMeshError> {
        for i in 0..outer.len() {
            let j = (i + 1) % outer.len();
            self.emit([outer[i], outer[j], inner[j]])?;
            self.emit([outer[i], inner[j], inner[i]])?;
        }
        Ok(())
    }
    fn disk(&mut self, outer: &[DisplayCorner]) -> Result<(), DisplayMeshError> {
        let count = outer.len();
        let center: Uv =
            std::array::from_fn(|k| outer.iter().map(|c| c.uv[k]).sum::<f64>() / count as f64);
        let center_corner = self.interior(center)?;
        let n = self.build.options.radial_divisions;
        let mut previous = vec![];
        for k in 1..=n {
            let row = if k == n {
                outer.to_vec()
            } else {
                outer
                    .iter()
                    .map(|c| self.interior(lerp(center, c.uv, k as f64 / n as f64)))
                    .collect::<Result<Vec<_>, _>>()?
            };
            if previous.is_empty() {
                for i in 0..count {
                    self.emit([row[i], row[(i + 1) % count], center_corner])?;
                }
            } else {
                self.strip(&row, &previous)?;
            }
            previous = row;
        }
        Ok(())
    }
    fn annulus(
        &mut self,
        outer: &[DisplayCorner],
        mut inner: Vec<DisplayCorner>,
    ) -> Result<(), DisplayMeshError> {
        if outer.len() != inner.len() {
            return Err(self.unsupported());
        }
        let o: Vec<_> = outer.iter().map(|c| self.normalized(c.uv)).collect();
        let mut i: Vec<_> = inner.iter().map(|c| self.normalized(c.uv)).collect();
        if signed_area(&i) * self.sign < 0. {
            inner.reverse();
            i.reverse();
        }
        if !convex(&i, self.sign) {
            return Err(self.unsupported());
        }
        let len = o.len();
        // Find a cyclic registration preserving orientation of every strip cell.
        // The union must have the exact polygonal area of the outer minus inner ring.
        let shift = (0..len)
            .filter_map(|shift| {
                let valid = (0..len).all(|k| {
                    let j = (k + 1) % len;
                    let a = i[(k + shift) % len];
                    let b = i[(j + shift) % len];
                    area(o[k], o[j], b) * self.sign > 1e-14 && area(o[k], b, a) * self.sign > 1e-14
                });
                let score = (0..len)
                    .map(|k| {
                        let a = o[k];
                        let b = i[(k + shift) % len];
                        (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)
                    })
                    .sum::<f64>();
                valid.then_some((shift, score))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(shift, _)| shift)
            .ok_or_else(|| self.unsupported())?;
        inner.rotate_left(shift);
        let n = self.build.options.radial_divisions;
        let mut previous = inner.clone();
        for k in 1..=n {
            let row = if k == n {
                outer.to_vec()
            } else {
                inner
                    .iter()
                    .zip(outer)
                    .map(|(a, b)| self.interior(lerp(a.uv, b.uv, k as f64 / n as f64)))
                    .collect::<Result<Vec<_>, _>>()?
            };
            self.strip(&row, &previous)?;
            previous = row;
        }
        Ok(())
    }

    /// Reuse the audited constrained trim triangulation on the original face.
    /// Its boundary subdivisions must equal the shell-wide native edge stations:
    /// no post-triangulation snapping or independent boundary refinement.
    fn multi_hole(&mut self, outer: &[DisplayCorner]) -> Result<f64, DisplayMeshError> {
        let n = self.build.options.edge_divisions;
        let open = mesh_open_trim_region(
            &self.face.region,
            OpenTrimMeshOptions {
                boundary_divisions: n,
                refinement_levels: 0,
                sampled_deviation_mm: self.build.options.sampled_deviation_mm,
            },
        )
        .map_err(|error| match error {
            OpenTrimMeshError::Tolerance {
                measured_mm,
                limit_mm,
            } => DisplayMeshError::Tolerance {
                measured_mm,
                limit_mm,
            },
            OpenTrimMeshError::ComplexityLimit => DisplayMeshError::ComplexityLimit,
            OpenTrimMeshError::SourceEvaluation => self.source_error(),
            OpenTrimMeshError::NonRegularTriangle => DisplayMeshError::NonRegularTriangle {
                face_id: self.face.id,
            },
            OpenTrimMeshError::InvalidIncidence | OpenTrimMeshError::InvalidSourceMapping => {
                DisplayMeshError::InvalidIncidence
            }
            _ => self.unsupported(),
        })?;
        let ring_lengths: Vec<_> = self.face.region.loops().iter().map(Vec::len).collect();
        let mut rings = vec![outer.to_vec()];
        let mut offset = ring_lengths[0];
        for (ring, &len) in ring_lengths.iter().enumerate().skip(1) {
            rings.push(self.boundary(ring, offset)?);
            offset += len;
        }
        let mut corners = vec![None; open.vertices.len()];
        // Match by original loop, arc and exact ordinal. The same native
        // edge sample index is used by its adjacent side face.
        for arc in &open.arcs {
            let row = rings
                .get(arc.ring)
                .ok_or(DisplayMeshError::InvalidIncidence)?;
            if arc.stations.len() != n + 1 || arc.arc >= ring_lengths[arc.ring] {
                return Err(DisplayMeshError::InvalidIncidence);
            }
            for (k, station) in arc.stations.iter().take(n).enumerate() {
                let corner = row[arc.arc * n + k];
                let src = open
                    .vertices
                    .get(station.vertex)
                    .ok_or(DisplayMeshError::InvalidIncidence)?;
                if src.uv != corner.uv || corners[station.vertex].replace(corner).is_some() {
                    return Err(DisplayMeshError::InvalidIncidence);
                }
            }
        }
        let corners = corners
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or(DisplayMeshError::InvalidIncidence)?;
        // The open face triangulator consistently chooses positive UV winding;
        // the closed shell's face winding and normal orientation remain native.
        for triangle in &open.triangles {
            let mut c = triangle.map(|k| corners[k]);
            if self.sign < 0. {
                c.swap(1, 2);
            }
            self.emit(c)?;
        }
        // Independently recover the target polygon's area from the actual
        // native boundary corner rings, not from the imported triangles.
        let ring_area = |row: &[DisplayCorner]| {
            signed_area(
                &row.iter()
                    .map(|c| self.normalized(c.uv))
                    .collect::<Vec<_>>(),
            )
            .abs()
        };
        Ok(ring_area(&rings[0]) - rings[1..].iter().map(|r| ring_area(r)).sum::<f64>())
    }
}
fn build(
    faces: &[NativeSewFace],
    edges: &[NativeSewEdge],
    expected_vertices: usize,
    euler: isize,
    options: DisplayMeshOptions,
) -> Result<NativeDisplayMesh, DisplayMeshError> {
    if !(2..=32).contains(&options.edge_divisions)
        || !(1..=32).contains(&options.radial_divisions)
        || !options.sampled_deviation_mm.is_finite()
        || options.sampled_deviation_mm <= 0.
        || !options.seam_gap_mm.is_finite()
        || options.seam_gap_mm <= 0.
        || options.seam_gap_mm > 0.01
    {
        return Err(DisplayMeshError::InvalidOptions);
    }
    let mut build = Builder {
        mesh: NativeDisplayMesh {
            vertices: vec![],
            triangles: vec![],
            edges: vec![],
            evidence: DisplayMeshEvidence {
                native_faces: faces.len(),
                native_edges: edges.len(),
                native_vertices: expected_vertices,
                ..DisplayMeshEvidence::default()
            },
        },
        vertices: BTreeMap::new(),
        options,
    };
    for face in faces {
        let rings = face.region.loops();
        if !(1..=9).contains(&rings.len())
            || (rings.len() == 2 && (rings[0].len() != 4 || rings[1].len() != 4))
        {
            return Err(DisplayMeshError::UnsupportedFace { face_id: face.id });
        }
        let s = face.region.surface();
        let bounds = [s.axes().0.domain(), s.axes().1.domain()];
        let mut fb = FaceBuilder {
            build: &mut build,
            face,
            bounds,
            sign: 1.,
            interior: 0,
        };
        let mut ring_points = vec![];
        for curve in &rings[0] {
            let [lo, hi] = curve.axis().domain();
            for k in 0..options.edge_divisions {
                let uv = curve
                    .jet(lo + (hi - lo) * k as f64 / options.edge_divisions as f64)
                    .map_err(|_| fb.source_error())?[0];
                ring_points.push(fb.normalized(uv));
            }
        }
        fb.sign = signed_area(&ring_points).signum();
        if !convex(&ring_points, fb.sign) {
            return Err(fb.unsupported());
        }
        let outer = fb.boundary(0, 0)?;
        let start = fb.build.mesh.triangles.len();
        let target_area = if rings.len() > 2 {
            let target = fb.multi_hole(&outer)?;
            fb.build.mesh.evidence.hole_faces += 1;
            target
        } else if rings.len() == 2 {
            let inner = fb.boundary(1, rings[0].len())?;
            let i: Vec<_> = inner.iter().map(|c| fb.normalized(c.uv)).collect();
            let target = signed_area(&ring_points).abs() - signed_area(&i).abs();
            fb.annulus(&outer, inner)?;
            fb.build.mesh.evidence.hole_faces += 1;
            target
        } else {
            fb.disk(&outer)?;
            signed_area(&ring_points).abs()
        };
        let actual = fb.build.mesh.triangles[start..]
            .iter()
            .map(|t| {
                let [a, b, c] = t.corners.map(|c| fb.normalized(c.uv));
                area(a, b, c).abs() * 0.5
            })
            .sum::<f64>();
        if target_area <= 0. || (actual - target_area).abs() > 1e-9 * target_area.max(1.) {
            return Err(fb.unsupported());
        }
    }
    let n = options.edge_divisions;
    for edge in edges {
        let mut ids = edge.uses[0].vertices;
        ids.sort_unstable();
        let samples = (0..=n)
            .map(|k| {
                let source = match k {
                    0 => DisplayVertexSource::NativeVertex(ids[0]),
                    k if k == n => DisplayVertexSource::NativeVertex(ids[1]),
                    _ => DisplayVertexSource::NativeEdgeSample {
                        edge_id: edge.id,
                        ordinal: k,
                        divisions: n,
                    },
                };
                build
                    .vertices
                    .get(&source)
                    .copied()
                    .ok_or(DisplayMeshError::InvalidIncidence)
            })
            .collect::<Result<Vec<_>, _>>()?;
        build.mesh.edges.push(DisplayEdge {
            edge_id: edge.id,
            endpoint_ids: ids,
            face_ids: edge.uses.map(|u| u.face_id),
            samples,
        });
    }
    // Exact indexed topological incidence with opposite directed edge uses.
    let mut incidence = BTreeMap::<[usize; 2], (usize, isize)>::new();
    for t in &build.mesh.triangles {
        let ids = t.corners.map(|c| c.vertex);
        for k in 0..3 {
            let a = ids[k];
            let b = ids[(k + 1) % 3];
            if a == b {
                return Err(DisplayMeshError::InvalidIncidence);
            }
            let v = incidence.entry([a.min(b), a.max(b)]).or_default();
            v.0 += 1;
            v.1 += if a < b { 1 } else { -1 };
        }
    }
    if incidence
        .values()
        .any(|&(count, orientation)| count != 2 || orientation != 0)
        || build
            .vertices
            .keys()
            .filter(|k| matches!(k, DisplayVertexSource::NativeVertex(_)))
            .count()
            != expected_vertices
    {
        return Err(DisplayMeshError::InvalidIncidence);
    }
    for e in &build.mesh.edges {
        if e.samples
            .windows(2)
            .any(|s| !incidence.contains_key(&[s[0].min(s[1]), s[0].max(s[1])]))
        {
            return Err(DisplayMeshError::InvalidIncidence);
        }
    }
    build.mesh.evidence.mesh_euler = build.mesh.vertices.len() as isize - incidence.len() as isize
        + build.mesh.triangles.len() as isize;
    if build.mesh.evidence.mesh_euler != euler {
        return Err(DisplayMeshError::InvalidIncidence);
    }
    let measured = build
        .mesh
        .evidence
        .max_boundary_chord_sample_mm
        .max(build.mesh.evidence.max_surface_triangle_sample_mm);
    if measured > options.sampled_deviation_mm {
        return Err(DisplayMeshError::Tolerance {
            measured_mm: measured,
            limit_mm: options.sampled_deviation_mm,
        });
    }
    Ok(build.mesh)
}
/// Tessellate an already admitted native closed disk-face shell.
pub fn mesh_native_shell(
    shell: &NativeTrimShell,
    options: DisplayMeshOptions,
) -> Result<NativeDisplayMesh, DisplayMeshError> {
    build(
        shell.faces(),
        shell.edges(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        options,
    )
}
/// Tessellate the admitted holed native shell, retaining all original hole rings.
pub fn mesh_native_holed_shell(
    shell: &NativeHoledTrimShell,
    options: DisplayMeshOptions,
) -> Result<NativeDisplayMesh, DisplayMeshError> {
    build(
        shell.faces(),
        shell.edges(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        options,
    )
}
pub mod certified;
