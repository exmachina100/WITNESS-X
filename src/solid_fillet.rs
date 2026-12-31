//! Exact native circular-rim fillet on an admitted cylindrical solid.
//! Restricts the original cylinder and planar cap, inserts rational torus
//! quadrants, and validates the complete oriented manifold at fixed tolerance.
use crate::{
    nurbs::{Axis, Surface},
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    shell_boolean::measure_shell,
    trim::{FreeTrimRegion, UvCurve},
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SolidFilletError {
    InvalidInput,
    Geometry,
    Sewing,
    Measurement,
}
type Result<T> = std::result::Result<T, SolidFilletError>;
type P = [f64; 3];
type UV = [f64; 2];
const W: f64 = std::f64::consts::FRAC_1_SQRT_2;
const SEAM: f64 = 1e-7;
#[derive(Debug, Clone)]
pub struct CylinderRimSolid {
    center: UV,
    z: f64,
    radius: f64,
    height: f64,
    phase: f64,
    shell: NativeHoledTrimShell,
}
#[derive(Debug, Clone)]
pub struct RimFillet {
    original: CylinderRimSolid,
    shell: NativeHoledTrimShell,
    volume_mm3: f64,
}
impl RimFillet {
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn volume_mm3(&self) -> f64 {
        self.volume_mm3
    }
    pub fn matches_source(&self, s: &CylinderRimSolid) -> bool {
        self.original.center == s.center
            && self.original.z == s.z
            && self.original.radius == s.radius
            && self.original.height == s.height
            && self.original.phase == s.phase
            && self.original.shell.faces() == s.shell.faces()
    }
}
fn axis(degree: usize) -> Result<Axis> {
    Axis::new(
        degree,
        [vec![0.; degree + 1], vec![1.; degree + 1]].concat(),
    )
    .map_err(|_| SolidFilletError::Geometry)
}
/// Exact directed loop equality up to starting-arc rotation. No reversal,
/// refit, tolerance, or source trim/edge identity change is permitted.
fn directed_loop_offset(actual: &[UvCurve], reference: &[UvCurve]) -> Option<usize> {
    if actual.is_empty() || actual.len() != reference.len() {
        return None;
    }
    let n = actual.len();
    let mut matches = (0..n).filter(|&offset| {
        actual
            .iter()
            .enumerate()
            .all(|(i, curve)| *curve == reference[(i + offset) % n])
    });
    let offset = matches.next()?;
    matches.next().is_none().then_some(offset)
}
fn line(a: UV, b: UV) -> Result<UvCurve> {
    UvCurve::new(axis(1)?, vec![a, b], vec![1.; 2]).map_err(|_| SolidFilletError::Geometry)
}
fn face(
    id: u64,
    s: Surface,
    curves: Vec<UvCurve>,
    edge_ids: &[u64],
    vertices: &[u64],
    reversed: bool,
) -> Result<NativeSewFace> {
    let arcs = edge_ids
        .iter()
        .enumerate()
        .map(|(i, &edge_id)| NativeSewArc {
            edge_id,
            vertices: [vertices[i], vertices[(i + 1) % vertices.len()]],
        })
        .collect();
    Ok(NativeSewFace {
        id,
        region: FreeTrimRegion::new(s, curves, vec![]).map_err(|_| SolidFilletError::Geometry)?,
        reversed,
        arcs,
    })
}
fn vertex(layer: usize, i: usize) -> u64 {
    (4 * layer + i % 4 + 1) as u64
}
fn ring(layer: usize, i: usize) -> u64 {
    vertex(layer, i)
}
fn vertical(layer: usize, i: usize) -> u64 {
    100 + vertex(layer, i)
}
fn strip(id: u64, s: Surface, upper: f64, i: usize, layer: usize) -> Result<NativeSewFace> {
    strip_range(id, s, 0., upper, i, layer)
}
fn strip_range(
    id: u64,
    s: Surface,
    lower: f64,
    upper: f64,
    i: usize,
    layer: usize,
) -> Result<NativeSewFace> {
    let p = [[0., lower], [1., lower], [1., upper], [0., upper]];
    let curves = (0..4)
        .map(|j| line(p[j], p[(j + 1) % 4]))
        .collect::<Result<Vec<_>>>()?;
    face(
        id,
        s,
        curves,
        &[
            ring(layer, i),
            vertical(layer, i + 1),
            ring(layer + 1, i),
            vertical(layer, i),
        ],
        &[
            vertex(layer, i),
            vertex(layer, i + 1),
            vertex(layer + 1, i + 1),
            vertex(layer + 1, i),
        ],
        false,
    )
}
fn directions(phase: f64) -> [UV; 4] {
    let (s, c) = phase.sin_cos();
    [[c, s], [-s, c], [-c, -s], [s, -c]]
}
fn quarter(d: &[UV; 4], i: usize) -> [UV; 3] {
    let a = d[i];
    let b = d[(i + 1) % 4];
    [a, [a[0] + b[0], a[1] + b[1]], b]
}
fn world(c: UV, d: UV, r: f64, z: f64) -> P {
    [c[0] + r * d[0], c[1] + r * d[1], z]
}
fn cap_surface(c: UV, r: f64, z: f64) -> Result<Surface> {
    let q = 1.5 * r;
    Surface::new(
        axis(1)?,
        axis(1)?,
        vec![
            [c[0] - q, c[1] - q, z],
            [c[0] + q, c[1] - q, z],
            [c[0] - q, c[1] + q, z],
            [c[0] + q, c[1] + q, z],
        ],
        vec![1.; 4],
    )
    .map_err(|_| SolidFilletError::Geometry)
}
fn cap(
    s: Surface,
    source_radius: f64,
    trim_radius: f64,
    d: &[UV; 4],
    id: u64,
    layer: usize,
    reversed: bool,
) -> Result<NativeSewFace> {
    let mut curves = Vec::new();
    for i in 0..4 {
        let uv = quarter(d, i).map(|xy| {
            [
                0.5 + xy[0] * trim_radius / (3. * source_radius),
                0.5 + xy[1] * trim_radius / (3. * source_radius),
            ]
        });
        curves.push(
            UvCurve::new(axis(2)?, uv.to_vec(), vec![1., W, 1.])
                .map_err(|_| SolidFilletError::Geometry)?,
        );
    }
    let ids = [0, 1, 2, 3].map(|i| ring(layer, i));
    let vs = [0, 1, 2, 3].map(|i| vertex(layer, i));
    face(id, s, curves, &ids, &vs, reversed)
}
impl CylinderRimSolid {
    /// Construct the admitted original positive-radius cylindrical solid. Its
    /// quarter supports and full planar cap supports remain immutable.
    pub fn new(center: UV, z: f64, radius: f64, height: f64, phase: f64) -> Result<Self> {
        if center
            .iter()
            .chain([z, radius, height, phase].iter())
            .any(|x| !x.is_finite())
            || radius <= 1e-4
            || height <= 1e-4
        {
            return Err(SolidFilletError::InvalidInput);
        }
        let d = directions(phase);
        let mut faces = Vec::new();
        for i in 0..4 {
            let q = quarter(&d, i);
            let poles = [z, z + height]
                .into_iter()
                .flat_map(|h| q.map(|xy| world(center, xy, radius, h)))
                .collect();
            let s = Surface::new(axis(2)?, axis(1)?, poles, vec![1., W, 1., 1., W, 1.])
                .map_err(|_| SolidFilletError::Geometry)?;
            faces.push(strip(i as u64 + 1, s, 1., i, 0)?);
        }
        faces.push(cap(
            cap_surface(center, radius, z)?,
            radius,
            radius,
            &d,
            5,
            0,
            true,
        )?);
        faces.push(cap(
            cap_surface(center, radius, z + height)?,
            radius,
            radius,
            &d,
            6,
            1,
            false,
        )?);
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        Ok(Self {
            center,
            z,
            radius,
            height,
            phase,
            shell,
        })
    }
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    /// Trim actual original supports and insert an inward convex quarter-torus
    /// rolling-ball envelope. Radius strictly smaller than cylinder R and H.
    pub fn fillet_top(&self, r: f64) -> Result<RimFillet> {
        if !r.is_finite() || r <= 1e-4 || self.radius - r <= 1e-4 || self.height - r <= 1e-4 {
            return Err(SolidFilletError::InvalidInput);
        }
        let d = directions(self.phase);
        let mut faces = Vec::new();
        let a = self.radius - r;
        let base = self.z + self.height - r;
        for i in 0..4 {
            let original = &self.shell.faces()[i];
            faces.push(strip(
                original.id,
                original.region.surface().clone(),
                (self.height - r) / self.height,
                i,
                0,
            )?);
            let q = quarter(&d, i);
            let mut poles = Vec::new();
            let mut weights = Vec::new();
            for (rad, z, wm) in [
                (self.radius, base, 1.),
                (self.radius, base + r, W),
                (a, base + r, 1.),
            ] {
                for (xy, wa) in q.into_iter().zip([1., W, 1.]) {
                    poles.push(world(self.center, xy, rad, z));
                    weights.push(wa * wm);
                }
            }
            let torus = Surface::new(axis(2)?, axis(2)?, poles, weights)
                .map_err(|_| SolidFilletError::Geometry)?;
            faces.push(strip(7 + i as u64, torus, 1., i, 1)?);
        }
        faces.push(self.shell.faces()[4].clone());
        faces.push(cap(
            self.shell.faces()[5].region.surface().clone(),
            self.radius,
            a,
            &d,
            6,
            2,
            false,
        )?);
        // Retire original sharp rim identity: new edges/vertices receive fresh IDs.
        for f in &mut faces {
            for arc in &mut f.arcs {
                if (5..=12).contains(&arc.edge_id) {
                    arc.edge_id += 200;
                }
                for v in &mut arc.vertices {
                    if *v >= 5 {
                        *v += 30;
                    }
                }
            }
        }
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        let pi = std::f64::consts::PI;
        let exact = pi
            * (self.radius * self.radius * (self.height - r)
                + a * a * r
                + a * pi * r * r / 2.
                + 2. * r * r * r / 3.);
        if !m.volume_mm3.is_finite()
            || m.volume_mm3 <= 0.
            || (m.volume_mm3 - exact).abs() > 1e-7 * exact.max(1.)
        {
            return Err(SolidFilletError::Measurement);
        }
        Ok(RimFillet {
            original: self.clone(),
            shell,
            volume_mm3: m.volume_mm3,
        })
    }
}

impl CylinderRimSolid {
    /// Round both circular rims simultaneously with independent constant radii.
    /// Refuses interfering fillets; the original six rational supports remain
    /// immutable and the result is one checked embedded closed solid.
    pub fn fillet_rims(&self, bottom: f64, top: f64) -> Result<RimFillet> {
        if [bottom, top]
            .iter()
            .any(|r| !r.is_finite() || *r <= 1e-4 || self.radius - r <= 1e-4)
            || self.height - bottom - top <= 1e-4
        {
            return Err(SolidFilletError::InvalidInput);
        }
        let d = directions(self.phase);
        let mut faces = Vec::new();
        for i in 0..4 {
            let original = &self.shell.faces()[i];
            faces.push(strip_range(
                original.id,
                original.region.surface().clone(),
                bottom / self.height,
                (self.height - top) / self.height,
                i,
                1,
            )?);
            // Positive angular chart and increasing axial meridian give
            // outward orientation on both curved bands.
            let q = quarter(&d, i);
            let ztop = self.z + self.height;
            for (id, layer, meridian) in [
                (
                    7 + i as u64,
                    0,
                    [
                        (self.radius - bottom, self.z, 1.),
                        (self.radius, self.z, W),
                        (self.radius, self.z + bottom, 1.),
                    ],
                ),
                (
                    11 + i as u64,
                    2,
                    [
                        (self.radius, ztop - top, 1.),
                        (self.radius, ztop, W),
                        (self.radius - top, ztop, 1.),
                    ],
                ),
            ] {
                let mut poles = Vec::new();
                let mut weights = Vec::new();
                for (rad, z, wm) in meridian {
                    for (xy, wa) in q.into_iter().zip([1., W, 1.]) {
                        poles.push(world(self.center, xy, rad, z));
                        weights.push(wa * wm);
                    }
                }
                let torus = Surface::new(axis(2)?, axis(2)?, poles, weights)
                    .map_err(|_| SolidFilletError::Geometry)?;
                faces.push(strip(id, torus, 1., i, layer)?);
            }
        }
        for (id, layer, r, reversed) in [(5, 0, bottom, true), (6, 3, top, false)] {
            faces.push(cap(
                self.shell.faces()[id as usize - 1].region.surface().clone(),
                self.radius,
                self.radius - r,
                &d,
                id,
                layer,
                reversed,
            )?);
        }
        // Both original rim vertex sets and sharp edges are gone. Keep
        // the four original side seam edge IDs, whose surviving segments
        // lie on the unchanged side support; all other edges are new.
        for face in &mut faces {
            for arc in &mut face.arcs {
                arc.edge_id = if (105..=108).contains(&arc.edge_id) {
                    arc.edge_id - 4
                } else {
                    arc.edge_id + 200
                };
                for vertex in &mut arc.vertices {
                    *vertex += 30;
                }
            }
        }
        let shell =
            sew_closed_native_region_shell(&faces, SEAM).map_err(|_| SolidFilletError::Sewing)?;
        let m = measure_shell(&shell).map_err(|_| SolidFilletError::Measurement)?;
        let pi = std::f64::consts::PI;
        let end_volume = |r: f64| {
            let a = self.radius - r;
            a * a * r + a * pi * r * r / 2. + 2. * r * r * r / 3.
        };
        let end_area = |r: f64| {
            let a = self.radius - r;
            a * a + 2. * r * (a * pi / 2. + r)
        };
        let middle = self.height - bottom - top;
        let volume =
            pi * (self.radius * self.radius * middle + end_volume(bottom) + end_volume(top));
        let area = pi * (2. * self.radius * middle + end_area(bottom) + end_area(top));
        if !m.volume_mm3.is_finite()
            || m.volume_mm3 <= 0.
            || (m.volume_mm3 - volume).abs() > 1e-7 * volume.max(1.)
            || !m.area_mm2.is_finite()
            || (m.area_mm2 - area).abs() > 1e-7 * area.max(1.)
        {
            return Err(SolidFilletError::Measurement);
        }
        Ok(RimFillet {
            original: self.clone(),
            shell,
            volume_mm3: m.volume_mm3,
        })
    }
}

mod box_fillet;
pub use box_fillet::{
    BoxFillet, NonlinearContactError, NonlinearContactEvidence, NonlinearRollingEnvelope,
    OrthogonalBoxSolid,
};

mod trimmed_box;
pub use trimmed_box::{fillet_trimmed_box_top_edges, TrimmedBoxTopFillet};

mod blind_mouth;
pub use blind_mouth::{fillet_blind_box_pocket_mouth, BlindMouthFillet};

mod disjoint_box;
pub use disjoint_box::{fillet_disjoint_blind_box_chains, DisjointBlindBoxFillet};

mod saddle;
pub use saddle::{
    build_orthogonal_equal_cylinder_saddle_branch_network,
    build_orthogonal_equal_cylinder_saddle_node_patch,
    build_orthogonal_equal_cylinder_saddle_node_patch_at,
    build_orthogonal_equal_cylinder_saddle_patch, fillet_orthogonal_equal_cylinder_saddle,
    OrthogonalSaddleBranchNetwork, OrthogonalSaddleError, OrthogonalSaddleHalfBranch,
    OrthogonalSaddleMiddlePatch, OrthogonalSaddleNodePatch, OrthogonalSaddlePatch,
    OrthogonalSaddleSolidError, OrthogonalSaddleSolidFillet, SaddleOriginalIdentity,
};

mod rotational_shoulder;
pub use rotational_shoulder::{
    fillet_native_circular_meridian_shoulder, fillet_native_double_spherical_shoulder,
    fillet_native_rotational_shoulder, RotationalShoulderError, RotationalShoulderFillet,
};
