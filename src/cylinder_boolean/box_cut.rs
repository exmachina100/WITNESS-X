//! Actual mixed rational cylindrical / original planar box Boolean.
//! A single verified vertical box wall bisects the certified cylinder
//! through its axis. Its opposite and other walls contain the half
//! completely. Intersection and Difference produce genuine half-cylinder
//! native closed solids using unchanged cylindrical supports, original
//! target cap half-disk trims and the original box cut-wall support.
use super::*;
use crate::graph_lens::EmbeddedGraphSlab;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CylinderBoxOperand {
    Cylinder,
    Box,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CylinderBoxFaceSource {
    pub operand: CylinderBoxOperand,
    pub original_face_id: u64,
    pub retrimmed: bool,
    pub reversed_from_source: bool,
}
#[derive(Clone, Debug, PartialEq)]
pub enum CylinderBoxError {
    UnsupportedOperation,
    UnsupportedBox,
    UnsupportedPlacement,
    InexactNativeCut,
    Native(CylinderBooleanError),
}
type BR<T> = Result<T, CylinderBoxError>;
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedCylinderBoxBoolean {
    shell: NativeTrimShell,
    operation: CylinderBooleanOp,
    volume: [f64; 2],
    sources: BTreeMap<u64, CylinderBoxFaceSource>,
}
impl EmbeddedCylinderBoxBoolean {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn operation(&self) -> CylinderBooleanOp {
        self.operation
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn original_face(&self, id: u64) -> Option<CylinderBoxFaceSource> {
        self.sources.get(&id).copied()
    }
    pub fn is_new_diameter_edge(&self, id: u64) -> bool {
        [50, 60].contains(&id)
    }
}
fn box_face(b: &EmbeddedGraphSlab, id: u64) -> BR<&NativeSewFace> {
    b.shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .ok_or(CylinderBoxError::UnsupportedBox)
}
fn box_bounds(b: &EmbeddedGraphSlab) -> BR<[[f64; 2]; 3]> {
    use CylinderBoxError::*;
    if b.projection_axes() != [0, 1, 2] {
        return Err(UnsupportedBox);
    }
    let lower = box_face(b, 1)?.region.surface();
    let upper = box_face(b, 2)?.region.surface();
    for s in [lower, upper] {
        if s.axes().0.degree() != 2
            || s.axes().1.degree() != 2
            || s.poles().len() != 9
            || s.weights() != [1.; 9]
        {
            return Err(UnsupportedBox);
        }
    }
    let x = [lower.poles()[0][0], lower.poles()[2][0]];
    let y = [lower.poles()[0][1], lower.poles()[6][1]];
    let z = [lower.poles()[0][2], upper.poles()[0][2]];
    if [x, y, z].iter().any(|p| p[0] >= p[1]) {
        return Err(UnsupportedBox);
    }
    let xx = [
        x[0],
        add(x[0], x[1]).map_err(|_| UnsupportedBox)? * 0.5,
        x[1],
    ];
    let yy = [
        y[0],
        add(y[0], y[1]).map_err(|_| UnsupportedBox)? * 0.5,
        y[1],
    ];
    for (side, s) in [lower, upper].into_iter().enumerate() {
        for (j, &yv) in yy.iter().enumerate() {
            for (i, &xv) in xx.iter().enumerate() {
                if s.poles()[j * 3 + i] != [xv, yv, z[side]] {
                    return Err(UnsupportedBox);
                }
            }
        }
    }
    // The actual original x-min plane is a native box face with
    // affine decreasing world Y in U and increasing Z in V.
    let wall = box_face(b, 6)?;
    let s = wall.region.surface();
    if wall.reversed
        || s.axes().0.degree() != 2
        || s.axes().1.degree() != 1
        || s.axes().0.domain() != [0., 1.]
        || s.axes().1.domain() != [0., 1.]
        || s.weights() != [1.; 6]
        || s.poles()
            != [
                [x[0], y[1], z[0]],
                [x[0], yy[1], z[0]],
                [x[0], y[0], z[0]],
                [x[0], y[1], z[1]],
                [x[0], yy[1], z[1]],
                [x[0], y[0], z[1]],
            ]
    {
        return Err(UnsupportedBox);
    }
    Ok([x, y, z])
}
fn quotient(a: f64, b: f64) -> BR<f64> {
    let q = a / b;
    if !q.is_finite() || q.mul_add(b, -a) != 0. || !(0.0..=1.).contains(&q) {
        return Err(CylinderBoxError::InexactNativeCut);
    }
    Ok(q)
}
fn half_cap(c: &EmbeddedNativeCylinder, top: bool, right: bool) -> R<NativeSewFace> {
    let id = if top { 6 } else { 5 };
    let old = original_face(c, id)?;
    let indices = if right { [3, 0] } else { [1, 2] };
    let mut ring = indices
        .iter()
        .map(|&i| old.region.loops()[0][i].clone())
        .collect::<Vec<_>>();
    let mut arcs = indices.iter().map(|&i| old.arcs[i]).collect::<Vec<_>>();
    let a = ring[1].poles()[2];
    let b = ring[0].poles()[0];
    ring.push(line(a, b)?);
    arcs.push(arc(
        if top { 60 } else { 50 },
        arcs[1].vertices[1],
        arcs[0].vertices[0],
    ));
    Ok(NativeSewFace {
        id,
        region: FreeTrimRegion::new(old.region.surface().clone(), ring, vec![])
            .map_err(CylinderBooleanError::Geometry)?,
        reversed: old.reversed,
        arcs,
    })
}
fn cut_face(
    c: &EmbeddedNativeCylinder,
    b: &EmbeddedGraphSlab,
    bounds: [[f64; 2]; 3],
    right: bool,
) -> BR<NativeSewFace> {
    use CylinderBoxError::*;
    let old = box_face(b, 6)?;
    let s = c.spec;
    let y = [
        add(s.center_mm[1], -s.radius_mm).map_err(Native)?,
        add(s.center_mm[1], s.radius_mm).map_err(Native)?,
    ];
    let yd = add(bounds[1][1], -bounds[1][0]).map_err(Native)?;
    let zd = add(bounds[2][1], -bounds[2][0]).map_err(Native)?;
    let u = [
        quotient(add(bounds[1][1], -y[1]).map_err(Native)?, yd)?,
        quotient(add(bounds[1][1], -y[0]).map_err(Native)?, yd)?,
    ];
    let v = [
        quotient(add(s.z_mm[0], -bounds[2][0]).map_err(Native)?, zd)?,
        quotient(add(s.z_mm[1], -bounds[2][0]).map_err(Native)?, zd)?,
    ];
    let p = [[u[0], v[0]], [u[1], v[0]], [u[1], v[1]], [u[0], v[1]]];
    let ring = (0..4)
        .map(|i| line(p[i], p[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()
        .map_err(Native)?;
    Ok(NativeSewFace {
        id: 1006,
        region: FreeTrimRegion::new(old.region.surface().clone(), ring, vec![])
            .map_err(|e| Native(CylinderBooleanError::Geometry(e)))?,
        reversed: !right,
        arcs: vec![
            arc(50, 101, 103),
            arc(33, 103, 203),
            arc(60, 203, 201),
            arc(31, 201, 101),
        ],
    })
}
/// Actual native half-cylinder Intersection or Difference against a
/// verified original planar box whose x-min face bisects the cylinder
/// through the exact axis. Other original box boundaries contain the
/// positive-X half. No arbitrary oblique cut, union, partial trim or
/// unsupported original box shape is admitted.
pub fn cylinder_box_bisect_boolean(
    c: &EmbeddedNativeCylinder,
    b: &EmbeddedGraphSlab,
    op: CylinderBooleanOp,
    tolerance_mm: f64,
) -> BR<EmbeddedCylinderBoxBoolean> {
    use CylinderBoxError::*;
    if !matches!(
        op,
        CylinderBooleanOp::Intersection | CylinderBooleanOp::Difference
    ) {
        return Err(UnsupportedOperation);
    }
    validate(c.spec, tolerance_mm).map_err(Native)?;
    let bounds = box_bounds(b)?;
    let s = c.spec;
    let xhigh = add(s.center_mm[0], s.radius_mm).map_err(Native)?;
    let ylow = add(s.center_mm[1], -s.radius_mm).map_err(Native)?;
    let yhigh = add(s.center_mm[1], s.radius_mm).map_err(Native)?;
    if bounds[0][0] != s.center_mm[0]
        || (bounds[0][1] - xhigh).next_down() <= tolerance_mm
        || (ylow - bounds[1][0]).next_down() <= tolerance_mm
        || (bounds[1][1] - yhigh).next_down() <= tolerance_mm
        || (s.z_mm[0] - bounds[2][0]).next_down() <= tolerance_mm
        || (bounds[2][1] - s.z_mm[1]).next_down() <= tolerance_mm
    {
        return Err(UnsupportedPlacement);
    }
    let right = op == CylinderBooleanOp::Intersection;
    let mut faces = vec![];
    let mut sources = BTreeMap::new();
    for id in if right { [1, 4] } else { [2, 3] } {
        faces.push(original_face(c, id).map_err(Native)?.clone());
        sources.insert(
            id,
            CylinderBoxFaceSource {
                operand: CylinderBoxOperand::Cylinder,
                original_face_id: id,
                retrimmed: false,
                reversed_from_source: false,
            },
        );
    }
    for top in [false, true] {
        let cap = half_cap(c, top, right).map_err(Native)?;
        sources.insert(
            cap.id,
            CylinderBoxFaceSource {
                operand: CylinderBoxOperand::Cylinder,
                original_face_id: cap.id,
                retrimmed: true,
                reversed_from_source: false,
            },
        );
        faces.push(cap);
    }
    let plane = cut_face(c, b, bounds, right)?;
    sources.insert(
        plane.id,
        CylinderBoxFaceSource {
            operand: CylinderBoxOperand::Box,
            original_face_id: 6,
            retrimmed: true,
            reversed_from_source: !right,
        },
    );
    faces.push(plane);
    let shell = sew_closed_native_trim_shell(&faces, tolerance_mm)
        .map_err(|e| Native(CylinderBooleanError::Sewing(e)))?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (5, 9, 6, 2, 0)
    {
        return Err(Native(CylinderBooleanError::Topology));
    }
    let r = P::exact(s.radius_mm);
    let p = pi().mul(r.mul(r)).mul(h(s));
    let volume = P::outward(p.lo * 0.5, p.hi * 0.5)
        .finish()
        .map_err(Native)?;
    Ok(EmbeddedCylinderBoxBoolean {
        shell,
        operation: op,
        volume,
        sources,
    })
}

mod union;
pub use union::{union_cylinder_box_bisect, CylinderBoxBoundarySource, EmbeddedCylinderBoxUnion};
