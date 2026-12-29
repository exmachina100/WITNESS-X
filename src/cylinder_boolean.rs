//! Native rational cylindrical B-rep and bounded coaxial through-cylinder
//! Boolean Difference. This is a genuine non-height-graph solid class:
//! the result has two vertical cylindrical walls and annular caps,
//! with genus one. No tessellated or graph-slab proxy.
use crate::{
    nurbs::{Axis, Surface},
    sewing::{
        sew_closed_native_circular_annulus_shell, sew_closed_native_trim_shell,
        NativeHoledTrimShell, NativeSewArc, NativeSewError, NativeSewFace, NativeTrimShell,
    },
    trim::{FreeTrimRegion, UvCurve},
    Error,
};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NativeCylinderSpec {
    /// Fixed world Z axis through this XY center.
    pub center_mm: [f64; 2],
    pub radius_mm: f64,
    pub z_mm: [f64; 2],
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CylinderBooleanOp {
    Difference,
    Union,
    Intersection,
}
#[derive(Clone, Debug, PartialEq)]
pub enum CylinderBooleanError {
    InvalidInput,
    InexactCoordinates,
    UnsupportedOperation,
    AxisMismatch,
    HeightMismatch,
    NotStrictlyContained,
    NumericRange,
    Topology,
    Geometry(Error),
    Sewing(NativeSewError),
}
type R<T> = Result<T, CylinderBooleanError>;
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedNativeCylinder {
    spec: NativeCylinderSpec,
    shell: NativeTrimShell,
    volume: [f64; 2],
}
impl EmbeddedNativeCylinder {
    pub fn spec(&self) -> NativeCylinderSpec {
        self.spec
    }
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CylinderOperand {
    Target,
    Tool,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CylinderSourceFace {
    pub operand: CylinderOperand,
    pub original_face_id: u64,
    /// The original support is retained. True for a new cap hole trim.
    pub retrimmed: bool,
    /// Tool side wall is turned inward to the hole.
    pub reversed_from_source: bool,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CylinderSourceIdentity {
    pub operand: CylinderOperand,
    pub original_id: u64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedCylinderDifference {
    target: NativeCylinderSpec,
    tool: NativeCylinderSpec,
    shell: NativeHoledTrimShell,
    volume: [f64; 2],
    faces: BTreeMap<u64, CylinderSourceFace>,
    edges: BTreeMap<u64, CylinderSourceIdentity>,
    vertices: BTreeMap<u64, CylinderSourceIdentity>,
}
impl EmbeddedCylinderDifference {
    pub fn target_spec(&self) -> NativeCylinderSpec {
        self.target
    }
    pub fn tool_spec(&self) -> NativeCylinderSpec {
        self.tool
    }
    pub fn shell(&self) -> &NativeHoledTrimShell {
        &self.shell
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn original_face(&self, id: u64) -> Option<CylinderSourceFace> {
        self.faces.get(&id).copied()
    }
    /// Original edges retain explicit operand identity.
    pub fn original_edge(&self, id: u64) -> Option<CylinderSourceIdentity> {
        self.edges.get(&id).copied()
    }
    pub fn original_vertex(&self, id: u64) -> Option<CylinderSourceIdentity> {
        self.vertices.get(&id).copied()
    }
}
// Error-free two-sum in the admitted bounded normal coordinate regime.
fn add(a: f64, b: f64) -> R<f64> {
    let s = a + b;
    let bp = s - a;
    let error = (a - (s - bp)) + (b - bp);
    if !s.is_finite() || error != 0. || [a, b, s].iter().any(|x| *x != 0. && x.abs() < 1e-180) {
        return Err(CylinderBooleanError::InexactCoordinates);
    }
    Ok(s)
}
fn axis(d: usize, l: f64, h: f64) -> R<Axis> {
    let k = [vec![l; d + 1], vec![h; d + 1]].concat();
    Axis::new(d, k).map_err(CylinderBooleanError::Geometry)
}
fn line(a: [f64; 2], b: [f64; 2]) -> R<UvCurve> {
    UvCurve::new(axis(1, 0., 1.)?, vec![a, b], vec![1.; 2]).map_err(CylinderBooleanError::Geometry)
}
type CirclePoints = ([[f64; 2]; 4], [[f64; 2]; 4]);
fn circle_points(s: NativeCylinderSpec) -> R<CirclePoints> {
    let [x, y] = s.center_mm;
    let r = s.radius_mm;
    let [xl, xh, yl, yh] = [add(x, -r)?, add(x, r)?, add(y, -r)?, add(y, r)?];
    let ends = [[xh, y], [x, yh], [xl, y], [x, yl]];
    let mids = [[xh, yh], [xl, yh], [xl, yl], [xh, yl]];
    Ok((ends, mids))
}
fn quarter(s: NativeCylinderSpec, i: usize) -> R<UvCurve> {
    let (p, m) = circle_points(s)?;
    // Exact rational circle: w1²/(w0*w2)=1/2. No rounded sqrt(1/2)
    // approximation, normalized parameter speed may differ at joins.
    UvCurve::new(
        axis(2, 0., 1.)?,
        vec![p[i], m[i], p[(i + 1) % 4]],
        vec![1., 0.5, 0.5],
    )
    .map_err(CylinderBooleanError::Geometry)
}
fn lateral(s: NativeCylinderSpec, i: usize) -> R<Surface> {
    let c = quarter(s, i)?;
    let mut poles = vec![];
    for z in s.z_mm {
        poles.extend(c.poles().iter().map(|p| [p[0], p[1], z]));
    }
    Surface::new(
        axis(2, 0., 1.)?,
        axis(1, 0., 1.)?,
        poles,
        [c.weights(), c.weights()].concat(),
    )
    .map_err(CylinderBooleanError::Geometry)
}
fn plane(s: NativeCylinderSpec, z: f64) -> R<Surface> {
    let [x, y] = s.center_mm;
    let e = 2. * s.radius_mm;
    let [xl, xh, yl, yh] = [add(x, -e)?, add(x, e)?, add(y, -e)?, add(y, e)?];
    // Exact original affine identity XY chart, with trim contained
    // strictly in the wider parameter domain.
    Surface::new(
        axis(1, xl, xh)?,
        axis(1, yl, yh)?,
        vec![[xl, yl, z], [xh, yl, z], [xl, yh, z], [xh, yh, z]],
        vec![1.; 4],
    )
    .map_err(CylinderBooleanError::Geometry)
}
fn rectangle(s: Surface) -> R<FreeTrimRegion> {
    let p = [[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
    let c = (0..4)
        .map(|i| line(p[i], p[(i + 1) % 4]))
        .collect::<R<Vec<_>>>()?;
    FreeTrimRegion::new(s, c, vec![]).map_err(CylinderBooleanError::Geometry)
}
fn arc(edge_id: u64, a: u64, b: u64) -> NativeSewArc {
    NativeSewArc {
        edge_id,
        vertices: [a, b],
    }
}
fn side_arcs(i: u64) -> Vec<NativeSewArc> {
    let j = (i + 1) % 4;
    vec![
        arc(10 + i, 100 + i, 100 + j),
        arc(30 + j, 100 + j, 200 + j),
        arc(20 + i, 200 + j, 200 + i),
        arc(30 + i, 200 + i, 100 + i),
    ]
}
fn cap_face(s: NativeCylinderSpec, top: bool) -> R<NativeSewFace> {
    let (id, edge, vertex) = if top { (6, 20, 200) } else { (5, 10, 100) };
    let z = s.z_mm[usize::from(top)];
    let curves = (0..4).map(|i| quarter(s, i)).collect::<R<Vec<_>>>()?;
    Ok(NativeSewFace {
        id,
        region: FreeTrimRegion::new(plane(s, z)?, curves, vec![])
            .map_err(CylinderBooleanError::Geometry)?,
        reversed: !top,
        arcs: (0..4)
            .map(|i| arc(edge + i, vertex + i, vertex + (i + 1) % 4))
            .collect(),
    })
}
fn validate(s: NativeCylinderSpec, tol: f64) -> R<()> {
    use CylinderBooleanError::*;
    if !tol.is_finite()
        || !(0. < tol && tol <= 0.01)
        || s.center_mm.iter().any(|x| !x.is_finite() || x.abs() > 1e6)
        || s.z_mm.iter().any(|x| !x.is_finite() || x.abs() > 1e6)
        || !s.radius_mm.is_finite()
        || !(1e-4..=1e6).contains(&s.radius_mm)
        || s.radius_mm <= 8. * tol
        || s.z_mm[1] - s.z_mm[0] <= 8. * tol
        || s.z_mm[1] - s.z_mm[0] < 1e-4
    {
        return Err(InvalidInput);
    }
    circle_points(s)?;
    Ok(())
}
#[derive(Clone, Copy)]
struct P {
    lo: f64,
    hi: f64,
}
impl P {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn outward(lo: f64, hi: f64) -> Self {
        Self {
            lo: lo.next_down(),
            hi: hi.next_up(),
        }
    }
    fn add(self, b: Self) -> Self {
        Self::outward(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Self {
        Self::outward(self.lo - b.hi, self.hi - b.lo)
    }
    fn mul(self, b: Self) -> Self {
        Self::outward(self.lo * b.lo, self.hi * b.hi)
    }
    fn finish(self) -> R<[f64; 2]> {
        if !self.lo.is_finite() || !self.hi.is_finite() || self.lo <= 0. || self.lo > self.hi {
            return Err(CylinderBooleanError::NumericRange);
        }
        Ok([self.lo, self.hi])
    }
}
fn pi() -> P {
    P::outward(std::f64::consts::PI, std::f64::consts::PI)
}
fn h(s: NativeCylinderSpec) -> P {
    P::exact(s.z_mm[1]).sub(P::exact(s.z_mm[0]))
}
/// Construct a real rational cylindrical six-face native closed shell.
/// Exact conic weights and affine height give a complete analytic cylinder
/// enclosure proof; the actual native sewer separately proves incidence.
pub fn build_native_cylinder(
    s: NativeCylinderSpec,
    tolerance_mm: f64,
) -> R<EmbeddedNativeCylinder> {
    validate(s, tolerance_mm)?;
    let mut faces = vec![];
    for i in 0..4 {
        faces.push(NativeSewFace {
            id: 1 + i,
            region: rectangle(lateral(s, i as usize)?)?,
            reversed: false,
            arcs: side_arcs(i),
        });
    }
    faces.push(cap_face(s, false)?);
    faces.push(cap_face(s, true)?);
    let shell =
        sew_closed_native_trim_shell(&faces, tolerance_mm).map_err(CylinderBooleanError::Sewing)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (6, 12, 8, 2, 0)
    {
        return Err(CylinderBooleanError::Topology);
    }
    let r = P::exact(s.radius_mm);
    let volume = pi().mul(r.mul(r)).mul(h(s)).finish()?;
    Ok(EmbeddedNativeCylinder {
        spec: s,
        shell,
        volume,
    })
}
fn original_face(s: &EmbeddedNativeCylinder, id: u64) -> R<&NativeSewFace> {
    s.shell
        .faces()
        .iter()
        .find(|f| f.id == id)
        .ok_or(CylinderBooleanError::Topology)
}
fn annular_cap(
    target: &EmbeddedNativeCylinder,
    tool: &EmbeddedNativeCylinder,
    top: bool,
) -> R<NativeSewFace> {
    let id = if top { 6 } else { 5 };
    let cap = original_face(target, id)?;
    let inner = original_face(tool, id)?;
    let outer_curves = cap.region.loops()[0].clone();
    let mut inner_curves = Vec::with_capacity(4);
    let mut arcs = cap.arcs.clone();
    for (curve, a) in inner.region.loops()[0].iter().zip(&inner.arcs).rev() {
        inner_curves.push(
            curve
                .reversed_bezier()
                .map_err(CylinderBooleanError::Geometry)?,
        );
        arcs.push(arc(
            a.edge_id + 1000,
            a.vertices[1] + 1000,
            a.vertices[0] + 1000,
        ));
    }
    Ok(NativeSewFace {
        id,
        region: FreeTrimRegion::new(
            cap.region.surface().clone(),
            outer_curves,
            vec![inner_curves],
        )
        .map_err(CylinderBooleanError::Geometry)?,
        reversed: cap.reversed,
        arcs,
    })
}
/// Actual coaxial cylindrical through-cut. Equal original Z extent and
/// exact common axis, strict nested radii, and Difference only. The
/// target's outer and tool's inner original cylindrical surfaces and
/// original target cap plane supports remain unchanged. The exact original
/// tool ring is retained as a true hole inside each original cap.
pub fn cylinder_boolean(
    target: &EmbeddedNativeCylinder,
    tool: &EmbeddedNativeCylinder,
    operation: CylinderBooleanOp,
    tolerance_mm: f64,
) -> R<EmbeddedCylinderDifference> {
    use CylinderBooleanError::*;
    if operation != CylinderBooleanOp::Difference {
        return Err(UnsupportedOperation);
    }
    validate(target.spec, tolerance_mm)?;
    validate(tool.spec, tolerance_mm)?;
    if target.spec.center_mm != tool.spec.center_mm {
        return Err(AxisMismatch);
    }
    if target.spec.z_mm != tool.spec.z_mm {
        return Err(HeightMismatch);
    }
    // Strict positive radial thickness exceeding the seam tolerance.
    if (target.spec.radius_mm - tool.spec.radius_mm).next_down() <= 8. * tolerance_mm {
        return Err(NotStrictlyContained);
    }
    let mut faces = vec![];
    let mut provenance = BTreeMap::new();
    for id in 1..=4 {
        let a = original_face(target, id)?.clone();
        provenance.insert(
            id,
            CylinderSourceFace {
                operand: CylinderOperand::Target,
                original_face_id: id,
                retrimmed: false,
                reversed_from_source: false,
            },
        );
        faces.push(a);
        let mut b = original_face(tool, id)?.clone();
        b.id += 1000;
        b.reversed = !b.reversed;
        for a in &mut b.arcs {
            a.edge_id += 1000;
            a.vertices = a.vertices.map(|v| v + 1000);
        }
        provenance.insert(
            b.id,
            CylinderSourceFace {
                operand: CylinderOperand::Tool,
                original_face_id: id,
                retrimmed: false,
                reversed_from_source: true,
            },
        );
        faces.push(b);
    }
    for top in [false, true] {
        let cap = annular_cap(target, tool, top)?;
        provenance.insert(
            cap.id,
            CylinderSourceFace {
                operand: CylinderOperand::Target,
                original_face_id: cap.id,
                retrimmed: true,
                reversed_from_source: false,
            },
        );
        faces.push(cap);
    }
    let shell = sew_closed_native_circular_annulus_shell(&faces, tolerance_mm).map_err(Sewing)?;
    if (
        shell.faces().len(),
        shell.edges().len(),
        shell.vertex_count(),
        shell.euler_characteristic(),
        shell.genus(),
    ) != (10, 24, 16, 0, 1)
    {
        return Err(Topology);
    }
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    for (operand, offset) in [(CylinderOperand::Target, 0), (CylinderOperand::Tool, 1000)] {
        for base in [10, 20, 30] {
            for i in 0..4 {
                edges.insert(
                    offset + base + i,
                    CylinderSourceIdentity {
                        operand,
                        original_id: base + i,
                    },
                );
            }
        }
        for base in [100, 200] {
            for i in 0..4 {
                vertices.insert(
                    offset + base + i,
                    CylinderSourceIdentity {
                        operand,
                        original_id: base + i,
                    },
                );
            }
        }
    }
    let r = P::exact(target.spec.radius_mm);
    let t = P::exact(tool.spec.radius_mm);
    let volume = pi()
        .mul(r.sub(t).mul(r.add(t)))
        .mul(h(target.spec))
        .finish()?;
    Ok(EmbeddedCylinderDifference {
        target: target.spec,
        tool: tool.spec,
        shell,
        volume,
        faces: provenance,
        edges,
        vertices,
    })
}

mod stepped;
pub use stepped::{
    stepped_cylinder_boolean, EmbeddedSteppedCylinderBoolean, SteppedCylinderEdgeSource,
    SteppedCylinderShell,
};

mod intersection;
pub use intersection::{
    intersect_parallel_native_cylinder_sides, intersect_xy_offset_native_cylinder_sides,
    CylinderIntersectionError, CylinderIntersectionKind, CylinderNativeLineUse,
    CylinderPairLineEvidence, NativeCylinderIntersection, NativeCylinderIntersectionBranch,
};

mod edit;
pub use edit::{
    draft_native_cylinder, move_native_cylinder_cap, remove_native_cylindrical_hole,
    CylinderDraftAnchor, CylinderEditError, CylinderEditFaceStatus, EmbeddedDraftedCylinder,
    NativeCylinderCapMove, NativeCylinderHoleRemoval,
};

mod topology;
pub use topology::{
    imprint_native_cylinder_side_pair, repair_native_cylinder_identity, split_native_cylinder_at_z,
    CylinderArcIdentityRepair, CylinderImprintedSide, CylinderTopologyError,
    NativeCylinderPairedImprint, NativeCylinderSplit, NativeCylinderSplitBody,
    NativeCylinderTopologyRepair,
};

mod history;
pub use history::{
    CylinderDocumentAction, CylinderDocumentBody, CylinderDocumentEdit, CylinderDocumentError,
    CylinderDocumentProposal, CylinderDocumentRef, CylinderDocumentSnapshot,
    NativeCylinderDocument,
};

mod eccentric;
pub use eccentric::{
    offset_cylinder_blind_difference, offset_cylinder_mixed_difference,
    offset_cylinder_multi_mixed_difference, offset_cylinder_through_difference,
    BlindCylinderEdgeSource, BlindCylinderVertexSource, EmbeddedBlindCylinderDifference,
    EmbeddedMixedCylinderDifference, EmbeddedMultiMixedCylinderDifference,
    EmbeddedOffsetCylinderDifference, MultiCylinderDifferenceError, MultiCylinderFaceSource,
    MultiCylinderSourceIdentity,
};

mod box_cut;
pub use box_cut::{
    cylinder_box_bisect_boolean, union_cylinder_box_bisect, CylinderBoxBoundarySource,
    CylinderBoxError, CylinderBoxFaceSource, CylinderBoxOperand, EmbeddedCylinderBoxBoolean,
    EmbeddedCylinderBoxUnion,
};

mod nonparallel;
pub use nonparallel::{
    intersect_orthogonal_equal_radius_native_cylinder_sides, place_native_cylinder_world_x,
    OrthogonalCylinderArc, OrthogonalCylinderArcEndpoint, OrthogonalCylinderBranch,
    OrthogonalCylinderEvidenceKind, OrthogonalCylinderIntersection,
    OrthogonalCylinderIntersectionError, OrthogonalCylinderTangentNode, WorldXNativeCylinder,
};

mod unequal_intersection;
pub use unequal_intersection::{
    intersect_orthogonal_unequal_radius_native_cylinder_sides, UnequalOrthogonalCylinderBranch,
    UnequalOrthogonalCylinderError, UnequalOrthogonalCylinderIntersection,
    UnequalOrthogonalCylinderSegment, UnequalOrthogonalFailure,
};
