//! Exact-representation enclosure for a bounded two-face graph lens.
//! Unlike abstract sewing, this uses control-coefficient identities and
//! strict monotonicity to prove an embedded, outward-oriented boundary.
use crate::{
    nurbs::Surface,
    sewing::{NativeSewFace, NativeTrimShell},
};
use std::collections::BTreeMap;

#[derive(Clone, Debug, PartialEq)]
pub struct EmbeddedGraphLens {
    shell: NativeTrimShell,
    axes: [usize; 3],
    lower_face: u64,
    upper_face: u64,
    volume: [f64; 2],
}
impl EmbeddedGraphLens {
    pub fn shell(&self) -> &NativeTrimShell {
        &self.shell
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
    pub fn projection_axes(&self) -> [usize; 3] {
        self.axes
    }
    pub fn lower_face_id(&self) -> u64 {
        self.lower_face
    }
    pub fn upper_face_id(&self) -> u64 {
        self.upper_face
    }
    /// Outward-rounded algebraic volume bounds in cubic millimetres.
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.volume
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GraphLensError {
    InvalidInput,
    UnsupportedSupport,
    UnsupportedBoundary,
    Projection,
    BoundaryMismatch,
    InteriorSeparation,
    Orientation,
    NumericRange,
}
fn degree(s: &Surface) -> Result<[usize; 2], GraphLensError> {
    let a = [s.axes().0, s.axes().1];
    if a.iter()
        .any(|a| !(2..=6).contains(&a.degree()) || a.pole_count() != a.degree() + 1)
        || s.weights().iter().any(|&w| w != s.weights()[0])
    {
        return Err(GraphLensError::UnsupportedSupport);
    }
    Ok(a.map(|a| a.degree()))
}
/// All four full-domain sides as exact rational line arcs; return original
/// edge identity -> canonical side and physical traversal sense in UV.
fn boundary(f: &NativeSewFace) -> Result<(BTreeMap<u64, usize>, bool), GraphLensError> {
    let [u0, u1] = f.region.surface().axes().0.domain();
    let [v0, v1] = f.region.surface().axes().1.domain();
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let rings = f.region.loops();
    if rings.len() != 1 || rings[0].len() != 4 || f.arcs.len() != 4 {
        return Err(GraphLensError::UnsupportedBoundary);
    }
    let mut seen = [false; 4];
    let mut mapped = BTreeMap::new();
    let mut sense = None;
    for (i, c) in rings[0].iter().enumerate() {
        if c.axis().degree() != 1 || c.poles().len() != 2 {
            return Err(GraphLensError::UnsupportedBoundary);
        }
        let from = corners
            .iter()
            .position(|p| p == &c.poles()[0])
            .ok_or(GraphLensError::UnsupportedBoundary)?;
        let to = corners
            .iter()
            .position(|p| p == &c.poles()[1])
            .ok_or(GraphLensError::UnsupportedBoundary)?;
        let ccw = (from + 1) % 4 == to;
        if !ccw && (to + 1) % 4 != from || sense.is_some_and(|v| v != ccw) {
            return Err(GraphLensError::UnsupportedBoundary);
        }
        sense = Some(ccw);
        let side = if ccw { from } else { to };
        if seen[side] {
            return Err(GraphLensError::UnsupportedBoundary);
        }
        seen[side] = true;
        mapped.insert(f.arcs[i].edge_id, side);
    }
    Ok((
        mapped,
        sense.ok_or(GraphLensError::UnsupportedBoundary)? != f.reversed,
    ))
}
fn monotone(x: &[f64]) -> Option<bool> {
    if x.windows(2).all(|w| w[0] < w[1]) {
        Some(true)
    } else if x.windows(2).all(|w| w[0] > w[1]) {
        Some(false)
    } else {
        None
    }
}

// Nonnegative outward-rounded floating intervals. All operations in the
// positive Bernstein integration formula are monotone, and every
// arithmetic result expands by one representable number at both ends.
// Exact zero lower bounds are clamped to zero. Nonfinite or underflowed
// total volume fails closed. Inputs are the stored binary64 coefficients.
#[derive(Clone, Copy)]
struct Positive {
    lo: f64,
    hi: f64,
}
impl Positive {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn rounded(lo: f64, hi: f64) -> Self {
        Self {
            lo: lo.next_down().max(0.),
            hi: hi.next_up(),
        }
    }
    fn difference(x: f64, y: f64) -> Self {
        let z = (x - y).abs();
        Self::rounded(z, z)
    }
    fn add(self, b: Self) -> Self {
        Self::rounded(self.lo + b.lo, self.hi + b.hi)
    }
    fn mul(self, b: Self) -> Self {
        Self::rounded(self.lo * b.lo, self.hi * b.hi)
    }
    fn div_exact(self, b: f64) -> Self {
        Self::rounded(self.lo / b, self.hi / b)
    }
}
fn binomial(n: usize, k: usize) -> u64 {
    let k = k.min(n - k);
    (0..k).fold(1, |m, i| m * (n - i) as u64 / (i + 1) as u64)
}
// Integral B_i^p * |x'| = sum_k dx_k*C(p,i)*C(p-1,k)/(2*C(2p-1,i+k)).
// Integer combinatorics are exact within the admitted degree range.
fn projected_weights(x: &[f64]) -> Vec<Positive> {
    let p = x.len() - 1;
    (0..=p)
        .map(|i| {
            x.windows(2)
                .enumerate()
                .fold(Positive::exact(0.), |sum, (k, w)| {
                    let num = (binomial(p, i) * binomial(p - 1, k)) as f64;
                    let den = (2 * binomial(2 * p - 1, i + k)) as f64;
                    sum.add(
                        Positive::difference(w[0], w[1])
                            .mul(Positive::exact(num))
                            .div_exact(den),
                    )
                })
        })
        .collect()
}

/// Admit two polynomial tensor-product Bezier graph faces in original UV
/// coordinates with potentially different knot domains but the same
/// normalized degree and separable strictly monotone projection. All
/// boundary height coefficients must be bit-value equal; all interior
/// height differences must have the same strict sign. The polynomial
/// difference therefore vanishes on the perimeter and nowhere inside.
/// The two graphs enclose one positive-volume embedded region. No
/// sampling assumptions, snapping, or general curved B-rep assertions.
pub fn certify_graph_lens(
    shell: &NativeTrimShell,
    axes: [usize; 3],
) -> Result<EmbeddedGraphLens, GraphLensError> {
    if axes.iter().any(|&a| a >= 3)
        || axes[0] == axes[1]
        || axes[0] == axes[2]
        || axes[1] == axes[2]
    {
        return Err(GraphLensError::InvalidInput);
    }
    let [a, b] = shell.faces() else {
        return Err(GraphLensError::UnsupportedSupport);
    };
    if shell.edges().len() != 4 || shell.vertex_count() != 4 || shell.genus() != 0 {
        return Err(GraphLensError::UnsupportedBoundary);
    }
    let (amap, asense) = boundary(a)?;
    let (bmap, bsense) = boundary(b)?;
    if amap != bmap {
        return Err(GraphLensError::BoundaryMismatch);
    }
    let sa = a.region.surface();
    let sb = b.region.surface();
    let [p, q] = degree(sa)?;
    if degree(sb)? != [p, q] {
        return Err(GraphLensError::UnsupportedSupport);
    }
    let [xd, yd, zd] = axes;
    let x = (0..=p).map(|i| sa.poles()[i][xd]).collect::<Vec<_>>();
    let y = (0..=q)
        .map(|j| sa.poles()[j * (p + 1)][yd])
        .collect::<Vec<_>>();
    let x_up = monotone(&x).ok_or(GraphLensError::Projection)?;
    let y_up = monotone(&y).ok_or(GraphLensError::Projection)?;
    let mut a_upper = None;
    let mut difference = vec![];
    for (j, &yj) in y.iter().enumerate() {
        for (i, &xi) in x.iter().enumerate() {
            let k = j * (p + 1) + i;
            let pa = sa.poles()[k];
            let pb = sb.poles()[k];
            if pa[xd] != xi || pa[yd] != yj || pb[xd] != xi || pb[yd] != yj {
                return Err(GraphLensError::Projection);
            }
            if i == 0 || j == 0 || i == p || j == q {
                if pa[zd] != pb[zd] {
                    return Err(GraphLensError::BoundaryMismatch);
                }
            } else {
                if pa[zd] == pb[zd] {
                    return Err(GraphLensError::InteriorSeparation);
                }
                let up = pa[zd] > pb[zd];
                if a_upper.is_some_and(|prior| prior != up) {
                    return Err(GraphLensError::InteriorSeparation);
                }
                a_upper = Some(up);
                difference.push((i, j, Positive::difference(pa[zd], pb[zd])));
            }
        }
    }
    let a_upper = a_upper.ok_or(GraphLensError::InteriorSeparation)?;
    let perm_positive =
        (usize::from(xd > yd) + usize::from(xd > zd) + usize::from(yd > zd)) % 2 == 0;
    let normal_positive = perm_positive == (x_up == y_up);
    if (asense == normal_positive) != a_upper || (bsense == normal_positive) == a_upper {
        return Err(GraphLensError::Orientation);
    }
    let wx = projected_weights(&x);
    let wy = projected_weights(&y);
    let volume = difference
        .into_iter()
        .fold(Positive::exact(0.), |sum, (i, j, h)| {
            sum.add(h.mul(wx[i]).mul(wy[j]))
        });
    if !volume.lo.is_finite() || !volume.hi.is_finite() || volume.lo <= 0. || volume.lo > volume.hi
    {
        return Err(GraphLensError::NumericRange);
    }
    Ok(EmbeddedGraphLens {
        shell: shell.clone(),
        axes,
        lower_face: if a_upper { b.id } else { a.id },
        upper_face: if a_upper { a.id } else { b.id },
        volume: [volume.lo, volume.hi],
    })
}

mod classify;
pub use classify::{GraphLensPointLocation, GraphLensPointReport};

mod boolean;
pub use boolean::{
    graph_lens_boolean, GraphLensBooleanComponent, GraphLensBooleanError, GraphLensBooleanOp,
    GraphLensBooleanResult, GraphLensSourceFace,
};

mod document;
pub use document::{
    GraphLensBody, GraphLensBodyProvenance, GraphLensBodyRef, GraphLensBooleanEdit,
    GraphLensBooleanReport, GraphLensDocument, GraphLensDocumentHeightEdit,
    GraphLensDocumentHeightReport, GraphLensFaceRef, GraphLensHeightProposal, GraphLensOutputBody,
    GraphLensOutputFace, GraphLensProposal, GraphLensTransactionError,
};

mod height;
pub use height::{
    edit_graph_lens_height, GraphLensHeightEdit, GraphLensHeightEditError, GraphLensHeightReport,
    GraphLensHeightResult,
};

mod slab;
pub use slab::{build_graph_slab, EmbeddedGraphSlab, GraphSlabError};

mod slab_boolean;
pub use slab_boolean::{
    graph_slab_boolean, GraphSlabBooleanComponent, GraphSlabBooleanError, GraphSlabBooleanResult,
};

mod slab_partial;
pub use slab_partial::{
    graph_slab_partial_boolean, GraphSlabCell, GraphSlabFootprint, GraphSlabPartialError,
    GraphSlabPartialResult,
};

mod slab_fusion;
pub use slab_fusion::{
    fuse_graph_slab_cells, fuse_graph_slabs, FusedGraphSlab, FusedSlabEdgeSource,
    FusedSlabFaceSource, FusedSlabVertexSource, GraphSlabFusionError, RemovedSlabWallPair,
};

mod slab_split_fusion;
pub use slab_split_fusion::{
    fuse_split_graph_slabs, GraphSlabSplitFusionError, SplitFusedGraphSlab, SplitSlabCell,
    SplitSlabFaceSource,
};

mod slab_crossing_boolean;
pub use slab_crossing_boolean::{
    graph_slab_crossing_auto, graph_slab_crossing_boolean, AutoCrossingGraphSlabBoolean,
    AutoCrossingGraphSlabResult, CrossingGraphSlabBoolean, GraphSlabAutoCrossingError,
    GraphSlabCrossingError,
};

mod slab_ridge_blend;
pub use slab_ridge_blend::{
    blend_graph_slab_ridge, GraphSlabRidgeBlend, GraphSlabRidgeBlendError, RidgeBlendContinuity,
};

mod slab_offset;
pub use slab_offset::{
    offset_graph_slab, shell_graph_surface, GraphOffsetMode, GraphSlabOffset, GraphSlabOffsetError,
    GraphSlabOffsetSpec,
};

mod slab_wedge;
pub use slab_wedge::{
    build_graph_wedge, graph_slab_crossing_difference, CrossingGraphSlabDifference,
    EmbeddedGraphWedge, GraphWedgeError,
};

mod ellipse_crossing;
pub use ellipse_crossing::{
    intersect_graph_ellipse, GraphEllipseError, GraphEllipseIntersection, GraphEllipseSpec,
};

mod ellipse_document;
mod ellipse_lens;
mod ellipse_slab_boolean;
pub use ellipse_document::{
    EllipseEditSource, EllipseSolidDocument, EllipseSolidEdit, EllipseSolidEditError,
    EllipseSolidProposal, EllipseSolidRef, EllipseSolidSnapshot,
};
pub use ellipse_lens::{
    build_ellipse_graph_lens, graph_slab_ellipse_difference, EmbeddedEllipseGraphLens,
    GraphEllipseLensError,
};
pub use ellipse_slab_boolean::{
    graph_slab_ellipse_boolean, EmbeddedEllipseSlabBoolean, GraphEllipseSlabBooleanError,
};

mod offset_side_trim;
pub use offset_side_trim::{
    trim_offset_graph_against_side, OffsetSideTrim, OffsetSideTrimError, OffsetSideTrimSpec,
    OffsetTrimKeep,
};

mod trimmed_offset_shell;
pub use trimmed_offset_shell::{
    build_clipped_offset_shell, build_variable_clipped_offset_shell, ClippedOffsetError,
    ClippedOffsetShell, ClippedOffsetSpec, VariableClippedOffsetShell, VariableClippedOffsetSpec,
};
pub(crate) use trimmed_offset_shell::{
    clipped_step_edge_poles, clipped_step_ring_ccw, infer_variable_clipped_step_spec,
};

mod cylinder_normal;
pub use cylinder_normal::{
    offset_circular_extrusion_normal, CylinderNormalOffset, CylinderNormalOffsetCertificate,
    CylinderNormalOffsetError, CylinderNormalOffsetEvidence, CylinderNormalOffsetSpec,
    CylinderOffsetMetric,
};

mod variable_edge_blend;
pub use variable_edge_blend::{
    blend_variable_circular_edge, VariableEdgeBlend, VariableEdgeBlendCertificate,
    VariableEdgeBlendError, VariableEdgeBlendEvidence, VariableEdgeBlendSpec,
};

mod variable_g2_blend;
pub use variable_g2_blend::{
    blend_variable_width_g2_edge, VariableWidthG2Blend, VariableWidthG2BlendError,
    VariableWidthG2BlendSpec, VariableWidthG2Certificate, VariableWidthG2Evidence,
};

mod ellipse_multicell;
pub use ellipse_multicell::{
    intersect_multicell_graph_ellipse, intersect_multicell_graph_ellipse_c1, MultiCellEllipseError,
    MultiCellEllipseEvent, MultiCellEllipseIntersection,
};

mod native_corner_blend;
pub use native_corner_blend::{
    blend_native_spherical_corner, NativeCornerBlend, NativeCornerBlendError,
    NativeCornerBlendSpec, NativeCornerCertificate, NativeCornerEvidence, NativeCornerFace,
    NativeCornerSeam,
};

mod two_circle_partition;
pub use two_circle_partition::{
    partition_two_circle_graphs, GraphCircleFootprint, GraphTwoCircleSpec, TwoCircleGraphError,
    TwoCircleGraphPartition, TwoCircleOriginalPartition,
};

mod closed_imprint;
pub use closed_imprint::{
    ClosedImprintDocument, ClosedImprintEdit, ClosedImprintError, ClosedImprintGraph,
    ClosedImprintProposal, ClosedImprintRecipe, ClosedImprintRef, ImprintArcUse, ImprintEdge,
    ImprintEdgeRole, ImprintRegion, ImprintRegionRole, ImprintVertex,
};

mod imprint_shell;
pub use imprint_shell::{
    sew_closed_imprint_component, EmbeddedImprintShell, ImprintShellError, ImprintShellFaceSource,
};

mod rational_sweep;
pub use rational_sweep::{
    sweep_native_rational_section, NativeRationalSweep, NativeRationalSweepBoundaries,
    NativeRationalSweepCertificate, NativeRationalSweepError, NativeRationalSweepEvidence,
    NativeRationalSweepSpec, SweepMonotonicCertificate, SweepOrientation,
};

mod rational_loft;
pub use rational_loft::{
    loft_native_rational_sections, NativeLoftSection, NativeRationalLoft,
    NativeRationalLoftBoundaries, NativeRationalLoftCertificate, NativeRationalLoftError,
    NativeRationalLoftEvidence, NativeRationalLoftSpec,
};

mod imprint_classify;
pub use imprint_classify::{
    ImprintClassifyError, ImprintFootprint, ImprintHeightEvidence, ImprintPointReport,
    ImprintProjectionLocation,
};

mod rational_revolve;
pub use rational_revolve::{
    revolve_native_closed_rational_meridian, NativeRationalRevolve, NativeRationalRevolveError,
    NativeRationalRevolveSpec, NativeRevolveCertificate, NativeRevolveEvidence,
    NativeRevolveFaceSource,
};

mod native_extrusion;
pub use native_extrusion::{
    extrude_native_orthogonal_polygon_region, extrude_native_planar_region,
    EmbeddedNativePlanarExtrusion, NativeExtrusionSideSource, NativePlanarExtrusionError,
    NativePlanarExtrusionEvidence, NativePlanarExtrusionSpec,
};

mod circular_rim_edit;
pub use circular_rim_edit::{
    edit_native_circular_terminal_rim, CircularRimCertificate, CircularRimEditError,
    CircularRimEditSpec, CircularRimEvidence, CircularRimOperation, EmbeddedCircularRimEdit,
};

mod torus_normal_offset;
pub use torus_normal_offset::{
    offset_native_torus_normal, thicken_native_torus_layer, EmbeddedNativeTorusLayer,
    NativeTorusNormalOffset, TorusLayerSpec, TorusNormalOffsetError, TorusNormalOffsetEvidence,
    TorusNormalOffsetSpec,
};

mod native_angled_fillet;
pub use native_angled_fillet::{
    fillet_native_angled_lines, fillet_native_circle_circle, fillet_native_circle_line,
    AngledCurveFilletSpec, CircleCircleFilletError, CircleCircleFilletSpec, CircleLineFilletError,
    CircleLineFilletSpec, NativeAngledCurveFillet, NativeCircleCircleFillet,
    NativeCircleLineFillet,
};

mod native_curve_tools;
pub use native_curve_tools::{
    fillet_native_orthogonal_lines, intersect_native_rational_curve_line,
    offset_native_circular_curve, CircularCurveOffset, CircularCurveOffsetSpec, NativeCurveLineHit,
    NativeCurveLineIntersection, NativeCurveLineIntersectionSpec, NativeCurveToolError,
    NativeOrthogonalCurveFillet, OrthogonalCurveFilletSpec,
};

mod native_sphere;
pub use native_sphere::{
    build_native_regular_sphere, EmbeddedNativeSphere, NativeSphereError, NativeSphereEvidence,
    NativeSphereSpec,
};

mod native_frustum;
pub use native_frustum::{
    build_native_right_circular_frustum, EmbeddedNativeFrustum, NativeFrustumError,
    NativeFrustumEvidence, NativeFrustumKind, NativeFrustumSpec,
};

mod profile_revolve;
pub use profile_revolve::{
    revolve_native_capped_profile, ProfileRevolveError, ProfileRevolveFaceSource,
    ProfileRevolveResult, ProfileRevolveSpec,
};

mod multispan_extrusion;
pub use multispan_extrusion::{
    extrude_native_multispan_sketch, MultiSpanExtrusionSideSource, NativeMultiSpanSketchExtrusion,
};

mod mixed_rational_loft;
pub use mixed_rational_loft::{loft_native_mixed_rational_sections, NativeMixedLoftResult};

mod transported_sweep;
pub use transported_sweep::{
    sweep_native_rotation_minimizing_quarter, NativeTransportedSweep, TransportedSweepError,
    TransportedSweepSpec,
};

mod variable_curved_rim;
pub use variable_curved_rim::{
    blend_native_variable_curved_rim, NativeVariableCurvedRimBlend, VariableCurvedRimError,
    VariableCurvedRimSpec,
};

mod four_valence_corner;
pub use four_valence_corner::{
    blend_native_four_valence_corner, native_four_valence_source_planes, FourValenceCornerError,
    FourValenceCornerSpec, NativeFourValenceCorner,
};

mod variable_thickness;
pub use variable_thickness::{
    thicken_native_cylinder_variable_normal, NativeVariableThicknessError,
    NativeVariableThicknessLayer, NativeVariableThicknessSpec,
};

mod frustum_wall_offset;
pub use frustum_wall_offset::{thicken_native_frustum_normal, FrustumWallError, NativeFrustumWall};

mod sphere_wall;
pub use sphere_wall::{thicken_native_sphere_normal, NativeSphereWall, SphereWallError};

mod torus_sector_wall;
pub use torus_sector_wall::{thicken_native_torus_sector, NativeTorusSectorWall, TorusSectorError};
