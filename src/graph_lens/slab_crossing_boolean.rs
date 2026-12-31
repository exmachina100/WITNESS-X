//! Exact single-section crossing Boolean of positive curved graph slabs.
//! Union/intersection are real closed positive-volume native boundaries;
//! the graph-slab enclosure proof and exact conformal fusion remain
//! mandatory. Approximate trace evidence never substitutes for equality.
use super::{
    fuse_graph_slabs, graph_slab_boolean,
    slab_partial::{exact_slab_footprint, exact_slab_restriction},
    EmbeddedGraphSlab, FusedGraphSlab, GraphLensBooleanOp, GraphSlabBooleanComponent,
    GraphSlabBooleanError, GraphSlabFootprint, GraphSlabFusionError, GraphSlabPartialError,
};
use crate::{
    intersection::{
        partition_open_pcurve_segments, trace_open_intersection_pcurves, validate_paired_pcurves,
        OpenIntersectionPcurves, OpenPartitionError, OpenPcurveError, OpenPcurveOptions,
        PairedOpenSurfacePartition, PairedPcurveSegment, PcurveError, PcurveOptions, TraceAxis,
        TraceOptions,
    },
    nurbs::{Axis, Surface},
    trim::UvCurve,
    Error,
};
use std::cmp::Ordering;

#[derive(Clone, Debug, PartialEq)]
pub enum GraphSlabCrossingError {
    InvalidInput,
    IncompatibleSources,
    Restriction(GraphSlabPartialError),
    SectionMismatch { cell: usize, pole: usize },
    UnprovedCrossing { cell: usize, pole: usize },
    Geometry(Error),
    Trace(OpenPcurveError),
    TraceOffSection { normalized_error: f64 },
    Pcurve(PcurveError),
    Partition(OpenPartitionError),
    Boolean(GraphSlabBooleanError),
    UnexpectedComponent,
    Fusion(GraphSlabFusionError),
}
impl From<Error> for GraphSlabCrossingError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for GraphSlabCrossingError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "exact crossing graph slab Boolean: {self:?}")
    }
}
impl std::error::Error for GraphSlabCrossingError {}

#[derive(Clone, Debug, PartialEq)]
pub struct CrossingGraphSlabBoolean {
    pub fused: FusedGraphSlab,
    /// Two independently volume-certified ordered child slabs, with
    /// original lower/upper graph face selection provenance.
    pub cells: [GraphSlabBooleanComponent; 2],
    pub footprints: [GraphSlabFootprint; 2],
    pub projection_axis: usize,
    pub world_cut: f64,
    /// Strict lower bound on magnitude of every non-interface height
    /// coefficient comparison; not a minimum point-to-point clearance.
    pub min_noninterface_coefficient_gap_mm: f64,
    /// Independent numerical intersection trace of the unique proved
    /// section, kept as diagnostic evidence (not used to infer topology).
    pub upper_trace: OpenIntersectionPcurves,
    pub max_trace_section_error_normalized: f64,
    /// Exact native pcurve pair derived from the algebraic section proof.
    /// Not a snapped or relabeled numerical trace.
    pub exact_upper_section: PairedPcurveSegment,
    /// Independently admitted paired partitions of both full original
    /// upper graph supports along the exact native section.
    pub upper_partitions: PairedOpenSurfacePartition,
}
type R<T> = Result<T, GraphSlabCrossingError>;
fn graph(s: &EmbeddedGraphSlab, upper: bool) -> R<&Surface> {
    let id = if upper {
        s.upper_face_id()
    } else {
        s.lower_face_id()
    };
    s.shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .map(|f| f.region.surface())
        .ok_or(GraphSlabCrossingError::IncompatibleSources)
}
fn strict_order(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    axis: usize,
    cut: f64,
    cell: usize,
) -> R<(Ordering, f64)> {
    use GraphSlabCrossingError::*;
    let a_top = graph(a, true)?;
    let b_top = graph(b, true)?;
    let [_, _, z] = a.projection_axes();
    let d = a.projection_axes()[axis];
    let expected_count = if axis == 0 {
        a_top.axes().1.pole_count()
    } else {
        a_top.axes().0.pole_count()
    };
    let mut count = 0;
    let mut order = Ordering::Equal;
    let mut min = f64::INFINITY;
    for (i, (p, q)) in a_top.poles().iter().zip(b_top.poles()).enumerate() {
        if p[d] == cut {
            count += 1;
            if p != q {
                return Err(SectionMismatch { cell, pole: i });
            }
        } else {
            let s = p[z]
                .partial_cmp(&q[z])
                .ok_or(UnprovedCrossing { cell, pole: i })?;
            if s == Ordering::Equal || (order != Ordering::Equal && order != s) {
                return Err(UnprovedCrossing { cell, pole: i });
            }
            order = s;
            let gap = (p[z] - q[z]).abs().next_down();
            if !gap.is_finite() || gap <= 0. {
                return Err(UnprovedCrossing { cell, pole: i });
            }
            min = min.min(gap);
        }
    }
    if count != expected_count || order == Ordering::Equal || !min.is_finite() {
        return Err(UnprovedCrossing { cell, pole: 0 });
    }
    Ok((order, min))
}

/// Native regularized union/intersection of positive graph slabs with
/// one exact, transverse, coordinate-aligned dyadic top-graph crossing.
/// Require exact common lower support and affine common projection,
/// and identical unit-weight native parameter bases. Restrict both
/// original slabs into two exact child rectangles. Coefficients must
/// coincide exactly along the section and have strictly opposite
/// height ordering throughout the two open sides. Thus the upper
/// min/max is the actual selected original restricted graph, and no
/// other crossing exists. Fuse the selected cells through the exact
/// full-wall native operation. Difference vanishes in thickness on
/// the seam and is not admitted by this positive-slab profile.
pub fn graph_slab_crossing_boolean(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    op: GraphLensBooleanOp,
    axis: usize,
    cut: f64,
    tolerance_mm: f64,
) -> R<CrossingGraphSlabBoolean> {
    use GraphLensBooleanOp::*;
    use GraphSlabCrossingError::*;
    if axis >= 2
        || !cut.is_finite()
        || op == Difference
        || !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let lower = graph(a, false)?;
    let at = graph(a, true)?;
    let bt = graph(b, true)?;
    if a.projection_axes() != b.projection_axes()
        || lower != graph(b, false)?
        || at.axes() != lower.axes()
        || bt.axes() != lower.axes()
        || [lower, at, bt]
            .iter()
            .any(|s| s.weights().iter().any(|w| *w != 1.))
    {
        return Err(IncompatibleSources);
    }
    let rect = exact_slab_footprint(a).map_err(Restriction)?;
    if !(rect[axis][0] < cut && cut < rect[axis][1]) {
        return Err(InvalidInput);
    }
    let mut footprints = [rect, rect];
    footprints[0][axis][1] = cut;
    footprints[1][axis][0] = cut;
    let mut restricted = Vec::new();
    for f in footprints {
        restricted.push([
            exact_slab_restriction(a, f, tolerance_mm).map_err(Restriction)?,
            exact_slab_restriction(b, f, tolerance_mm).map_err(Restriction)?,
        ]);
    }
    let (o0, g0) = strict_order(&restricted[0][0], &restricted[0][1], axis, cut, 0)?;
    let (o1, g1) = strict_order(&restricted[1][0], &restricted[1][1], axis, cut, 1)?;
    if o0 == o1 {
        return Err(UnprovedCrossing { cell: 1, pole: 0 });
    }
    // Exact original native parameter of the world subdivision follows
    // from the independently certified affine dyadic restriction.
    let a0 = graph(&restricted[0][0], true)?;
    let native_sub = [a0.axes().0.domain(), a0.axes().1.domain()];
    let native = [at.axes().0.domain(), at.axes().1.domain()];
    let d = a.projection_axes()[axis];
    let first = at.poles()[0][d];
    let fixed = if first < cut {
        native_sub[axis][1]
    } else {
        native_sub[axis][0]
    };
    let other = 1 - axis;
    let mut start = [0.; 2];
    let mut end = [0.; 2];
    start[axis] = fixed;
    end[axis] = fixed;
    start[other] = native[other][0];
    end[other] = native[other][1];
    let gauge = if other == 0 {
        TraceAxis::AU
    } else {
        TraceAxis::AV
    };
    let upper_trace = trace_open_intersection_pcurves(
        at,
        bt,
        [start[0], start[1], start[0], start[1]],
        gauge,
        end[other],
        OpenPcurveOptions {
            trace: TraceOptions {
                max_step: 0.25,
                ..TraceOptions::default()
            },
            curves: PcurveOptions {
                tolerance_mm,
                ..PcurveOptions::default()
            },
        },
    )
    .map_err(Trace)?;
    let mut max_trace_section_error_normalized = 0.0_f64;
    for s in &upper_trace.segments {
        for p in s.a.poles().iter().chain(s.b.poles()) {
            max_trace_section_error_normalized = max_trace_section_error_normalized
                .max((p[axis] - fixed).abs() / (native[axis][1] - native[axis][0]));
        }
    }
    if max_trace_section_error_normalized > 1e-7 {
        return Err(TraceOffSection {
            normalized_error: max_trace_section_error_normalized,
        });
    }
    // Independent exact line pcurves, algebraically known from the
    // section row equality; raw numerical trace is not edited/snapped.
    let curve = UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.])?,
        vec![start, end],
        vec![1.; 2],
    )?;
    let evidence = validate_paired_pcurves(at, bt, &curve, &curve, tolerance_mm).map_err(Pcurve)?;
    let exact_upper_section = PairedPcurveSegment {
        a: curve.clone(),
        b: curve,
        evidence,
    };
    let upper_partitions = partition_open_pcurve_segments(
        at,
        bt,
        std::slice::from_ref(&exact_upper_section),
        tolerance_mm,
    )
    .map_err(Partition)?;
    let mut cells = Vec::new();
    for (r, o) in restricted.iter().zip([o0, o1]) {
        let mut c = graph_slab_boolean(&r[0], &r[1], op, tolerance_mm)
            .map_err(Boolean)?
            .components;
        if c.len() != 1 {
            return Err(UnexpectedComponent);
        }
        let c = c.pop().unwrap();
        let expected = usize::from(
            (op == Union && o == Ordering::Less) || (op == Intersection && o == Ordering::Greater),
        );
        if c.upper.operand != expected {
            return Err(UnexpectedComponent);
        }
        cells.push(c);
    }
    let cells: [GraphSlabBooleanComponent; 2] =
        cells.try_into().map_err(|_| UnexpectedComponent)?;
    let fused = fuse_graph_slabs(
        &[cells[0].solid.clone(), cells[1].solid.clone()],
        tolerance_mm,
    )
    .map_err(Fusion)?;
    Ok(CrossingGraphSlabBoolean {
        fused,
        cells,
        footprints,
        projection_axis: axis,
        world_cut: cut,
        min_noninterface_coefficient_gap_mm: g0.min(g1),
        upper_trace,
        max_trace_section_error_normalized,
        exact_upper_section,
        upper_partitions,
    })
}

/// Closed certified result of the automatically discovered one-section
/// crossing operation. The existing typed result/provenance is retained.
#[derive(Clone, Debug, PartialEq)]
pub enum AutoCrossingGraphSlabResult {
    Fused(Box<CrossingGraphSlabBoolean>),
    Difference(Box<super::CrossingGraphSlabDifference>),
}
#[derive(Clone, Debug, PartialEq)]
pub struct AutoCrossingGraphSlabBoolean {
    pub projection_axis: usize,
    pub world_cut: f64,
    pub result: AutoCrossingGraphSlabResult,
}
#[derive(Clone, Debug, PartialEq)]
pub enum GraphSlabAutoCrossingError {
    InvalidInput,
    IncompatibleSources,
    UnprovedCrossing,
    Crossing(GraphSlabCrossingError),
    Difference(super::GraphWedgeError),
}
impl std::fmt::Display for GraphSlabAutoCrossingError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "automatic exact crossing graph slab Boolean: {self:?}")
    }
}
impl std::error::Error for GraphSlabAutoCrossingError {}

/// Infer an exact unique crossing on admitted certified graph slabs.
/// No caller-supplied axis, cut, or seed; other profiles refuse.
pub fn graph_slab_crossing_auto(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
    op: GraphLensBooleanOp,
    tolerance_mm: f64,
) -> Result<AutoCrossingGraphSlabBoolean, GraphSlabAutoCrossingError> {
    use GraphSlabAutoCrossingError::*;
    if !tolerance_mm.is_finite() || !(0. < tolerance_mm && tolerance_mm <= 0.01) {
        return Err(InvalidInput);
    }
    let (projection_axis, world_cut) = discover_crossing(a, b)?;
    let result = if op == GraphLensBooleanOp::Difference {
        AutoCrossingGraphSlabResult::Difference(Box::new(
            super::graph_slab_crossing_difference(a, b, projection_axis, world_cut, tolerance_mm)
                .map_err(Difference)?,
        ))
    } else {
        AutoCrossingGraphSlabResult::Fused(Box::new(
            graph_slab_crossing_boolean(a, b, op, projection_axis, world_cut, tolerance_mm)
                .map_err(Crossing)?,
        ))
    };
    Ok(AutoCrossingGraphSlabBoolean {
        projection_axis,
        world_cut,
        result,
    })
}

/// Exact common affine projection, then the complete stored Bernstein
/// height-difference net. No numerical trace or point sample determines
/// which section to cut. The established restriction/sewing/trace gates
/// are still mandatory after this single algebraic inference.
fn discover_crossing(
    a: &EmbeddedGraphSlab,
    b: &EmbeddedGraphSlab,
) -> Result<(usize, f64), GraphSlabAutoCrossingError> {
    use super::slab_partial::{exact_add, exact_mul, exact_sub};
    use GraphSlabAutoCrossingError::*;
    let lower = graph(a, false).map_err(Crossing)?;
    let at = graph(a, true).map_err(Crossing)?;
    let bt = graph(b, true).map_err(Crossing)?;
    if a.projection_axes() != b.projection_axes()
        || lower != graph(b, false).map_err(Crossing)?
        || at.axes() != lower.axes()
        || bt.axes() != lower.axes()
        || [lower, at, bt]
            .iter()
            .any(|s| s.weights().iter().any(|&w| w != 1.))
    {
        return Err(IncompatibleSources);
    }
    let [x, y, z] = a.projection_axes();
    if lower
        .poles()
        .iter()
        .zip(at.poles())
        .zip(bt.poles())
        .any(|((l, p), q)| [x, y].iter().any(|&k| l[k] != p[k] || p[k] != q[k]))
    {
        return Err(IncompatibleSources);
    }
    let rect = exact_slab_footprint(a).map_err(|_| IncompatibleSources)?;
    if exact_slab_footprint(b).map_err(|_| IncompatibleSources)? != rect {
        return Err(IncompatibleSources);
    }
    let nu = at.axes().0.pole_count();
    let nv = at.axes().1.pole_count();
    if [at.axes().0, at.axes().1]
        .iter()
        .any(|axis| axis.pole_count() != axis.degree() + 1)
    {
        return Err(IncompatibleSources);
    }
    let diff = at
        .poles()
        .iter()
        .zip(bt.poles())
        .map(|(p, q)| exact_sub(p[z], q[z]))
        .collect::<Option<Vec<_>>>()
        .ok_or(UnprovedCrossing)?;
    let mut found = None;
    for axis in 0..2 {
        let (n, m) = if axis == 0 { (nu, nv) } else { (nv, nu) };
        let idx = |i, j| if axis == 0 { j * nu + i } else { i * nu + j };
        let d0 = diff[idx(0, 0)];
        let dn = diff[idx(n - 1, 0)];
        if !((d0 < 0. && dn > 0.) || (d0 > 0. && dn < 0.)) {
            continue;
        }
        let step = exact_sub(diff[idx(1, 0)], d0).ok_or(UnprovedCrossing)?;
        let extent = exact_sub(dn, d0).ok_or(UnprovedCrossing)?;
        if step == 0.
            || exact_mul(step, (n - 1) as f64) != Some(extent)
            || (0..m).any(|j| (0..n).any(|i| diff[idx(i, j)] != diff[idx(i, 0)]))
            || (0..n - 1).any(|i| exact_sub(diff[idx(i + 1, 0)], diff[idx(i, 0)]) != Some(step))
        {
            continue;
        }
        // An affine Bernstein sequence is d0 + (dn-d0) t. Verify its
        // unique root by exact multiplication-back and the same dyadic
        // gate used by the existing native slab restriction.
        let t = -d0 / extent;
        if !(0. < t && t < 1.) || exact_mul(t, extent) != Some(-d0) || (t * 65536.).fract() != 0. {
            continue;
        }
        let k = [x, y][axis];
        let start = at.poles()[idx(0, 0)][k];
        let end = at.poles()[idx(n - 1, 0)][k];
        let world_extent = exact_sub(end, start).ok_or(UnprovedCrossing)?;
        let cut = exact_add(start, exact_mul(t, world_extent).ok_or(UnprovedCrossing)?)
            .ok_or(UnprovedCrossing)?;
        if !(rect[axis][0] < cut && cut < rect[axis][1]) || found.is_some() {
            return Err(UnprovedCrossing);
        }
        found = Some((axis, cut));
    }
    found.ok_or(UnprovedCrossing)
}
