//! Complementary native trim partitions along a paired regular open
//! crossing of two rectangular native supports. A strict monotone
//! graph across opposite domain sides is the topology admission proof.
use super::{
    validate_paired_pcurves, OpenIntersectionPcurves, PairedPcurveSegment, PcurveError,
    PcurveEvidence,
};
use crate::{
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OpenPartitionArcUse {
    /// Arc index in the output region's single outer loop, ring zero.
    pub arc_index: usize,
    /// Reverse the original segment's shared native parameter as
    /// t -> domain_lo + domain_hi - t to use this arc.
    pub reversed: bool,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OpenPartitionSeamUse {
    pub lower: OpenPartitionArcUse,
    pub upper: OpenPartitionArcUse,
}
#[derive(Clone, Debug, PartialEq)]
pub struct OpenSurfacePartition {
    /// Native parameter axis (0=U, 1=V) traversing opposite domain sides.
    pub crossing_axis: usize,
    /// Region on the lower side of the *other* native parameter.
    pub lower: FreeTrimRegion,
    /// Region on the higher side of the other native parameter.
    pub upper: FreeTrimRegion,
    /// Indexed by original paired pcurve segment index, preserving
    /// the exact original source parameter interval on each output use.
    pub seam_uses: Vec<OpenPartitionSeamUse>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct PairedOpenSurfacePartition {
    pub a: OpenSurfacePartition,
    pub b: OpenSurfacePartition,
    /// Fresh whole-span validation on the supplied current supports,
    /// rather than trusting the trace's old evidence.
    pub evidence: Vec<PcurveEvidence>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum OpenPartitionError {
    InvalidInput,
    Discontinuous {
        side: usize,
        segment: usize,
    },
    ParameterMismatch {
        segment: usize,
    },
    BoundaryEndpoints {
        side: usize,
        start: [f64; 2],
        end: [f64; 2],
    },
    Nonmonotone {
        side: usize,
        segment: usize,
    },
    BoundaryContact {
        side: usize,
        segment: usize,
    },
    Pcurve {
        segment: usize,
        source: PcurveError,
    },
    InvalidRegion {
        side: usize,
        upper: bool,
        source: Error,
    },
}
impl std::fmt::Display for OpenPartitionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "open paired partition: {self:?}")
    }
}
impl std::error::Error for OpenPartitionError {}

const MAX_SPANS: usize = 253; // three exact perimeter arcs complete each FreeTrimRegion ring.
const MARGIN: f64 = 1e-10;

fn line(a: [f64; 2], b: [f64; 2]) -> Result<UvCurve, Error> {
    UvCurve::new(Axis::new(1, vec![0., 0., 1., 1.])?, vec![a, b], vec![1.; 2])
}

fn region(
    surface: &Surface,
    path: &[&UvCurve],
    bounds: [[f64; 2]; 2],
    cross: usize,
    upper: bool,
    forward: bool,
) -> Result<FreeTrimRegion, Error> {
    let mut ring = if forward {
        path.iter().map(|c| (*c).clone()).collect::<Vec<_>>()
    } else {
        path.iter()
            .rev()
            .map(|c| c.reversed_bezier())
            .collect::<Result<Vec<_>, _>>()?
    };
    let start = ring[0].poles()[0];
    let end = *ring.last().unwrap().poles().last().unwrap();
    let other = 1 - cross;
    let mut c0 = end;
    let mut c1 = start;
    c0[other] = bounds[other][usize::from(upper)];
    c1[other] = c0[other];
    // Exact pieces of the original rectangle perimeter. No new
    // approximation of the source or of the crossing is introduced.
    ring.extend([line(end, c0)?, line(c0, c1)?, line(c1, start)?]);
    FreeTrimRegion::new(surface.clone(), ring, Vec::new())
}

fn partition(
    surface: &Surface,
    path: &[&UvCurve],
    side: usize,
) -> Result<OpenSurfacePartition, OpenPartitionError> {
    use OpenPartitionError::*;
    let bounds = [surface.axes().0.domain(), surface.axes().1.domain()];
    let start = path[0].poles()[0];
    let end = *path.last().unwrap().poles().last().unwrap();
    let cross = (0..2)
        .find(|&k| [start[k], end[k]] == bounds[k] || [end[k], start[k]] == bounds[k])
        .ok_or(BoundaryEndpoints { side, start, end })?;
    let other = 1 - cross;
    let dir = (end[cross] - start[cross]).signum();
    let width = bounds[cross][1] - bounds[cross][0];
    let orth_width = bounds[other][1] - bounds[other][0];
    for (i, c) in path.iter().enumerate() {
        // Strict monotonicity of positive-weight Bernstein controls in
        // a common native axis implies the rational projection is
        // strictly monotone between the two endpoints.
        if c.poles()
            .windows(2)
            .any(|w| dir * (w[1][cross] - w[0][cross]) / width <= MARGIN)
        {
            return Err(Nonmonotone { side, segment: i });
        }
        // The non-crossing parameter lies strictly inside its entire
        // domain by the positive-weight hull property, so no corner,
        // adjacent-side contact or other boundary crossing is admitted.
        if c.poles().iter().any(|p| {
            let f = (p[other] - bounds[other][0]) / orth_width;
            !f.is_finite()
                || f <= MARGIN
                || f >= 1. - MARGIN
                || !(bounds[cross][0]..=bounds[cross][1]).contains(&p[cross])
        }) {
            return Err(BoundaryContact { side, segment: i });
        }
        if i > 0 && path[i - 1].poles().last() != c.poles().first() {
            return Err(Discontinuous { side, segment: i });
        }
    }
    // Both region loops are counterclockwise in the native UV plane:
    // crossing direction is opposite on their common seam.
    let lower_forward = (cross == 1) == (dir > 0.);
    let lower = region(surface, path, bounds, cross, false, lower_forward).map_err(|source| {
        InvalidRegion {
            side,
            upper: false,
            source,
        }
    })?;
    let upper = region(surface, path, bounds, cross, true, !lower_forward).map_err(|source| {
        InvalidRegion {
            side,
            upper: true,
            source,
        }
    })?;
    let arc_use = |i, forward| OpenPartitionArcUse {
        arc_index: if forward { i } else { path.len() - 1 - i },
        reversed: !forward,
    };
    let seam_uses = (0..path.len())
        .map(|i| OpenPartitionSeamUse {
            lower: arc_use(i, lower_forward),
            upper: arc_use(i, !lower_forward),
        })
        .collect();
    Ok(OpenSurfacePartition {
        crossing_axis: cross,
        lower,
        upper,
        seam_uses,
    })
}

/// Split each original native rectangular face into two complementary
/// free trim regions along one exact opposite-side crossing. The path
/// on either support may use a different crossing axis/direction.
/// Strict monotonicity and interior control hulls ensure a single graph
/// covering the crossing coordinate, so the two complementary loops
/// partition the original domain, without self overlap or extra holes.
/// Revalidate actual source lift agreement, preserve original pcurve
/// coefficients and their corresponding native intervals, and create
/// existing canonical FreeTrimRegion objects. No snapping, healing,
/// support mutation, arbitrary trimmed face intersection or solid Boolean.
pub fn partition_surface_pair_by_open_pcurves(
    a: &Surface,
    b: &Surface,
    paired: &OpenIntersectionPcurves,
    tolerance_mm: f64,
) -> Result<PairedOpenSurfacePartition, OpenPartitionError> {
    partition_open_pcurve_segments(a, b, &paired.segments, tolerance_mm)
}

/// Internal canonical partition of already constructed native pcurve
/// pairs, also used for algebraically exact Boolean section curves.
pub(crate) fn partition_open_pcurve_segments(
    a: &Surface,
    b: &Surface,
    segments: &[PairedPcurveSegment],
    tolerance_mm: f64,
) -> Result<PairedOpenSurfacePartition, OpenPartitionError> {
    use OpenPartitionError::*;
    if !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
        || !(1..=MAX_SPANS).contains(&segments.len())
    {
        return Err(InvalidInput);
    }
    let mut evidence = Vec::with_capacity(segments.len());
    for (i, s) in segments.iter().enumerate() {
        if s.a.axis().domain() != s.b.axis().domain()
            || (i > 0 && segments[i - 1].a.axis().domain()[1] != s.a.axis().domain()[0])
        {
            return Err(ParameterMismatch { segment: i });
        }
        if i > 0 {
            for (side, (prev, cur)) in [(&segments[i - 1].a, &s.a), (&segments[i - 1].b, &s.b)]
                .into_iter()
                .enumerate()
            {
                if prev.poles().last() != cur.poles().first() {
                    return Err(Discontinuous { side, segment: i });
                }
            }
        }
        evidence.push(
            validate_paired_pcurves(a, b, &s.a, &s.b, tolerance_mm)
                .map_err(|source| Pcurve { segment: i, source })?,
        );
    }
    let a = partition(a, &segments.iter().map(|s| &s.a).collect::<Vec<_>>(), 0)?;
    let b = partition(b, &segments.iter().map(|s| &s.b).collect::<Vec<_>>(), 1)?;
    Ok(PairedOpenSurfacePartition { a, b, evidence })
}
