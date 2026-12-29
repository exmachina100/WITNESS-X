//! Complementary native trim regions from one admitted strictly interior
//! paired loop. This is parameter-domain partition, not a solid Boolean.
use super::{validate_paired_pcurves, PairedPcurveLoop, PcurveError, PcurveEvidence};
use crate::{
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
    Error,
};

#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceLoopPartition {
    pub inside: FreeTrimRegion,
    pub outside: FreeTrimRegion,
}
#[derive(Clone, Debug, PartialEq)]
pub struct PairedSurfacePartition {
    pub a: SurfaceLoopPartition,
    pub b: SurfaceLoopPartition,
    /// Recomputed on the actual input sources. Index corresponds to
    /// inside ring 0 and outside hole 1 on both surfaces. Ring traversal
    /// is identical in storage; the outside hole has opposite region
    /// sense, not a different parameter correspondence.
    pub evidence: Vec<PcurveEvidence>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum PairedPartitionError {
    InvalidInput,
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
        outside: bool,
        source: Error,
    },
}
const MAX_LOOP_SPANS: usize = 252; // four domain edges + loop <= FreeTrimRegion's 256
const MIN_NORMALIZED_BORDER: f64 = 1e-10;

fn rectangle(surface: &Surface) -> Result<Vec<UvCurve>, Error> {
    let [u0, u1] = surface.axes().0.domain();
    let [v0, v1] = surface.axes().1.domain();
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let axis = Axis::new(1, vec![0., 0., 1., 1.])?;
    (0..4)
        .map(|i| {
            UvCurve::new(
                axis.clone(),
                vec![corners[i], corners[(i + 1) % 4]],
                vec![1., 1.],
            )
        })
        .collect()
}
fn strictly_interior(surface: &Surface, curve: &UvCurve) -> bool {
    let bounds = [surface.axes().0.domain(), surface.axes().1.domain()];
    // Positive rational weights make this a conservative control-hull
    // admission test. Do not snap or infer a clearance from samples.
    curve.poles().iter().all(|p| {
        (0..2).all(|k| {
            let [lo, hi] = bounds[k];
            let f = (p[k] - lo) / (hi - lo);
            f.is_finite() && f > MIN_NORMALIZED_BORDER && f < 1. - MIN_NORMALIZED_BORDER
        })
    })
}
fn partition(
    surface: &Surface,
    ring: Vec<UvCurve>,
    side: usize,
) -> Result<SurfaceLoopPartition, PairedPartitionError> {
    let inside = FreeTrimRegion::new(surface.clone(), ring.clone(), vec![]).map_err(|source| {
        PairedPartitionError::InvalidRegion {
            side,
            outside: false,
            source,
        }
    })?;
    let outside = rectangle(surface)
        .and_then(|outer| FreeTrimRegion::new(surface.clone(), outer, vec![ring]))
        .map_err(|source| PairedPartitionError::InvalidRegion {
            side,
            outside: true,
            source,
        })?;
    Ok(SurfaceLoopPartition { inside, outside })
}

/// Revalidate paired lifted agreement on the current source surfaces,
/// then create both complementary native trim regions on each original
/// support. Input ring vertices and curves are unchanged; existing trim
/// regions, multiple loops, touching/open loops, and solid topology are
/// outside this operation's admission scope.
pub fn partition_surface_pair_by_pcurves(
    a: &Surface,
    b: &Surface,
    paired: &PairedPcurveLoop,
    tolerance_mm: f64,
) -> Result<PairedSurfacePartition, PairedPartitionError> {
    if !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
        || !(3..=MAX_LOOP_SPANS).contains(&paired.segments.len())
    {
        return Err(PairedPartitionError::InvalidInput);
    }
    let mut evidence = Vec::with_capacity(paired.segments.len());
    for (segment, p) in paired.segments.iter().enumerate() {
        for (side, surface, curve) in [(0, a, &p.a), (1, b, &p.b)] {
            if !strictly_interior(surface, curve) {
                return Err(PairedPartitionError::BoundaryContact { side, segment });
            }
        }
        evidence.push(
            validate_paired_pcurves(a, b, &p.a, &p.b, tolerance_mm)
                .map_err(|source| PairedPartitionError::Pcurve { segment, source })?,
        );
    }
    let a = partition(a, paired.segments.iter().map(|p| p.a.clone()).collect(), 0)?;
    let b = partition(b, paired.segments.iter().map(|p| p.b.clone()).collect(), 1)?;
    Ok(PairedSurfacePartition { a, b, evidence })
}
