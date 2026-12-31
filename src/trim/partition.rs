//! Exact-source partition of existing canonical free UV trim regions.
//! This stage consumes already constructed original pcurves and, for an
//! open cut, explicit original outer-arc endpoint picks. No intersection
//! endpoint healing, support refit, sampling-based topology or solid Boolean.
use super::{Error, FreeTrimRegion, TrimLocation, TrimSegment, UvCurve, MAX_VERTICES};
use crate::nurbs::{Axis, Surface};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrimBoundaryPoint {
    /// Index in the original outer ring (ring zero).
    pub arc_index: usize,
    /// Strictly interior native parameter of that original arc.
    pub native_parameter: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PartitionSide {
    /// Open cut: original outer traversal from first pick to second.
    /// Closed cut: material inside the supplied closed cutter.
    First,
    Second,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimArcOrigin {
    Original(TrimSegment),
    /// Index in the original supplied cutter list, never a new fit.
    Cutter {
        segment_index: usize,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrimPartitionArcUse {
    pub origin: TrimArcOrigin,
    /// Exact native interval retained on the original arc or cutter.
    pub source_span: [f64; 2],
    pub target: TrimSegment,
    /// For target t, evaluate the original at lo + hi - t if true.
    pub reversed: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TrimHoleOwnership {
    pub source_ring: usize,
    pub side: PartitionSide,
    pub target_ring: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub enum FreeTrimPartitionError {
    InvalidInput,
    InvalidEndpoint {
        endpoint: usize,
        pick: TrimBoundaryPoint,
    },
    EndpointMismatch {
        endpoint: usize,
        original_uv: [f64; 2],
        cutter_uv: [f64; 2],
        normalized_gap: f64,
    },
    NonTransverseEndpoint {
        endpoint: usize,
        normalized_sine: f64,
    },
    CutterDiscontinuous {
        segment: usize,
    },
    CutterOutsideMaterial {
        segment: usize,
        location: TrimLocation,
    },
    AmbiguousHoleOwnership {
        source_ring: usize,
        first_location: TrimLocation,
        second_location: TrimLocation,
    },
    SourceGeometry(Error),
    InvalidChild {
        side: PartitionSide,
        source: Error,
    },
    /// A cutter end is not on a straight outer edge of this region that lies
    /// on an original domain side. The cut is incomplete here: no face
    /// split is inferred and the end is not moved.
    DanglingEndpoint {
        endpoint: usize,
        uv: [f64; 2],
    },
    /// A cutter end coincides with an existing outer vertex.
    VertexContact {
        endpoint: usize,
        uv: [f64; 2],
    },
    StaleSource,
    ReplayMismatch,
}

impl std::fmt::Display for FreeTrimPartitionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "free trim partition: {self:?}")
    }
}
impl std::error::Error for FreeTrimPartitionError {}

#[derive(Clone, Debug, PartialEq)]
pub struct FreeTrimPartitionChild {
    region: FreeTrimRegion,
    arc_uses: Vec<TrimPartitionArcUse>,
}
impl FreeTrimPartitionChild {
    pub fn region(&self) -> &FreeTrimRegion {
        &self.region
    }
    pub fn arc_uses(&self) -> &[TrimPartitionArcUse] {
        &self.arc_uses
    }
}

#[derive(Clone, Debug, PartialEq)]
enum PartitionRequest {
    Open {
        cutter: Vec<UvCurve>,
        picks: [TrimBoundaryPoint; 2],
    },
    Closed {
        cutter: Vec<UvCurve>,
    },
    /// Open cut whose ends lie exactly on straight domain-side edges.
    DomainOpen {
        cutter: Vec<UvCurve>,
    },
}

/// Both complementary children are returned atomically only after the
/// existing native region guards accept all their original and cutter arcs.
/// The immutable source snapshot and request allow exact replay verification
/// before a calling document commits the parts. Document revision identity
/// and the final B-rep classification/assembly are separate responsibilities.
#[derive(Clone, Debug, PartialEq)]
pub struct FreeTrimPartition {
    source: FreeTrimRegion,
    request: PartitionRequest,
    first: FreeTrimPartitionChild,
    second: FreeTrimPartitionChild,
    holes: Vec<TrimHoleOwnership>,
}
impl FreeTrimPartition {
    pub fn child(&self, side: PartitionSide) -> &FreeTrimPartitionChild {
        match side {
            PartitionSide::First => &self.first,
            PartitionSide::Second => &self.second,
        }
    }
    pub fn hole_ownership(&self) -> &[TrimHoleOwnership] {
        &self.holes
    }
    /// Recompute the exact partition against the current immutable source.
    /// A changed native support or trim loop is stale, even if superficially
    /// similar. A calling document still checks its revision token.
    pub fn revalidate(&self, current: &FreeTrimRegion) -> Result<Self, FreeTrimPartitionError> {
        if current != &self.source {
            return Err(FreeTrimPartitionError::StaleSource);
        }
        let next = match &self.request {
            PartitionRequest::Open { cutter, picks } => {
                partition_free_region_by_open_pcurves(current, cutter, *picks)?
            }
            PartitionRequest::Closed { cutter } => {
                partition_free_region_by_closed_pcurves(current, cutter)?
            }
            PartitionRequest::DomainOpen { cutter } => {
                partition_free_region_between_domain_edges(current, cutter)?
            }
        };
        if &next != self {
            return Err(FreeTrimPartitionError::ReplayMismatch);
        }
        Ok(next)
    }
}

#[derive(Clone)]
struct Fragment {
    curve: UvCurve,
    origin: TrimArcOrigin,
    reversed: bool,
}
impl Fragment {
    fn original(curve: UvCurve, ring: usize, segment: usize) -> Self {
        Self {
            curve,
            origin: TrimArcOrigin::Original(TrimSegment {
                loop_index: ring,
                segment_index: segment,
            }),
            reversed: false,
        }
    }
    fn cutter(
        curve: &UvCurve,
        segment: usize,
        reverse: bool,
    ) -> Result<Self, FreeTrimPartitionError> {
        Ok(Self {
            curve: if reverse {
                curve
                    .reversed_bezier()
                    .map_err(FreeTrimPartitionError::SourceGeometry)?
            } else {
                curve.clone()
            },
            origin: TrimArcOrigin::Cutter {
                segment_index: segment,
            },
            reversed: reverse,
        })
    }
}

struct Builder {
    rings: Vec<Vec<UvCurve>>,
    arc_uses: Vec<TrimPartitionArcUse>,
}
impl Builder {
    fn new(outer: Vec<Fragment>) -> Self {
        let mut b = Self {
            rings: Vec::new(),
            arc_uses: Vec::new(),
        };
        b.push_ring(outer);
        b
    }
    fn push_ring(&mut self, fragments: Vec<Fragment>) -> usize {
        let ring = self.rings.len();
        let mut curves = Vec::with_capacity(fragments.len());
        for (i, frag) in fragments.into_iter().enumerate() {
            self.arc_uses.push(TrimPartitionArcUse {
                origin: frag.origin,
                source_span: frag.curve.axis().domain(),
                target: TrimSegment {
                    loop_index: ring,
                    segment_index: i,
                },
                reversed: frag.reversed,
            });
            curves.push(frag.curve);
        }
        self.rings.push(curves);
        ring
    }
    fn region(
        &self,
        surface: &Surface,
        side: PartitionSide,
    ) -> Result<FreeTrimRegion, FreeTrimPartitionError> {
        FreeTrimRegion::new(
            surface.clone(),
            self.rings[0].clone(),
            self.rings[1..].to_vec(),
        )
        .map_err(|source| FreeTrimPartitionError::InvalidChild { side, source })
    }
    fn finish(
        self,
        surface: &Surface,
        side: PartitionSide,
    ) -> Result<FreeTrimPartitionChild, FreeTrimPartitionError> {
        Ok(FreeTrimPartitionChild {
            region: self.region(surface, side)?,
            arc_uses: self.arc_uses,
        })
    }
}

fn original_ring(source: &FreeTrimRegion, ring: usize) -> Vec<Fragment> {
    source.loops()[ring]
        .iter()
        .cloned()
        .enumerate()
        .map(|(i, c)| Fragment::original(c, ring, i))
        .collect()
}
fn cutter_ring(cutter: &[UvCurve], reverse: bool) -> Result<Vec<Fragment>, FreeTrimPartitionError> {
    if reverse {
        cutter
            .iter()
            .enumerate()
            .rev()
            .map(|(i, c)| Fragment::cutter(c, i, true))
            .collect()
    } else {
        cutter
            .iter()
            .enumerate()
            .map(|(i, c)| Fragment::cutter(c, i, false))
            .collect()
    }
}
fn check_cutter(
    source: &FreeTrimRegion,
    cutter: &[UvCurve],
    closed: bool,
) -> Result<(), FreeTrimPartitionError> {
    use FreeTrimPartitionError::*;
    if cutter.is_empty() || cutter.len() > MAX_VERTICES || (closed && cutter.len() < 3) {
        return Err(InvalidInput);
    }
    for (i, c) in cutter.iter().enumerate() {
        if c.poles().len() != c.axis().degree() + 1 {
            return Err(InvalidInput);
        }
        if (i + 1 < cutter.len() || closed)
            && c.poles().last() != cutter[(i + 1) % cutter.len()].poles().first()
        {
            return Err(CutterDiscontinuous { segment: i });
        }
        let [lo, hi] = c.axis().domain();
        let mid = lo + (hi - lo) * 0.5;
        if !(lo < mid && mid < hi) {
            return Err(InvalidInput);
        }
        let location = source
            .classify(c.bezier_point(mid).map_err(SourceGeometry)?)
            .map_err(SourceGeometry)?;
        if location != TrimLocation::Inside {
            return Err(CutterOutsideMaterial {
                segment: i,
                location,
            });
        }
    }
    Ok(())
}

fn assign_original_holes(
    source: &FreeTrimRegion,
    first: &mut Builder,
    second: &mut Builder,
) -> Result<Vec<TrimHoleOwnership>, FreeTrimPartitionError> {
    use FreeTrimPartitionError::*;
    // Provisional child boundaries validate each complete Jordan loop,
    // including all retained source-piece and cutter adjacency/separation.
    // For a closed cutter the provisional outside child also contains its
    // cutter hole. No original holes are assigned before this succeeds.
    let a = first.region(source.surface(), PartitionSide::First)?;
    let b = second.region(source.surface(), PartitionSide::Second)?;
    let mut owners = Vec::new();
    for source_ring in 1..source.loops().len() {
        let representative = source.loops()[source_ring][0].poles()[0];
        let first_location = a.classify(representative).map_err(SourceGeometry)?;
        let second_location = b.classify(representative).map_err(SourceGeometry)?;
        let (side, target_ring) = match (first_location, second_location) {
            (TrimLocation::Inside, TrimLocation::Outside) => (
                PartitionSide::First,
                first.push_ring(original_ring(source, source_ring)),
            ),
            (TrimLocation::Outside, TrimLocation::Inside) => (
                PartitionSide::Second,
                second.push_ring(original_ring(source, source_ring)),
            ),
            _ => {
                return Err(AmbiguousHoleOwnership {
                    source_ring,
                    first_location,
                    second_location,
                })
            }
        };
        owners.push(TrimHoleOwnership {
            source_ring,
            side,
            target_ring,
        });
    }
    // Final validation on actual children (below) proves separation of
    // all original hole arcs against retained outer arcs, cutter, and
    // the other holes. A representative alone never admits a crossed hole.
    Ok(owners)
}

fn split_outer(
    source: &FreeTrimRegion,
    picks: [TrimBoundaryPoint; 2],
) -> Result<(Vec<Fragment>, [usize; 2]), FreeTrimPartitionError> {
    use FreeTrimPartitionError::*;
    let outer = &source.loops()[0];
    for (endpoint, pick) in picks.iter().copied().enumerate() {
        let c = outer
            .get(pick.arc_index)
            .ok_or(InvalidEndpoint { endpoint, pick })?;
        let [lo, hi] = c.axis().domain();
        if !(lo < pick.native_parameter && pick.native_parameter < hi) {
            return Err(InvalidEndpoint { endpoint, pick });
        }
    }
    if picks[0] == picks[1] {
        return Err(InvalidInput);
    }
    let mut fragments = Vec::new();
    for (i, c) in outer.iter().enumerate() {
        let mut cuts = picks
            .iter()
            .filter(|p| p.arc_index == i)
            .map(|p| p.native_parameter)
            .collect::<Vec<_>>();
        cuts.sort_by(f64::total_cmp);
        let mut remaining = c.clone();
        for t in cuts {
            let (left, right) = remaining.split_bezier(t).map_err(SourceGeometry)?;
            fragments.push(Fragment::original(left, 0, i));
            remaining = right;
        }
        fragments.push(Fragment::original(remaining, 0, i));
    }
    let mut indexes = [0; 2];
    for (endpoint, pick) in picks.iter().copied().enumerate() {
        let source_segment = TrimSegment {
            loop_index: 0,
            segment_index: pick.arc_index,
        };
        indexes[endpoint] = fragments
            .iter()
            .position(|f| {
                f.origin == TrimArcOrigin::Original(source_segment)
                    && f.curve.axis().domain()[0] == pick.native_parameter
            })
            .ok_or(InvalidEndpoint { endpoint, pick })?;
    }
    Ok((fragments, indexes))
}

fn endpoint_match(
    source: &FreeTrimRegion,
    cutter: &UvCurve,
    cut_end: bool,
    point: &Fragment,
    pick: TrimBoundaryPoint,
    endpoint: usize,
) -> Result<(), FreeTrimPartitionError> {
    use FreeTrimPartitionError::*;
    let original_uv = point.curve.poles()[0];
    let cutter_uv = if cut_end {
        *cutter.poles().last().unwrap()
    } else {
        cutter.poles()[0]
    };
    let [u0, u1] = source.surface().axes().0.domain();
    let [v0, v1] = source.surface().axes().1.domain();
    let widths = [u1 - u0, v1 - v0];
    let norm = |v: [f64; 2]| [v[0] / widths[0], v[1] / widths[1]];
    if original_uv != cutter_uv {
        let z = norm([original_uv[0] - cutter_uv[0], original_uv[1] - cutter_uv[1]]);
        return Err(EndpointMismatch {
            endpoint,
            original_uv,
            cutter_uv,
            normalized_gap: z[0].hypot(z[1]),
        });
    }
    let [a, b] = cutter.axis().domain();
    let x = norm(
        source.loops()[0][pick.arc_index]
            .jet(pick.native_parameter)
            .map_err(SourceGeometry)?[1],
    );
    let y = norm(
        cutter
            .jet(if cut_end { b } else { a })
            .map_err(SourceGeometry)?[1],
    );
    let den = x[0].hypot(x[1]) * y[0].hypot(y[1]);
    let sine = (x[0] * y[1] - x[1] * y[0]).abs() / den;
    // Same strict relative transversality bound as the existing
    // rational UV crossing code. No tolerance admits an endpoint join;
    // UVs were required to agree exactly above.
    if !sine.is_finite() || sine <= 1e-7 {
        return Err(NonTransverseEndpoint {
            endpoint,
            normalized_sine: sine,
        });
    }
    Ok(())
}

fn cycle(fragments: &[Fragment], from: usize, to: usize) -> Vec<Fragment> {
    let mut result = Vec::new();
    let mut i = from;
    while i != to {
        result.push(fragments[i].clone());
        i = (i + 1) % fragments.len();
    }
    result
}

/// Split an **existing** free region along an exact, simple interior
/// rational Bezier cutter chain between two explicit original outer-arc
/// picks. Native parameters on different cutter segments may differ.
/// Every output arc either retains an original untouched arc or its
/// homogeneous exact restriction, or is one original cutter use in its
/// native interval (opposite traversal on the two complementary boundaries).
/// No axis-alignment requirement, proxy geometry, source surface mutation,
/// approximate endpoint weld, or through-hole crossing is admitted.
pub fn partition_free_region_by_open_pcurves(
    source: &FreeTrimRegion,
    cutter: &[UvCurve],
    picks: [TrimBoundaryPoint; 2],
) -> Result<FreeTrimPartition, FreeTrimPartitionError> {
    check_cutter(source, cutter, false)?;
    let (fragments, [start, end]) = split_outer(source, picks)?;
    endpoint_match(source, &cutter[0], false, &fragments[start], picks[0], 0)?;
    endpoint_match(
        source,
        cutter.last().unwrap(),
        true,
        &fragments[end],
        picks[1],
        1,
    )?;
    complete_open(
        source,
        cutter,
        &fragments,
        [start, end],
        PartitionRequest::Open {
            cutter: cutter.to_vec(),
            picks,
        },
    )
}

fn complete_open(
    source: &FreeTrimRegion,
    cutter: &[UvCurve],
    fragments: &[Fragment],
    [start, end]: [usize; 2],
    request: PartitionRequest,
) -> Result<FreeTrimPartition, FreeTrimPartitionError> {
    let mut first_outer = cycle(fragments, start, end);
    first_outer.extend(cutter_ring(cutter, true)?);
    let mut second_outer = cycle(fragments, end, start);
    second_outer.extend(cutter_ring(cutter, false)?);
    let mut first = Builder::new(first_outer);
    let mut second = Builder::new(second_outer);
    let holes = assign_original_holes(source, &mut first, &mut second)?;
    Ok(FreeTrimPartition {
        source: source.clone(),
        request,
        first: first.finish(source.surface(), PartitionSide::First)?,
        second: second.finish(source.surface(), PartitionSide::Second)?,
        holes,
    })
}

/// Outer arc owning a point that lies exactly on an original domain side,
/// with its native parameter. Only a degree-one, equal-weight arc along
/// that side qualifies: any point of it subdivides it into two straight
/// arcs with an unchanged image, so the cutter end can be the shared vertex
/// bit for bit, without a parameter search, weld or moved coordinate.
fn domain_edge_pick(
    source: &FreeTrimRegion,
    uv: [f64; 2],
    endpoint: usize,
) -> Result<TrimBoundaryPoint, FreeTrimPartitionError> {
    use FreeTrimPartitionError::*;
    let axes = source.surface().axes();
    let domains = [axes.0.domain(), axes.1.domain()];
    let outer = &source.loops()[0];
    if outer.iter().any(|c| c.poles()[0] == uv) {
        return Err(VertexContact { endpoint, uv });
    }
    for (arc_index, c) in outer.iter().enumerate() {
        let [p, q] = c.poles() else { continue };
        if c.weights()[0] != c.weights()[1] {
            continue;
        }
        for k in 0..2 {
            let along = 1 - k;
            let between = (p[along] < uv[along] && uv[along] < q[along])
                || (q[along] < uv[along] && uv[along] < p[along]);
            if !(domains[k].contains(&uv[k]) && p[k] == uv[k] && q[k] == uv[k] && between) {
                continue;
            }
            let [lo, hi] = c.axis().domain();
            let native_parameter =
                lo + (hi - lo) * ((uv[along] - p[along]) / (q[along] - p[along]));
            let pick = TrimBoundaryPoint {
                arc_index,
                native_parameter,
            };
            if !(lo < native_parameter && native_parameter < hi) {
                return Err(InvalidEndpoint { endpoint, pick });
            }
            return Ok(pick);
        }
    }
    Err(DanglingEndpoint { endpoint, uv })
}

/// Split a region by an open cutter whose two ends lie exactly on straight
/// outer edges on the original domain sides, locating the edges itself.
/// This is the direct form for automatic intersection branches, whose
/// boundary contacts are already pinned to the native domain. Subdivided
/// edges keep their image exactly; their native parameter at the new vertex
/// is rounded. Interior, trimmed-curve or vertex ends are typed refusals.
pub fn partition_free_region_between_domain_edges(
    source: &FreeTrimRegion,
    cutter: &[UvCurve],
) -> Result<FreeTrimPartition, FreeTrimPartitionError> {
    use FreeTrimPartitionError::*;
    check_cutter(source, cutter, false)?;
    let ends = [
        cutter[0].poles()[0],
        *cutter[cutter.len() - 1].poles().last().unwrap(),
    ];
    let picks = [
        domain_edge_pick(source, ends[0], 0)?,
        domain_edge_pick(source, ends[1], 1)?,
    ];
    let straight = |a, b, range: [f64; 2]| {
        UvCurve::new(
            Axis::new(1, vec![range[0], range[0], range[1], range[1]])?,
            vec![a, b],
            vec![1.; 2],
        )
    };
    let mut fragments = Vec::new();
    let mut indexes = [0; 2];
    for (i, c) in source.loops()[0].iter().enumerate() {
        let mut cuts: Vec<_> = (0..2)
            .filter(|&e| picks[e].arc_index == i)
            .map(|e| (picks[e].native_parameter, e))
            .collect();
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        if cuts.is_empty() {
            fragments.push(Fragment::original(c.clone(), 0, i));
            continue;
        }
        let [mut lo, hi] = c.axis().domain();
        let mut at = c.poles()[0];
        for (t, e) in cuts {
            if lo >= t || at == ends[e] {
                return Err(InvalidInput);
            }
            let piece = straight(at, ends[e], [lo, t]).map_err(SourceGeometry)?;
            fragments.push(Fragment::original(piece, 0, i));
            indexes[e] = fragments.len();
            (lo, at) = (t, ends[e]);
        }
        let rest = straight(at, c.poles()[1], [lo, hi]).map_err(SourceGeometry)?;
        fragments.push(Fragment::original(rest, 0, i));
    }
    for e in 0..2 {
        endpoint_match(
            source,
            &cutter[if e == 0 { 0 } else { cutter.len() - 1 }],
            e == 1,
            &fragments[indexes[e]],
            picks[e],
            e,
        )?;
    }
    complete_open(
        source,
        cutter,
        &fragments,
        indexes,
        PartitionRequest::DomainOpen {
            cutter: cutter.to_vec(),
        },
    )
}

/// Complementary inside/outside partition by one strictly interior simple
/// rational cutter loop on an existing free region. Complete existing holes
/// are retained in their unique owning child. The outside child preserves
/// the entire original outer ring, adding the original cutter as a reversed
/// hole. Boundary contacts, crossing/overlapping holes and nested invalid
/// material selections fail closed under existing native region guards.
pub fn partition_free_region_by_closed_pcurves(
    source: &FreeTrimRegion,
    cutter: &[UvCurve],
) -> Result<FreeTrimPartition, FreeTrimPartitionError> {
    check_cutter(source, cutter, true)?;
    let mut first = Builder::new(cutter_ring(cutter, false)?);
    let mut second = Builder::new(original_ring(source, 0));
    second.push_ring(cutter_ring(cutter, true)?);
    let holes = assign_original_holes(source, &mut first, &mut second)?;
    Ok(FreeTrimPartition {
        source: source.clone(),
        request: PartitionRequest::Closed {
            cutter: cutter.to_vec(),
        },
        first: first.finish(source.surface(), PartitionSide::First)?,
        second: second.finish(source.surface(), PartitionSide::Second)?,
        holes,
    })
}

use crate::intersection::{
    validate_paired_pcurves_with_proof, LiftProof, PairedPcurveSegment, PcurveError, PcurveEvidence,
};

#[derive(Clone, Debug, PartialEq)]
pub enum PairedFreeTrimPartitionError {
    InvalidInput,
    ParameterMismatch {
        segment: usize,
    },
    Pcurve {
        segment: usize,
        source: PcurveError,
    },
    Partition {
        side: usize,
        source: FreeTrimPartitionError,
    },
    ReplayMismatch,
}
impl std::fmt::Display for PairedFreeTrimPartitionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "paired existing free trim partition: {self:?}")
    }
}
impl std::error::Error for PairedFreeTrimPartitionError {}

/// Two original restricted-chart partitions and the freshly recomputed
/// shared source lift certificate for each paired native pcurve segment.
#[derive(Clone, Debug, PartialEq)]
pub struct PairedFreeTrimPartition {
    a: FreeTrimPartition,
    b: FreeTrimPartition,
    evidence: Vec<PcurveEvidence>,
    tolerance_mm: f64,
}
impl PairedFreeTrimPartition {
    pub fn a(&self) -> &FreeTrimPartition {
        &self.a
    }
    pub fn b(&self) -> &FreeTrimPartition {
        &self.b
    }
    pub fn evidence(&self) -> &[PcurveEvidence] {
        &self.evidence
    }
    /// Revalidate both source identities, exact partition replay and the
    /// paired world lift evidence before any higher-level topology commit.
    pub fn revalidate(
        &self,
        a: &FreeTrimRegion,
        b: &FreeTrimRegion,
    ) -> Result<Self, PairedFreeTrimPartitionError> {
        use PairedFreeTrimPartitionError::*;
        let pa = self
            .a
            .revalidate(a)
            .map_err(|source| Partition { side: 0, source })?;
        let pb = self
            .b
            .revalidate(b)
            .map_err(|source| Partition { side: 1, source })?;
        let (PartitionRequest::Open { cutter: ca, .. }, PartitionRequest::Open { cutter: cb, .. }) =
            (&pa.request, &pb.request)
        else {
            return Err(ReplayMismatch);
        };
        let evidence = validate_pair(a, b, ca, cb, self.tolerance_mm)?;
        let next = Self {
            a: pa,
            b: pb,
            evidence,
            tolerance_mm: self.tolerance_mm,
        };
        if &next != self {
            return Err(ReplayMismatch);
        }
        Ok(next)
    }
}

pub(super) fn validate_pair(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    ca: &[UvCurve],
    cb: &[UvCurve],
    tolerance_mm: f64,
) -> Result<Vec<PcurveEvidence>, PairedFreeTrimPartitionError> {
    validate_pair_with_proof(a, b, ca, cb, tolerance_mm, LiftProof::Legacy)
}

pub(super) fn validate_pair_with_proof(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    ca: &[UvCurve],
    cb: &[UvCurve],
    tolerance_mm: f64,
    proof: LiftProof,
) -> Result<Vec<PcurveEvidence>, PairedFreeTrimPartitionError> {
    use PairedFreeTrimPartitionError::*;
    if !tolerance_mm.is_finite()
        || tolerance_mm <= 0.
        || tolerance_mm > 0.01
        || ca.is_empty()
        || ca.len() > MAX_VERTICES
        || ca.len() != cb.len()
    {
        return Err(InvalidInput);
    }
    let mut evidence = Vec::with_capacity(ca.len());
    for (i, (x, y)) in ca.iter().zip(cb).enumerate() {
        if x.axis().domain() != y.axis().domain()
            || (i > 0 && ca[i - 1].axis().domain()[1] != x.axis().domain()[0])
        {
            return Err(ParameterMismatch { segment: i });
        }
        evidence.push(
            validate_paired_pcurves_with_proof(a.surface(), b.surface(), x, y, tolerance_mm, proof)
                .map_err(|source| Pcurve { segment: i, source })?,
        );
    }
    Ok(evidence)
}

/// Direct second-stage handoff of already constructed paired *open* native
/// intersection pcurves. Each original region can have its own different
/// curved chart boundary and explicit original arc picks. Recompute the
/// existing whole-span paired lifted agreement on the actual current
/// supports, ignore old supplied evidence, then partition both regions
/// atomically. This does not discover intersections, heal endpoints, or
/// classify/assemble a solid Boolean.
pub fn partition_paired_free_regions_by_open_pcurves(
    a: &FreeTrimRegion,
    b: &FreeTrimRegion,
    segments: &[PairedPcurveSegment],
    picks_a: [TrimBoundaryPoint; 2],
    picks_b: [TrimBoundaryPoint; 2],
    tolerance_mm: f64,
) -> Result<PairedFreeTrimPartition, PairedFreeTrimPartitionError> {
    use PairedFreeTrimPartitionError::*;
    if segments.is_empty() || segments.len() > MAX_VERTICES {
        return Err(InvalidInput);
    }
    let ca = segments.iter().map(|s| s.a.clone()).collect::<Vec<_>>();
    let cb = segments.iter().map(|s| s.b.clone()).collect::<Vec<_>>();
    let evidence = validate_pair(a, b, &ca, &cb, tolerance_mm)?;
    let pa = partition_free_region_by_open_pcurves(a, &ca, picks_a)
        .map_err(|source| Partition { side: 0, source })?;
    let pb = partition_free_region_by_open_pcurves(b, &cb, picks_b)
        .map_err(|source| Partition { side: 1, source })?;
    Ok(PairedFreeTrimPartition {
        a: pa,
        b: pb,
        evidence,
        tolerance_mm,
    })
}
