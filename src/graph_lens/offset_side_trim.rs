//! Exact directional graph offset sheet trimmed against an unchanged side.
//! This is a native paired open trim, not a closed offset solid or global
//! intersection-discovery claim.
use super::{shell_graph_surface, GraphOffsetMode, GraphSlabOffsetError, GraphSlabOffsetSpec};
use crate::{
    distance,
    intersection::{
        partition_surface_pair_by_open_pcurves, trace_open_intersection_pcurves,
        OpenIntersectionPcurves, OpenPartitionError, OpenPcurveError, OpenPcurveOptions,
        OpenSurfacePartition, PairedOpenSurfacePartition, TraceAxis,
    },
    nurbs::Surface,
    trim::FreeTrimRegion,
    Error,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OffsetTrimKeep {
    Lower,
    Upper,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetSideTrimSpec {
    pub projection_axes: [usize; 3],
    pub delta_mm: f64,
    pub mode: GraphOffsetMode,
    /// Known seed on the offset sheet and original side in paired native UV.
    pub seed: [f64; 4],
    pub gauge: TraceAxis,
    pub target: f64,
    /// Selection is in native UV space, not a solid inside/outside claim.
    pub keep_offset: OffsetTrimKeep,
    pub keep_side: OffsetTrimKeep,
    pub options: OpenPcurveOptions,
}

#[derive(Clone, Debug, PartialEq)]
pub enum OffsetSideTrimError {
    InvalidInput,
    Offset(GraphSlabOffsetError),
    MissingOffsetSupport,
    Trace(OpenPcurveError),
    Partition(OpenPartitionError),
    Geometry(Error),
    OriginalTranslation {
        gap_mm: f64,
        target_mm: f64,
    },
    OriginalSideLift {
        gap_mm: f64,
        bound_mm: f64,
    },
}
impl From<Error> for OffsetSideTrimError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
impl std::fmt::Display for OffsetSideTrimError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "offset sheet side trim: {self:?}")
    }
}
impl std::error::Error for OffsetSideTrimError {}

#[derive(Clone, Debug, PartialEq)]
pub struct OffsetSideTrim {
    pub spec: OffsetSideTrimSpec,
    pub intersection: OpenIntersectionPcurves,
    /// Both complementary native regions on each actual support.
    pub partition: PairedOpenSurfacePartition,
    /// Independent off-grid measurement of the original graph plus the
    /// declared displacement against the offset support.
    pub max_original_translation_gap_mm: f64,
    /// Independent off-grid original side versus offset-sheet seam gap.
    pub max_original_side_lift_gap_mm: f64,
    pub off_grid_stations: usize,
}
fn selected(face: &OpenSurfacePartition, keep: OffsetTrimKeep) -> &FreeTrimRegion {
    match keep {
        OffsetTrimKeep::Lower => &face.lower,
        OffsetTrimKeep::Upper => &face.upper,
    }
}
impl OffsetSideTrim {
    pub fn selected_offset_region(&self) -> &FreeTrimRegion {
        selected(&self.partition.a, self.spec.keep_offset)
    }
    pub fn selected_original_side_region(&self) -> &FreeTrimRegion {
        selected(&self.partition.b, self.spec.keep_side)
    }
}

/// Build a native exact directional translated graph sheet, intersect it
/// with an unchanged single-cell side support, and construct complementary
/// actual trim regions on both supports. Only a seeded, regular, monotone
/// opposite-boundary open crossing admitted by the existing native tracer
/// and partition proof is supported. The original graph/side remain
/// unchanged, including native parameter domains. The side need not be a
/// graph. Curved directional offsets are never called normal offsets.
pub fn trim_offset_graph_against_side(
    original_graph: &Surface,
    original_side: &Surface,
    spec: OffsetSideTrimSpec,
) -> Result<OffsetSideTrim, OffsetSideTrimError> {
    use OffsetSideTrimError::*;
    let tolerance = spec.options.curves.tolerance_mm;
    if !spec.delta_mm.is_finite()
        || spec.delta_mm == 0.
        || !tolerance.is_finite()
        || !(0. < tolerance && tolerance <= 0.01)
    {
        return Err(InvalidInput);
    }
    // The existing graph slab proof certifies the exact translation and
    // positively separated offset support. Its generated walls are not
    // returned as the trimmed original side or treated as a final solid.
    let shell = shell_graph_surface(
        original_graph,
        spec.projection_axes,
        GraphSlabOffsetSpec {
            lower_delta_mm: spec.delta_mm.min(0.),
            upper_delta_mm: spec.delta_mm.max(0.),
            mode: spec.mode,
        },
        tolerance,
    )
    .map_err(Offset)?;
    let solid = &shell.solid;
    let id = if spec.delta_mm > 0. {
        solid.upper_face_id()
    } else {
        solid.lower_face_id()
    };
    let offset = solid
        .shell()
        .faces()
        .iter()
        .find(|f| f.id == id)
        .map(|f| f.region.surface())
        .ok_or(MissingOffsetSupport)?;
    if offset.axes() != original_graph.axes() {
        return Err(MissingOffsetSupport);
    }
    let intersection = trace_open_intersection_pcurves(
        offset,
        original_side,
        spec.seed,
        spec.gauge,
        spec.target,
        spec.options,
    )
    .map_err(Trace)?;
    let partition =
        partition_surface_pair_by_open_pcurves(offset, original_side, &intersection, tolerance)
            .map_err(Partition)?;
    let mut translation_gap: f64 = 0.;
    let mut side_gap: f64 = 0.;
    let mut stations = 0;
    for (segment, evidence) in intersection.segments.iter().zip(&partition.evidence) {
        let [lo, hi] = segment.a.axis().domain();
        for i in 0..7 {
            let t = lo + (hi - lo) * (i as f64 + 0.381) / 7.;
            let u = segment.a.jet(t)?[0];
            let v = segment.b.jet(t)?[0];
            let mut original = original_graph.jet_ordered(u[0], u[1], 0)?[0][0];
            original[spec.projection_axes[2]] += spec.delta_mm;
            let p = offset.jet_ordered(u[0], u[1], 0)?[0][0];
            let q = original_side.jet_ordered(v[0], v[1], 0)?[0][0];
            let translated = distance(p, original);
            let seam = distance(p, q);
            if !translated.is_finite() || translated > tolerance {
                return Err(OriginalTranslation {
                    gap_mm: translated,
                    target_mm: tolerance,
                });
            }
            if !seam.is_finite() || seam > evidence.lift_gap_bound_mm {
                return Err(OriginalSideLift {
                    gap_mm: seam,
                    bound_mm: evidence.lift_gap_bound_mm,
                });
            }
            translation_gap = translation_gap.max(translated);
            side_gap = side_gap.max(seam);
            stations += 1;
        }
    }
    Ok(OffsetSideTrim {
        spec,
        intersection,
        partition,
        max_original_translation_gap_mm: translation_gap,
        max_original_side_lift_gap_mm: side_gap,
        off_grid_stations: stations,
    })
}
