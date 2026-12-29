//! Exact dyadic conformalization of T-junction graph slabs. All child
//! geometry is certified against the original polynomial restriction;
//! full-wall fusion remains the only operation that removes topology.
use super::{
    fuse_graph_slabs,
    slab_partial::{exact_slab_footprint, exact_slab_restriction},
    EmbeddedGraphSlab, FusedGraphSlab, GraphSlabFootprint, GraphSlabFusionError,
    GraphSlabPartialError,
};

const MAX_CELLS: usize = 32;

#[derive(Clone, Debug, PartialEq)]
pub enum GraphSlabSplitFusionError {
    InvalidInput,
    ProjectedOverlap {
        cells: [usize; 2],
    },
    Footprint {
        original_cell_index: usize,
        cause: GraphSlabPartialError,
    },
    RestrictedCellLimit {
        limit: usize,
    },
    Restriction {
        original_cell_index: usize,
        footprint: GraphSlabFootprint,
        cause: GraphSlabPartialError,
    },
    Fusion(GraphSlabFusionError),
    Provenance {
        split_cell_index: usize,
        source_face_id: u64,
    },
}
impl std::fmt::Display for GraphSlabSplitFusionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "split graph slab fusion: {self:?}")
    }
}
impl std::error::Error for GraphSlabSplitFusionError {}

#[derive(Clone, Debug, PartialEq)]
pub struct SplitSlabCell {
    pub original_cell_index: usize,
    pub footprint: GraphSlabFootprint,
    /// The exact stored native polynomial restriction of the source.
    pub solid: EmbeddedGraphSlab,
    /// Zero, as required by the independent coefficient enclosure.
    pub max_source_fidelity_bound_mm: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SplitSlabFaceSource {
    pub split_cell_index: usize,
    pub split_face_id: u64,
    pub original_cell_index: usize,
    pub original_face_id: u64,
    pub output_face_id: u64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct SplitFusedGraphSlab {
    fused: FusedGraphSlab,
    cells: Vec<SplitSlabCell>,
    face_sources: Vec<SplitSlabFaceSource>,
}
impl SplitFusedGraphSlab {
    pub fn fused(&self) -> &FusedGraphSlab {
        &self.fused
    }
    pub fn cells(&self) -> &[SplitSlabCell] {
        &self.cells
    }
    /// Every retained exterior face derives from an actual original
    /// exterior support. Generated subdivision walls are never retained.
    pub fn face_sources(&self) -> &[SplitSlabFaceSource] {
        &self.face_sources
    }
}

fn source_face(
    original: &EmbeddedGraphSlab,
    child: &EmbeddedGraphSlab,
    id: u64,
    rect: GraphSlabFootprint,
    source_rect: GraphSlabFootprint,
) -> Option<u64> {
    if id == child.lower_face_id() {
        return Some(original.lower_face_id());
    }
    if id == child.upper_face_id() {
        return Some(original.upper_face_id());
    }
    let f = child.shell().faces().iter().find(|f| f.id == id)?;
    for (k, axis) in child.projection_axes()[..2].iter().copied().enumerate() {
        for endpoint in 0..2 {
            let coord = rect[k][endpoint];
            if coord != source_rect[k][endpoint]
                || !f.region.surface().poles().iter().all(|p| p[axis] == coord)
            {
                continue;
            }
            return original
                .shell()
                .faces()
                .iter()
                .find(|of| {
                    original.side_face_ids().contains(&of.id)
                        && of.region.surface().poles().iter().all(|p| p[axis] == coord)
                })
                .map(|of| of.id);
        }
    }
    None
}

/// Subdivide disjoint projected rectangles into a common exact dyadic
/// coordinate grid and perform native full-wall fusion. Source equality
/// must be exact after independently certified restriction; this operation
/// never snaps or heals an uncertain or partially coincident wall.
pub fn fuse_split_graph_slabs(
    originals: &[EmbeddedGraphSlab],
    tolerance_mm: f64,
) -> Result<SplitFusedGraphSlab, GraphSlabSplitFusionError> {
    use GraphSlabSplitFusionError::*;
    if !(2..=MAX_CELLS).contains(&originals.len())
        || !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
        || originals
            .iter()
            .any(|s| s.projection_axes() != originals[0].projection_axes())
    {
        return Err(InvalidInput);
    }
    let footprints = originals
        .iter()
        .enumerate()
        .map(|(i, s)| {
            exact_slab_footprint(s).map_err(|cause| Footprint {
                original_cell_index: i,
                cause,
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    for (i, a) in footprints.iter().enumerate() {
        for (j, b) in footprints.iter().enumerate().skip(i + 1) {
            if (0..2).all(|k| a[k][0].max(b[k][0]) < a[k][1].min(b[k][1])) {
                return Err(ProjectedOverlap { cells: [i, j] });
            }
        }
    }
    let coords: [Vec<f64>; 2] = std::array::from_fn(|k| {
        let mut p: Vec<_> = footprints.iter().flat_map(|r| r[k]).collect();
        p.sort_by(f64::total_cmp);
        p.dedup();
        p
    });
    let mut cells = Vec::new();
    for (i, source) in originals.iter().enumerate() {
        let r = footprints[i];
        let cut: [Vec<f64>; 2] = std::array::from_fn(|k| {
            coords[k]
                .iter()
                .copied()
                .filter(|&c| r[k][0] <= c && c <= r[k][1])
                .collect()
        });
        if cells.len() + (cut[0].len() - 1) * (cut[1].len() - 1) > MAX_CELLS {
            return Err(RestrictedCellLimit { limit: MAX_CELLS });
        }
        for x in cut[0].windows(2) {
            for y in cut[1].windows(2) {
                let footprint = [[x[0], x[1]], [y[0], y[1]]];
                let solid =
                    exact_slab_restriction(source, footprint, tolerance_mm).map_err(|cause| {
                        Restriction {
                            original_cell_index: i,
                            footprint,
                            cause,
                        }
                    })?;
                cells.push(SplitSlabCell {
                    original_cell_index: i,
                    footprint,
                    solid,
                    max_source_fidelity_bound_mm: 0.,
                });
            }
        }
    }
    let solids: Vec<_> = cells.iter().map(|c| c.solid.clone()).collect();
    let fused = fuse_graph_slabs(&solids, tolerance_mm).map_err(Fusion)?;
    let mut face_sources = Vec::new();
    for m in fused.face_sources() {
        let c = &cells[m.cell_index];
        let i = c.original_cell_index;
        let original_face_id = source_face(
            &originals[i],
            &c.solid,
            m.source_face_id,
            c.footprint,
            footprints[i],
        )
        .ok_or(Provenance {
            split_cell_index: m.cell_index,
            source_face_id: m.source_face_id,
        })?;
        face_sources.push(SplitSlabFaceSource {
            split_cell_index: m.cell_index,
            split_face_id: m.source_face_id,
            original_cell_index: i,
            original_face_id,
            output_face_id: m.output_face_id,
        });
    }
    Ok(SplitFusedGraphSlab {
        fused,
        cells,
        face_sources,
    })
}
