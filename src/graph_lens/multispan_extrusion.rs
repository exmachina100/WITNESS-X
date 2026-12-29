//! Native planar sketch extrusion from actual original multi-span rational trimming curves.
//! Exact native Bezier cell extraction, original sketch is retained unchanged.
use super::{
    extrude_native_planar_region, slab_partial::exact_mul, EmbeddedNativePlanarExtrusion,
    NativePlanarExtrusionError, NativePlanarExtrusionSpec,
};
use crate::{
    distance,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
type R<T> = Result<T, NativePlanarExtrusionError>;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MultiSpanExtrusionSideSource {
    pub face_id: u64,
    pub original_curve_index: usize,
    pub original_span_index: usize,
    pub original_native_parameter: [f64; 2],
    pub split_cap_arc_index: usize,
    pub original_arc_count: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub struct NativeMultiSpanSketchExtrusion {
    pub original_support: Surface,
    pub original_outer_sketch: Vec<UvCurve>,
    pub extrusion: EmbeddedNativePlanarExtrusion,
    pub side_sources: Vec<MultiSpanExtrusionSideSource>,
    pub actual_original_position_stations: usize,
    pub actual_original_first_jet_stations: usize,
    pub maximum_original_position_gap_mm: f64,
    pub maximum_original_first_jet_gap: f64,
}
fn extract(c: &UvCurve, index: usize) -> R<Vec<UvCurve>> {
    use NativePlanarExtrusionError::*;
    let d = c.axis().degree();
    let mut spans = c.axis().knots().to_vec();
    spans.dedup();
    if !(1..=3).contains(&d)
        || spans.len() < 2
        || spans.len() > 33
        || c.axis().knots()
            != spans
                .iter()
                .enumerate()
                .flat_map(|(i, &x)| {
                    vec![
                        x;
                        if i == 0 || i + 1 == spans.len() {
                            d + 1
                        } else {
                            d
                        }
                    ]
                })
                .collect::<Vec<_>>()
    {
        return Err(UnsupportedArc { arc: index });
    }
    (0..spans.len() - 1)
        .map(|m| {
            let w = c.weights()[m * d..=m * d + d].to_vec();
            let local = UvCurve::new(
                Axis::new(
                    d,
                    [vec![spans[m]; d + 1], vec![spans[m + 1]; d + 1]].concat(),
                )?,
                c.poles()[m * d..=m * d + d].to_vec(),
                w.clone(),
            )?;
            let max = w.iter().copied().fold(0., f64::max);
            if local
                .weights()
                .iter()
                .zip(&w)
                .any(|(&a, &b)| exact_mul(a, max) != Some(b))
            {
                return Err(InexactArithmetic);
            }
            Ok(local)
        })
        .collect()
}
fn gate(metric: &'static str, value: f64, target: f64) -> R<()> {
    if !value.is_finite() || value > target {
        Err(NativePlanarExtrusionError::Residual {
            metric,
            value,
            target,
        })
    } else {
        Ok(())
    }
}
/// The original input is an actual native sketch on an affine planar support.
/// Fully clamped piecewise Bezier source arcs up to degree3; exact original
/// weights and poles retained, geometric cap trim only segmented at native
/// knots. Existing strict closed G20 product-shell and Green volume gates
/// apply unchanged. Arbitrary knot continuity, holes, nonstar outlines or
/// silent trim refitting are not admitted.
pub fn extrude_native_multispan_sketch(
    support: &Surface,
    original: &[UvCurve],
    spec: NativePlanarExtrusionSpec,
) -> R<NativeMultiSpanSketchExtrusion> {
    use NativePlanarExtrusionError::*;
    if original.is_empty() || original.len() > 32 {
        return Err(UnsupportedTrimRings);
    }
    let mut split = vec![];
    let mut map = vec![];
    for (i, c) in original.iter().enumerate() {
        for (j, cell) in extract(c, i)?.into_iter().enumerate() {
            let flat = split.len();
            map.push(MultiSpanExtrusionSideSource {
                face_id: 3 + flat as u64,
                original_curve_index: i,
                original_span_index: j,
                original_native_parameter: cell.axis().domain(),
                split_cap_arc_index: flat,
                original_arc_count: original.len(),
            });
            split.push(cell);
        }
    }
    if split.len() == original.len() {
        return Err(UnsupportedTrimRings);
    }
    let region = FreeTrimRegion::new(support.clone(), split, vec![])?;
    let extrusion = extrude_native_planar_region(&region, spec)?;
    let mut result = NativeMultiSpanSketchExtrusion {
        original_support: support.clone(),
        original_outer_sketch: original.to_vec(),
        extrusion,
        side_sources: map,
        actual_original_position_stations: 0,
        actual_original_first_jet_stations: 0,
        maximum_original_position_gap_mm: 0.,
        maximum_original_first_jet_gap: 0.,
    };
    for m in &result.side_sources {
        let src = &original[m.original_curve_index];
        let cap = &result.extrusion.source().loops()[0][m.split_cap_arc_index];
        let side = &result.extrusion.shell().faces()[m.face_id as usize - 1].region;
        let [lo, hi] = m.original_native_parameter;
        for i in 0..=18 {
            let t = if i == 0 {
                lo
            } else if i == 18 {
                hi
            } else {
                lo + (hi - lo) * (i as f64 - 0.331) / 18.
            };
            let p = src.lifted_jet(support, t)?;
            let q = cap.lifted_jet(support, t)?;
            let got = side.surface().jet_ordered(t, 0., 1)?;
            let pos = distance(p[0], q[0]).max(distance(p[0], got[0][0]));
            gate("original_unsplit_position", pos, spec.position_tolerance_mm)?;
            result.actual_original_position_stations += 1;
            result.maximum_original_position_gap_mm =
                result.maximum_original_position_gap_mm.max(pos);
            if i > 0 && i < 18 {
                let jet = distance(p[1], q[1]).max(distance(p[1], got[1][0]));
                gate(
                    "original_unsplit_first_jet",
                    jet,
                    spec.jet_tolerance_mm_per_native_parameter,
                )?;
                result.actual_original_first_jet_stations += 1;
                result.maximum_original_first_jet_gap =
                    result.maximum_original_first_jet_gap.max(jet);
            }
        }
    }
    Ok(result)
}
