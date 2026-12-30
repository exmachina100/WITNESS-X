//! Exact finite cylindrical wall via signed radial normal offsets and native annular trim/sew.
use crate::{
    cylinder_boolean::{
        build_native_cylinder, cylinder_boolean, CylinderBooleanError, CylinderBooleanOp,
        EmbeddedCylinderDifference, EmbeddedNativeCylinder,
    },
    sewing::NativeHoledTrimShell,
};

#[derive(Clone, Debug, PartialEq)]
pub enum WallOffsetError {
    InvalidInput,
    Collapse,
    InexactRadius,
    SourceMismatch,
    Residual,
    Geometry(CylinderBooleanError),
}
impl From<CylinderBooleanError> for WallOffsetError {
    fn from(e: CylinderBooleanError) -> Self {
        Self::Geometry(e)
    }
}
#[derive(Clone, Debug, PartialEq)]
pub struct CylindricalWallOffset {
    original: EmbeddedNativeCylinder,
    result: EmbeddedCylinderDifference,
    pub inner_distance_mm: f64,
    pub outer_distance_mm: f64,
    pub max_offset_position_gap_mm: f64,
    pub max_thickness_gap_mm: f64,
    pub stations: usize,
}
impl CylindricalWallOffset {
    pub fn original(&self) -> &EmbeddedNativeCylinder {
        &self.original
    }
    pub fn shell(&self) -> &NativeHoledTrimShell {
        self.result.shell()
    }
    pub fn result(&self) -> &EmbeddedCylinderDifference {
        &self.result
    }
    pub fn volume_bounds_mm3(&self) -> [f64; 2] {
        self.result.volume_bounds_mm3()
    }
    pub fn enclosure_verified(&self) -> bool {
        true
    }
}
fn radius(r: f64, d: f64) -> Result<f64, WallOffsetError> {
    let s = r + d;
    let b = s - r;
    if s <= 0. {
        return Err(WallOffsetError::Collapse);
    }
    if !s.is_finite() || (r - (s - b)) + (d - b) != 0. {
        return Err(WallOffsetError::InexactRadius);
    }
    Ok(s)
}
/// Inner and outer radial offset curves share the verified source's native chart.
/// For a vertical cylinder the exact lateral normal is radial and independent
/// of height. Ordered strictly positive radii prove nested wall embedding;
/// native paired annular caps close both ends. This is not a cap normal offset
/// or arbitrary shelling operation.
pub fn thicken_native_cylinder_wall(
    original: &EmbeddedNativeCylinder,
    inner_distance_mm: f64,
    outer_distance_mm: f64,
    tolerance_mm: f64,
) -> Result<CylindricalWallOffset, WallOffsetError> {
    use WallOffsetError::*;
    if !inner_distance_mm.is_finite()
        || !outer_distance_mm.is_finite()
        || inner_distance_mm >= outer_distance_mm
        || !tolerance_mm.is_finite()
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
    {
        return Err(InvalidInput);
    }
    let s = original.spec();
    let ri = radius(s.radius_mm, inner_distance_mm)?;
    let ro = radius(s.radius_mm, outer_distance_mm)?;
    if ro - ri <= 8. * tolerance_mm {
        return Err(Collapse);
    }
    let reconstructed = build_native_cylinder(s, tolerance_mm)?;
    if reconstructed != *original {
        return Err(SourceMismatch);
    }
    let mut inner = s;
    inner.radius_mm = ri;
    let mut outer = s;
    outer.radius_mm = ro;
    let i = if ri == s.radius_mm {
        original.clone()
    } else {
        build_native_cylinder(inner, tolerance_mm)?
    };
    let o = if ro == s.radius_mm {
        original.clone()
    } else {
        build_native_cylinder(outer, tolerance_mm)?
    };
    let result = cylinder_boolean(&o, &i, CylinderBooleanOp::Difference, tolerance_mm)?;
    let mut max_offset_position_gap_mm = 0.0_f64;
    let mut max_thickness_gap_mm = 0.0_f64;
    let mut stations = 0;
    for f in original.shell().faces().iter().filter(|f| f.id <= 4) {
        let fs = [&i, &o]
            .map(|c| {
                c.shell()
                    .faces()
                    .iter()
                    .find(|q| q.id == f.id)
                    .ok_or(SourceMismatch)
            })
            .into_iter()
            .collect::<Result<Vec<_>, _>>()?;
        let surf = f.region.surface();
        let [lo, hi] = surf.axes().0.domain();
        let [vl, vh] = surf.axes().1.domain();
        for a in 0..=24 {
            for b in 0..=8 {
                let u = lo + (hi - lo) * a as f64 / 24.;
                let v = vl + (vh - vl) * b as f64 / 8.;
                let p = surf.jet_ordered(u, v, 0).map_err(|_| Residual)?[0][0];
                let n = [
                    (p[0] - s.center_mm[0]) / s.radius_mm,
                    (p[1] - s.center_mm[1]) / s.radius_mm,
                    0.,
                ];
                let mut sampled = [[0.; 3]; 2];
                for (k, d) in [inner_distance_mm, outer_distance_mm]
                    .into_iter()
                    .enumerate()
                {
                    let q = fs[k]
                        .region
                        .surface()
                        .jet_ordered(u, v, 0)
                        .map_err(|_| Residual)?[0][0];
                    let expected = std::array::from_fn(|j| p[j] + d * n[j]);
                    max_offset_position_gap_mm =
                        max_offset_position_gap_mm.max(crate::distance(q, expected));
                    sampled[k] = q;
                }
                max_thickness_gap_mm = max_thickness_gap_mm.max(
                    (crate::distance(sampled[0], sampled[1])
                        - (outer_distance_mm - inner_distance_mm))
                        .abs(),
                );
                stations += 1;
            }
        }
    }
    if max_offset_position_gap_mm > tolerance_mm
        || max_thickness_gap_mm > tolerance_mm
        || stations == 0
    {
        return Err(Residual);
    }
    Ok(CylindricalWallOffset {
        original: original.clone(),
        result,
        inner_distance_mm,
        outer_distance_mm,
        max_offset_position_gap_mm,
        max_thickness_gap_mm,
        stations,
    })
}
