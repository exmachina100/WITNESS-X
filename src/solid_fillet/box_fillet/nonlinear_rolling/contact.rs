//! Specialized whole-interval boundary/affine-plane coincidence proof.
//! Extracts a full native tensor boundary directly, never changes the
//! general-purpose surface-pcurve composition degree gate.
use super::SEAM;
use crate::{nurbs::Surface, sewing::NativeSewFace, trim::UvCurve};

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NonlinearContactError {
    InvalidProfile,
    UnsupportedBoundary,
    NonFinite,
    Tolerance { edge_id: u64, bound_mm: f64 },
}
type Result<T> = std::result::Result<T, NonlinearContactError>;
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NonlinearContactEvidence {
    pub edge_id: u64,
    /// Outward-rounded L1 upper bound, hence also Euclidean upper bound,
    /// on the full common native normalized parameter interval.
    pub lift_gap_bound_mm: f64,
    pub denominator_lower_bound: f64,
    pub source_face_id: u64,
    pub source_arc_index: usize,
    pub band_arc_index: usize,
    pub max_sample_gap_mm: f64,
    /// Outward interval-width allowance, including any observed
    /// evaluation-rounding extension of the mathematical bound.
    pub floating_margin_mm: f64,
    pub stations: usize,
}
#[derive(Copy, Clone, Debug)]
struct Interval {
    lo: f64,
    hi: f64,
}
impl Interval {
    fn exact(v: f64) -> Result<Self> {
        if v.is_finite() {
            Ok(Self { lo: v, hi: v })
        } else {
            Err(NonlinearContactError::NonFinite)
        }
    }
    fn rounded(lo: f64, hi: f64) -> Result<Self> {
        let lo = lo.next_down();
        let hi = hi.next_up();
        if lo.is_finite() && hi.is_finite() && lo <= hi {
            Ok(Self { lo, hi })
        } else {
            Err(NonlinearContactError::NonFinite)
        }
    }
    fn add(self, b: Self) -> Result<Self> {
        Self::rounded(self.lo + b.lo, self.hi + b.hi)
    }
    fn sub(self, b: Self) -> Result<Self> {
        Self::rounded(self.lo - b.hi, self.hi - b.lo)
    }
    fn mul(self, b: Self) -> Result<Self> {
        let v = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if v.iter().any(|v| !v.is_finite()) {
            return Err(NonlinearContactError::NonFinite);
        }
        Self::rounded(
            v.into_iter().fold(f64::INFINITY, f64::min),
            v.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn div_positive(self, b: Self) -> Result<Self> {
        if b.lo <= 0. {
            return Err(NonlinearContactError::InvalidProfile);
        }
        let v = [
            self.lo / b.lo,
            self.lo / b.hi,
            self.hi / b.lo,
            self.hi / b.hi,
        ];
        if v.iter().any(|v| !v.is_finite()) {
            return Err(NonlinearContactError::NonFinite);
        }
        Self::rounded(
            v.into_iter().fold(f64::INFINITY, f64::min),
            v.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
    fn abs_upper(self) -> f64 {
        self.lo.abs().max(self.hi.abs())
    }
}
type H = [Interval; 4];
fn binomial(n: usize, k: usize) -> u64 {
    // n<=14 in the admitted pair, all these integers are exactly
    // representable in binary64; divide only after exact integer work.
    (0..k).fold(1_u64, |v, i| v * (n - i) as u64 / (i + 1) as u64)
}
fn clamped_unit(s: &crate::nurbs::Axis, d: usize) -> bool {
    s.degree() == d && s.knots() == [vec![0.; d + 1], vec![1.; d + 1]].concat()
}
fn weighted(p: [f64; 3], w: f64, origin: [f64; 3]) -> Result<H> {
    let w = Interval::exact(w)?;
    if w.lo <= 0. {
        return Err(NonlinearContactError::InvalidProfile);
    }
    let mut h = [w; 4];
    for k in 0..3 {
        h[k] = Interval::exact(p[k])?
            .sub(Interval::exact(origin[k])?)?
            .mul(w)?;
    }
    Ok(h)
}
/// Only a full boundary of the exact single native degree9x2 chart.
/// No trimming by a sampled correspondence or arbitrary high-degree
/// interior surface substitution.
fn tensor_boundary(s: &Surface, c: &UvCurve, origin: [f64; 3]) -> Result<Vec<H>> {
    if !clamped_unit(s.axes().0, 9)
        || !clamped_unit(s.axes().1, 2)
        || c.axis().degree() != 1
        || c.weights() != [1., 1.]
        || c.poles().len() != 2
    {
        return Err(NonlinearContactError::UnsupportedBoundary);
    }
    let a = c.poles()[0];
    let b = c.poles()[1];
    let indices: Vec<_> = match (a, b) {
        ([0., 0.], [1., 0.]) => (0..10).collect(),
        ([1., 0.], [0., 0.]) => (0..10).rev().collect(),
        ([0., 1.], [1., 1.]) => (20..30).collect(),
        ([1., 1.], [0., 1.]) => (20..30).rev().collect(),
        ([0., 0.], [0., 1.]) => vec![0, 10, 20],
        ([0., 1.], [0., 0.]) => vec![20, 10, 0],
        ([1., 0.], [1., 1.]) => vec![9, 19, 29],
        ([1., 1.], [1., 0.]) => vec![29, 19, 9],
        _ => return Err(NonlinearContactError::UnsupportedBoundary),
    };
    indices
        .into_iter()
        .map(|i| weighted(s.poles()[i], s.weights()[i], origin))
        .collect()
}
/// Only original affine coordinate planes; each coordinate is constant
/// or depends on exactly one affine native parameter. Then lifting the
/// actual polynomial/rational pcurve is exactly an affine operation on
/// its homogeneous controls, with no high-degree surface composition.
fn affine_plane(s: &Surface, c: &UvCurve, origin: [f64; 3]) -> Result<Vec<H>> {
    if !clamped_unit(s.axes().0, 1)
        || !clamped_unit(s.axes().1, 1)
        || s.weights() != [1.; 4]
        || ![2, 5].contains(&c.axis().degree())
        || !clamped_unit(c.axis(), c.axis().degree())
        || c.poles()
            .iter()
            .any(|p| p.iter().any(|v| !v.is_finite() || !(0.0..=1.0).contains(v)))
    {
        return Err(NonlinearContactError::InvalidProfile);
    }
    let p = s.poles();
    if (0..3).any(|k| {
        !(p[0][k] == p[2][k] && p[1][k] == p[3][k] || p[0][k] == p[1][k] && p[2][k] == p[3][k])
    }) {
        return Err(NonlinearContactError::InvalidProfile);
    }
    c.poles()
        .iter()
        .zip(c.weights())
        .map(|(uv, w)| {
            let w = Interval::exact(*w)?;
            if w.lo <= 0. {
                return Err(NonlinearContactError::InvalidProfile);
            }
            let mut h = [w; 4];
            for k in 0..3 {
                let p0 = Interval::exact(p[0][k])?;
                let base = p0.sub(Interval::exact(origin[k])?)?;
                let u = Interval::exact(p[1][k])?
                    .sub(p0)?
                    .mul(Interval::exact(uv[0])?)?;
                let v = Interval::exact(p[2][k])?
                    .sub(p0)?
                    .mul(Interval::exact(uv[1])?)?;
                h[k] = base.add(u)?.add(v)?.mul(w)?;
            }
            Ok(h)
        })
        .collect()
}
fn whole_bound(a: &[H], b: &[H], edge_id: u64) -> Result<NonlinearContactEvidence> {
    let m = a.len() - 1;
    let n = b.len() - 1;
    if ![(9, 5), (2, 2)].contains(&(m, n)) {
        return Err(NonlinearContactError::UnsupportedBoundary);
    }
    let zero = Interval::exact(0.)?;
    let mut num = vec![[zero; 3]; m + n + 1];
    let mut den = vec![zero; m + n + 1];
    for (i, a) in a.iter().enumerate() {
        for (j, b) in b.iter().enumerate() {
            let c = Interval::exact((binomial(m, i) * binomial(n, j)) as f64)?
                .div_positive(Interval::exact(binomial(m + n, i + j) as f64)?)?;
            den[i + j] = den[i + j].add(c.mul(a[3])?.mul(b[3])?)?;
            for k in 0..3 {
                let h = a[k].mul(b[3])?.sub(b[k].mul(a[3])?)?;
                num[i + j][k] = num[i + j][k].add(c.mul(h)?)?;
            }
        }
    }
    let mut bound = 0_f64;
    let mut lower = f64::INFINITY;
    let mut margin = 0_f64;
    for (p, w) in num.iter().zip(den) {
        if w.lo <= 0. {
            return Err(NonlinearContactError::InvalidProfile);
        }
        lower = lower.min(w.lo);
        let mut l1 = zero;
        let mut width = zero;
        for x in p {
            l1 = l1.add(Interval::exact(x.abs_upper())?)?;
            width = width.add(Interval::exact(x.hi)?.sub(Interval::exact(x.lo)?)?)?;
        }
        bound = bound.max(l1.div_positive(w)?.hi);
        let wl = Interval::exact(w.lo)?;
        let dw = Interval::exact(w.hi)?.sub(wl)?;
        // Conservative full enclosure width of N/W due to the
        // outward coefficient widths; denominator variation uses
        // the positive lower endpoint squared.
        let allowance = width
            .div_positive(wl)?
            .add(l1.mul(dw)?.div_positive(wl.mul(wl)?)?)?;
        margin = margin.max(allowance.hi);
    }
    if bound > SEAM {
        return Err(NonlinearContactError::Tolerance {
            edge_id,
            bound_mm: bound,
        });
    }
    Ok(NonlinearContactEvidence {
        edge_id,
        lift_gap_bound_mm: bound,
        denominator_lower_bound: lower,
        source_face_id: 0,
        source_arc_index: 0,
        band_arc_index: 0,
        max_sample_gap_mm: 0.,
        floating_margin_mm: margin,
        stations: 0,
    })
}
pub(super) fn certify(
    faces: &[NativeSewFace],
    original: &[NativeSewFace],
) -> Result<Vec<NonlinearContactEvidence>> {
    let band = faces
        .iter()
        .find(|f| f.id == 7)
        .ok_or(NonlinearContactError::InvalidProfile)?;
    if faces.len() != 7
        || band.region.loops().len() != 1
        || band.arcs.len() != 4
        || band.region.loops()[0].len() != 4
    {
        return Err(NonlinearContactError::InvalidProfile);
    }
    let mut output = Vec::with_capacity(4);
    for (i, a) in band.arcs.iter().enumerate() {
        let mates: Vec<_> = faces
            .iter()
            .filter(|f| f.id != band.id)
            .flat_map(|f| {
                f.arcs
                    .iter()
                    .enumerate()
                    .filter(move |(_, b)| b.edge_id == a.edge_id)
                    .map(move |(j, b)| (f, j, b))
            })
            .collect();
        let [(face, j, b)] = mates.as_slice() else {
            return Err(NonlinearContactError::InvalidProfile);
        };
        if ![1, 2, 3, 6].contains(&face.id)
            || face.region.loops().len() != 1
            || original
                .iter()
                .find(|f| f.id == face.id)
                .is_none_or(|f| f.region.surface() != face.region.surface())
        {
            return Err(NonlinearContactError::InvalidProfile);
        }
        let bc = &band.region.loops()[0][i];
        let pc = &face.region.loops()[0][*j];
        // A common relative origin is immaterial algebraically; reduce
        // cancellation using a stored native support pole, not a sample fit.
        let origin = face.region.surface().poles()[0];
        let h = tensor_boundary(band.region.surface(), bc, origin)?;
        let mut g = affine_plane(face.region.surface(), pc, origin)?;
        let reversed = a.vertices == [b.vertices[1], b.vertices[0]];
        if reversed {
            g.reverse();
        } else if a.vertices != b.vertices {
            return Err(NonlinearContactError::InvalidProfile);
        }
        let mut evidence = whole_bound(&h, &g, a.edge_id)?;
        // Diagnostic actual native surface evaluations, corresponding
        // analytic interval proof remains the source of the whole bound.
        const STATIONS: usize = 17;
        let mut sample = 0_f64;
        for k in 0..STATIONS {
            let t = k as f64 / (STATIONS - 1) as f64;
            let u = bc
                .jet(t)
                .map_err(|_| NonlinearContactError::InvalidProfile)?[0];
            let v = pc
                .jet(if reversed { 1. - t } else { t })
                .map_err(|_| NonlinearContactError::InvalidProfile)?[0];
            let p = band
                .region
                .surface()
                .jet_ordered(u[0], u[1], 0)
                .map_err(|_| NonlinearContactError::InvalidProfile)?[0][0];
            let q = face
                .region
                .surface()
                .jet_ordered(v[0], v[1], 0)
                .map_err(|_| NonlinearContactError::InvalidProfile)?[0][0];
            let gap = crate::distance(p, q);
            if !gap.is_finite() {
                return Err(NonlinearContactError::NonFinite);
            }
            sample = sample.max(gap);
        }
        if sample > evidence.lift_gap_bound_mm {
            // The existing interval already bounds the mathematical
            // stored curves. Enlarge only to additionally contain the
            // observed finite-evaluator roundoff, at the same tolerance.
            let bound = sample.next_up();
            evidence.floating_margin_mm =
                (evidence.floating_margin_mm + (bound - evidence.lift_gap_bound_mm)).next_up();
            evidence.lift_gap_bound_mm = bound;
        }
        if evidence.lift_gap_bound_mm > SEAM {
            return Err(NonlinearContactError::Tolerance {
                edge_id: a.edge_id,
                bound_mm: evidence.lift_gap_bound_mm,
            });
        }
        evidence.source_face_id = face.id;
        evidence.source_arc_index = *j;
        evidence.band_arc_index = i;
        evidence.max_sample_gap_mm = sample;
        evidence.stations = STATIONS;
        output.push(evidence);
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{solid_fillet::OrthogonalBoxSolid, trim::FreeTrimRegion};
    #[test]
    fn actual_perturbed_native_boundary_refuses_outward_hull_certificate() {
        let s = OrthogonalBoxSolid::new([0.; 3], [40., 30., 20.]).unwrap();
        let p = s
            .build_nonlinear_rational_rolling_south_top_envelope(
                s.shell().faces()[5].arcs[0].edge_id,
                1.,
                0.25,
            )
            .unwrap();
        let mut faces = p.faces().to_vec();
        let f = faces.iter_mut().find(|f| f.id == 7).unwrap();
        let surface = f.region.surface();
        let mut points = surface.poles().to_vec();
        points[5][2] += 0.001;
        let perturbed = Surface::new(
            surface.axes().0.clone(),
            surface.axes().1.clone(),
            points,
            surface.weights().to_vec(),
        )
        .unwrap();
        f.region = FreeTrimRegion::new(perturbed, f.region.loops()[0].clone(), vec![]).unwrap();
        let failure = certify(&faces, s.shell().faces()).unwrap_err();
        eprintln!("actual perturbed high-degree native boundary refusal {failure:?}");
        assert!(
            matches!(failure,NonlinearContactError::Tolerance{edge_id:100101,bound_mm} if bound_mm>SEAM)
        );

        let band = p.faces().iter().find(|f| f.id == 7).unwrap();
        let partial = UvCurve::new(
            crate::nurbs::Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
            vec![[0., 0.], [0.5, 0.]],
            vec![1.; 2],
        )
        .unwrap();
        assert!(matches!(
            tensor_boundary(band.region.surface(), &partial, [0.; 3]),
            Err(NonlinearContactError::UnsupportedBoundary)
        ));
        let face = p.faces().iter().find(|f| f.id == 3).unwrap();
        let surface = face.region.surface();
        let mut points = surface.poles().to_vec();
        points[3][1] += 0.001;
        let nonaffine = Surface::new(
            surface.axes().0.clone(),
            surface.axes().1.clone(),
            points,
            surface.weights().to_vec(),
        )
        .unwrap();
        assert!(matches!(
            affine_plane(&nonaffine, &face.region.loops()[0][1], [0.; 3]),
            Err(NonlinearContactError::InvalidProfile)
        ));
    }
}
