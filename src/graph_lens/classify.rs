//! Conservative point classification for certified monotone graph lenses.
use super::{EmbeddedGraphLens, GraphLensError};
use crate::{nurbs::Surface, Point};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GraphLensPointLocation {
    Inside,
    Outside,
    /// Proven within the requested height-direction tolerance of a graph,
    /// or exactly on a certified slab's vertical wall. Not a Euclidean
    /// boundary-distance band.
    Boundary,
    /// Available numerical enclosures overlap a classification threshold.
    Unresolved,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphLensPointReport {
    pub location: GraphLensPointLocation,
    /// Normalized UV bracket on the shared projection; absent outside it.
    pub normalized_uv_bounds: Option<[[f64; 2]; 2]>,
    /// Intervals for the actual original graph heights at the query XY.
    pub lower_height_mm: Option<[f64; 2]>,
    pub upper_height_mm: Option<[f64; 2]>,
}
#[derive(Clone, Copy)]
struct Interval {
    lo: f64,
    hi: f64,
}
impl Interval {
    fn exact(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    fn bounds(self) -> [f64; 2] {
        [self.lo, self.hi]
    }
    fn checked(lo: f64, hi: f64) -> Result<Self, GraphLensError> {
        if !lo.is_finite() || !hi.is_finite() || lo > hi {
            Err(GraphLensError::NumericRange)
        } else {
            Ok(Self { lo, hi })
        }
    }
    fn outward(lo: f64, hi: f64) -> Result<Self, GraphLensError> {
        Self::checked(lo.next_down(), hi.next_up())
    }
    fn add(self, b: Self) -> Result<Self, GraphLensError> {
        Self::outward(self.lo + b.lo, self.hi + b.hi)
    }
    fn mul(self, b: Self) -> Result<Self, GraphLensError> {
        let terms = [
            self.lo * b.lo,
            self.lo * b.hi,
            self.hi * b.lo,
            self.hi * b.hi,
        ];
        if terms.iter().any(|x| !x.is_finite()) {
            return Err(GraphLensError::NumericRange);
        }
        Self::outward(
            terms.into_iter().fold(f64::INFINITY, f64::min),
            terms.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
}
fn casteljau(mut p: Vec<Interval>, t: Interval) -> Result<Interval, GraphLensError> {
    if t.lo == 0. && t.hi == 0. {
        return Ok(p[0]);
    }
    if t.lo == 1. && t.hi == 1. {
        return Ok(*p.last().ok_or(GraphLensError::NumericRange)?);
    }
    let c = Interval::checked(
        (1. - t.hi).next_down().max(0.),
        (1. - t.lo).next_up().min(1.),
    )?;
    for d in 1..p.len() {
        for i in 0..p.len() - d {
            p[i] = p[i].mul(c)?.add(p[i + 1].mul(t)?)?;
        }
    }
    Ok(p[0])
}
fn inverse(p: &[f64], query: f64) -> Result<Interval, GraphLensError> {
    if query == p[0] {
        return Ok(Interval::exact(0.));
    }
    if query == p[p.len() - 1] {
        return Ok(Interval::exact(1.));
    }
    let increasing = p[0] < p[p.len() - 1];
    let query = if increasing { query } else { -query };
    let p = p
        .iter()
        .map(|x| Interval::exact(if increasing { *x } else { -*x }))
        .collect::<Vec<_>>();
    // Lower bound always has a proven value below query; upper bound
    // always has a proven value above query. Independent binary searches
    // retain those guarantees even when a midpoint's interval overlaps
    // the query (including an exactly representable root).
    let (mut lower, mut other) = (0., 1.);
    for _ in 0..64 {
        let m = lower + (other - lower) * 0.5;
        if m == lower || m == other {
            break;
        }
        let value = casteljau(p.clone(), Interval::exact(m))?;
        if value.hi < query {
            lower = m;
        } else {
            other = m;
        }
    }
    let (mut other, mut upper) = (0., 1.);
    for _ in 0..64 {
        let m = other + (upper - other) * 0.5;
        if m == upper || m == other {
            break;
        }
        let value = casteljau(p.clone(), Interval::exact(m))?;
        if value.lo > query {
            upper = m;
        } else {
            other = m;
        }
    }
    Interval::checked(lower, upper)
}
fn height(s: &Surface, z: usize, u: Interval, v: Interval) -> Result<Interval, GraphLensError> {
    let n = s.axes().0.degree() + 1;
    let mut rows = Vec::new();
    for row in s.poles().chunks_exact(n) {
        rows.push(casteljau(
            row.iter().map(|p| Interval::exact(p[z])).collect(),
            u,
        )?);
    }
    casteljau(rows, v)
}
fn margin(a: f64, b: f64) -> f64 {
    (a - b).next_down()
}
fn near(z: f64, h: Interval, tolerance: f64) -> bool {
    if h.lo == z && h.hi == z {
        return true;
    }
    ((z - h.lo).abs().max((z - h.hi).abs())).next_up() <= tolerance
}
impl EmbeddedGraphLens {
    /// Classify only the certified graph-lens representation. Projection
    /// membership is exact for the stored rectangle. Inside requires a
    /// height margin on both graphs; Boundary means the full height
    /// enclosure lies within the requested vertical tolerance. A point
    /// outside the rectangle is Outside without tolerance expansion.
    /// No nearest-point or Euclidean boundary-distance claim.
    pub fn classify_point(
        &self,
        p: Point,
        tolerance_mm: f64,
    ) -> Result<GraphLensPointReport, GraphLensError> {
        let lower = self
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == self.lower_face_id())
            .ok_or(GraphLensError::InvalidInput)?
            .region
            .surface();
        let upper = self
            .shell()
            .faces()
            .iter()
            .find(|f| f.id == self.upper_face_id())
            .ok_or(GraphLensError::InvalidInput)?
            .region
            .surface();
        classify_graph_point(lower, upper, self.projection_axes(), p, tolerance_mm, false)
    }
}

/// Shared outward-rounded inverse and height proof for already certified
/// graph domains. Only the slab caller may classify an interior vertical
/// wall point as a boundary; the lens has no positive-thickness side wall.
pub(super) fn classify_graph_point(
    lower: &Surface,
    upper: &Surface,
    axes: [usize; 3],
    p: Point,
    tolerance_mm: f64,
    vertical_walls: bool,
) -> Result<GraphLensPointReport, GraphLensError> {
    if p.iter().any(|x| !x.is_finite())
        || !tolerance_mm.is_finite()
        || !(0.0..=0.01).contains(&tolerance_mm)
    {
        return Err(GraphLensError::InvalidInput);
    }
    let [xd, yd, zd] = axes;
    let nu = lower.axes().0.degree() + 1;
    let nv = lower.axes().1.degree() + 1;
    let x = (0..nu).map(|i| lower.poles()[i][xd]).collect::<Vec<_>>();
    let y = (0..nv)
        .map(|j| lower.poles()[j * nu][yd])
        .collect::<Vec<_>>();
    let inside_axis = |a: &[f64], value: f64| {
        let first = a[0];
        let last = a[a.len() - 1];
        (first.min(last)..=first.max(last)).contains(&value)
    };
    if !inside_axis(&x, p[xd]) || !inside_axis(&y, p[yd]) {
        return Ok(GraphLensPointReport {
            location: GraphLensPointLocation::Outside,
            normalized_uv_bounds: None,
            lower_height_mm: None,
            upper_height_mm: None,
        });
    }
    let u = inverse(&x, p[xd])?;
    let v = inverse(&y, p[yd])?;
    let l = height(lower, zd, u, v)?;
    let h = height(upper, zd, u, v)?;
    let side = p[xd] == x[0] || p[xd] == x[nu - 1] || p[yd] == y[0] || p[yd] == y[nv - 1];
    let z = p[zd];
    use GraphLensPointLocation::*;
    let location = if margin(l.lo, z) > tolerance_mm || margin(z, h.hi) > tolerance_mm {
        Outside
    } else if margin(z, l.hi) > tolerance_mm && margin(h.lo, z) > tolerance_mm {
        if !side {
            Inside
        } else if vertical_walls {
            Boundary
        } else {
            Unresolved
        }
    } else if near(z, l, tolerance_mm) || near(z, h, tolerance_mm) {
        Boundary
    } else {
        Unresolved
    };
    Ok(GraphLensPointReport {
        location,
        normalized_uv_bounds: Some([u.bounds(), v.bounds()]),
        lower_height_mm: Some(l.bounds()),
        upper_height_mm: Some(h.bounds()),
    })
}
