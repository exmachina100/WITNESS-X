//! Exact straight-segment trim loops in native surface parameter coordinates.
//! Normalized UV tolerances govern admission; no polygonal approximation of
//! curved trims or topology operations is implied.
use crate::nurbs::{Axis, Surface};
use crate::{Error, Jet, Point, CHOOSE};

type Uv = [f64; 2];
const EPS: f64 = 1e-10;
const MAX_VERTICES: usize = 256;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrimLocation {
    Inside,
    Boundary,
    Outside,
}

#[derive(Clone, Debug, PartialEq)]
pub struct TrimDomain {
    bounds: [[f64; 2]; 2],
    outer: Vec<Uv>,
    holes: Vec<Vec<Uv>>,
    normalized: Vec<Vec<Uv>>,
}

fn sub(a: Uv, b: Uv) -> Uv {
    [a[0] - b[0], a[1] - b[1]]
}

fn dot(a: Uv, b: Uv) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: Uv, b: Uv) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn length(a: Uv) -> f64 {
    a[0].hypot(a[1])
}

fn segment_distance(p: Uv, a: Uv, b: Uv) -> f64 {
    let d = sub(b, a);
    let t = (dot(sub(p, a), d) / dot(d, d)).clamp(0.0, 1.0);
    length(sub(p, [a[0] + t * d[0], a[1] + t * d[1]]))
}

fn segments_touch(a: Uv, b: Uv, c: Uv, d: Uv) -> bool {
    if segment_distance(a, c, d) <= EPS
        || segment_distance(b, c, d) <= EPS
        || segment_distance(c, a, b) <= EPS
        || segment_distance(d, a, b) <= EPS
    {
        return true;
    }
    let side = |x, y, p| cross(sub(y, x), sub(p, x));
    let x = side(a, b, c);
    let y = side(a, b, d);
    let z = side(c, d, a);
    let w = side(c, d, b);
    (x > 0.0 && y < 0.0 || x < 0.0 && y > 0.0) && (z > 0.0 && w < 0.0 || z < 0.0 && w > 0.0)
}

fn locate(p: Uv, poly: &[Uv]) -> TrimLocation {
    let mut inside = false;
    for i in 0..poly.len() {
        let a = poly[i];
        let b = poly[(i + 1) % poly.len()];
        if segment_distance(p, a, b) <= EPS {
            return TrimLocation::Boundary;
        }
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if p[0] < x {
                inside = !inside;
            }
        }
    }
    if inside {
        TrimLocation::Inside
    } else {
        TrimLocation::Outside
    }
}

fn validate_loop(poly: &[Uv], positive: bool) -> Result<(), Error> {
    let n = poly.len();
    if n < 3 || poly.iter().flatten().any(|v| !(0.0..=1.0).contains(v)) {
        return Err(Error::InvalidInput);
    }
    let mut area = 0.0;
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        let c = poly[(i + 2) % n];
        let d = sub(b, a);
        let e = sub(c, b);
        if length(d) <= EPS || length(e) <= EPS {
            return Err(Error::InvalidInput);
        }
        // Adjacent edges cannot overlap or reverse direction.
        if cross(d, e).abs() <= EPS * length(d) * length(e) && dot(d, e) < 0.0 {
            return Err(Error::InvalidInput);
        }
        area += cross(a, b);
        for j in i + 1..n {
            if j == i + 1 || (i == 0 && j == n - 1) {
                continue;
            }
            if segments_touch(a, b, poly[j], poly[(j + 1) % n]) {
                return Err(Error::InvalidInput);
            }
        }
    }
    if (if positive { area } else { -area }) <= EPS {
        return Err(Error::InvalidInput);
    }
    Ok(())
}

fn loops_touch(a: &[Uv], b: &[Uv]) -> bool {
    (0..a.len()).any(|i| {
        (0..b.len()).any(|j| segments_touch(a[i], a[(i + 1) % a.len()], b[j], b[(j + 1) % b.len()]))
    })
}

impl TrimDomain {
    /// Implicitly closed straight UV loops; outer CCW, holes CW.
    /// No repeated closing vertex, touching loops, self intersections or nesting.
    pub fn new(bounds: [[f64; 2]; 2], outer: Vec<Uv>, holes: Vec<Vec<Uv>>) -> Result<Self, Error> {
        if !bounds
            .iter()
            .all(|b| b.iter().all(|x| x.is_finite()) && (b[1] - b[0]).is_finite() && b[1] > b[0])
            || outer
                .len()
                .saturating_add(holes.iter().map(Vec::len).sum::<usize>())
                > MAX_VERTICES
        {
            return Err(Error::InvalidInput);
        }
        let normalize =
            |p: &Uv| std::array::from_fn(|k| (p[k] - bounds[k][0]) / (bounds[k][1] - bounds[k][0]));
        let normalized: Vec<Vec<Uv>> = std::iter::once(&outer)
            .chain(&holes)
            .map(|poly| poly.iter().map(normalize).collect())
            .collect();
        for (i, poly) in normalized.iter().enumerate() {
            validate_loop(poly, i == 0)?;
        }
        for (i, hole) in normalized.iter().enumerate().skip(1) {
            if locate(hole[0], &normalized[0]) != TrimLocation::Inside
                || loops_touch(hole, &normalized[0])
            {
                return Err(Error::InvalidInput);
            }
            for previous in &normalized[1..i] {
                if loops_touch(hole, previous)
                    || locate(hole[0], previous) != TrimLocation::Outside
                    || locate(previous[0], hole) != TrimLocation::Outside
                {
                    return Err(Error::InvalidInput);
                }
            }
        }
        Ok(Self {
            bounds,
            outer,
            holes,
            normalized,
        })
    }

    pub fn bounds(&self) -> [[f64; 2]; 2] {
        self.bounds
    }
    pub fn outer(&self) -> &[Uv] {
        &self.outer
    }
    pub fn holes(&self) -> &[Vec<Uv>] {
        &self.holes
    }

    pub fn classify(&self, p: Uv) -> Result<TrimLocation, Error> {
        if !p.iter().all(|v| v.is_finite()) {
            return Err(Error::InvalidInput);
        }
        if p.iter()
            .zip(self.bounds)
            .any(|(&x, b)| x < b[0] || x > b[1])
        {
            return Ok(TrimLocation::Outside);
        }
        let q = std::array::from_fn(|k| {
            (p[k] - self.bounds[k][0]) / (self.bounds[k][1] - self.bounds[k][0])
        });
        let outer = locate(q, &self.normalized[0]);
        if outer != TrimLocation::Inside {
            return Ok(outer);
        }
        for h in &self.normalized[1..] {
            match locate(q, h) {
                TrimLocation::Inside => return Ok(TrimLocation::Outside),
                TrimLocation::Boundary => return Ok(TrimLocation::Boundary),
                TrimLocation::Outside => {}
            }
        }
        Ok(TrimLocation::Inside)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct TrimmedSurface {
    surface: Surface,
    domain: TrimDomain,
}

impl TrimmedSurface {
    pub fn new(surface: Surface, domain: TrimDomain) -> Result<Self, Error> {
        if domain.bounds() != [surface.axes().0.domain(), surface.axes().1.domain()] {
            return Err(Error::InvalidInput);
        }
        Ok(Self { surface, domain })
    }

    pub fn surface(&self) -> &Surface {
        &self.surface
    }
    pub fn domain(&self) -> &TrimDomain {
        &self.domain
    }

    pub fn jet(&self, u: f64, v: f64) -> Result<Jet, Error> {
        if self.domain.classify([u, v])? == TrimLocation::Outside {
            return Err(Error::ConstraintViolation);
        }
        self.surface.jet(u, v)
    }
}

/// Exact positive-weight rational curve in a surface's native UV coordinates.
/// This evaluator alone does not certify a closed or simple curved trim loop.
#[derive(Clone, Debug, PartialEq)]
pub struct UvCurve {
    axis: Axis,
    poles: Vec<Uv>,
    weights: Vec<f64>,
}

impl UvCurve {
    pub fn new(axis: Axis, poles: Vec<Uv>, weights: Vec<f64>) -> Result<Self, Error> {
        if poles.len() != axis.pole_count()
            || weights.len() != poles.len()
            || !poles.iter().flatten().all(|v| v.is_finite())
            || !weights.iter().all(|w| w.is_finite() && *w > 0.0)
        {
            return Err(Error::InvalidInput);
        }
        let max = weights.iter().copied().fold(0.0_f64, f64::max);
        let weights: Vec<_> = weights.into_iter().map(|w| w / max).collect();
        if weights.iter().any(|w| *w < 1e-12) {
            return Err(Error::InvalidInput);
        }
        Ok(Self {
            axis,
            poles,
            weights,
        })
    }

    pub fn axis(&self) -> &Axis {
        &self.axis
    }
    pub fn poles(&self) -> &[Uv] {
        &self.poles
    }
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// Native curve derivatives of orders zero through three.
    pub fn jet(&self, t: f64) -> Result<[Uv; 4], Error> {
        let basis = self.axis.basis_jet(t)?;
        let mut h = [[0.0; 3]; 4];
        for (i, b) in basis.iter().enumerate() {
            for (k, row) in h.iter_mut().enumerate() {
                let w = b[k] * self.weights[i];
                row[0] += w * self.poles[i][0];
                row[1] += w * self.poles[i][1];
                row[2] += w;
            }
        }
        if h[0][2] <= 0.0 || !h.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        let mut result = [[0.0; 2]; 4];
        for k in 0..4 {
            for d in 0..2 {
                let mut v = h[k][d];
                for i in 1..=k {
                    v -= CHOOSE[k][i] * h[i][2] * result[k - i][d];
                }
                result[k][d] = v / h[0][2];
            }
        }
        if !result.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        Ok(result)
    }

    /// Evaluate the exact composed curve in XYZ without refitting.
    pub fn lifted_jet(&self, surface: &Surface, t: f64) -> Result<[Point; 4], Error> {
        let uv = self.jet(t)?;
        lift_jet(surface, &uv)
    }
}

fn lift_jet(surface: &Surface, uv: &[Uv; 4]) -> Result<[Point; 4], Error> {
    let j = surface.jet(uv[0][0], uv[0][1])?;
    let [a, b] = uv[1];
    let [c, d] = uv[2];
    let [e, f] = uv[3];
    let first = std::array::from_fn(|k| j[1][0][k] * a + j[0][1][k] * b);
    let second = std::array::from_fn(|k| {
        j[1][0][k] * c
            + j[0][1][k] * d
            + j[2][0][k] * a * a
            + 2.0 * j[1][1][k] * a * b
            + j[0][2][k] * b * b
    });
    let third = std::array::from_fn(|k| {
        j[1][0][k] * e
            + j[0][1][k] * f
            + 3.0 * (j[2][0][k] * a * c + j[1][1][k] * (a * d + b * c) + j[0][2][k] * b * d)
            + j[3][0][k] * a.powi(3)
            + 3.0 * j[2][1][k] * a * a * b
            + 3.0 * j[1][2][k] * a * b * b
            + j[0][3][k] * b.powi(3)
    });
    let result = [j[0][0], first, second, third];
    if !result.iter().flatten().all(|v| v.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(result)
}
