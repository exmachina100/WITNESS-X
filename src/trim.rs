//! Exact straight-segment trim loops in native surface parameter coordinates.
//! Normalized UV tolerances govern admission; no polygonal approximation of
//! curved trims or topology operations is implied.
use crate::nurbs::Surface;
use crate::{Error, Jet};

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
