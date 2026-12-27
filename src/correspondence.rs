//! Nonlinear parameter correspondence for conservatively admitted rational XY graphs.
//! The projection is inverted without fitting or modifying the source geometry.
use crate::differential::{
    certify_rational_surface_normal, compare_ordered, infer_local_map, NormalAlignment,
    OrderedSeamReport,
};
use crate::nurbs::{Axis, Surface};
use crate::{Error, Jet, Point};

const RESIDUAL_MM: f64 = 1e-8;
type MapJet = [[[f64; 2]; 4]; 4];

fn c1_knots(axis: &Axis) -> bool {
    let interior = &axis.knots()[axis.degree() + 1..axis.pole_count()];
    let mut i = 0;
    while i < interior.len() {
        let n = interior[i..].partition_point(|x| *x == interior[i]);
        if n >= axis.degree() {
            return false;
        }
        i += n;
    }
    true
}

/// Continuous rectangular projected graph. Admission is sufficient, not
/// necessary: each V row has the same strictly monotone X control values,
/// opposite V edges have constant Y, and the flattened support passes
/// a whole-cell projected-normal check. Arbitrary positive weights are
/// allowed; X can therefore depend on V. No global interval proof.
#[derive(Debug)]
pub struct ProjectedGraph<'a> {
    surface: &'a Surface,
    bounds: [[f64; 2]; 2],
    reversed: [bool; 2],
}

impl<'a> ProjectedGraph<'a> {
    pub fn new(surface: &'a Surface) -> Result<Self, Error> {
        let (u, v) = surface.axes();
        if !c1_knots(u) || !c1_knots(v) || surface.poles().len() > 1024 {
            return Err(Error::InvalidInput);
        }
        let nu = u.pole_count();
        let nv = v.pole_count();
        let p = surface.poles();
        let x = [p[0][0], p[nu - 1][0]];
        let y = [p[0][1], p[(nv - 1) * nu][1]];
        let reversed = [x[0] > x[1], y[0] > y[1]];
        let bounds = [
            [x[0].min(x[1]), x[0].max(x[1])],
            [y[0].min(y[1]), y[0].max(y[1])],
        ];
        if bounds
            .iter()
            .any(|r| !(r[1] - r[0]).is_finite() || r[0] >= r[1])
        {
            return Err(Error::ConstraintViolation);
        }
        for j in 0..nv {
            for i in 0..nu {
                let q = p[j * nu + i];
                if q[0] != p[i][0] || (j == 0 && q[1] != y[0]) || (j == nv - 1 && q[1] != y[1]) {
                    return Err(Error::ConstraintViolation);
                }
            }
        }
        if !p[..nu].windows(2).all(|w| {
            if reversed[0] {
                w[0][0] > w[1][0]
            } else {
                w[0][0] < w[1][0]
            }
        }) {
            return Err(Error::ConstraintViolation);
        }
        let projected = Surface::new(
            u.clone(),
            v.clone(),
            p.iter().map(|q| [q[0], q[1], 0.0]).collect(),
            surface.weights().to_vec(),
        )?;
        let sign = if reversed[0] ^ reversed[1] { -1.0 } else { 1.0 };
        certify_rational_surface_normal(&projected, [0.0, 0.0, sign])?;
        Ok(Self {
            surface,
            bounds,
            reversed,
        })
    }

    pub fn bounds(&self) -> [[f64; 2]; 2] {
        self.bounds
    }
    pub fn reverses_orientation(&self) -> bool {
        self.reversed[0] ^ self.reversed[1]
    }

    fn native(&self) -> [[f64; 2]; 2] {
        [
            self.surface.axes().0.domain(),
            self.surface.axes().1.domain(),
        ]
    }

    fn edge_parameter(&self, k: usize, value: f64) -> Option<f64> {
        let native = self.native()[k];
        if value == self.bounds[k][0] {
            Some(native[usize::from(self.reversed[k])])
        } else if value == self.bounds[k][1] {
            Some(native[usize::from(!self.reversed[k])])
        } else {
            None
        }
    }

    fn edge_coordinate(&self, k: usize, value: f64) -> Option<f64> {
        let native = self.native()[k];
        if value == native[0] {
            Some(self.bounds[k][usize::from(self.reversed[k])])
        } else if value == native[1] {
            Some(self.bounds[k][usize::from(!self.reversed[k])])
        } else {
            None
        }
    }

    fn x_at(&self, x: f64, v: f64) -> Result<f64, Error> {
        if let Some(u) = self.edge_parameter(0, x) {
            return Ok(u);
        }
        let curve = self.surface.iso_curve(crate::refine::Direction::U, v)?;
        bisect(self.native()[0], self.reversed[0], x, |u| {
            Ok(curve.jet_ordered(u, 0)?[0][0])
        })
    }

    /// Invert a world XY point. The inner scalar root solves X at fixed
    /// V; the outer root solves Y on that constant-X curve. The
    /// projected determinant divided by X_u gives its signed derivative.
    /// All solves are bounded; actual original surface residual is checked.
    pub fn invert(&self, xy: [f64; 2]) -> Result<[f64; 2], Error> {
        if !(0..2).all(|k| (self.bounds[k][0]..=self.bounds[k][1]).contains(&xy[k])) {
            return Err(Error::InvalidInput);
        }
        let v = if let Some(v) = self.edge_parameter(1, xy[1]) {
            v
        } else {
            bisect(self.native()[1], self.reversed[1], xy[1], |v| {
                let u = self.x_at(xy[0], v)?;
                Ok(self.surface.jet_ordered(u, v, 0)?[0][0][1])
            })?
        };
        let u = self.x_at(xy[0], v)?;
        let p = self.surface.jet_ordered(u, v, 0)?[0][0];
        let gap = (p[0] - xy[0]).hypot(p[1] - xy[1]);
        if !gap.is_finite() || gap > RESIDUAL_MM {
            return Err(Error::ConstraintViolation);
        }
        Ok([u, v])
    }
}

fn bisect(
    [mut lo, mut hi]: [f64; 2],
    reverse: bool,
    target: f64,
    evaluate: impl Fn(f64) -> Result<f64, Error>,
) -> Result<f64, Error> {
    let mut root = lo + (hi - lo) * 0.5;
    for _ in 0..64 {
        root = lo + (hi - lo) * 0.5;
        if root == lo || root == hi {
            break;
        }
        let x = evaluate(root)?;
        if !x.is_finite() {
            return Err(Error::Singular);
        }
        if x == target {
            break;
        }
        if (x < target) ^ reverse {
            lo = root;
        } else {
            hi = root;
        }
    }
    Ok(root)
}

/// Map derivatives are indexed [source du][source dv][target UV].
/// Constant derivative entry contains the target point; unused entries
/// are zero. The XYZ jet is evaluated on the original target support
/// and composed into the source's native derivative coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CorrespondenceJet {
    pub target_uv: [f64; 2],
    pub derivatives: MapJet,
    pub determinant: Option<f64>,
    pub projected_residual_mm: f64,
    pub mapped_jet: Jet,
}

/// Nonlinear parameter map through an admitted common XY rectangle.
/// It does not imply the original surfaces share the same height.
#[derive(Debug)]
pub struct GraphCorrespondence<'a> {
    source: ProjectedGraph<'a>,
    target: ProjectedGraph<'a>,
}

fn flatten(jet: &Jet) -> Jet {
    jet.map(|row| row.map(|p| [p[0], p[1], 0.0]))
}

fn second(j: &Jet, a: [f64; 2], b: [f64; 2]) -> Point {
    std::array::from_fn(|k| {
        a[0] * b[0] * j[2][0][k]
            + (a[0] * b[1] + a[1] * b[0]) * j[1][1][k]
            + a[1] * b[1] * j[0][2][k]
    })
}

fn third(j: &Jet, a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Point {
    std::array::from_fn(|k| {
        let mut x = 0.0;
        for (i, aa) in a.iter().enumerate() {
            for (n, bb) in b.iter().enumerate() {
                for (m, cc) in c.iter().enumerate() {
                    let v = i + n + m;
                    x += aa * bb * cc * j[3 - v][v][k];
                }
            }
        }
        x
    })
}

fn compose(j: &Jet, map: &MapJet, order: usize) -> Result<Jet, Error> {
    let mut out = [[[0.0; 3]; 4]; 4];
    out[0][0] = j[0][0];
    let first = |i: usize| map[1 - i][i];
    let pair = |i: usize, k: usize| map[2 - i - k][i + k];
    for total in 1..=order {
        for du in 0..=total {
            let dv = total - du;
            let [i, k, l] = [
                usize::from(du == 0),
                usize::from(du < 2),
                usize::from(du < 3),
            ];
            let lower = match total {
                1 => [0.0; 3],
                2 => second(j, first(i), first(k)),
                3 => {
                    let a = third(j, first(i), first(k), first(l));
                    let b = second(j, pair(i, k), first(l));
                    let c = second(j, pair(i, l), first(k));
                    let d = second(j, pair(k, l), first(i));
                    std::array::from_fn(|x| a[x] + b[x] + c[x] + d[x])
                }
                _ => return Err(Error::InvalidInput),
            };
            let [a, b] = map[du][dv];
            out[du][dv] = std::array::from_fn(|x| lower[x] + a * j[1][0][x] + b * j[0][1][x]);
        }
    }
    if !out.iter().flatten().flatten().all(|x| x.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(out)
}

impl<'a> GraphCorrespondence<'a> {
    pub fn new(source: &'a Surface, target: &'a Surface) -> Result<Self, Error> {
        let source = ProjectedGraph::new(source)?;
        let target = ProjectedGraph::new(target)?;
        if source.bounds() != target.bounds() {
            return Err(Error::ConstraintViolation);
        }
        Ok(Self { source, target })
    }

    pub fn jet(&self, uv: [f64; 2], order: usize) -> Result<CorrespondenceJet, Error> {
        if order > 3 {
            return Err(Error::InvalidInput);
        }
        let a = self.source.surface.jet_ordered(uv[0], uv[1], order)?;
        // Known native edges have exact constant projected coordinates;
        // use the exact edge identity, not a proximity-based snap.
        let xy =
            std::array::from_fn(|k| self.source.edge_coordinate(k, uv[k]).unwrap_or(a[0][0][k]));
        let target_uv = self.target.invert(xy)?;
        let b = self
            .target
            .surface
            .jet_ordered(target_uv[0], target_uv[1], order)?;
        let mut derivatives = [[[0.0; 2]; 4]; 4];
        let determinant = if order > 0 {
            let local = infer_local_map(&flatten(&a), &flatten(&b), order)?;
            if (local.determinant < 0.0)
                != (self.source.reverses_orientation() ^ self.target.reverses_orientation())
            {
                return Err(Error::ConstraintViolation);
            }
            derivatives = local.derivatives;
            Some(local.determinant)
        } else {
            None
        };
        derivatives[0][0] = target_uv;
        let mapped_jet = compose(&b, &derivatives, order)?;
        let projected_residual_mm =
            (a[0][0][0] - mapped_jet[0][0][0]).hypot(a[0][0][1] - mapped_jet[0][0][1]);
        for du in 0..=order {
            for dv in 0..=order - du {
                let p = a[du][dv];
                let q = mapped_jet[du][dv];
                let residual = (p[0] - q[0]).hypot(p[1] - q[1]);
                if !residual.is_finite() || residual > RESIDUAL_MM {
                    return Err(Error::ConstraintViolation);
                }
            }
        }
        Ok(CorrespondenceJet {
            target_uv,
            derivatives,
            determinant,
            projected_residual_mm,
            mapped_jet,
        })
    }

    /// Compare actual XYZ geometry at the inferred projected
    /// correspondence; the composed target jet carries source orientation.
    pub fn compare_at(&self, uv: [f64; 2], order: usize) -> Result<OrderedSeamReport, Error> {
        let j = self.jet(uv, order)?;
        let a = self.source.surface.jet_ordered(uv[0], uv[1], order)?;
        compare_ordered(&a, &j.mapped_jet, NormalAlignment::Same, order)
    }
}

/// Native inverse map and original surface jet in world XY coordinates.
/// Derivatives are with respect to world X and Y in mm.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WorldGraphJet {
    pub native_uv: [f64; 2],
    pub native_derivatives: MapJet,
    pub xyz: Jet,
    pub max_projection_residual: f64,
}

impl ProjectedGraph<'_> {
    pub fn world_jet(&self, xy: [f64; 2], order: usize) -> Result<WorldGraphJet, Error> {
        if order > 3 {
            return Err(Error::InvalidInput);
        }
        let uv = self.invert(xy)?;
        let native = self.surface.jet_ordered(uv[0], uv[1], order)?;
        let mut identity = [[[0.0; 3]; 4]; 4];
        identity[0][0] = [xy[0], xy[1], 0.0];
        if order > 0 {
            identity[1][0] = [1.0, 0.0, 0.0];
            identity[0][1] = [0.0, 1.0, 0.0];
        }
        let mut map = [[[0.0; 2]; 4]; 4];
        if order > 0 {
            let local = infer_local_map(&identity, &flatten(&native), order)?;
            if (local.determinant < 0.0) != self.reverses_orientation() {
                return Err(Error::ConstraintViolation);
            }
            map = local.derivatives;
        }
        map[0][0] = uv;
        let xyz = compose(&native, &map, order)?;
        let mut residual = 0.0_f64;
        for (du, row) in xyz.iter().enumerate().take(order + 1) {
            for (dv, p) in row.iter().enumerate().take(order + 1 - du) {
                let q = identity[du][dv];
                let e = (p[0] - q[0]).hypot(p[1] - q[1]);
                if !e.is_finite() || e > RESIDUAL_MM {
                    return Err(Error::ConstraintViolation);
                }
                residual = residual.max(e);
            }
        }
        Ok(WorldGraphJet {
            native_uv: uv,
            native_derivatives: map,
            xyz,
            max_projection_residual: residual,
        })
    }

    fn edge_height_range(&self, k: usize, upper: bool) -> [f64; 2] {
        let nu = self.surface.axes().0.pole_count();
        let nv = self.surface.axes().1.pole_count();
        let native_upper = upper ^ self.reversed[k];
        let mut range = [f64::INFINITY, f64::NEG_INFINITY];
        for (i, p) in self.surface.poles().iter().enumerate() {
            let index = [i % nu, i / nu][k];
            let end = [nu - 1, nv - 1][k];
            if index == if native_upper { end } else { 0 } {
                range = [range[0].min(p[2]), range[1].max(p[2])];
            }
        }
        range
    }
}

/// World-side orientation is independent of native surface orientation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WorldSide {
    Lower,
    Boundary,
    Upper,
}

/// Continuous intersection jet with respect to the fixed world coordinate.
/// UV jets refer to the original surfaces; no reconstructed trim fitting.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphIntersectionJet {
    pub xyz: [Point; 4],
    pub a_uv: [[f64; 2]; 4],
    pub b_uv: [[f64; 2]; 4],
    pub max_position_gap_mm: f64,
    pub max_jet_gap: f64,
}

/// An implicit continuous section of two admitted rectangular XY graphs.
/// Disjoint world slope bounds and opposite edge-height hull signs
/// establish uniqueness and coverage over the fixed world coordinate.
/// Conservative floating-point admission; no general surface intersection.
#[derive(Debug)]
pub struct GraphIntersection<'a> {
    a: ProjectedGraph<'a>,
    b: ProjectedGraph<'a>,
    varying: usize,
    decreasing: bool,
}

impl<'a> GraphIntersection<'a> {
    pub fn new(
        a: &'a Surface,
        b: &'a Surface,
        varying: crate::refine::Direction,
    ) -> Result<Self, Error> {
        let a = ProjectedGraph::new(a)?;
        let b = ProjectedGraph::new(b)?;
        if a.bounds() != b.bounds() {
            return Err(Error::ConstraintViolation);
        }
        let k = match varying {
            crate::refine::Direction::U => 0,
            crate::refine::Direction::V => 1,
        };
        let sa = crate::differential::projected_height_gradient_bounds(a.surface)?[k];
        let sb = crate::differential::projected_height_gradient_bounds(b.surface)?[k];
        let decreasing = if sa[0] > sb[1] {
            false
        } else if sa[1] < sb[0] {
            true
        } else {
            return Err(Error::ConstraintViolation);
        };
        let lo = a.edge_height_range(k, false);
        let lb = b.edge_height_range(k, false);
        let hi = a.edge_height_range(k, true);
        let hb = b.edge_height_range(k, true);
        let (low, high) = if decreasing {
            (lb[1] - lo[0], hb[0] - hi[1])
        } else {
            (lo[1] - lb[0], hi[0] - hb[1])
        };
        if !low.is_finite() || !high.is_finite() || low >= -RESIDUAL_MM || high <= RESIDUAL_MM {
            return Err(Error::ConstraintViolation);
        }
        Ok(Self {
            a,
            b,
            varying: k,
            decreasing,
        })
    }

    pub fn fixed_domain(&self) -> [f64; 2] {
        self.a.bounds[1 - self.varying]
    }

    fn xy(&self, varying: f64, fixed: f64) -> [f64; 2] {
        if self.varying == 0 {
            [varying, fixed]
        } else {
            [fixed, varying]
        }
    }

    fn difference(&self, xy: [f64; 2]) -> Result<f64, Error> {
        let a = self.a.world_jet(xy, 0)?.xyz[0][0][2];
        let b = self.b.world_jet(xy, 0)?.xyz[0][0][2];
        let gap = a - b;
        if !gap.is_finite() {
            return Err(Error::Singular);
        }
        Ok(gap)
    }

    pub fn jet(&self, fixed: f64, order: usize) -> Result<GraphIntersectionJet, Error> {
        let [lo, hi] = self.fixed_domain();
        if order > 3 || !(lo..=hi).contains(&fixed) {
            return Err(Error::InvalidInput);
        }
        let root = bisect(self.a.bounds[self.varying], self.decreasing, 0.0, |x| {
            self.difference(self.xy(x, fixed))
        })?;
        let xy = self.xy(root, fixed);
        let a = self.a.world_jet(xy, order)?;
        let b = self.b.world_jet(xy, order)?;
        let f = |i: usize, j: usize| {
            let (u, v) = if self.varying == 0 { (i, j) } else { (j, i) };
            a.xyz[u][v][2] - b.xyz[u][v][2]
        };
        let mut path = [[[0.0; 2]; 4]; 4];
        path[0][0] = xy;
        if order > 0 {
            let fx = f(1, 0);
            if !fx.is_finite() || fx == 0.0 || (fx < 0.0) != self.decreasing {
                return Err(Error::ConstraintViolation);
            }
            let d1 = -f(0, 1) / fx;
            path[1][0] = self.xy(d1, 1.0);
            if order >= 2 {
                let d2 = -(f(0, 2) + 2.0 * f(1, 1) * d1 + f(2, 0) * d1 * d1) / fx;
                path[2][0] = self.xy(d2, 0.0);
                if order == 3 {
                    let d3 = -(f(0, 3)
                        + 3.0 * f(1, 2) * d1
                        + 3.0 * f(2, 1) * d1 * d1
                        + f(3, 0) * d1.powi(3)
                        + 3.0 * (f(1, 1) + f(2, 0) * d1) * d2)
                        / fx;
                    path[3][0] = self.xy(d3, 0.0);
                }
            }
        }
        let lift = |g: &ProjectedGraph<'_>,
                    w: &WorldGraphJet|
         -> Result<([[f64; 2]; 4], [Point; 4]), Error> {
            let native_map = w
                .native_derivatives
                .map(|row| row.map(|uv| [uv[0], uv[1], 0.0]));
            let curve = compose(&native_map, &path, order)?;
            let uv = curve.map(|row| [row[0][0], row[0][1]]);
            let mut map = [[[0.0; 2]; 4]; 4];
            for (i, p) in uv.iter().enumerate().take(order + 1) {
                map[i][0] = *p;
            }
            let original = g.surface.jet_ordered(uv[0][0], uv[0][1], order)?;
            let xyz = compose(&original, &map, order)?.map(|r| r[0]);
            let independent = compose(&w.xyz, &path, order)?.map(|r| r[0]);
            for (&p, q) in xyz.iter().zip(independent).take(order + 1) {
                let gap = crate::distance(p, q);
                if !gap.is_finite() || gap > RESIDUAL_MM {
                    return Err(Error::ConstraintViolation);
                }
            }
            Ok((uv, xyz))
        };
        let (a_uv, xyz) = lift(&self.a, &a)?;
        let (b_uv, other) = lift(&self.b, &b)?;
        let mut max_gap = 0.0_f64;
        for (&p, q) in xyz.iter().zip(other).take(order + 1) {
            let e = crate::distance(p, q);
            if !e.is_finite() || e > RESIDUAL_MM {
                return Err(Error::ConstraintViolation);
            }
            max_gap = max_gap.max(e);
        }
        Ok(GraphIntersectionJet {
            xyz,
            a_uv,
            b_uv,
            max_position_gap_mm: crate::distance(xyz[0], other[0]),
            max_jet_gap: max_gap,
        })
    }

    fn classify(&self, g: &ProjectedGraph<'_>, uv: [f64; 2]) -> Result<WorldSide, Error> {
        let p = g.surface.jet_ordered(uv[0], uv[1], 0)?[0][0];
        let xy: [f64; 2] = std::array::from_fn(|k| g.edge_coordinate(k, uv[k]).unwrap_or(p[k]));
        let section = self.jet(xy[1 - self.varying], 0)?;
        let [lo, hi] = g.bounds[self.varying];
        let delta = (xy[self.varying] - section.xyz[0][self.varying]) / (hi - lo);
        if !delta.is_finite() {
            return Err(Error::Singular);
        }
        if delta.abs() <= 1e-12 {
            let e = crate::distance(p, section.xyz[0]);
            if !e.is_finite() || e > RESIDUAL_MM {
                return Err(Error::ConstraintViolation);
            }
            return Ok(WorldSide::Boundary);
        }
        Ok(if delta < 0.0 {
            WorldSide::Lower
        } else {
            WorldSide::Upper
        })
    }

    pub fn classify_a(&self, uv: [f64; 2]) -> Result<WorldSide, Error> {
        self.classify(&self.a, uv)
    }
    pub fn classify_b(&self, uv: [f64; 2]) -> Result<WorldSide, Error> {
        self.classify(&self.b, uv)
    }

    pub fn face_a_jet(&self, side: WorldSide, uv: [f64; 2], order: usize) -> Result<Jet, Error> {
        let actual = self.classify_a(uv)?;
        if actual != side && actual != WorldSide::Boundary {
            return Err(Error::ConstraintViolation);
        }
        self.a.surface.jet_ordered(uv[0], uv[1], order)
    }
    pub fn face_b_jet(&self, side: WorldSide, uv: [f64; 2], order: usize) -> Result<Jet, Error> {
        let actual = self.classify_b(uv)?;
        if actual != side && actual != WorldSide::Boundary {
            return Err(Error::ConstraintViolation);
        }
        self.b.surface.jet_ordered(uv[0], uv[1], order)
    }
}
