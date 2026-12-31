//! X0.4h: compatible multi-span rational NURBS networks with fixed weights.
use crate::constraints::{
    solve, Constraint, Factorization, PivotedFactorization, Solution, SolveError,
    SparseFactorization,
};
use crate::differential::{compare, NormalAlignment};
use crate::energy::{surface_energy, surface_energy_gradient};
use crate::network::{Edge, EdgeRef, Edit, NetworkError, Seam};
use crate::nurbs::{Axis, Surface};
use crate::optimize::{OptimizationOptions, Termination};
use crate::{cross, distance, norm, Point};
use std::collections::BTreeSet;

const TOL: f64 = 1e-8;
const MAX_POLES: usize = 256;
const MAX_ROWS: usize = 1024;
const SPARSE_MAX_POLES: usize = 2048;
const SPARSE_MAX_ROWS: usize = 4096;

#[derive(Clone, Debug, PartialEq)]
pub struct SplineCandidate {
    pub surfaces: Vec<Surface>,
    pub max_seam_residual: f64,
    pub max_edit_residual: f64,
    pub rank: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SplineOptimized {
    pub candidate: SplineCandidate,
    pub energy_history: Vec<f64>,
    pub termination: Termination,
    pub rejected_trials: usize,
}

/// Prescribed local transverse reparameterization from side A to B.
/// Inward distances r are in mm. At the seam, r_B = -scale*r_A
/// plus acceleration*r_A^2/2 and jerk*r_A^3/6, through third order.
/// Along-edge correspondence remains fixed and affine.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TransverseMap {
    pub scale: f64,
    pub acceleration: f64,
    pub jerk: f64,
}

impl TransverseMap {
    pub(crate) fn valid(self) -> bool {
        (1e-3..=1e3).contains(&self.scale)
            && (-1.0..=1.0).contains(&self.acceleration)
            && (-1.0..=1.0).contains(&self.jerk)
    }

    fn compose(self, x: [f64; 4]) -> [f64; 4] {
        [
            x[0],
            -self.scale * x[1],
            self.scale.powi(2) * x[2] + self.acceleration * x[1],
            -self.scale.powi(3) * x[3] - 3.0 * self.scale * self.acceleration * x[2]
                + self.jerk * x[1],
        ]
    }
}

#[derive(Clone, Debug)]
pub struct SplineNetwork {
    surfaces: Vec<Surface>,
    seams: Vec<Seam>,
    offsets: Vec<usize>,
    seam_rows: Vec<Constraint>,
    sparse: bool,
    maps: Option<Vec<TransverseMap>>,
    shears: Option<Vec<f64>>,
    variable_shears: Option<Vec<[f64; 2]>>,
    projected_normals: Option<Vec<Point>>,
}

struct Boundary<'a> {
    surface: &'a Surface,
    edge: Edge,
    offset: usize,
}

impl Boundary<'_> {
    fn transverse_u(&self) -> bool {
        matches!(self.edge, Edge::UMin | Edge::UMax)
    }

    fn at_max(&self) -> bool {
        matches!(self.edge, Edge::UMax | Edge::VMax)
    }

    fn axes(&self) -> (&Axis, &Axis) {
        let (u, v) = self.surface.axes();
        if self.transverse_u() {
            (u, v)
        } else {
            (v, u)
        }
    }

    fn index(&self, along: usize, transverse: usize) -> usize {
        let nu = self.surface.axes().0.pole_count();
        if self.transverse_u() {
            along * nu + transverse
        } else {
            transverse * nu + along
        }
    }

    fn transverse_basis(&self, width: f64) -> Result<Vec<[f64; 4]>, NetworkError> {
        let axis = self.axes().0;
        let [a, b] = axis.domain();
        let scale = (b - a) / width * if self.at_max() { -1.0 } else { 1.0 };
        let mut values = axis
            .basis_jet(if self.at_max() { b } else { a })
            .map_err(NetworkError::Geometry)?;
        for value in &mut values {
            for (k, derivative) in value.iter_mut().enumerate() {
                *derivative *= scale.powi(k as i32);
                if !derivative.is_finite() {
                    return Err(NetworkError::Validation);
                }
            }
        }
        Ok(values)
    }

    fn native_jet(&self, t: f64) -> Result<crate::Jet, NetworkError> {
        let (transverse, along) = self.axes();
        let [a, b] = transverse.domain();
        let [c, d] = along.domain();
        let x = if self.at_max() { b } else { a };
        let y = (c + (d - c) * t).clamp(c, d);
        if self.transverse_u() {
            self.surface.jet(x, y)
        } else {
            self.surface.jet(y, x)
        }
        .map_err(NetworkError::Geometry)
    }

    fn inward_jet(&self, t: f64, width: f64) -> Result<[Point; 4], NetworkError> {
        let [a, b] = self.axes().0.domain();
        let j = self.native_jet(t)?;
        let scale = (b - a) / width * if self.at_max() { -1.0 } else { 1.0 };
        Ok(std::array::from_fn(|k| {
            let p = if self.transverse_u() {
                j[k][0]
            } else {
                j[0][k]
            };
            p.map(|value| value * scale.powi(k as i32))
        }))
    }
}

fn normalized_knots(axis: &Axis) -> Vec<f64> {
    let [a, b] = axis.domain();
    axis.knots().iter().map(|k| (k - a) / (b - a)).collect()
}

fn same_basis(a: &Axis, b: &Axis, reverse: bool) -> bool {
    if a.degree() != b.degree() || a.pole_count() != b.pole_count() {
        return false;
    }
    let a = normalized_knots(a);
    let mut b = normalized_knots(b);
    if reverse {
        b.reverse();
        for k in &mut b {
            *k = 1.0 - *k;
        }
    }
    a.iter().zip(b).all(|(x, y)| (x - y).abs() <= 1e-12)
}

fn samples(axis: &Axis) -> Vec<f64> {
    let knots = normalized_knots(axis);
    let mut values = vec![0.0];
    for w in knots.windows(2).filter(|w| w[1] > w[0]) {
        for i in 1..=5 {
            values.push(w[0] + (w[1] - w[0]) * i as f64 / 5.0);
        }
    }
    values
}

fn seam_constraints(
    a: &Boundary<'_>,
    b: &Boundary<'_>,
    seam: &Seam,
    mapping: Option<TransverseMap>,
) -> Result<Vec<Constraint>, NetworkError> {
    let along = a.axes().1;
    if !same_basis(along, b.axes().1, seam.reverse) {
        return Err(NetworkError::Unsupported);
    }
    let count = along.pole_count();
    let ba = a.transverse_basis(seam.widths[0])?;
    let mut bb = b.transverse_basis(seam.widths[1])?;
    if let Some(map) = mapping {
        for value in &mut bb {
            *value = map.compose(*value);
        }
    }
    let weight = |edge: &Boundary<'_>, along: usize, basis: &[[f64; 4]], k: usize| -> f64 {
        basis
            .iter()
            .enumerate()
            .map(|(i, c)| c[k] * edge.surface.weights()[edge.index(along, i)])
            .sum()
    };
    let paired = |j: usize| if seam.reverse { count - 1 - j } else { j };
    let ratio = weight(a, 0, &ba, 0) / weight(b, paired(0), &bb, 0);
    if !(1e-6..=1e6).contains(&ratio) {
        return Err(NetworkError::Unsupported);
    }
    let mut rows = Vec::new();
    for k in 0..=seam.order {
        let sign = if mapping.is_some() || k.is_multiple_of(2) {
            -1.0
        } else {
            1.0
        };
        for j in 0..count {
            let mut terms = Vec::new();
            let mut denominator_residual = 0.0;
            let mut magnitude = 0.0;
            for (edge, along, basis, factor) in
                [(a, j, &ba, 1.0), (b, paired(j), &bb, ratio * sign)]
            {
                for (i, value) in basis.iter().enumerate() {
                    let index = edge.index(along, i);
                    let coefficient = value[k] * edge.surface.weights()[index] * factor;
                    if !coefficient.is_finite() {
                        return Err(NetworkError::Validation);
                    }
                    if coefficient != 0.0 {
                        terms.push((edge.offset + index, coefficient));
                        denominator_residual += coefficient;
                        magnitude += coefficient.abs();
                    }
                }
            }
            if !magnitude.is_finite() || denominator_residual.abs() > 1e-12 * magnitude.max(1e-12) {
                return Err(NetworkError::Unsupported);
            }
            if !terms.is_empty() {
                rows.push(Constraint {
                    terms,
                    target: [0.0; 3],
                });
            }
        }
    }
    Ok(rows)
}

fn binomial(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    (0..k).fold(1.0, |v, i| v * (n - i) as f64 / (i + 1) as f64)
}

// Coefficient at output Bernstein index j of the dth derivative of
// B_i^p, elevated from degree p-d back to p. Normalized along coordinates.
fn bernstein_derivative(p: usize, i: usize, j: usize, d: usize) -> f64 {
    if d > p {
        return 0.0;
    }
    let falling = (0..d).fold(1.0, |v, k| v * (p - k) as f64);
    let mut sum = 0.0;
    for h in 0..=d {
        if i < h || i - h > p - d || j < i - h {
            continue;
        }
        let m = i - h;
        let sign = if (d - h).is_multiple_of(2) { 1.0 } else { -1.0 };
        sum += sign * binomial(d, h) * binomial(p - d, m) * binomial(d, j - m) / binomial(p, j);
    }
    falling * sum
}

fn sheared_constraints(
    a: &Boundary<'_>,
    b: &Boundary<'_>,
    seam: &Seam,
    map: TransverseMap,
    shear: f64,
) -> Result<Vec<Constraint>, NetworkError> {
    let along = a.axes().1;
    let p = along.degree();
    if !same_basis(along, b.axes().1, seam.reverse) {
        return Err(NetworkError::Unsupported);
    }
    if along.pole_count() != p + 1 {
        return span_shear_constraints(a, b, seam, map, [shear; 2]);
    }
    let ba = a.transverse_basis(seam.widths[0])?;
    let bb: Vec<_> = b
        .transverse_basis(seam.widths[1])?
        .into_iter()
        .map(|x| map.compose(x))
        .collect();
    let paired = |i| if seam.reverse { p - i } else { i };
    let weight = |edge: &Boundary<'_>, j, basis: &[[f64; 4]]| -> f64 {
        basis
            .iter()
            .enumerate()
            .map(|(i, c)| c[0] * edge.surface.weights()[edge.index(j, i)])
            .sum()
    };
    let ratio = weight(a, 0, &ba) / weight(b, paired(0), &bb);
    if !(1e-6..=1e6).contains(&ratio) {
        return Err(NetworkError::Unsupported);
    }
    let mut rows = Vec::new();
    for k in 0..=seam.order {
        for j in 0..=p {
            let mut terms = Vec::new();
            for (i, c) in ba.iter().enumerate() {
                let index = a.index(j, i);
                let value = c[k] * a.surface.weights()[index];
                if value != 0.0 {
                    terms.push((a.offset + index, value));
                }
            }
            for l in 0..=p {
                for (i, c) in bb.iter().enumerate() {
                    let value: f64 = (0..=k)
                        .map(|d| {
                            binomial(k, d)
                                * shear.powi(d as i32)
                                * bernstein_derivative(p, l, j, d)
                                * c[k - d]
                        })
                        .sum();
                    let index = b.index(paired(l), i);
                    let value = -ratio * value * b.surface.weights()[index];
                    if value != 0.0 {
                        terms.push((b.offset + index, value));
                    }
                }
            }
            let magnitude: f64 = terms.iter().map(|(_, v)| v.abs()).sum();
            let residual: f64 = terms.iter().map(|(_, v)| v).sum();
            if !magnitude.is_finite() || residual.abs() > 1e-12 * magnitude.max(1e-12) {
                return Err(NetworkError::Unsupported);
            }
            if !terms.is_empty() {
                rows.push(Constraint {
                    terms,
                    target: [0.0; 3],
                });
            }
        }
    }
    Ok(rows)
}

// On each nonempty along span the homogeneous mismatch is a polynomial.
// Use distinct interior Chebyshev nodes, enough to determine that polynomial.
// This avoids choosing a side at knots and permits derivative/product terms
// outside the original spline space without changing the control net.
fn span_shear_constraints(
    a: &Boundary<'_>,
    b: &Boundary<'_>,
    seam: &Seam,
    map: TransverseMap,
    shear: [f64; 2],
) -> Result<Vec<Constraint>, NetworkError> {
    let along = a.axes().1;
    let p = along.degree();
    if !same_basis(along, b.axes().1, seam.reverse) {
        return Err(NetworkError::Unsupported);
    }
    for axis in [along, b.axes().1] {
        let knots = axis.knots();
        let [lo, hi] = axis.domain();
        let mut i = 0;
        while i < knots.len() {
            let k = knots[i];
            let mut j = i + 1;
            while j < knots.len() && knots[j] == k {
                j += 1;
            }
            if k > lo && k < hi && j - i + seam.order > p {
                return Err(NetworkError::Unsupported);
            }
            i = j;
        }
    }
    let ba = a.transverse_basis(seam.widths[0])?;
    let bb: Vec<_> = b
        .transverse_basis(seam.widths[1])?
        .into_iter()
        .map(|x| map.compose(x))
        .collect();
    let [a0, a1] = along.domain();
    let [b0, b1] = b.axes().1.domain();
    let bscale = (b1 - b0) * if seam.reverse { -1.0 } else { 1.0 };
    let weight = |edge: &Boundary<'_>, j, basis: &[[f64; 4]]| -> f64 {
        basis
            .iter()
            .enumerate()
            .map(|(i, c)| c[0] * edge.surface.weights()[edge.index(j, i)])
            .sum()
    };
    let ratio = weight(a, 0, &ba)
        / weight(
            b,
            if seam.reverse {
                b.axes().1.pole_count() - 1
            } else {
                0
            },
            &bb,
        );
    if !(1e-6..=1e6).contains(&ratio) {
        return Err(NetworkError::Unsupported);
    }
    let mut rows = Vec::new();
    let nodes = p + 1;
    for span in normalized_knots(along).windows(2).filter(|w| w[1] > w[0]) {
        for j in 0..nodes {
            let q = 0.5
                * (1.0 - ((2 * j + 1) as f64 * std::f64::consts::PI / (2 * nodes) as f64).cos());
            let t = span[0] + q * (span[1] - span[0]);
            let other = if seam.reverse { 1.0 - t } else { t };
            let av = along
                .basis_jet((a0 + (a1 - a0) * t).clamp(a0, a1))
                .map_err(NetworkError::Geometry)?;
            let bv = b
                .axes()
                .1
                .basis_jet((b0 + (b1 - b0) * other).clamp(b0, b1))
                .map_err(NetworkError::Geometry)?;
            let sigma = shear[0] + (shear[1] - shear[0]) * t;
            for k in 0..=seam.order {
                let mut terms = Vec::new();
                for (l, v) in av.iter().enumerate() {
                    for (i, c) in ba.iter().enumerate() {
                        let index = a.index(l, i);
                        let value = v[0] * c[k] * a.surface.weights()[index];
                        if value != 0.0 {
                            terms.push((a.offset + index, value));
                        }
                    }
                }
                for (l, v) in bv.iter().enumerate() {
                    for (i, c) in bb.iter().enumerate() {
                        let sum: f64 = (0..=k)
                            .map(|d| {
                                binomial(k, d) * (sigma * bscale).powi(d as i32) * v[d] * c[k - d]
                            })
                            .sum();
                        let index = b.index(l, i);
                        let value = -ratio * sum * b.surface.weights()[index];
                        if value != 0.0 {
                            terms.push((b.offset + index, value));
                        }
                    }
                }
                let magnitude: f64 = terms.iter().map(|(_, v)| v.abs()).sum();
                let residual: f64 = terms.iter().map(|(_, v)| v).sum();
                if !magnitude.is_finite() || residual.abs() > 1e-12 * magnitude.max(1e-12) {
                    return Err(NetworkError::Unsupported);
                }
                if !terms.is_empty() {
                    if rows.len() >= SPARSE_MAX_ROWS || terms.len() > 1024 {
                        return Err(NetworkError::InvalidInput);
                    }
                    rows.push(Constraint {
                        terms,
                        target: [0.0; 3],
                    });
                }
            }
        }
    }
    crate::constraints::pivot_order(&mut rows).map_err(NetworkError::Solve)?;
    Ok(rows)
}

fn sheared_jet(
    b: &Boundary<'_>,
    t: f64,
    width: f64,
    reverse: bool,
    map: TransverseMap,
    shear: f64,
) -> Result<[Point; 4], NetworkError> {
    let jet = b.native_jet(t)?;
    let [a, z] = b.axes().0.domain();
    let [c, d] = b.axes().1.domain();
    let r = (z - a) / width * if b.at_max() { -1.0 } else { 1.0 };
    let s = (d - c) * if reverse { -1.0 } else { 1.0 };
    Ok(std::array::from_fn(|k| {
        std::array::from_fn(|xyz| {
            (0..=k)
                .map(|m| {
                    let mut transverse = [0.0; 4];
                    for (i, value) in transverse.iter_mut().enumerate().take(4 - m) {
                        let p = if b.transverse_u() {
                            jet[i][m]
                        } else {
                            jet[m][i]
                        };
                        *value = p[xyz] * r.powi(i as i32) * s.powi(m as i32);
                    }
                    binomial(k, m) * shear.powi(m as i32) * map.compose(transverse)[k - m]
                })
                .sum()
        })
    }))
}

impl SplineNetwork {
    pub fn new(surfaces: Vec<Surface>, seams: Vec<Seam>) -> Result<Self, NetworkError> {
        Self::build(surfaces, seams, false, None, None, None)
    }

    /// Opt-in larger compatible network using rank-aware sparse projection.
    /// The existing dense construction and optimization bounds remain unchanged.
    pub fn new_sparse(surfaces: Vec<Surface>, seams: Vec<Seam>) -> Result<Self, NetworkError> {
        Self::build(surfaces, seams, true, None, None, None)
    }

    /// Match full compatible edges under prescribed regular transverse maps.
    /// Each map belongs to the seam at the same index. No automatic inference,
    /// tangential shear, or variable-along-edge maps are supported here.
    pub fn new_geometric(
        surfaces: Vec<Surface>,
        seams: Vec<Seam>,
        maps: Vec<TransverseMap>,
        sparse: bool,
    ) -> Result<Self, NetworkError> {
        Self::build(surfaces, seams, sparse, Some(maps), None, None)
    }

    /// Infer a single constant transverse map per already matching full edge.
    /// Reject gaps, nonconstant maps, and unsupported denominator jets rather
    /// than modifying the input to make an inferred map appear feasible.
    pub fn infer_geometric(
        surfaces: Vec<Surface>,
        seams: Vec<Seam>,
        sparse: bool,
    ) -> Result<Self, NetworkError> {
        let max_surfaces = if sparse { 32 } else { 16 };
        let max_poles = if sparse { SPARSE_MAX_POLES } else { MAX_POLES };
        if surfaces.is_empty()
            || surfaces.len() > max_surfaces
            || surfaces.iter().map(|s| s.poles().len()).sum::<usize>() > max_poles
            || seams.len() > 2 * surfaces.len()
        {
            return Err(NetworkError::InvalidInput);
        }
        let mut maps = Vec::with_capacity(seams.len());
        let mut used = BTreeSet::new();
        for seam in &seams {
            if seam.a.patch >= surfaces.len()
                || seam.b.patch >= surfaces.len()
                || seam.a.patch == seam.b.patch
                || seam.order > 3
                || !seam.widths.iter().all(|w| (1e-3..=1e3).contains(w))
                || !used.insert(seam.a)
                || !used.insert(seam.b)
            {
                return Err(NetworkError::InvalidInput);
            }
            let a = Boundary {
                surface: &surfaces[seam.a.patch],
                edge: seam.a.edge,
                offset: 0,
            };
            let b = Boundary {
                surface: &surfaces[seam.b.patch],
                edge: seam.b.edge,
                offset: 0,
            };
            if !same_basis(a.axes().1, b.axes().1, seam.reverse) {
                return Err(NetworkError::Unsupported);
            }
            // Use the midpoint of the first nonempty knot span, not an
            // interior knot, to recover the local transverse derivatives.
            let knots = normalized_knots(a.axes().1);
            let span = knots
                .windows(2)
                .find(|w| w[1] > w[0])
                .ok_or(NetworkError::Validation)?;
            let t = span[0] + 0.5 * (span[1] - span[0]);
            let other = if seam.reverse { 1.0 - t } else { t };
            let x = a.inward_jet(t, seam.widths[0])?;
            let y = b.inward_jet(other, seam.widths[1])?;
            let mut map = TransverseMap {
                scale: 1.0,
                acceleration: 0.0,
                jerk: 0.0,
            };
            if seam.order >= 1 {
                let speed = norm(y[1]);
                if !speed.is_finite() || speed <= 1e-10 {
                    return Err(NetworkError::Validation);
                }
                let unit = y[1].map(|v| v / speed);
                let component =
                    |p: Point| p.iter().zip(unit).map(|(a, b)| a * b).sum::<f64>() / speed;
                map.scale = -component(x[1]);
                if seam.order >= 2 {
                    map.acceleration = component(std::array::from_fn(|k| {
                        x[2][k] - map.scale.powi(2) * y[2][k]
                    }));
                }
                if seam.order >= 3 {
                    map.jerk = component(std::array::from_fn(|k| {
                        x[3][k]
                            + map.scale.powi(3) * y[3][k]
                            + 3.0 * map.scale * map.acceleration * y[2][k]
                    }));
                }
            }
            if !map.valid() {
                return Err(NetworkError::Unsupported);
            }
            maps.push(map);
        }
        let network = Self::new_geometric(surfaces, seams, maps, sparse)?;
        // Check every original hard row in its normalized coefficient space,
        // then independently evaluate geometry without any projection.
        let points = flatten(&network.surfaces);
        for row in &network.seam_rows {
            let length = row.terms.iter().fold(0.0_f64, |n, (_, c)| n.hypot(*c));
            if !length.is_finite() || length <= 0.0 {
                return Err(NetworkError::Validation);
            }
            let mut residual = row.target.map(|v| -v / length);
            for &(i, c) in &row.terms {
                for (r, p) in residual.iter_mut().zip(points[i]) {
                    *r += (c / length) * p;
                }
            }
            if !residual.iter().all(|v| v.is_finite()) || norm(residual) > TOL {
                return Err(NetworkError::Unsupported);
            }
        }
        network.validate_solution(
            Solution {
                points,
                rank: 0,
                max_residual: 0.0,
            },
            &[],
        )?;
        Ok(network)
    }

    pub fn transverse_maps(&self) -> Option<&[TransverseMap]> {
        self.maps.as_deref()
    }

    /// Prescribe constant tangential shear in normalized along-edge coordinates
    /// per mm of A's inward distance, in addition to a transverse map.
    /// Multi-span shear requires along-knot continuity at the requested order.
    pub fn new_sheared(
        surfaces: Vec<Surface>,
        seams: Vec<Seam>,
        maps: Vec<TransverseMap>,
        shears: Vec<f64>,
        sparse: bool,
    ) -> Result<Self, NetworkError> {
        Self::build(surfaces, seams, sparse, Some(maps), Some(shears), None)
    }

    pub fn tangential_shears(&self) -> Option<&[f64]> {
        self.shears.as_deref()
    }

    /// Affine along-dependent shear in canonical normalized edge coordinates.
    /// Each pair specifies the shear at t=0 and t=1, per mm inward distance.
    pub fn new_variable_shear(
        surfaces: Vec<Surface>,
        seams: Vec<Seam>,
        maps: Vec<TransverseMap>,
        shears: Vec<[f64; 2]>,
        sparse: bool,
    ) -> Result<Self, NetworkError> {
        Self::build(surfaces, seams, sparse, Some(maps), None, Some(shears))
    }

    pub fn variable_tangential_shears(&self) -> Option<&[[f64; 2]]> {
        self.variable_shears.as_deref()
    }

    fn build(
        surfaces: Vec<Surface>,
        seams: Vec<Seam>,
        sparse: bool,
        maps: Option<Vec<TransverseMap>>,
        shears: Option<Vec<f64>>,
        variable_shears: Option<Vec<[f64; 2]>>,
    ) -> Result<Self, NetworkError> {
        if let Some(s) = &variable_shears {
            if maps.is_none()
                || shears.is_some()
                || s.len() != seams.len()
                || !s.iter().flatten().all(|x| (-1.0..=1.0).contains(x))
            {
                return Err(NetworkError::InvalidInput);
            }
        }
        if let Some(s) = &shears {
            if maps.is_none()
                || s.len() != seams.len()
                || !s.iter().all(|x| (-1.0..=1.0).contains(x))
            {
                return Err(NetworkError::InvalidInput);
            }
        }
        if let Some(maps) = &maps {
            if maps.len() != seams.len() || !maps.iter().all(|map| map.valid()) {
                return Err(NetworkError::InvalidInput);
            }
        }
        let max_surfaces = if sparse { 32 } else { 16 };
        let max_poles = if sparse { SPARSE_MAX_POLES } else { MAX_POLES };
        if surfaces.is_empty() || surfaces.len() > max_surfaces || seams.len() > 2 * surfaces.len()
        {
            return Err(NetworkError::InvalidInput);
        }
        let mut offsets = vec![0];
        for surface in &surfaces {
            let next = offsets.last().copied().unwrap_or(0) + surface.poles().len();
            if next > max_poles {
                return Err(NetworkError::InvalidInput);
            }
            offsets.push(next);
        }
        let mut network = Self {
            surfaces,
            seams,
            offsets,
            seam_rows: Vec::new(),
            sparse,
            maps,
            shears,
            variable_shears,
            projected_normals: None,
        };
        let mut used = BTreeSet::new();
        for (i, seam) in network.seams.iter().enumerate() {
            if seam.a.patch >= network.surfaces.len()
                || seam.b.patch >= network.surfaces.len()
                || seam.a.patch == seam.b.patch
                || seam.order > 3
                || !seam.widths.iter().all(|w| (1e-3..=1e3).contains(w))
                || !used.insert(seam.a)
                || !used.insert(seam.b)
            {
                return Err(NetworkError::InvalidInput);
            }
            let a = network.boundary(seam.a);
            let b = network.boundary(seam.b);
            let mapping = network.maps.as_ref().map(|m| m[i]);
            let shear = network.shears.as_ref().map_or(0.0, |s| s[i]);
            let rows = if let Some(values) = network.variable_shears.as_ref().map(|s| s[i]) {
                if values == [0.0; 2] {
                    seam_constraints(&a, &b, seam, mapping)?
                } else {
                    span_shear_constraints(
                        &a,
                        &b,
                        seam,
                        mapping.ok_or(NetworkError::InvalidInput)?,
                        values,
                    )?
                }
            } else if shear == 0.0 {
                seam_constraints(&a, &b, seam, mapping)?
            } else {
                sheared_constraints(
                    &a,
                    &b,
                    seam,
                    mapping.ok_or(NetworkError::InvalidInput)?,
                    shear,
                )?
            };
            if network.seam_rows.len() + rows.len() > network.max_rows() {
                return Err(NetworkError::InvalidInput);
            }
            network.seam_rows.extend(rows);
        }
        Ok(network)
    }

    /// Opt in to a conservative projected-normal lower bound on every
    /// support cell, with one explicitly oriented direction per surface.
    pub fn with_projected_normals(mut self, directions: Vec<Point>) -> Result<Self, NetworkError> {
        if directions.len() != self.surfaces.len() {
            return Err(NetworkError::InvalidInput);
        }
        for (surface, &direction) in self.surfaces.iter().zip(&directions) {
            crate::differential::certify_rational_surface_normal(surface, direction)
                .map_err(NetworkError::Geometry)?;
        }
        self.projected_normals = Some(directions);
        Ok(self)
    }

    pub fn projected_normals(&self) -> Option<&[Point]> {
        self.projected_normals.as_deref()
    }

    pub fn surfaces(&self) -> &[Surface] {
        &self.surfaces
    }

    fn max_rows(&self) -> usize {
        if self.sparse {
            SPARSE_MAX_ROWS
        } else {
            MAX_ROWS
        }
    }

    fn boundary(&self, edge: EdgeRef) -> Boundary<'_> {
        Boundary {
            surface: &self.surfaces[edge.patch],
            edge: edge.edge,
            offset: self.offsets[edge.patch],
        }
    }

    fn edit_row(&self, edit: Edit) -> Result<Constraint, NetworkError> {
        let patch = match edit {
            Edit::Pole { patch, .. } | Edit::Point { patch, .. } => patch,
        };
        let surface = self.surfaces.get(patch).ok_or(NetworkError::InvalidInput)?;
        let (u_axis, v_axis) = surface.axes();
        let offset = self.offsets[patch];
        let (terms, target) = match edit {
            Edit::Pole { u, v, target, .. } => {
                if u >= u_axis.pole_count() || v >= v_axis.pole_count() {
                    return Err(NetworkError::InvalidInput);
                }
                (vec![(offset + v * u_axis.pole_count() + u, 1.0)], target)
            }
            Edit::Point { uv, target, .. } => {
                let u = u_axis.basis_jet(uv[0]).map_err(NetworkError::Geometry)?;
                let v = v_axis.basis_jet(uv[1]).map_err(NetworkError::Geometry)?;
                let mut terms = Vec::new();
                for (j, b) in v.iter().enumerate() {
                    for (i, a) in u.iter().enumerate() {
                        let index = j * u.len() + i;
                        let coefficient = a[0] * b[0] * surface.weights()[index];
                        if coefficient != 0.0 {
                            terms.push((offset + index, coefficient));
                        }
                    }
                }
                let sum: f64 = terms.iter().map(|(_, c)| c).sum();
                if !sum.is_finite() || sum <= 0.0 {
                    return Err(NetworkError::Validation);
                }
                for (_, c) in &mut terms {
                    *c /= sum;
                }
                (terms, target)
            }
        };
        if !target.iter().all(|x| x.is_finite()) {
            return Err(NetworkError::InvalidInput);
        }
        Ok(Constraint { terms, target })
    }

    fn hard_rows(&self, edits: &[Edit]) -> Result<Vec<Constraint>, NetworkError> {
        if edits.len() > self.max_rows() - self.seam_rows.len() {
            return Err(NetworkError::InvalidInput);
        }
        let mut rows = self.seam_rows.clone();
        for &edit in edits {
            rows.push(self.edit_row(edit)?);
        }
        Ok(rows)
    }

    pub fn propose(&self, edits: &[Edit]) -> Result<SplineCandidate, NetworkError> {
        let reference = flatten(&self.surfaces);
        let rows = self.hard_rows(edits)?;
        let solution = if self.sparse {
            let terms: Vec<_> = rows.iter().map(|r| r.terms.clone()).collect();
            let targets: Vec<_> = rows.iter().map(|r| r.target).collect();
            let result = SparseFactorization::new_rank_aware(reference.len(), &terms)
                .and_then(|factors| factors.project(&reference, &targets));
            match result {
                Err(SolveError::IllConditioned) => {
                    match PivotedFactorization::new(reference.len(), &terms) {
                        Ok(factors) => factors.project(&reference, &targets),
                        Err(SolveError::InvalidInput) => Err(SolveError::IllConditioned),
                        Err(e) => Err(e),
                    }
                }
                other => other,
            }
        } else {
            solve(&reference, &rows)
        }
        .map_err(NetworkError::Solve)?;
        self.validate_solution(solution, edits)
    }

    /// Exact coefficient constraints from already composed native curve paths.
    pub(crate) fn propose_coefficient_rows(
        &self,
        edits: &[Edit],
        coefficients: &[Constraint],
    ) -> Result<SplineCandidate, NetworkError> {
        let mut rows = self.hard_rows(edits)?;
        if rows.len().saturating_add(coefficients.len()) > self.max_rows() {
            return Err(NetworkError::InvalidInput);
        }
        rows.extend_from_slice(coefficients);
        let reference = flatten(&self.surfaces);
        let terms: Vec<_> = rows.iter().map(|r| r.terms.clone()).collect();
        let targets: Vec<_> = rows.iter().map(|r| r.target).collect();
        let solution = PivotedFactorization::new(reference.len(), &terms)
            .and_then(|f| f.project(&reference, &targets))
            .map_err(NetworkError::Solve)?;
        self.validate_solution(solution, edits)
    }

    /// Joint weighted quadratic objective on the unchanged exact hard rows.
    pub(crate) fn propose_coefficient_shape(
        &self,
        edits: &[Edit],
        coefficients: &[Constraint],
        objectives: &[crate::constraints::Objective],
    ) -> Result<(SplineCandidate, SplineCandidate, Vec<f64>), NetworkError> {
        let mut rows = self.hard_rows(edits)?;
        if rows.len().saturating_add(coefficients.len()) > self.max_rows()
            || objectives.len() > 1024
            || objectives
                .iter()
                .any(|o| !o.weight.is_finite() || o.weight <= 0.)
        {
            return Err(NetworkError::InvalidInput);
        }
        rows.extend_from_slice(coefficients);
        let reference = flatten(&self.surfaces);
        let terms: Vec<_> = rows.iter().map(|r| r.terms.clone()).collect();
        let targets: Vec<_> = rows.iter().map(|r| r.target).collect();
        let factors =
            PivotedFactorization::new(reference.len(), &terms).map_err(NetworkError::Solve)?;
        let initial = factors
            .project(&reference, &targets)
            .map_err(NetworkError::Solve)?;
        let anchor = initial.points.clone();
        let baseline = self.validate_solution(initial.clone(), edits)?;
        let mut current = initial;
        let objective = |points: &[Point]| {
            let mut value = points
                .iter()
                .zip(&anchor)
                .map(|(&p, &a)| distance(p, a).powi(2))
                .sum::<f64>();
            for o in objectives {
                let actual: Point = std::array::from_fn(|d| {
                    o.row.terms.iter().map(|&(i, c)| points[i][d] * c).sum()
                });
                value += o.weight * distance(actual, o.row.target).powi(2);
            }
            value
        };
        let mut history = vec![objective(&current.points)];
        if !history[0].is_finite() {
            return Err(NetworkError::Validation);
        }
        let zero = vec![[0.; 3]; targets.len()];
        for _ in 0..48 {
            let mut gradient: Vec<Point> = current
                .points
                .iter()
                .zip(&anchor)
                .map(|(&p, &a)| std::array::from_fn(|d| p[d] - a[d]))
                .collect();
            for o in objectives {
                let residual: Point = std::array::from_fn(|d| {
                    o.row
                        .terms
                        .iter()
                        .map(|&(i, c)| current.points[i][d] * c)
                        .sum::<f64>()
                        - o.row.target[d]
                });
                for &(i, c) in &o.row.terms {
                    for (d, g) in gradient[i].iter_mut().enumerate() {
                        *g += o.weight * c * residual[d];
                    }
                }
            }
            let direction = factors
                .project(&gradient, &zero)
                .map_err(NetworkError::Solve)?
                .points;
            let norm2 = direction.iter().map(|&p| norm(p).powi(2)).sum::<f64>();
            if !norm2.is_finite() {
                return Err(NetworkError::Validation);
            }
            if norm2 <= 1e-24 {
                break;
            }
            let mut curvature = norm2;
            for o in objectives {
                let delta: Point = std::array::from_fn(|d| {
                    o.row.terms.iter().map(|&(i, c)| direction[i][d] * c).sum()
                });
                curvature += o.weight * norm(delta).powi(2);
            }
            if !curvature.is_finite() || curvature <= 0. {
                return Err(NetworkError::Validation);
            }
            let step = norm2 / curvature;
            let proposed: Vec<Point> = current
                .points
                .iter()
                .zip(direction)
                .map(|(&p, g)| std::array::from_fn(|d| p[d] - step * g[d]))
                .collect();
            let projected = factors
                .project(&proposed, &targets)
                .map_err(NetworkError::Solve)?;
            let value = objective(&projected.points);
            if !value.is_finite() {
                return Err(NetworkError::Validation);
            }
            if value
                >= history[history.len() - 1] - 1e-12 * history[history.len() - 1].abs().max(1.)
            {
                break;
            }
            history.push(value);
            current = projected;
        }
        Ok((baseline, self.validate_solution(current, edits)?, history))
    }

    /// Eliminate explicitly locked point variables from the canonical seam
    /// rows before the minimum-displacement projection. This preserves the
    /// exact same hard equations and objective on the remaining variables,
    /// but avoids thousands of redundant source/outer-row lock equations.
    /// Reconstruct fixed poles exactly and validate every original equation,
    /// seam, normal and lock through the ordinary candidate validator.
    pub(crate) fn propose_fixed_poles(
        &self,
        locks: &[Edit],
    ) -> Result<SplineCandidate, NetworkError> {
        self.propose_fixed_poles_impl(locks, None)
    }

    /// Keep two coordinate components of every reference pole exactly.
    /// The canonical seam system and squared-displacement objective are
    /// component-wise independent. Solve the ordinary free-point system
    /// once, retain only the remaining coordinate component, and require
    /// unchanged projected coordinates to satisfy every original row
    /// before the ordinary candidate validator. This never accepts a
    /// change that would need to move the locked projection.
    pub(crate) fn propose_fixed_poles_preserving_axes(
        &self,
        locks: &[Edit],
        axes: [usize; 2],
    ) -> Result<SplineCandidate, NetworkError> {
        if axes[0] >= 3 || axes[1] >= 3 || axes[0] == axes[1] {
            return Err(NetworkError::InvalidInput);
        }
        self.propose_fixed_poles_impl(locks, Some(axes))
    }

    fn propose_fixed_poles_impl(
        &self,
        locks: &[Edit],
        axes: Option<[usize; 2]>,
    ) -> Result<SplineCandidate, NetworkError> {
        use std::collections::BTreeMap;
        if locks.len() > self.max_rows() - self.seam_rows.len() {
            return Err(NetworkError::InvalidInput);
        }
        let reference = flatten(&self.surfaces);
        let mut fixed = vec![None; reference.len()];
        for &lock in locks {
            if !matches!(lock, Edit::Pole { .. }) {
                return Err(NetworkError::InvalidInput);
            }
            let row = self.edit_row(lock)?;
            let i = row.terms[0].0;
            if fixed[i].is_some_and(|p| p != row.target) {
                return Err(NetworkError::Solve(SolveError::Infeasible));
            }
            fixed[i] = Some(row.target);
        }
        let mut free_indices = vec![None; reference.len()];
        let mut free_reference = Vec::new();
        for (i, &p) in reference.iter().enumerate() {
            if fixed[i].is_none() {
                free_indices[i] = Some(free_reference.len());
                free_reference.push(p);
            }
        }
        // Canonicalize duplicate terms exactly as the base solver does.
        // Only identically zero free rows are dropped, and then their
        // normalized original fixed residual must already satisfy TOL.
        let canonical = |row: &Constraint| {
            let mut out = BTreeMap::<usize, f64>::new();
            for &(i, c) in &row.terms {
                *out.entry(i).or_default() += c;
            }
            out
        };
        let mut rows = Vec::new();
        for row in &self.seam_rows {
            let terms = canonical(row);
            let scale = terms.values().fold(0.0_f64, |a, b| a.hypot(*b));
            if !scale.is_finite() || scale <= 0.0 {
                return Err(NetworkError::InvalidInput);
            }
            let mut target = row.target;
            let mut reduced = Vec::new();
            for (i, c) in terms {
                if c == 0.0 {
                    continue;
                }
                if let Some(p) = fixed[i] {
                    for (x, y) in target.iter_mut().zip(p) {
                        *x -= c * y;
                    }
                } else {
                    reduced.push((free_indices[i].ok_or(NetworkError::InvalidInput)?, c));
                }
            }
            if !target.iter().all(|x| x.is_finite()) {
                return Err(NetworkError::Validation);
            }
            if reduced.is_empty() {
                if norm(target) / scale > TOL {
                    return Err(NetworkError::Solve(SolveError::Infeasible));
                }
            } else {
                rows.push(Constraint {
                    terms: reduced,
                    target,
                });
            }
        }
        let solution = if rows.is_empty() {
            Solution {
                points: free_reference,
                rank: 0,
                max_residual: 0.0,
            }
        } else {
            let terms: Vec<_> = rows.iter().map(|r| r.terms.clone()).collect();
            let targets: Vec<_> = rows.iter().map(|r| r.target).collect();
            // After substitution the smaller system can use the robust
            // pivoted rank decision without broadening the global budgets.
            let result = match PivotedFactorization::new(free_reference.len(), &terms) {
                Ok(factors) => factors.project(&free_reference, &targets),
                Err(SolveError::InvalidInput) if self.sparse => {
                    SparseFactorization::new_rank_aware(free_reference.len(), &terms)
                        .and_then(|factors| factors.project(&free_reference, &targets))
                }
                Err(error) => Err(error),
            };
            result.map_err(NetworkError::Solve)?
        };
        let mut points = reference;
        for i in 0..points.len() {
            let mut next = match fixed[i] {
                Some(p) => p,
                None => solution.points[free_indices[i].ok_or(NetworkError::InvalidInput)?],
            };
            if let Some(axes) = axes {
                for k in axes {
                    if fixed[i].is_some() && next[k] != points[i][k] {
                        return Err(NetworkError::Solve(SolveError::Infeasible));
                    }
                    next[k] = points[i][k];
                }
            }
            points[i] = next;
        }
        // Check the complete coefficient-space system, not only native
        // seam stations. No tolerance is relaxed after elimination.
        let mut max_residual = 0.0_f64;
        for row in &self.seam_rows {
            let terms = canonical(row);
            let scale = terms.values().fold(0.0_f64, |a, b| a.hypot(*b));
            let mut residual = row.target;
            for (i, c) in terms {
                for (x, y) in residual.iter_mut().zip(points[i]) {
                    *x -= c * y;
                }
            }
            let gap = norm(residual) / scale;
            if !gap.is_finite() || gap > TOL {
                return Err(NetworkError::Validation);
            }
            max_residual = max_residual.max(gap);
        }
        let rank = solution.rank + fixed.iter().filter(|x| x.is_some()).count();
        self.validate_solution(
            Solution {
                points,
                rank,
                max_residual,
            },
            locks,
        )
    }

    fn validate_solution(
        &self,
        solution: Solution,
        edits: &[Edit],
    ) -> Result<SplineCandidate, NetworkError> {
        let mut surfaces = Vec::new();
        for (i, s) in self.surfaces.iter().enumerate() {
            let (u, v) = s.axes();
            let next = Surface::new(
                u.clone(),
                v.clone(),
                solution.points[self.offsets[i]..self.offsets[i + 1]].to_vec(),
                s.weights().to_vec(),
            )
            .map_err(NetworkError::Geometry)?;
            let [u0, u1] = u.domain();
            let [v0, v1] = v.domain();
            for a in samples(u) {
                for b in samples(v) {
                    let j = next
                        .jet(
                            (u0 + (u1 - u0) * a).clamp(u0, u1),
                            (v0 + (v1 - v0) * b).clamp(v0, v1),
                        )
                        .map_err(NetworkError::Geometry)?;
                    let magnitude = norm(cross(j[1][0], j[0][1]));
                    if !magnitude.is_finite() || magnitude <= TOL {
                        return Err(NetworkError::Validation);
                    }
                }
            }
            if let Some(directions) = &self.projected_normals {
                crate::differential::certify_rational_surface_normal(&next, directions[i])
                    .map_err(NetworkError::Geometry)?;
            }
            surfaces.push(next);
        }
        let next = Self::build(
            surfaces,
            self.seams.clone(),
            self.sparse,
            self.maps.clone(),
            self.shears.clone(),
            self.variable_shears.clone(),
        )?;
        let mut max_seam_residual = 0.0_f64;
        for (i, seam) in next.seams.iter().enumerate() {
            let mapping = next.maps.as_ref().map(|m| m[i]);
            let constant_shear = next.shears.as_ref().map_or(0.0, |s| s[i]);
            let a = next.boundary(seam.a);
            let b = next.boundary(seam.b);
            for t in samples(a.axes().1) {
                let shear = next
                    .variable_shears
                    .as_ref()
                    .map_or(constant_shear, |s| s[i][0] + (s[i][1] - s[i][0]) * t);
                let x = a.inward_jet(t, seam.widths[0])?;
                let other_t = if seam.reverse { 1.0 - t } else { t };
                let y = b.inward_jet(other_t, seam.widths[1])?;
                let mapped: [Point; 4] = if shear != 0.0 {
                    sheared_jet(
                        &b,
                        other_t,
                        seam.widths[1],
                        seam.reverse,
                        mapping.ok_or(NetworkError::InvalidInput)?,
                        shear,
                    )?
                } else if let Some(map) = mapping {
                    std::array::from_fn(|k| {
                        std::array::from_fn(|xyz| {
                            map.compose(std::array::from_fn(|j| y[j][xyz]))[k]
                        })
                    })
                } else {
                    std::array::from_fn(|k| y[k].map(|c| if k.is_multiple_of(2) { c } else { -c }))
                };
                for k in 0..=seam.order {
                    let gap = distance(x[k], mapped[k]);
                    if !gap.is_finite() || gap > TOL {
                        return Err(NetworkError::Validation);
                    }
                    max_seam_residual = max_seam_residual.max(gap);
                }
                if mapping.is_some() && seam.order >= 1 {
                    let positive = |edge: Edge| matches!(edge, Edge::UMin | Edge::VMax);
                    let same = (positive(seam.a.edge) == positive(seam.b.edge)) == seam.reverse;
                    let alignment = if same {
                        NormalAlignment::Same
                    } else {
                        NormalAlignment::Opposite
                    };
                    let report = compare(&a.native_jet(t)?, &b.native_jet(other_t)?, alignment)
                        .map_err(NetworkError::Geometry)?;
                    if report.position_gap_mm > TOL
                        || report.normal_angle_deg > TOL
                        || (seam.order >= 2 && report.shape_operator_gap > TOL)
                        || (seam.order >= 3 && report.curvature_gradient_gap > TOL)
                    {
                        return Err(NetworkError::Validation);
                    }
                }
            }
        }
        let mut max_edit_residual = 0.0_f64;
        for &edit in edits {
            let (actual, target) = match edit {
                Edit::Pole {
                    patch,
                    u,
                    v,
                    target,
                } => {
                    let s = &next.surfaces[patch];
                    (s.poles()[v * s.axes().0.pole_count() + u], target)
                }
                Edit::Point { patch, uv, target } => (
                    next.surfaces[patch]
                        .jet(uv[0], uv[1])
                        .map_err(NetworkError::Geometry)?[0][0],
                    target,
                ),
            };
            let gap = distance(actual, target);
            if !gap.is_finite() || gap > TOL {
                return Err(NetworkError::Validation);
            }
            max_edit_residual = max_edit_residual.max(gap);
        }
        Ok(SplineCandidate {
            surfaces: next.surfaces,
            max_edit_residual,
            max_seam_residual,
            rank: solution.rank,
        })
    }

    /// Bounded feasible descent on fixed-weight compatible multi-span surfaces.
    /// Reuse one hard-row factorization throughout; never mutate the network.
    pub fn optimize(
        &self,
        edits: &[Edit],
        options: OptimizationOptions,
    ) -> Result<SplineOptimized, NetworkError> {
        if (!self.sparse && self.surfaces.len() > 8)
            || (!self.sparse && self.offsets.last().copied().unwrap_or(0) > MAX_POLES)
            || self.seam_rows.len().saturating_add(edits.len()) > self.max_rows()
            || self.surfaces.iter().any(|s| s.poles().len() > MAX_POLES)
            || !(1..=8).contains(&options.iterations)
            || !(0.001..=100.0).contains(&options.step_mm)
            || !(0.001..=100.0).contains(&options.max_displacement_mm)
            || !(0.0..=1000.0).contains(&options.variation_length_mm)
            || !(1..=4).contains(&options.subdivisions)
        {
            return Err(NetworkError::InvalidInput);
        }
        // Bound total work in addition to each surface's gradient budget.
        // Count nonempty tensor-product knot cells before allocating quadrature.
        if self.sparse {
            let mut cells = 0_usize;
            for surface in &self.surfaces {
                let (u, v) = surface.axes();
                let spans = |axis: &Axis| axis.knots().windows(2).filter(|w| w[1] > w[0]).count();
                cells = cells
                    .checked_add(spans(u) * spans(v))
                    .ok_or(NetworkError::InvalidInput)?;
            }
            if cells * 25 * options.subdivisions.pow(2) > 32_000 {
                return Err(NetworkError::InvalidInput);
            }
        }
        let reference = flatten(&self.surfaces);
        let rows = self.hard_rows(edits)?;
        let terms: Vec<_> = rows.iter().map(|r| r.terms.clone()).collect();
        let targets: Vec<_> = rows.iter().map(|r| r.target).collect();
        let factors = if self.sparse {
            match SparseFactorization::new_rank_aware(reference.len(), &terms) {
                Ok(f) => ProjectionFactors::Sparse(f),
                Err(SolveError::IllConditioned) => ProjectionFactors::Pivoted(
                    PivotedFactorization::new(reference.len(), &terms).map_err(|e| {
                        NetworkError::Solve(if e == SolveError::InvalidInput {
                            SolveError::IllConditioned
                        } else {
                            e
                        })
                    })?,
                ),
                Err(e) => return Err(NetworkError::Solve(e)),
            }
        } else {
            ProjectionFactors::Dense(
                Factorization::new(reference.len(), &terms).map_err(NetworkError::Solve)?,
            )
        };
        let initial = self.validate_solution(
            factors
                .project(&reference, &targets)
                .map_err(NetworkError::Solve)?,
            edits,
        )?;
        let initial_points = flatten(&initial.surfaces);
        let value = objective(&initial.surfaces, options)?;
        let mut result = SplineOptimized {
            candidate: initial,
            energy_history: vec![value],
            termination: Termination::IterationLimit,
            rejected_trials: 0,
        };
        if factors.rank() == reference.len() {
            result.termination = Termination::FullyConstrained;
            return Ok(result);
        }
        for _ in 0..options.iterations {
            let current = flatten(&result.candidate.surfaces);
            let gradients = result
                .candidate
                .surfaces
                .iter()
                .map(|s| {
                    surface_energy_gradient(s, options.subdivisions, options.variation_length_mm)
                        .map_err(NetworkError::Geometry)
                })
                .collect::<Result<Vec<_>, _>>()?;
            let gradient: Vec<Point> = gradients.into_iter().flatten().collect();
            let scale = gradient.iter().map(|p| norm(*p)).fold(0.0_f64, f64::max);
            if !scale.is_finite() {
                return Err(NetworkError::Validation);
            }
            if scale <= 1e-14 {
                result.termination = Termination::NoImprovement;
                return Ok(result);
            }
            let old = *result
                .energy_history
                .last()
                .ok_or(NetworkError::Validation)?;
            let mut accepted = false;
            for trial in 0..12 {
                let step = options.step_mm * 0.5_f64.powi(trial);
                let trial_points: Vec<Point> = current
                    .iter()
                    .zip(&gradient)
                    .map(|(p, g)| std::array::from_fn(|k| p[k] - step * (g[k] / scale)))
                    .collect();
                let projected = factors
                    .project(&trial_points, &targets)
                    .map_err(NetworkError::Solve)?;
                if projected
                    .points
                    .iter()
                    .zip(&initial_points)
                    .any(|(a, b)| distance(*a, *b) > options.max_displacement_mm)
                {
                    result.rejected_trials += 1;
                    continue;
                }
                let candidate = match self.validate_solution(projected, edits) {
                    Ok(c) => c,
                    Err(NetworkError::Geometry(_) | NetworkError::Validation) => {
                        result.rejected_trials += 1;
                        continue;
                    }
                    Err(e) => return Err(e),
                };
                let value = match objective(&candidate.surfaces, options) {
                    Ok(v) => v,
                    Err(NetworkError::Geometry(_) | NetworkError::Validation) => {
                        result.rejected_trials += 1;
                        continue;
                    }
                    Err(e) => return Err(e),
                };
                if value < old - 1e-12 * old.abs().max(1.0) {
                    result.candidate = candidate;
                    result.energy_history.push(value);
                    accepted = true;
                    break;
                }
                result.rejected_trials += 1;
            }
            if !accepted {
                result.termination = Termination::NoImprovement;
                return Ok(result);
            }
        }
        Ok(result)
    }
}

#[derive(Debug)]
enum ProjectionFactors {
    Dense(Factorization),
    Sparse(SparseFactorization),
    Pivoted(PivotedFactorization),
}

impl ProjectionFactors {
    fn rank(&self) -> usize {
        match self {
            Self::Dense(f) => f.rank(),
            Self::Sparse(f) => f.rank(),
            Self::Pivoted(f) => f.rank(),
        }
    }

    fn project(
        &self,
        reference: &[Point],
        targets: &[Point],
    ) -> Result<Solution, crate::constraints::SolveError> {
        match self {
            Self::Dense(f) => f.project(reference, targets),
            Self::Sparse(f) => f.project(reference, targets),
            Self::Pivoted(f) => f.project(reference, targets),
        }
    }
}

fn flatten(surfaces: &[Surface]) -> Vec<Point> {
    surfaces
        .iter()
        .flat_map(|s| s.poles().iter().copied())
        .collect()
}

fn objective(surfaces: &[Surface], options: OptimizationOptions) -> Result<f64, NetworkError> {
    let mut total = 0.0;
    for surface in surfaces {
        let e = surface_energy(surface, options.subdivisions).map_err(NetworkError::Geometry)?;
        total += e.bending + options.variation_length_mm.powi(2) * e.variation;
    }
    if !total.is_finite() {
        return Err(NetworkError::Validation);
    }
    Ok(total)
}

/// A single-entry cache: only coefficient rows and their factors survive.
#[derive(Debug)]
struct DragFactorCache {
    count: usize,
    terms: Vec<Vec<(usize, f64)>>,
    factors: std::sync::Arc<ProjectionFactors>,
}

/// Revision-safe document for an already refined and compatible spline graph.
/// Refinement changes pole indexing and must occur before document construction.
#[derive(Debug)]
pub struct SplineDocument {
    id: u64,
    revision: u64,
    network: SplineNetwork,
    undo: Vec<SplineNetwork>,
    drag_cache: std::sync::Mutex<Option<DragFactorCache>>,
}

#[derive(Debug)]
pub struct SplineProposal {
    document_id: u64,
    revision: u64,
    edits: Vec<Edit>,
    candidate: SplineCandidate,
    optimization: Option<(OptimizationOptions, SplineOptimized)>,
}

impl SplineProposal {
    pub fn candidate(&self) -> &SplineCandidate {
        &self.candidate
    }

    pub fn optimization_report(&self) -> Option<&SplineOptimized> {
        self.optimization.as_ref().map(|(_, report)| report)
    }
}

/// Reuse the fixed hard-row factorization for an interactive sparse-network drag.
/// The immutable document borrow prevents topology or revision changes during
/// the session. Each proposal still undergoes ordinary independent validation.
pub struct PreparedDrag<'a> {
    document: &'a SplineDocument,
    edits: Vec<Edit>,
    reference: Vec<Point>,
    seam_targets: Vec<Point>,
    factors: std::sync::Arc<ProjectionFactors>,
    reused_factors: bool,
}

impl PreparedDrag<'_> {
    /// True when the exact ordered coefficient matrix was already cached.
    pub fn reused_factors(&self) -> bool {
        self.reused_factors
    }

    /// Change only target coordinates; edit locations and weights remain fixed.
    /// Include the original target for each protected pole or point.
    pub fn preview(&self, targets: &[Point]) -> Result<SplineProposal, NetworkError> {
        if targets.len() != self.edits.len() || !targets.iter().flatten().all(|x| x.is_finite()) {
            return Err(NetworkError::InvalidInput);
        }
        let mut edits = self.edits.clone();
        for (edit, &value) in edits.iter_mut().zip(targets) {
            match edit {
                Edit::Pole { target, .. } | Edit::Point { target, .. } => *target = value,
            }
        }
        let mut rhs = self.seam_targets.clone();
        rhs.extend_from_slice(targets);
        let candidate = match self.factors.project(&self.reference, &rhs) {
            Err(SolveError::IllConditioned)
                if matches!(self.factors.as_ref(), ProjectionFactors::Sparse(_)) =>
            {
                // Preserve the ordinary sparse-to-pivoted fallback, including
                // its bounds and error mapping, rather than relax a tolerance.
                self.document.network.propose(&edits)?
            }
            result => self
                .document
                .network
                .validate_solution(result.map_err(NetworkError::Solve)?, &edits)?,
        };
        Ok(SplineProposal {
            document_id: self.document.id,
            revision: self.document.revision,
            edits,
            candidate,
            optimization: None,
        })
    }
}

impl SplineDocument {
    pub fn new(network: SplineNetwork) -> Result<Self, NetworkError> {
        use std::sync::atomic::Ordering;
        let id = crate::NEXT_DOCUMENT
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |id| id.checked_add(1))
            .map_err(|_| NetworkError::RevisionExhausted)?;
        Ok(Self {
            id,
            revision: 0,
            network,
            undo: Vec::new(),
            drag_cache: std::sync::Mutex::new(None),
        })
    }

    pub fn revision(&self) -> u64 {
        self.revision
    }

    pub fn network(&self) -> &SplineNetwork {
        &self.network
    }

    /// Prepare a fixed edit layout on a sparse spline graph. The targets can
    /// change repeatedly until the session is dropped. Commit recomputes the
    /// ordinary proposal independently and rejects stale or different results.
    pub fn prepare_drag(&self, edits: &[Edit]) -> Result<PreparedDrag<'_>, NetworkError> {
        if !self.network.sparse {
            return Err(NetworkError::Unsupported);
        }
        let reference = flatten(&self.network.surfaces);
        let rows = self.network.hard_rows(edits)?;
        let terms: Vec<_> = rows.iter().map(|r| r.terms.clone()).collect();
        let mut cache = self
            .drag_cache
            .lock()
            .map_err(|_| NetworkError::Validation)?;
        let (factors, reused_factors) = match cache.as_ref() {
            Some(entry) if entry.count == reference.len() && entry.terms == terms => {
                (std::sync::Arc::clone(&entry.factors), true)
            }
            _ => {
                let factors = match SparseFactorization::new_rank_aware(reference.len(), &terms) {
                    Ok(factors) => ProjectionFactors::Sparse(factors),
                    Err(SolveError::IllConditioned) => ProjectionFactors::Pivoted(
                        PivotedFactorization::new(reference.len(), &terms).map_err(|e| {
                            NetworkError::Solve(if e == SolveError::InvalidInput {
                                SolveError::IllConditioned
                            } else {
                                e
                            })
                        })?,
                    ),
                    Err(e) => return Err(NetworkError::Solve(e)),
                };
                let factors = std::sync::Arc::new(factors);
                *cache = Some(DragFactorCache {
                    count: reference.len(),
                    terms,
                    factors: std::sync::Arc::clone(&factors),
                });
                (factors, false)
            }
        };
        Ok(PreparedDrag {
            document: self,
            edits: edits.to_vec(),
            reference,
            seam_targets: self.network.seam_rows.iter().map(|r| r.target).collect(),
            factors,
            reused_factors,
        })
    }

    pub fn preview(&self, edits: &[Edit]) -> Result<SplineProposal, NetworkError> {
        let candidate = self.network.propose(edits)?;
        Ok(SplineProposal {
            document_id: self.id,
            revision: self.revision,
            edits: edits.to_vec(),
            candidate,
            optimization: None,
        })
    }

    pub fn preview_optimized(
        &self,
        edits: &[Edit],
        options: OptimizationOptions,
    ) -> Result<SplineProposal, NetworkError> {
        let report = self.network.optimize(edits, options)?;
        Ok(SplineProposal {
            document_id: self.id,
            revision: self.revision,
            edits: edits.to_vec(),
            candidate: report.candidate.clone(),
            optimization: Some((options, report)),
        })
    }

    pub fn commit(&mut self, proposal: SplineProposal) -> Result<(), NetworkError> {
        if proposal.document_id != self.id || proposal.revision != self.revision {
            return Err(NetworkError::StaleProposal);
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(NetworkError::RevisionExhausted)?;
        let verified = match proposal.optimization {
            Some((options, expected)) => {
                let report = self.network.optimize(&proposal.edits, options)?;
                if report != expected {
                    return Err(NetworkError::Validation);
                }
                report.candidate
            }
            None => self.network.propose(&proposal.edits)?,
        };
        if verified != proposal.candidate {
            return Err(NetworkError::Validation);
        }
        let mut next = SplineNetwork::build(
            verified.surfaces,
            self.network.seams.clone(),
            self.network.sparse,
            self.network.maps.clone(),
            self.network.shears.clone(),
            self.network.variable_shears.clone(),
        )?;
        next.projected_normals = self.network.projected_normals.clone();
        let previous = std::mem::replace(&mut self.network, next);
        if self.undo.len() == 32 {
            self.undo.remove(0);
        }
        self.undo.push(previous);
        self.revision = revision;
        Ok(())
    }

    pub fn undo(&mut self) -> Result<(), NetworkError> {
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(NetworkError::RevisionExhausted)?;
        let previous = self.undo.pop().ok_or(NetworkError::NoUndo)?;
        self.network = previous;
        self.revision = revision;
        Ok(())
    }
}

#[cfg(test)]
mod fixed_pole_elimination_tests {
    use super::*;
    use crate::nurbs::Axis;

    fn sheet(x0: f64, x1: f64) -> Surface {
        let a = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        Surface::new(
            a.clone(),
            a,
            vec![[x0, 0., 0.], [x1, 0., 0.], [x0, 1., 0.], [x1, 1., 0.]],
            vec![1.; 4],
        )
        .unwrap()
    }
    fn network(gap: f64) -> SplineNetwork {
        SplineNetwork::new_sparse(
            vec![sheet(0., 1.), sheet(1. + gap, 2. + gap)],
            vec![Seam {
                a: EdgeRef {
                    patch: 0,
                    edge: Edge::UMax,
                },
                b: EdgeRef {
                    patch: 1,
                    edge: Edge::UMin,
                },
                reverse: false,
                order: 0,
                widths: [1., 1.],
            }],
        )
        .unwrap()
    }
    fn lock(n: &SplineNetwork, patch: usize, u: usize, v: usize) -> Edit {
        Edit::Pole {
            patch,
            u,
            v,
            target: n.surfaces()[patch].poles()[v * 2 + u],
        }
    }
    #[test]
    fn reduced_projection_matches_ordinary_projection_and_locks_exactly() {
        let n = network(0.2);
        let locks = [
            lock(&n, 0, 0, 0),
            lock(&n, 0, 0, 1),
            lock(&n, 1, 0, 0),
            lock(&n, 1, 1, 0),
            lock(&n, 1, 0, 1),
            lock(&n, 1, 1, 1),
        ];
        let old = n.propose(&locks).unwrap();
        let reduced = n.propose_fixed_poles(&locks).unwrap();
        for (a, b) in old.surfaces.iter().zip(&reduced.surfaces) {
            for (&p, &q) in a.poles().iter().zip(b.poles()) {
                assert!(distance(p, q) <= TOL);
            }
        }
        assert_eq!(reduced.surfaces[1], n.surfaces()[1]);
        assert_eq!(reduced.surfaces[0].poles()[1], [1.2, 0., 0.]);
    }
    #[test]
    fn coordinate_lock_allows_only_height_and_refuses_required_lateral_motion() {
        let a = sheet(0., 1.);
        let b = sheet(1., 2.);
        let b = Surface::new(
            b.axes().0.clone(),
            b.axes().1.clone(),
            b.poles().iter().map(|p| [p[0], p[1], 0.2]).collect(),
            b.weights().to_vec(),
        )
        .unwrap();
        let n = SplineNetwork::new_sparse(
            vec![a, b],
            vec![Seam {
                a: EdgeRef {
                    patch: 0,
                    edge: Edge::UMax,
                },
                b: EdgeRef {
                    patch: 1,
                    edge: Edge::UMin,
                },
                reverse: false,
                order: 0,
                widths: [1., 1.],
            }],
        )
        .unwrap();
        let locks = [
            lock(&n, 0, 0, 0),
            lock(&n, 0, 0, 1),
            lock(&n, 1, 0, 0),
            lock(&n, 1, 1, 0),
            lock(&n, 1, 0, 1),
            lock(&n, 1, 1, 1),
        ];
        let candidate = n
            .propose_fixed_poles_preserving_axes(&locks, [0, 1])
            .unwrap();
        for (a, b) in n.surfaces().iter().zip(&candidate.surfaces) {
            for (p, q) in a.poles().iter().zip(b.poles()) {
                assert_eq!([p[0], p[1]], [q[0], q[1]]);
            }
        }
        assert_eq!(candidate.surfaces[0].poles()[1], [1., 0., 0.2]);
        let n = network(0.2);
        let locks = [
            lock(&n, 1, 0, 0),
            lock(&n, 1, 1, 0),
            lock(&n, 1, 0, 1),
            lock(&n, 1, 1, 1),
        ];
        assert!(n
            .propose_fixed_poles_preserving_axes(&locks, [0, 1])
            .is_err());
    }

    #[test]
    fn fully_fixed_rows_and_conflicting_duplicate_locks() {
        for gap in [0., 0.2] {
            let n = network(gap);
            let locks: Vec<_> = (0..2)
                .flat_map(|p| (0..2).flat_map(move |v| (0..2).map(move |u| (p, u, v))))
                .map(|(p, u, v)| lock(&n, p, u, v))
                .collect();
            if gap == 0. {
                assert_eq!(
                    n.propose_fixed_poles(&locks).unwrap().surfaces,
                    n.surfaces()
                );
            } else {
                assert_eq!(
                    n.propose_fixed_poles(&locks),
                    Err(NetworkError::Solve(SolveError::Infeasible))
                );
            }
        }
        let n = network(0.);
        let a = lock(&n, 0, 0, 0);
        let b = Edit::Pole {
            patch: 0,
            u: 0,
            v: 0,
            target: [0., 0., 0.1],
        };
        assert_eq!(
            n.propose_fixed_poles(&[a, b]),
            Err(NetworkError::Solve(SolveError::Infeasible))
        );
    }
}
