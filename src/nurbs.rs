//! General clamped tensor-product NURBS evaluator (X0.3a).
//! Derivatives at interior knots are right-sided, at the final endpoint left-sided.
use crate::{Error, Jet, Point, CHOOSE};

#[derive(Clone, Debug, PartialEq)]
pub struct Axis {
    degree: usize,
    knots: Vec<f64>,
    count: usize,
}

impl Axis {
    /// Open clamped, nonperiodic knots. Degrees 1–12, at most 256 poles.
    pub fn new(degree: usize, knots: Vec<f64>) -> Result<Self, Error> {
        if !(1..=12).contains(&degree) || !knots.iter().all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        let count = knots
            .len()
            .checked_sub(degree + 1)
            .ok_or(Error::InvalidInput)?;
        if !(degree + 1..=256).contains(&count) || knots.windows(2).any(|w| w[0] > w[1]) {
            return Err(Error::InvalidInput);
        }
        let start = knots[degree];
        let end = knots[count];
        if start >= end
            || !(end - start).is_finite()
            || knots[..=degree].iter().any(|x| *x != start)
            || knots[count..].iter().any(|x| *x != end)
        {
            return Err(Error::InvalidInput);
        }
        let mut previous = start;
        let mut multiplicity = 0;
        for &k in &knots[degree + 1..count] {
            if k <= start || k >= end {
                return Err(Error::InvalidInput);
            }
            if k == previous {
                multiplicity += 1;
            } else {
                multiplicity = 1;
                previous = k;
            }
            if multiplicity > degree {
                return Err(Error::InvalidInput);
            }
        }
        Ok(Self {
            degree,
            knots,
            count,
        })
    }

    pub fn degree(&self) -> usize {
        self.degree
    }

    pub fn knots(&self) -> &[f64] {
        &self.knots
    }

    pub fn pole_count(&self) -> usize {
        self.count
    }

    pub fn domain(&self) -> [f64; 2] {
        [self.knots[self.degree], self.knots[self.count]]
    }

    // Cox–de Boor recursion for the basis and its first three derivatives.
    // A single nonzero degree-zero span gives the desired one-sided limit.
    pub(crate) fn basis_jet(&self, t: f64) -> Result<Vec<[f64; 4]>, Error> {
        self.basis_derivatives(t, 3)
    }

    /// Evaluate only the requested basis derivative order (0–3).
    /// Entries above that order are zero. Native knot side convention is unchanged.
    pub fn basis_derivatives(&self, t: f64, order: usize) -> Result<Vec<[f64; 4]>, Error> {
        let (first, active) = self.active_basis(t, order)?;
        let mut dense = vec![[0.0; 4]; self.count];
        dense[first..first + self.degree + 1].copy_from_slice(&active[..=self.degree]);
        Ok(dense)
    }

    // Only p+1 basis functions have support at a selected one-sided span.
    // One extra zero sentinel represents the recursion neighbour at span+1.
    fn active_basis(&self, t: f64, order: usize) -> Result<(usize, [[f64; 4]; 14]), Error> {
        if order > 3 {
            return Err(Error::InvalidInput);
        }
        let [start, end] = self.domain();
        if !(start..=end).contains(&t) {
            return Err(Error::InvalidInput);
        }
        let span = if t == end {
            self.count - 1
        } else {
            self.knots.partition_point(|k| *k <= t) - 1
        };
        let first = span - self.degree;
        let mut old = [[0.0; 4]; 14];
        old[self.degree][0] = 1.0;
        for degree in 1..=self.degree {
            let mut next = [[0.0; 4]; 14];
            for (offset, dest) in next
                .iter_mut()
                .enumerate()
                .take(self.degree + 1)
                .skip(self.degree - degree)
            {
                let i = first + offset;
                let a = self.knots[i + degree] - self.knots[i];
                let b = self.knots[i + degree + 1] - self.knots[i + 1];
                if a > 0.0 && old[offset][0] != 0.0 {
                    dest[0] += ((t - self.knots[i]) / a) * old[offset][0];
                }
                if b > 0.0 && old[offset + 1][0] != 0.0 {
                    dest[0] += ((self.knots[i + degree + 1] - t) / b) * old[offset + 1][0];
                }
                for (order, value) in dest.iter_mut().enumerate().take(order + 1).skip(1) {
                    if order > degree {
                        break;
                    }
                    if a > 0.0 && old[offset][order - 1] != 0.0 {
                        *value += (degree as f64 / a) * old[offset][order - 1];
                    }
                    if b > 0.0 && old[offset + 1][order - 1] != 0.0 {
                        *value -= (degree as f64 / b) * old[offset + 1][order - 1];
                    }
                }
            }
            old = next;
        }
        if !old.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        Ok((first, old))
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Surface {
    u: Axis,
    v: Axis,
    poles: Vec<Point>,
    weights: Vec<f64>,
    unit_weights: bool,
}

impl Surface {
    /// Flat row-major [v][u] control net in mm. Strictly positive weights.
    pub fn new(u: Axis, v: Axis, poles: Vec<Point>, weights: Vec<f64>) -> Result<Self, Error> {
        let count = u.count * v.count;
        if poles.len() != count
            || weights.len() != count
            || !poles.iter().flatten().all(|x| x.is_finite())
            || !weights.iter().all(|w| w.is_finite() && *w > 0.0)
        {
            return Err(Error::InvalidInput);
        }
        let max = weights.iter().copied().fold(0.0_f64, f64::max);
        let weights: Vec<f64> = weights.into_iter().map(|w| w / max).collect();
        if weights.iter().any(|w| *w < 1e-12) {
            return Err(Error::InvalidInput);
        }
        Ok(Self {
            u,
            v,
            poles,
            unit_weights: weights.iter().all(|&w| w == 1.0),
            weights,
        })
    }

    pub fn axes(&self) -> (&Axis, &Axis) {
        (&self.u, &self.v)
    }

    pub fn poles(&self) -> &[Point] {
        &self.poles
    }

    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// Mixed parametric derivatives of total order <= 3 in the original knot domains.
    pub fn jet(&self, u: f64, v: f64) -> Result<Jet, Error> {
        self.jet_ordered(u, v, 3)
    }

    /// Native surface derivatives through the requested total order.
    /// Higher derivatives are not computed; their entries are zero.
    pub fn jet_ordered(&self, u: f64, v: f64, order: usize) -> Result<Jet, Error> {
        let (first_u, bu) = self.u.active_basis(u, order)?;
        let (first_v, bv) = self.v.active_basis(v, order)?;
        let bu = &bu[..=self.u.degree];
        let bv = &bv[..=self.v.degree];
        let mut h = [[[0.0; 4]; 4]; 4];
        for (a, row) in h.iter_mut().enumerate().take(order + 1) {
            for (b, entry) in row.iter_mut().enumerate().take(order + 1 - a) {
                for (j, v_basis) in bv.iter().enumerate() {
                    if v_basis[b] == 0.0 {
                        continue;
                    }
                    for (i, u_basis) in bu.iter().enumerate() {
                        if u_basis[a] == 0.0 {
                            continue;
                        }
                        let k = (first_v + j) * self.u.count + first_u + i;
                        let f = u_basis[a] * v_basis[b] * self.weights[k];
                        for (sum, coord) in entry.iter_mut().zip(self.poles[k]) {
                            *sum += f * coord;
                        }
                        entry[3] += f;
                    }
                }
            }
        }
        // With unit weights the denominator is identically one by the
        // partition of unity. Do not turn roundoff in its derivatives into
        // fictitious rational derivatives or normalized hard constraints.
        if self.unit_weights {
            for (a, row) in h.iter_mut().enumerate().take(order + 1) {
                for (b, entry) in row.iter_mut().enumerate().take(order + 1 - a) {
                    entry[3] = if a + b == 0 { 1.0 } else { 0.0 };
                }
            }
        }
        let w = h[0][0][3];
        if !w.is_finite() || w <= 0.0 {
            return Err(Error::Singular);
        }
        let mut out = [[[0.0; 3]; 4]; 4];
        for total in 0..=order {
            for a in 0..=total {
                let b = total - a;
                let mut p = [h[a][b][0], h[a][b][1], h[a][b][2]];
                for (i, row) in h.iter().enumerate().take(a + 1) {
                    for (j, value) in row.iter().enumerate().take(b + 1) {
                        if i + j == 0 {
                            continue;
                        }
                        let scale = CHOOSE[a][i] * CHOOSE[b][j] * value[3];
                        for (k, coord) in p.iter_mut().enumerate() {
                            *coord -= scale * out[a - i][b - j][k];
                        }
                    }
                }
                out[a][b] = p.map(|x| x / w);
            }
        }
        if !out.iter().flatten().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        Ok(out)
    }
}

/// Derivatives of a fixed-weight rational basis coefficient in native domains.
/// Multiplication by a pole displacement gives its exact contribution to the
/// surface jet. Index uses the surface's flat row-major control net.
#[derive(Clone, Debug, PartialEq)]
pub struct PoleSensitivity {
    pub index: usize,
    pub jet: [[f64; 4]; 4],
}

impl Surface {
    /// Sparse analytic Jacobian of the surface jet with respect to Euclidean
    /// poles. Knots and weights are held fixed. Total derivative order <= 3.
    pub fn pole_sensitivities(&self, u: f64, v: f64) -> Result<Vec<PoleSensitivity>, Error> {
        self.pole_sensitivities_ordered(u, v, 3)
    }

    /// Fixed-weight Jacobians through requested total derivative order only.
    pub fn pole_sensitivities_ordered(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<Vec<PoleSensitivity>, Error> {
        let (first_u, bu) = self.u.active_basis(u, order)?;
        let (first_v, bv) = self.v.active_basis(v, order)?;
        let bu = &bu[..=self.u.degree];
        let bv = &bv[..=self.v.degree];
        let mut denominator = [[0.0; 4]; 4];
        let mut terms = Vec::new();
        for (j, vb) in bv.iter().enumerate() {
            if vb.iter().all(|x| *x == 0.0) {
                continue;
            }
            for (i, ub) in bu.iter().enumerate() {
                if ub.iter().all(|x| *x == 0.0) {
                    continue;
                }
                let index = (first_v + j) * self.u.count + first_u + i;
                let mut weighted = [[0.0; 4]; 4];
                for (a, row) in weighted.iter_mut().enumerate().take(order + 1) {
                    for (b, value) in row.iter_mut().enumerate().take(order + 1 - a) {
                        *value = ub[a] * vb[b] * self.weights[index];
                        denominator[a][b] += *value;
                    }
                }
                if weighted.iter().flatten().any(|x| *x != 0.0) {
                    terms.push(PoleSensitivity {
                        index,
                        jet: weighted,
                    });
                }
            }
        }
        // The constant-weight case is exactly polynomial, not rational.
        if self.unit_weights {
            denominator = [[0.0; 4]; 4];
            denominator[0][0] = 1.0;
        }
        let w = denominator[0][0];
        if w <= 0.0 || !denominator.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        for term in &mut terms {
            let mut rational = [[0.0; 4]; 4];
            for total in 0..=order {
                for a in 0..=total {
                    let b = total - a;
                    let mut value = term.jet[a][b];
                    for (i, row) in denominator.iter().enumerate().take(a + 1) {
                        for (j, d) in row.iter().enumerate().take(b + 1) {
                            if i + j != 0 {
                                value -= CHOOSE[a][i] * CHOOSE[b][j] * d * rational[a - i][b - j];
                            }
                        }
                    }
                    rational[a][b] = value / w;
                }
            }
            if !rational.iter().flatten().all(|x| x.is_finite()) {
                return Err(Error::Singular);
            }
            term.jet = rational;
        }
        Ok(terms)
    }
}

impl Surface {
    /// Isolate simple intersections of a native isoparametric surface
    /// curve with a world-space plane. Returns brackets in the original
    /// varying parameter domain. Internally refine that axis into exact
    /// positive-weight Bezier spans; no tessellation or surface fitting.
    /// Contacts at knots/endpoints, coincident spans and unresolved
    /// tangencies fail closed. This is not full surface-plane tracing.
    pub fn isolate_iso_plane_crossings(
        &self,
        varying: crate::refine::Direction,
        fixed: f64,
        origin: Point,
        normal: Point,
    ) -> Result<Vec<[f64; 2]>, Error> {
        use crate::refine::{insert_knot, Direction};
        use crate::trim::UvCurve;
        if !origin.iter().chain(&normal).all(|x| x.is_finite()) {
            return Err(Error::InvalidInput);
        }
        let norm = crate::norm(normal);
        if !norm.is_finite() || norm <= 0.0 {
            return Err(Error::InvalidInput);
        }
        let n = normal.map(|x| x / norm);
        let signed = |p: Point| -> f64 {
            p.iter()
                .zip(origin)
                .zip(n)
                .map(|((&x, o), d)| (x - o) * d)
                .sum()
        };
        let along = |s: &Surface| match varying {
            Direction::U => s.axes().0.clone(),
            Direction::V => s.axes().1.clone(),
        };
        let axis = along(self);
        let degree = axis.degree();
        if degree > 3 {
            return Err(Error::InvalidInput);
        }
        let fixed_axis = match varying {
            Direction::U => &self.v,
            Direction::V => &self.u,
        };
        let basis = fixed_axis.basis_jet(fixed)?;
        let [start, end] = axis.domain();
        let mut interior: Vec<_> = axis
            .knots()
            .iter()
            .copied()
            .filter(|&x| x > start && x < end)
            .collect();
        interior.dedup();
        if interior.len() > 32 {
            return Err(Error::InvalidInput);
        }
        let mut refined = self.clone();
        for knot in interior {
            while along(&refined)
                .knots()
                .iter()
                .filter(|&&x| x == knot)
                .count()
                < degree
            {
                refined = insert_knot(&refined, varying, knot)?;
            }
        }
        let axis = along(&refined);
        let count = axis.pole_count();
        let mut poles = Vec::with_capacity(count);
        let mut weights = Vec::with_capacity(count);
        for i in 0..count {
            let mut numerator = 0.0;
            let mut denominator = 0.0;
            for (j, b) in basis.iter().enumerate() {
                let k = match varying {
                    Direction::U => j * refined.u.count + i,
                    Direction::V => i * refined.u.count + j,
                };
                let w = b[0] * refined.weights[k];
                numerator += w * signed(refined.poles[k]);
                denominator += w;
            }
            if !denominator.is_finite() || denominator <= 0.0 || !numerator.is_finite() {
                return Err(Error::Singular);
            }
            poles.push([0.0, numerator / denominator]);
            weights.push(denominator);
        }
        let mut hits = Vec::new();
        for span in degree..count {
            let lo = axis.knots()[span];
            let hi = axis.knots()[span + 1];
            if lo == hi {
                continue;
            }
            let range = span - degree..=span;
            let cell_axis = Axis::new(
                degree,
                vec![lo; degree + 1]
                    .into_iter()
                    .chain(vec![hi; degree + 1])
                    .collect(),
            )?;
            let curve = UvCurve::new(
                cell_axis,
                poles[range.clone()].to_vec(),
                weights[range].to_vec(),
            )?;
            for [a, b] in curve.isolate_bezier_line_crossings([0.0, 0.0], [1.0, 0.0])? {
                let native = [lo + (hi - lo) * a, lo + (hi - lo) * b];
                let value = |t| -> Result<f64, Error> {
                    let p = match varying {
                        Direction::U => self.jet(t, fixed)?[0][0],
                        Direction::V => self.jet(fixed, t)?[0][0],
                    };
                    Ok(signed(p))
                };
                let x = value(native[0])?;
                let y = value(native[1])?;
                if !x.is_finite()
                    || !y.is_finite()
                    || x == 0.0
                    || y == 0.0
                    || x.is_sign_positive() == y.is_sign_positive()
                {
                    return Err(Error::ConstraintViolation);
                }
                hits.push(native);
            }
        }
        Ok(hits)
    }
}

/// Exact native rational isoparametric curve, obtained by contracting
/// one tensor-product axis in homogeneous coordinates.
#[derive(Clone, Debug, PartialEq)]
pub struct IsoCurve {
    axis: Axis,
    poles: Vec<Point>,
    weights: Vec<f64>,
    unit_weights: bool,
}

impl IsoCurve {
    /// Construct a native nonperiodic rational 3D curve with a clamped
    /// axis and strictly positive weights. Also used by STEP translation.
    pub fn new(axis: Axis, poles: Vec<Point>, weights: Vec<f64>) -> Result<Self, Error> {
        if poles.len() != axis.pole_count()
            || weights.len() != poles.len()
            || !poles.iter().flatten().all(|x| x.is_finite())
            || !weights.iter().all(|w| w.is_finite() && *w > 0.0)
        {
            return Err(Error::InvalidInput);
        }
        let max = weights.iter().copied().fold(0.0_f64, f64::max);
        let weights: Vec<f64> = weights.into_iter().map(|w| w / max).collect();
        if weights.iter().any(|w| *w < 1e-12) {
            return Err(Error::InvalidInput);
        }
        Ok(Self {
            axis,
            poles,
            unit_weights: weights.iter().all(|&w| w == 1.0),
            weights,
        })
    }

    pub fn axis(&self) -> &Axis {
        &self.axis
    }
    pub fn poles(&self) -> &[Point] {
        &self.poles
    }
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    pub fn jet(&self, t: f64) -> Result<[Point; 4], Error> {
        self.jet_ordered(t, 3)
    }

    pub fn jet_ordered(&self, t: f64, order: usize) -> Result<[Point; 4], Error> {
        let (first, basis) = self.axis.active_basis(t, order)?;
        let mut h = [[0.0; 4]; 4];
        for (offset, b) in basis[..=self.axis.degree].iter().enumerate() {
            let k = first + offset;
            for (d, row) in h.iter_mut().enumerate().take(order + 1) {
                let f = b[d] * self.weights[k];
                if f == 0.0 {
                    continue;
                }
                for (x, p) in row.iter_mut().zip(self.poles[k]) {
                    *x += f * p;
                }
                row[3] += f;
            }
        }
        if self.unit_weights {
            for (d, row) in h.iter_mut().enumerate().take(order + 1) {
                row[3] = if d == 0 { 1.0 } else { 0.0 };
            }
        }
        let w = h[0][3];
        if !w.is_finite() || w <= 0.0 {
            return Err(Error::Singular);
        }
        let mut out = [[0.0; 3]; 4];
        for d in 0..=order {
            let mut p = [h[d][0], h[d][1], h[d][2]];
            for i in 1..=d {
                let factor = CHOOSE[d][i] * h[i][3];
                for (x, y) in p.iter_mut().zip(out[d - i]) {
                    *x -= factor * y;
                }
            }
            out[d] = p.map(|x| x / w);
        }
        if !out.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        Ok(out)
    }
}

impl Surface {
    /// Direction is the varying axis; fixed is a coordinate on the other
    /// axis. Preserve the original varying knots and degree exactly.
    pub fn iso_curve(
        &self,
        direction: crate::refine::Direction,
        fixed: f64,
    ) -> Result<IsoCurve, Error> {
        use crate::refine::Direction;
        let (axis, other) = match direction {
            Direction::U => (&self.u, &self.v),
            Direction::V => (&self.v, &self.u),
        };
        let basis = other.basis_derivatives(fixed, 0)?;
        let mut poles = Vec::with_capacity(axis.count);
        let mut weights = Vec::with_capacity(axis.count);
        for i in 0..axis.count {
            let mut q = [0.0; 3];
            let mut w = 0.0;
            for (j, b) in basis.iter().enumerate() {
                let k = match direction {
                    Direction::U => j * self.u.count + i,
                    Direction::V => i * self.u.count + j,
                };
                let f = b[0] * self.weights[k];
                for (x, p) in q.iter_mut().zip(self.poles[k]) {
                    *x += f * p;
                }
                w += f;
            }
            if !w.is_finite() || w <= 0.0 {
                return Err(Error::Singular);
            }
            let p = q.map(|x| x / w);
            if !p.iter().all(|x| x.is_finite()) {
                return Err(Error::Singular);
            }
            poles.push(p);
            weights.push(w);
        }
        let max = weights.iter().copied().fold(0.0_f64, f64::max);
        for w in &mut weights {
            *w /= max;
        }
        if weights.iter().any(|x| !x.is_finite() || *x < 1e-12) {
            return Err(Error::Singular);
        }
        Ok(IsoCurve {
            axis: axis.clone(),
            poles,
            unit_weights: weights.iter().all(|&w| w == 1.0),
            weights,
        })
    }
}
