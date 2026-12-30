//! Local native rolling-ball contact continuation on original untrimmed supports.
//! A successful station is a pointwise equal-center solution, not a certified
//! entire spine, trimmed blend, or globally unique result.
use crate::{nurbs::Surface, Point};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ContactError {
    InvalidInput,
    SingularSurface,
    FocalOrReversed,
    IllConditioned,
    NoConvergence,
}

#[derive(Clone, Copy, Debug)]
pub struct ContactRequest<'a> {
    /// Signed radii relative to each chart's u-cross-v normal.
    pub signed_radii: [f64; 2],
    /// Fixed native chart coordinate index: left u/v then right u/v.
    pub gauge: usize,
    pub seed: [f64; 4],
    pub stations: &'a [f64],
    /// Maximum dimensionless movement of any coordinate per station.
    pub max_chart_step: f64,
}
#[derive(Clone, Debug)]
pub struct ContactStation {
    pub parameters: [f64; 4],
    pub center: Point,
    pub points: [Point; 2],
    pub normals: [Point; 2],
    pub center_gap_mm: f64,
}
#[derive(Clone, Debug)]
pub struct ContactTrace {
    sources: [Surface; 2],
    radii: [f64; 2],
    contacts: Vec<ContactStation>,
}
impl ContactTrace {
    pub fn matches_sources(&self, a: &Surface, b: &Surface) -> bool {
        self.sources[0] == *a && self.sources[1] == *b
    }
    pub fn contacts(&self) -> &[ContactStation] {
        &self.contacts
    }
    pub fn signed_radii(&self) -> [f64; 2] {
        self.radii
    }
}
fn add(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|i| a[i] - b[i])
}
fn mul(a: Point, s: f64) -> Point {
    a.map(|x| x * s)
}
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn len(a: Point) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
struct OffsetJet {
    p: Point,
    n: Point,
    c: Point,
    du: Point,
    dv: Point,
}
fn offset(s: &Surface, u: f64, v: f64, r: f64) -> Result<OffsetJet, ContactError> {
    let j = s
        .jet_ordered(u, v, 2)
        .map_err(|_| ContactError::SingularSurface)?;
    let a = j[1][0];
    let b = j[0][1];
    let q = cross(a, b);
    let l = len(q);
    if !l.is_finite() || l <= 1e-12 * len(a) * len(b) || l == 0.0 {
        return Err(ContactError::SingularSurface);
    }
    let n = mul(q, 1. / l);
    let qu = add(cross(j[2][0], b), cross(a, j[1][1]));
    let qv = add(cross(j[1][1], b), cross(a, j[0][2]));
    let normal_delta = |dq| mul(sub(dq, mul(n, dot(n, dq))), 1. / l);
    let du = add(a, mul(normal_delta(qu), r));
    let dv = add(b, mul(normal_delta(qv), r));
    // Positive definite original-first-form paired with the offset Jacobian:
    // rejects either signed focal crossing, including two simultaneously flipped directions.
    let h00 = dot(a, du) / (len(a) * len(a));
    let h11 = dot(b, dv) / (len(b) * len(b));
    let h01 = dot(a, dv) / (len(a) * len(b));
    let h10 = dot(b, du) / (len(a) * len(b));
    if !h00.is_finite()
        || !h11.is_finite()
        || !h01.is_finite()
        || !h10.is_finite()
        || h00 <= 1e-10
        || h11 <= 1e-10
        || h00 * h11 - h01 * h10 <= 1e-10
    {
        return Err(ContactError::FocalOrReversed);
    }
    let p = j[0][0];
    Ok(OffsetJet {
        p,
        n,
        c: add(p, mul(n, r)),
        du,
        dv,
    })
}
fn solve(cols: [Point; 3], rhs: Point) -> Result<Point, ContactError> {
    // Normalize columns before Gaussian elimination; pivot floor is dimensionless.
    let lengths = cols.map(len);
    if lengths.iter().any(|x| !x.is_finite() || *x <= 1e-14) {
        return Err(ContactError::IllConditioned);
    }
    let mut a: [[f64; 4]; 3] = std::array::from_fn(|i| {
        [
            cols[0][i] / lengths[0],
            cols[1][i] / lengths[1],
            cols[2][i] / lengths[2],
            rhs[i],
        ]
    });
    for k in 0..3 {
        let pivot = (k..3)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .unwrap();
        a.swap(k, pivot);
        let p = a[k][k];
        if !p.is_finite() || p.abs() < 1e-9 {
            return Err(ContactError::IllConditioned);
        }
        for v in &mut a[k][k..] {
            *v /= p;
        }
        let row = a[k];
        for (i, values) in a.iter_mut().enumerate() {
            if i != k {
                let c = values[k];
                for j in k..4 {
                    values[j] -= c * row[j];
                }
            }
        }
    }
    let r = std::array::from_fn(|i| a[i][3] / lengths[i]);
    if r.iter().any(|x| !x.is_finite()) {
        Err(ContactError::IllConditioned)
    } else {
        Ok(r)
    }
}
/// Seeded local continuation solving S1+r1*n1=S2+r2*n2 at explicit native gauge stations.
/// All coordinates, derivatives and signed normals come from the original surfaces.
pub fn trace_rolling_ball_contacts(
    a: &Surface,
    b: &Surface,
    r: ContactRequest<'_>,
) -> Result<ContactTrace, ContactError> {
    if r.gauge >= 4
        || r.stations.is_empty()
        || r.stations.len() > 1024
        || !r.max_chart_step.is_finite()
        || r.max_chart_step <= 0.
        || r.max_chart_step > 1.
        || r.signed_radii.iter().any(|x| !x.is_finite() || *x == 0.)
        || r.signed_radii[0].abs() != r.signed_radii[1].abs()
    {
        return Err(ContactError::InvalidInput);
    }
    let (au, av) = a.axes();
    let (bu, bv) = b.axes();
    let domains = [au.domain(), av.domain(), bu.domain(), bv.domain()];
    let span = domains.map(|d| d[1] - d[0]);
    let valid = |x: [f64; 4]| {
        (0..4).all(|i| x[i].is_finite() && (domains[i][0]..=domains[i][1]).contains(&x[i]))
    };
    if !valid(r.seed)
        || r.stations
            .iter()
            .any(|x| !x.is_finite() || !(domains[r.gauge][0]..=domains[r.gauge][1]).contains(x))
    {
        return Err(ContactError::InvalidInput);
    }
    // No reversed or repeated gauge sequence: each is an ordered local continuation step.
    if r.stations.windows(2).any(|w| w[0] == w[1])
        || r.stations
            .windows(3)
            .any(|w| (w[1] - w[0]).signum() != (w[2] - w[1]).signum())
    {
        return Err(ContactError::InvalidInput);
    }
    let free: Vec<_> = (0..4).filter(|i| *i != r.gauge).collect();
    let jets = |x: [f64; 4]| -> Result<[OffsetJet; 2], ContactError> {
        Ok([
            offset(a, x[0], x[1], r.signed_radii[0])?,
            offset(b, x[2], x[3], r.signed_radii[1])?,
        ])
    };
    let mut last = r.seed;
    let mut contacts = Vec::with_capacity(r.stations.len());
    for &t in r.stations {
        let mut x = last;
        x[r.gauge] = t;
        let bounded = |y: [f64; 4]| {
            valid(y) && (0..4).all(|i| (y[i] - last[i]).abs() <= r.max_chart_step * span[i])
        };
        if !bounded(x) {
            return Err(ContactError::NoConvergence);
        }
        let mut done = None;
        for _ in 0..32 {
            let [l, h] = jets(x)?;
            let residual = sub(l.c, h.c);
            let columns = [l.du, l.dv, mul(h.du, -1.), mul(h.dv, -1.)];
            let delta = solve(
                std::array::from_fn(|i| mul(columns[free[i]], span[free[i]])),
                mul(residual, -1.),
            )?;
            if len(residual) <= 1e-9 {
                done = Some(ContactStation {
                    parameters: x,
                    center: mul(add(l.c, h.c), 0.5),
                    points: [l.p, h.p],
                    normals: [l.n, h.n],
                    center_gap_mm: len(residual),
                });
                break;
            }
            let mut accepted = None;
            for k in 0..16 {
                let mut y = x;
                let scale = 0.5_f64.powi(k);
                for i in 0..3 {
                    y[free[i]] += delta[i] * span[free[i]] * scale;
                }
                if bounded(y) {
                    if let Ok([ll, hh]) = jets(y) {
                        if len(sub(ll.c, hh.c)) < len(residual) {
                            accepted = Some(y);
                            break;
                        }
                    }
                }
            }
            x = accepted.ok_or(ContactError::NoConvergence)?;
        }
        let station = done.ok_or(ContactError::NoConvergence)?;
        last = station.parameters;
        contacts.push(station);
    }
    Ok(ContactTrace {
        sources: [a.clone(), b.clone()],
        radii: r.signed_radii,
        contacts,
    })
}

/// Variable positive C1 radius law over the selected original native gauge.
#[derive(Clone, Copy, Debug)]
pub struct VariableContactRequest<'a> {
    pub law: &'a crate::variable_blend::VariableRadiusLaw,
    /// Exactly +1 or -1 relative to the original chart normal.
    pub normal_signs: [f64; 2],
    pub gauge: usize,
    pub seed: [f64; 4],
    pub stations: &'a [f64],
    pub max_chart_step: f64,
}

#[derive(Clone, Debug)]
pub struct VariableContactStation {
    pub contact: ContactStation,
    pub radius: f64,
    pub radius_derivative: f64,
    /// Derivatives with respect to native gauge, not normalized chart.
    pub parameter_derivatives: [f64; 4],
    pub center_derivative: Point,
}

#[derive(Clone, Debug)]
pub struct VariableContactTrace {
    sources: [Surface; 2],
    law: crate::variable_blend::VariableRadiusLaw,
    signs: [f64; 2],
    gauge: usize,
    max_chart_step: f64,
    contacts: Vec<VariableContactStation>,
}
impl VariableContactTrace {
    pub fn matches_sources(&self, a: &Surface, b: &Surface) -> bool {
        self.sources[0] == *a && self.sources[1] == *b
    }
    pub fn contacts(&self) -> &[VariableContactStation] {
        &self.contacts
    }
    pub fn normal_signs(&self) -> [f64; 2] {
        self.signs
    }
    pub fn gauge(&self) -> usize {
        self.gauge
    }
    /// Replay at an interior native gauge value using cubic-Hermite chart
    /// prediction, then correct on the immutable originals. This is a local
    /// evaluation, not an interval certificate or a global uniqueness proof.
    pub fn evaluate_at(&self, t: f64) -> Result<VariableContactStation, ContactError> {
        if !t.is_finite() {
            return Err(ContactError::InvalidInput);
        }
        if let Some(c) = self
            .contacts
            .iter()
            .find(|c| c.contact.parameters[self.gauge] == t)
        {
            return Ok(c.clone());
        }
        let pair = self
            .contacts
            .windows(2)
            .find(|w| {
                let a = w[0].contact.parameters[self.gauge];
                let b = w[1].contact.parameters[self.gauge];
                t > a.min(b) && t < a.max(b)
            })
            .ok_or(ContactError::InvalidInput)?;
        let a = pair[0].contact.parameters;
        let b = pair[1].contact.parameters;
        let dt = b[self.gauge] - a[self.gauge];
        let q = (t - a[self.gauge]) / dt;
        let q2 = q * q;
        let q3 = q2 * q;
        let seed = std::array::from_fn(|k| {
            (2. * q3 - 3. * q2 + 1.) * a[k]
                + (q3 - 2. * q2 + q) * dt * pair[0].parameter_derivatives[k]
                + (-2. * q3 + 3. * q2) * b[k]
                + (q3 - q2) * dt * pair[1].parameter_derivatives[k]
        });
        let request = VariableContactRequest {
            law: &self.law,
            normal_signs: self.signs,
            gauge: self.gauge,
            seed: a,
            stations: &[],
            max_chart_step: self.max_chart_step,
        };
        variable_station(&self.sources[0], &self.sources[1], &request, a, seed, t)
    }
}

fn variable_station(
    a: &Surface,
    b: &Surface,
    r: &VariableContactRequest<'_>,
    last: [f64; 4],
    mut x: [f64; 4],
    t: f64,
) -> Result<VariableContactStation, ContactError> {
    let [radius, rate] = r
        .law
        .radius_jet(t)
        .map_err(|_| ContactError::InvalidInput)?;
    let radii = r.normal_signs.map(|s| s * radius);
    let (au, av) = a.axes();
    let (bu, bv) = b.axes();
    let domains = [au.domain(), av.domain(), bu.domain(), bv.domain()];
    let span = domains.map(|d| d[1] - d[0]);
    let bounded = |y: [f64; 4]| {
        (0..4).all(|i| {
            y[i].is_finite()
                && (domains[i][0]..=domains[i][1]).contains(&y[i])
                && (y[i] - last[i]).abs() <= r.max_chart_step * span[i]
        })
    };
    let free: Vec<_> = (0..4).filter(|i| *i != r.gauge).collect();
    let jets = |x: [f64; 4]| -> Result<[OffsetJet; 2], ContactError> {
        Ok([
            offset(a, x[0], x[1], radii[0])?,
            offset(b, x[2], x[3], radii[1])?,
        ])
    };
    x[r.gauge] = t;
    // Fallback to the previous iterate when the predictor exits the trust box.
    if !bounded(x) {
        x = last;
        x[r.gauge] = t;
    }
    if !bounded(x) {
        return Err(ContactError::NoConvergence);
    }
    for _ in 0..32 {
        let [l, h] = jets(x)?;
        let residual = sub(l.c, h.c);
        let cols = [l.du, l.dv, mul(h.du, -1.), mul(h.dv, -1.)];
        let normalized = std::array::from_fn(|i| mul(cols[free[i]], span[free[i]]));
        let delta = solve(normalized, mul(residual, -1.))?;
        if len(residual) <= 1e-9 {
            // F(x,r(t))=0, x_g=t. Include the actual radius-law derivative.
            let radius_term = mul(
                sub(mul(l.n, r.normal_signs[0]), mul(h.n, r.normal_signs[1])),
                rate,
            );
            let unknown = solve(normalized, mul(add(cols[r.gauge], radius_term), -1.))?;
            let mut dx = [0.; 4];
            dx[r.gauge] = 1.;
            for i in 0..3 {
                dx[free[i]] = unknown[i] * span[free[i]];
            }
            let left = add(
                add(mul(l.du, dx[0]), mul(l.dv, dx[1])),
                mul(l.n, r.normal_signs[0] * rate),
            );
            let right = add(
                add(mul(h.du, dx[2]), mul(h.dv, dx[3])),
                mul(h.n, r.normal_signs[1] * rate),
            );
            if !len(left).is_finite()
                || !len(right).is_finite()
                || len(sub(left, right)) > 1e-9 * (1. + len(left) + len(right))
            {
                return Err(ContactError::IllConditioned);
            }
            return Ok(VariableContactStation {
                contact: ContactStation {
                    parameters: x,
                    center: mul(add(l.c, h.c), 0.5),
                    points: [l.p, h.p],
                    normals: [l.n, h.n],
                    center_gap_mm: len(residual),
                },
                radius,
                radius_derivative: rate,
                parameter_derivatives: dx,
                center_derivative: mul(add(left, right), 0.5),
            });
        }
        let mut accepted = None;
        for k in 0..16 {
            let mut y = x;
            let scale = 0.5_f64.powi(k);
            for i in 0..3 {
                y[free[i]] += delta[i] * span[free[i]] * scale;
            }
            if bounded(y) {
                if let Ok([ll, hh]) = jets(y) {
                    if len(sub(ll.c, hh.c)) < len(residual) {
                        accepted = Some(y);
                        break;
                    }
                }
            }
        }
        x = accepted.ok_or(ContactError::NoConvergence)?;
    }
    Err(ContactError::NoConvergence)
}

/// Native predictor-corrector tracing with a continuously varying radius.
/// Stations and derivative replay are local evidence, not a certified spine.
pub fn trace_variable_rolling_ball_contacts(
    a: &Surface,
    b: &Surface,
    r: VariableContactRequest<'_>,
) -> Result<VariableContactTrace, ContactError> {
    if r.gauge >= 4
        || r.stations.len() < 2
        || r.stations.len() > 1024
        || r.normal_signs.iter().any(|x| x.abs() != 1.)
        || !r.max_chart_step.is_finite()
        || r.max_chart_step <= 0.
        || r.max_chart_step > 1.
    {
        return Err(ContactError::InvalidInput);
    }
    let (au, av) = a.axes();
    let (bu, bv) = b.axes();
    let domains = [au.domain(), av.domain(), bu.domain(), bv.domain()];
    let law_domain = r.law.domain();
    if !(0..4)
        .all(|i| r.seed[i].is_finite() && (domains[i][0]..=domains[i][1]).contains(&r.seed[i]))
        || r.stations.iter().any(|t| {
            !t.is_finite()
                || !(law_domain[0]..=law_domain[1]).contains(t)
                || !(domains[r.gauge][0]..=domains[r.gauge][1]).contains(t)
        })
        || r.stations.windows(2).any(|w| w[0] == w[1])
        || r.stations
            .windows(3)
            .any(|w| (w[1] - w[0]).signum() != (w[2] - w[1]).signum())
    {
        return Err(ContactError::InvalidInput);
    }
    let mut contacts: Vec<VariableContactStation> = Vec::with_capacity(r.stations.len());
    let mut last = r.seed;
    for &t in r.stations {
        let mut prediction = last;
        if let Some(prev) = contacts.last() {
            let dt = t - last[r.gauge];
            prediction = std::array::from_fn(|i| last[i] + dt * prev.parameter_derivatives[i]);
        }
        let contact = variable_station(a, b, &r, last, prediction, t)?;
        last = contact.contact.parameters;
        contacts.push(contact);
    }
    Ok(VariableContactTrace {
        sources: [a.clone(), b.clone()],
        law: r.law.clone(),
        signs: r.normal_signs,
        gauge: r.gauge,
        max_chart_step: r.max_chart_step,
        contacts,
    })
}
