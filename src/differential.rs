//! Intrinsic differential measurements from an exact surface jet.
//! Units: mm, inverse mm, inverse mm squared. Normal orientation follows Su x Sv.
use crate::{cross, distance, norm, Error, Jet, Point};

type Matrix = [[f64; 3]; 3];
type Tensor = [[[f64; 3]; 3]; 3];

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Differential {
    pub normal: Point,
    pub principal: [f64; 2],
    pub mean: f64,
    pub gaussian: f64,
    pub curvature_gradient_norm: f64,
    /// Second fundamental form embedded in world coordinates.
    pub shape_operator: Matrix,
    /// Covariant derivative of the second fundamental form in world coordinates.
    pub curvature_gradient: Tensor,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NormalAlignment {
    Same,
    Opposite,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SeamReport {
    pub position_gap_mm: f64,
    pub normal_angle_deg: f64,
    pub shape_operator_gap: f64,
    pub curvature_gradient_gap: f64,
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

fn second(j: &Jet, a: [f64; 2], b: [f64; 2]) -> Point {
    std::array::from_fn(|xyz| {
        a[0] * b[0] * j[2][0][xyz]
            + (a[0] * b[1] + a[1] * b[0]) * j[1][1][xyz]
            + a[1] * b[1] * j[0][2][xyz]
    })
}

fn third(j: &Jet, a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Point {
    std::array::from_fn(|xyz| {
        let mut sum = 0.0;
        for (i, x) in a.iter().enumerate() {
            for (k, y) in b.iter().enumerate() {
                for (l, z) in c.iter().enumerate() {
                    let dv = i + k + l;
                    sum += x * y * z * j[3 - dv][dv][xyz];
                }
            }
        }
        sum
    })
}

/// Use a locally orthonormal tangent frame to avoid treating parameter speed as curvature.
/// The third-order tensor is the covariant derivative of the second fundamental form.
pub fn analyze(jet: &Jet) -> Result<Differential, Error> {
    analyze_through(jet, 3)
}

fn finite_through(jet: &Jet, order: usize) -> bool {
    order <= 3
        && jet.iter().enumerate().take(order + 1).all(|(a, row)| {
            row.iter()
                .take(order + 1 - a)
                .flatten()
                .all(|x| x.is_finite())
        })
}

fn analyze_through(jet: &Jet, order: usize) -> Result<Differential, Error> {
    if !finite_through(jet, order) {
        return Err(Error::InvalidInput);
    }
    let u = jet[1][0];
    let v = jet[0][1];
    let lu = norm(u);
    let lv = norm(v);
    if !lu.is_finite() || !lv.is_finite() || lu <= 0.0 || lv <= 0.0 {
        return Err(Error::Singular);
    }
    let e = u.map(|x| x / lu);
    let v_unit = v.map(|x| x / lv);
    let n_raw = cross(e, v_unit);
    let sine = norm(n_raw);
    if !sine.is_finite() || sine < 1e-10 {
        return Err(Error::Singular);
    }
    let normal = n_raw.map(|x| x / sine);
    let f = cross(normal, e);
    let projection = dot(e, v_unit);
    let coefficients = [
        [1.0 / lu, 0.0],
        [-projection / (lu * sine), 1.0 / (lv * sine)],
    ];
    let frame = [e, f];
    let d2: [[Point; 2]; 2] = std::array::from_fn(|i| {
        std::array::from_fn(|j| second(jet, coefficients[i], coefficients[j]))
    });
    let h: [[f64; 2]; 2] = std::array::from_fn(|i| std::array::from_fn(|j| dot(normal, d2[i][j])));
    let gamma: [[[f64; 2]; 2]; 2] = std::array::from_fn(|i| {
        std::array::from_fn(|j| std::array::from_fn(|k| dot(frame[k], d2[i][j])))
    });
    let cov: [[[f64; 2]; 2]; 2] = if order == 3 {
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                std::array::from_fn(|k| {
                    let mut value = dot(
                        normal,
                        third(jet, coefficients[i], coefficients[j], coefficients[k]),
                    );
                    for l in 0..2 {
                        value -= gamma[i][j][l] * h[k][l]
                            + gamma[i][k][l] * h[j][l]
                            + gamma[j][k][l] * h[i][l];
                    }
                    value
                })
            })
        })
    } else {
        [[[0.0; 2]; 2]; 2]
    };
    let shape_operator: Matrix = std::array::from_fn(|x| {
        std::array::from_fn(|y| {
            h.iter()
                .enumerate()
                .map(|(i, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(j, a)| a * frame[i][x] * frame[j][y])
                        .sum::<f64>()
                })
                .sum()
        })
    });
    let curvature_gradient: Tensor = std::array::from_fn(|x| {
        std::array::from_fn(|y| {
            std::array::from_fn(|z| {
                cov.iter()
                    .enumerate()
                    .map(|(i, plane)| {
                        plane
                            .iter()
                            .enumerate()
                            .map(|(j, row)| {
                                row.iter()
                                    .enumerate()
                                    .map(|(k, value)| {
                                        value * frame[i][x] * frame[j][y] * frame[k][z]
                                    })
                                    .sum::<f64>()
                            })
                            .sum::<f64>()
                    })
                    .sum()
            })
        })
    });
    let mean = 0.5 * h[0][0] + 0.5 * h[1][1];
    let radius = (0.5 * h[0][0] - 0.5 * h[1][1]).hypot(h[0][1]);
    let principal = [mean - radius, mean + radius];
    let gaussian = h[0][0] * h[1][1] - h[0][1] * h[1][0];
    let curvature_gradient_norm = cov
        .iter()
        .flatten()
        .flatten()
        .fold(0.0_f64, |a, b| a.hypot(*b));
    if !principal
        .iter()
        .chain([mean, gaussian, curvature_gradient_norm].iter())
        .all(|x| x.is_finite())
        || !shape_operator.iter().flatten().all(|x| x.is_finite())
        || !curvature_gradient
            .iter()
            .flatten()
            .flatten()
            .all(|x| x.is_finite())
    {
        return Err(Error::Singular);
    }
    Ok(Differential {
        normal,
        principal,
        mean,
        gaussian,
        curvature_gradient_norm,
        shape_operator,
        curvature_gradient,
    })
}

/// Compare corresponding points in the same world frame, with explicit normal orientation.
/// These local residuals do not certify an entire seam or its parameter correspondence.
pub fn compare(a: &Jet, b: &Jet, alignment: NormalAlignment) -> Result<SeamReport, Error> {
    let x = analyze(a)?;
    let y = analyze(b)?;
    let sign = if alignment == NormalAlignment::Same {
        1.0
    } else {
        -1.0
    };
    let aligned = y.normal.map(|n| n * sign);
    let normal_angle_deg = norm(cross(x.normal, aligned))
        .atan2(dot(x.normal, aligned))
        .to_degrees();
    let shape_operator_gap = x
        .shape_operator
        .iter()
        .flatten()
        .zip(y.shape_operator.iter().flatten())
        .fold(0.0_f64, |n, (a, b)| n.hypot(a - sign * b));
    let curvature_gradient_gap = x
        .curvature_gradient
        .iter()
        .flatten()
        .flatten()
        .zip(y.curvature_gradient.iter().flatten().flatten())
        .fold(0.0_f64, |n, (a, b)| n.hypot(a - sign * b));
    let position_gap_mm = distance(a[0][0], b[0][0]);
    if ![
        position_gap_mm,
        normal_angle_deg,
        shape_operator_gap,
        curvature_gradient_gap,
    ]
    .iter()
    .all(|v| v.is_finite())
    {
        return Err(Error::Singular);
    }
    Ok(SeamReport {
        position_gap_mm,
        normal_angle_deg,
        shape_operator_gap,
        curvature_gradient_gap,
    })
}

/// Local derivatives of a two-dimensional reparameterization from A to B.
/// Indexed by derivative orders in A's native parameters, then B's coordinate.
/// The constant entry is zero: the jets already specify their evaluation points.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalMap {
    pub derivatives: [[[f64; 2]; 4]; 4],
    pub determinant: f64,
    pub max_residual: f64,
}

/// Recover a regular local map (including tangential shear) from corresponding
/// surface jets, through the requested order 1, 2 or 3. This is a pointwise
/// numerical test, not a whole-edge correspondence or a surface repair.
pub fn infer_local_map(a: &Jet, b: &Jet, order: usize) -> Result<LocalMap, Error> {
    const TOL: f64 = 1e-8;
    if !(1..=3).contains(&order) || ![a, b].iter().all(|j| finite_through(j, order)) {
        return Err(Error::InvalidInput);
    }
    let gap = distance(a[0][0], b[0][0]);
    if !gap.is_finite() || gap > TOL {
        return Err(Error::ConstraintViolation);
    }
    let regular_frame = |jet: &Jet| {
        let u = jet[1][0];
        let v = jet[0][1];
        let lu = norm(u);
        let lv = norm(v);
        if !lu.is_finite() || !lv.is_finite() || lu <= 0.0 || lv <= 0.0 {
            return Err(Error::Singular);
        }
        let e = u.map(|x| x / lu);
        let v_unit = v.map(|x| x / lv);
        let n = cross(e, v_unit);
        let sine = norm(n);
        if !sine.is_finite() || sine < 1e-10 {
            return Err(Error::Singular);
        }
        let f = cross(n.map(|x| x / sine), e);
        Ok((e, f, lu, lv, sine, dot(e, v_unit)))
    };
    regular_frame(a)?;
    let (e, f, lu, lv, sine, cosine) = regular_frame(b)?;
    let mut map = LocalMap {
        derivatives: [[[0.0; 2]; 4]; 4],
        determinant: 0.0,
        max_residual: gap,
    };
    for total in 1..=order {
        for du in 0..=total {
            let dv = total - du;
            let directions = [
                usize::from(du == 0),
                usize::from(du < 2),
                usize::from(du < 3),
            ];
            let first = |i: usize| map.derivatives[1 - i][i];
            let pair = |i: usize, j: usize| map.derivatives[2 - i - j][i + j];
            let [i, j, k] = directions;
            let lower = match total {
                1 => [0.0; 3],
                2 => second(b, first(i), first(j)),
                3 => {
                    let cubic = third(b, first(i), first(j), first(k));
                    let x = second(b, pair(i, j), first(k));
                    let y = second(b, pair(i, k), first(j));
                    let z = second(b, pair(j, k), first(i));
                    std::array::from_fn(|q| cubic[q] + x[q] + y[q] + z[q])
                }
                _ => return Err(Error::InvalidInput),
            };
            let remainder: Point = std::array::from_fn(|q| a[du][dv][q] - lower[q]);
            // Solve the tangential two-column system in an orthonormal frame,
            // not via normal equations. Reject an unmatched normal component.
            let v_scaled = dot(remainder, f) / sine;
            let coefficients = [(dot(remainder, e) - cosine * v_scaled) / lu, v_scaled / lv];
            if !coefficients.iter().all(|x| x.is_finite()) {
                return Err(Error::Singular);
            }
            let matched = std::array::from_fn(|q| {
                b[1][0][q] * coefficients[0] + b[0][1][q] * coefficients[1]
            });
            let residual = distance(remainder, matched);
            if !residual.is_finite() || residual > TOL {
                return Err(Error::ConstraintViolation);
            }
            map.derivatives[du][dv] = coefficients;
            map.max_residual = map.max_residual.max(residual);
        }
    }
    let x = map.derivatives[1][0];
    let y = map.derivatives[0][1];
    map.determinant = x[0] * y[1] - x[1] * y[0];
    let scale = x[0].hypot(x[1]) * y[0].hypot(y[1]);
    if !map.determinant.is_finite()
        || !scale.is_finite()
        || scale <= 0.0
        || map.determinant.abs() / scale < 1e-10
    {
        return Err(Error::Singular);
    }
    Ok(map)
}

/// Sufficient projected-normal lower bound on a polynomial tensor-product
/// surface. All derivative-control-vector pairs are checked, including
/// pairs from different knot spans. This conservative floating-point test
/// does not certify injectivity, rational surfaces or arbitrary regularity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NormalCertificate {
    pub lower_bound: f64,
    pub pairs: usize,
}

pub fn certify_projected_normal(
    surface: &crate::nurbs::Surface,
    direction: Point,
) -> Result<NormalCertificate, Error> {
    if surface.weights().iter().any(|w| *w != 1.0) {
        return Err(Error::InvalidInput);
    }
    let scale = norm(direction);
    if !scale.is_finite() || scale <= 0.0 {
        return Err(Error::InvalidInput);
    }
    let axis = direction.map(|x| x / scale);
    let (u, v) = surface.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let count_u = (nu - 1) * nv;
    let count_v = nu * (nv - 1);
    let pairs = count_u.checked_mul(count_v).ok_or(Error::InvalidInput)?;
    if pairs > 65_536 {
        return Err(Error::InvalidInput);
    }
    let mut du = Vec::with_capacity(count_u);
    let mut dv = Vec::with_capacity(count_v);
    let poles = surface.poles();
    for j in 0..nv {
        for i in 0..nu - 1 {
            let extent = u.knots()[i + u.degree() + 1] - u.knots()[i + 1];
            if extent <= 0.0 || !extent.is_finite() {
                return Err(Error::Singular);
            }
            du.push(std::array::from_fn(|k| {
                u.degree() as f64 * (poles[j * nu + i + 1][k] - poles[j * nu + i][k]) / extent
            }));
        }
    }
    for j in 0..nv - 1 {
        for i in 0..nu {
            let extent = v.knots()[j + v.degree() + 1] - v.knots()[j + 1];
            if extent <= 0.0 || !extent.is_finite() {
                return Err(Error::Singular);
            }
            dv.push(std::array::from_fn(|k| {
                v.degree() as f64 * (poles[(j + 1) * nu + i][k] - poles[j * nu + i][k]) / extent
            }));
        }
    }
    let mut lower = f64::INFINITY;
    for &a in &du {
        for &b in &dv {
            let projected = dot(cross(a, b), axis);
            let margin = 1e-12 * norm(a) * norm(b);
            let bound = projected - margin;
            if !bound.is_finite() || bound <= 0.0 {
                return Err(Error::ConstraintViolation);
            }
            lower = lower.min(bound);
        }
    }
    Ok(NormalCertificate {
        lower_bound: lower,
        pairs,
    })
}

// Bernstein product coefficient multiplier. Degrees in this bounded
// certificate never exceed twenty-four, so the binomial coefficients are small.
fn binomial(n: usize, k: usize) -> f64 {
    let k = k.min(n - k);
    (1..=k).fold(1.0, |p, i| p * (n + 1 - i) as f64 / i as f64)
}
fn bernstein_product_weight(a: usize, i: usize, b: usize, j: usize) -> f64 {
    binomial(a, i) * binomial(b, j) / binomial(a + b, i + j)
}

// Control vectors for W*dQ - Q*dW, where Q=sum(wP*B), W=sum(w*B).
// The native derivative scale is included. Q is translated before
// products to avoid subtracting unnecessarily large world coordinates.
fn rational_bezier_derivative_controls(
    h: &[[f64; 4]],
    degrees: [usize; 2],
    extent: f64,
    axis: usize,
) -> Result<Vec<Point>, Error> {
    let [p, q] = degrees;
    let mut d = degrees;
    d[axis] -= 1;
    let [dp, dq] = d;
    let mut hd = Vec::with_capacity((dp + 1) * (dq + 1));
    let step = if axis == 0 { 1 } else { p + 1 };
    let scale = degrees[axis] as f64 / extent;
    for j in 0..=dq {
        for i in 0..=dp {
            let k = j * (p + 1) + i;
            hd.push(std::array::from_fn::<_, 4, _>(|v| {
                scale * (h[k + step][v] - h[k][v])
            }));
        }
    }
    let nu = p + dp + 1;
    let nv = q + dq + 1;
    let mut out = vec![[0.0; 3]; nu * nv];
    for (a, ha) in h.iter().enumerate() {
        let i = a % (p + 1);
        let j = a / (p + 1);
        for (b, hb) in hd.iter().enumerate() {
            let k = b % (dp + 1);
            let l = b / (dp + 1);
            let coefficient =
                bernstein_product_weight(p, i, dp, k) * bernstein_product_weight(q, j, dq, l);
            let point = &mut out[(j + l) * nu + i + k];
            for (v, x) in point.iter_mut().enumerate() {
                *x += coefficient * (ha[3] * hb[v] - ha[v] * hb[3]);
            }
        }
    }
    if !out.iter().flatten().all(|x| x.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(out)
}

/// The same numerator W*dQ - Q*dW in its true degree. Write a homogeneous
/// Bezier direction as h = (1-t) a + t b with a = h[..n], b = h[1..]. Then
/// h' = n (b - a), all terms in (1-t) and t cancel, and
///   W Q' - Q W' = n (a_w b_q - a_q b_w),
/// of degree 2n-2, not the 2n-1 of the expanded products above. This is an
/// identity, not an approximation. Its hull is no tighter, only smaller.
fn minimal_derivative_controls(
    h: &[[f64; 4]],
    degrees: [usize; 2],
    extent: f64,
    axis: usize,
) -> Result<Vec<Point>, Error> {
    let p = degrees[0];
    let mut d = degrees;
    d[axis] -= 1;
    let [dp, dq] = d;
    let step = if axis == 0 { 1 } else { p + 1 };
    let scale = degrees[axis] as f64 / extent;
    let nu = 2 * dp + 1;
    let mut out = vec![[0.0; 3]; nu * (2 * dq + 1)];
    for j in 0..=dq {
        for i in 0..=dp {
            let a = h[j * (p + 1) + i];
            for l in 0..=dq {
                for k in 0..=dp {
                    let b = h[l * (p + 1) + k + step];
                    let coefficient = scale
                        * bernstein_product_weight(dp, i, dp, k)
                        * bernstein_product_weight(dq, j, dq, l);
                    let point = &mut out[(j + l) * nu + i + k];
                    for (v, x) in point.iter_mut().enumerate() {
                        *x += coefficient * (a[3] * b[v] - a[v] * b[3]);
                    }
                }
            }
        }
    }
    if !out.iter().flatten().all(|x| x.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(out)
}

/// Coefficient pairs one rational Bezier cell may cost. Fixed budget.
const MAX_CELL_PAIRS: usize = 65_536;

/// Which exact representation of the two derivative numerators to pair.
#[derive(Clone, Copy, Debug, PartialEq)]
enum DerivativeNets {
    /// 2p(2q+1) by (2p+1)2q controls. Always used if it fits the budget.
    Expanded,
    /// (2p-1)(2q+1) by (2p+1)(2q-1) controls.
    Minimal,
}
fn cell_pairs(p: usize, q: usize, nets: DerivativeNets) -> Option<usize> {
    let r = usize::from(nets == DerivativeNets::Minimal);
    let (p2, q2) = (p.checked_mul(2)?, q.checked_mul(2)?);
    [
        p2.checked_sub(r)?,
        q2.checked_add(1)?,
        p2.checked_add(1)?,
        q2.checked_sub(r)?,
    ]
    .into_iter()
    .try_fold(1_usize, usize::checked_mul)
}
/// Representation and pair count for one cell within the fixed budget.
/// Only composed trim surfaces may fall back to the minimal nets, so every
/// other guard keeps its admission unchanged.
fn admitted_nets(p: usize, q: usize, composed: bool) -> Option<(DerivativeNets, usize)> {
    [DerivativeNets::Expanded, DerivativeNets::Minimal]
        .into_iter()
        .take(1 + usize::from(composed))
        .find_map(|nets| {
            cell_pairs(p, q, nets)
                .filter(|n| *n <= MAX_CELL_PAIRS)
                .map(|n| (nets, n))
        })
}

/// Sufficient global projected normal bound for fixed positive rational
/// Bezier surfaces, in native parameter units. Uses the exact homogeneous
/// numerator derivative control nets and positive denominator W <= 1.
/// Not an interval-arithmetic, injectivity or general NURBS certificate.
pub fn certify_rational_bezier_normal(
    surface: &crate::nurbs::Surface,
    direction: Point,
) -> Result<NormalCertificate, Error> {
    certify_bezier_normal_with_limit(surface, direction, 6, false)
}

fn certify_bezier_normal_with_limit(
    surface: &crate::nurbs::Surface,
    direction: Point,
    degree_limit: usize,
    composed: bool,
) -> Result<NormalCertificate, Error> {
    let (u, v) = surface.axes();
    let degrees = [u.degree(), v.degree()];
    if [u, v]
        .iter()
        .any(|a| a.degree() > degree_limit || a.pole_count() != a.degree() + 1)
    {
        return Err(Error::InvalidInput);
    }
    let scale = norm(direction);
    if !scale.is_finite() || scale <= 0.0 {
        return Err(Error::InvalidInput);
    }
    let axis = direction.map(|x| x / scale);
    let origin = surface.poles()[0];
    let h: Vec<[f64; 4]> = surface
        .poles()
        .iter()
        .zip(surface.weights())
        .map(|(p, &w)| {
            [
                w * (p[0] - origin[0]),
                w * (p[1] - origin[1]),
                w * (p[2] - origin[2]),
                w,
            ]
        })
        .collect();
    if !h.iter().flatten().all(|x| x.is_finite()) {
        return Err(Error::Singular);
    }
    let [a, b] = u.domain();
    let [c, d] = v.domain();
    let (nets, expected) =
        admitted_nets(degrees[0], degrees[1], composed).ok_or(Error::InvalidInput)?;
    let controls = match nets {
        DerivativeNets::Expanded => rational_bezier_derivative_controls,
        DerivativeNets::Minimal => minimal_derivative_controls,
    };
    let du = controls(&h, degrees, b - a, 0)?;
    let dv = controls(&h, degrees, d - c, 1)?;
    let pairs = du.len() * dv.len();
    if pairs != expected {
        return Err(Error::ConstraintViolation);
    }
    let mut lower = f64::INFINITY;
    for &a in &du {
        for &b in &dv {
            let projected = dot(cross(a, b), axis);
            let bound = projected - 1e-12 * norm(a) * norm(b);
            if !bound.is_finite() || bound <= 0.0 {
                return Err(Error::ConstraintViolation);
            }
            lower = lower.min(bound);
        }
    }
    // N = (W dQ_u - Q dW_u) x (W dQ_v - Q dW_v) / W^4.
    // W^4 <= 1 because normalized positive weights have maximum one.
    Ok(NormalCertificate {
        lower_bound: lower,
        pairs,
    })
}

/// Sufficient projected-normal bound on every positive native knot cell.
/// Raise interior multiplicities to degree using exact homogeneous knot
/// insertion, then extract the Bezier cells without changing their domains.
/// At non-C1 knots this bounds both one-sided jets, not differentiability.
pub fn certify_rational_surface_normal(
    surface: &crate::nurbs::Surface,
    direction: Point,
) -> Result<NormalCertificate, Error> {
    certify_surface_normal_with_limit(surface, direction, 6, false)
}

/// Septic endpoint-Hermite transitions need degree seven. Keep the
/// ordinary public degree-six guard and all existing coefficient budgets.
pub(crate) fn certify_septic_transition_normal(
    surface: &crate::nurbs::Surface,
    direction: Point,
) -> Result<NormalCertificate, Error> {
    certify_surface_normal_with_limit(surface, direction, 7, false)
}

/// The interior-guide correction requires one additional transverse
/// degree to vanish through third order at both boundaries. Retain
/// the existing pair budgets and ordinary public guard.
pub(crate) fn certify_guided_transition_normal(
    surface: &crate::nurbs::Surface,
    direction: Point,
) -> Result<NormalCertificate, Error> {
    certify_surface_normal_with_limit(surface, direction, 8, false)
}

/// Two or three independently stationed G3 guides use transverse
/// degree nine or ten. The original coefficient-pair and cell
/// budgets are unchanged, as are earlier public guard degrees.
pub(crate) fn certify_multiguide_transition_normal(
    surface: &crate::nurbs::Surface,
    direction: Point,
) -> Result<NormalCertificate, Error> {
    certify_surface_normal_with_limit(surface, direction, 10, false)
}

/// Whether one cell of these degrees is beyond the unchanged coefficient
/// pair budget in every exact representation, so that a trim solve can
/// refuse beforehand.
pub(crate) fn exceeds_normal_pair_budget(p: usize, q: usize) -> bool {
    admitted_nets(p, q, true).is_none()
}

/// Pairs one cell costs `certify_composed_trim_normal`, if it is admitted.
pub(crate) fn composed_normal_pairs(p: usize, q: usize) -> Option<usize> {
    admitted_nets(p, q, true).map(|(_, pairs)| pairs)
}

/// Exact higher-degree composition can exceed the public native guard's
/// degree-six profile. Apply the same coefficient-cone certificate and
/// unchanged per-cell and aggregate pair budgets, solely for trim matching.
pub(crate) fn certify_composed_trim_normal(
    surface: &crate::nurbs::Surface,
    direction: Point,
) -> Result<NormalCertificate, Error> {
    certify_surface_normal_with_limit(surface, direction, 12, true)
}

fn certify_surface_normal_with_limit(
    surface: &crate::nurbs::Surface,
    direction: Point,
    degree_limit: usize,
    composed: bool,
) -> Result<NormalCertificate, Error> {
    use crate::nurbs::{Axis, Surface};
    use crate::refine::{insert_knot, Direction};
    let (u, v) = surface.axes();
    let p = u.degree();
    let q = v.degree();
    if p > degree_limit || q > degree_limit {
        return Err(Error::InvalidInput);
    }
    let spans = |a: &Axis| {
        a.knots()
            .windows(2)
            .filter(|w| w[1] > w[0])
            .map(|w| [w[0], w[1]])
            .collect::<Vec<_>>()
    };
    let us = spans(u);
    let vs = spans(v);
    let cells = us.len().checked_mul(vs.len()).ok_or(Error::InvalidInput)?;
    // Derivative net pair count per cell, at most MAX_CELL_PAIRS.
    let (_, pairs_per_cell) = admitted_nets(p, q, composed).ok_or(Error::InvalidInput)?;
    let total_pairs = cells
        .checked_mul(pairs_per_cell)
        .ok_or(Error::InvalidInput)?;
    if total_pairs > 262_144 || us.len() * p >= 256 || vs.len() * q >= 256 {
        return Err(Error::InvalidInput);
    }
    let mut refined = surface.clone();
    for (axis, dir, spans) in [(u, Direction::U, &us), (v, Direction::V, &vs)] {
        for span in spans.iter().skip(1) {
            let t = span[0];
            let m = axis.knots().iter().filter(|&&x| x == t).count();
            for _ in m..axis.degree() {
                refined = insert_knot(&refined, dir, t)?;
            }
        }
    }
    let nu = refined.axes().0.pole_count();
    let nv = refined.axes().1.pole_count();
    if nu != us.len() * p + 1 || nv != vs.len() * q + 1 {
        return Err(Error::ConstraintViolation);
    }
    let mut lower = f64::INFINITY;
    let mut pairs = 0;
    let bezier_axis = |d: usize, [lo, hi]: [f64; 2]| {
        let mut k = vec![lo; d + 1];
        k.extend(vec![hi; d + 1]);
        Axis::new(d, k)
    };
    for (j, &vr) in vs.iter().enumerate() {
        for (i, &ur) in us.iter().enumerate() {
            let mut poles = Vec::with_capacity((p + 1) * (q + 1));
            let mut weights = Vec::with_capacity(poles.capacity());
            for b in 0..=q {
                for a in 0..=p {
                    let index = (j * q + b) * nu + i * p + a;
                    poles.push(refined.poles()[index]);
                    weights.push(refined.weights()[index]);
                }
            }
            let cell = Surface::new(bezier_axis(p, ur)?, bezier_axis(q, vr)?, poles, weights)?;
            let certificate =
                certify_bezier_normal_with_limit(&cell, direction, degree_limit, composed)?;
            lower = lower.min(certificate.lower_bound);
            pairs += certificate.pairs;
        }
    }
    if !lower.is_finite() || lower <= 0.0 || pairs != total_pairs {
        return Err(Error::ConstraintViolation);
    }
    Ok(NormalCertificate {
        lower_bound: lower,
        pairs,
    })
}

/// Pointwise continuity residuals through the requested order.
/// Unrequested metrics are absent and their jet entries are not inspected.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrderedSeamReport {
    pub position_gap_mm: f64,
    pub normal_angle_deg: Option<f64>,
    pub shape_operator_gap: Option<f64>,
    pub curvature_gradient_gap: Option<f64>,
}

fn unit_normal(jet: &Jet) -> Result<Point, Error> {
    let u = jet[1][0];
    let v = jet[0][1];
    let lu = norm(u);
    let lv = norm(v);
    if !lu.is_finite() || !lv.is_finite() || lu <= 0.0 || lv <= 0.0 {
        return Err(Error::Singular);
    }
    let n = cross(u.map(|x| x / lu), v.map(|x| x / lv));
    let sine = norm(n);
    if !sine.is_finite() || sine < 1e-10 {
        return Err(Error::Singular);
    }
    Ok(n.map(|x| x / sine))
}

pub fn compare_ordered(
    a: &Jet,
    b: &Jet,
    alignment: NormalAlignment,
    order: usize,
) -> Result<OrderedSeamReport, Error> {
    if !finite_through(a, order) || !finite_through(b, order) {
        return Err(Error::InvalidInput);
    }
    let gap = distance(a[0][0], b[0][0]);
    if !gap.is_finite() {
        return Err(Error::Singular);
    }
    let mut report = OrderedSeamReport {
        position_gap_mm: gap,
        normal_angle_deg: None,
        shape_operator_gap: None,
        curvature_gradient_gap: None,
    };
    if order == 0 {
        return Ok(report);
    }
    if order == 3 {
        let full = compare(a, b, alignment)?;
        report.normal_angle_deg = Some(full.normal_angle_deg);
        report.shape_operator_gap = Some(full.shape_operator_gap);
        report.curvature_gradient_gap = Some(full.curvature_gradient_gap);
        return Ok(report);
    }
    let sign = if alignment == NormalAlignment::Same {
        1.0
    } else {
        -1.0
    };
    let x = unit_normal(a)?;
    let y = unit_normal(b)?.map(|n| n * sign);
    let angle = norm(cross(x, y)).atan2(dot(x, y)).to_degrees();
    if !angle.is_finite() {
        return Err(Error::Singular);
    }
    report.normal_angle_deg = Some(angle);
    if order == 2 {
        let x = analyze_through(a, 2)?;
        let y = analyze_through(b, 2)?;
        let gap = x
            .shape_operator
            .iter()
            .flatten()
            .zip(y.shape_operator.iter().flatten())
            .fold(0.0_f64, |n, (a, b)| n.hypot(a - sign * b));
        if !gap.is_finite() {
            return Err(Error::Singular);
        }
        report.shape_operator_gap = Some(gap);
    }
    Ok(report)
}

/// Local offset differential sample. Principal curvatures follow the
/// original normal orientation. Not a global offset or injectivity proof.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OffsetSample {
    pub point: Point,
    pub du: Point,
    pub dv: Point,
    pub normal: Point,
    pub principal: [f64; 2],
}

pub fn offset_sample(jet: &Jet, distance_mm: f64) -> Result<OffsetSample, Error> {
    if !distance_mm.is_finite() {
        return Err(Error::InvalidInput);
    }
    let d = analyze_through(jet, 2)?;
    let factors = d.principal.map(|k| 1.0 - distance_mm * k);
    // Reject focal singularities and passage through them, not merely
    // the final local Jacobian sign.
    if factors.iter().any(|x| !x.is_finite() || *x <= 1e-10) {
        return Err(Error::ConstraintViolation);
    }
    let transform = |t: Point| -> Point {
        std::array::from_fn(|i| t[i] - distance_mm * dot(d.shape_operator[i], t))
    };
    let out = OffsetSample {
        point: std::array::from_fn(|i| jet[0][0][i] + distance_mm * d.normal[i]),
        du: transform(jet[1][0]),
        dv: transform(jet[0][1]),
        normal: d.normal,
        principal: std::array::from_fn(|i| d.principal[i] / factors[i]),
    };
    if !out
        .point
        .iter()
        .chain(&out.du)
        .chain(&out.dv)
        .chain(&out.principal)
        .all(|x| x.is_finite())
    {
        return Err(Error::Singular);
    }
    let mut offset_jet = [[[0.0; 3]; 4]; 4];
    offset_jet[1][0] = out.du;
    offset_jet[0][1] = out.dv;
    if dot(unit_normal(&offset_jet)?, out.normal) <= 0.0 {
        return Err(Error::ConstraintViolation);
    }
    Ok(out)
}

/// Sufficient bounds on world height derivatives dz/dx and dz/dy
/// wherever the XY projection is regular. For each rational Bezier cell,
/// the homogeneous derivative cross product is a positive combination
/// of pairwise control-vector cross products. Bound the normal ratios
/// -Nx/Nz and -Ny/Nz by those pairs with a common strict denominator sign.
/// Floating-point guard margins are conservative, not interval arithmetic.
/// This is not by itself a global projection injectivity certificate.
pub fn projected_height_gradient_bounds(
    surface: &crate::nurbs::Surface,
) -> Result<[[f64; 2]; 2], Error> {
    let (u, v) = surface.axes();
    let (p, q) = (u.degree(), v.degree());
    if p > 6 || q > 6 {
        return Err(Error::InvalidInput);
    }
    let spans = |a: &crate::nurbs::Axis| a.knots().windows(2).filter(|w| w[0] < w[1]).count();
    let pairs = spans(u) * spans(v) * 2 * p * (2 * q + 1) * (2 * p + 1) * 2 * q;
    if pairs > 262_144 {
        return Err(Error::InvalidInput);
    }
    let mut range = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    let mut orientation = 0.0_f64;
    for cell in crate::refine::bezier_cells(surface)? {
        let origin = cell.poles()[0];
        let h: Vec<[f64; 4]> = cell
            .poles()
            .iter()
            .zip(cell.weights())
            .map(|(p, &w)| {
                [
                    w * (p[0] - origin[0]),
                    w * (p[1] - origin[1]),
                    w * (p[2] - origin[2]),
                    w,
                ]
            })
            .collect();
        let [a, b] = cell.axes().0.domain();
        let [c, d] = cell.axes().1.domain();
        let du = rational_bezier_derivative_controls(&h, [p, q], b - a, 0)?;
        let dv = rational_bezier_derivative_controls(&h, [p, q], d - c, 1)?;
        for &x in &du {
            for &y in &dv {
                let n = cross(x, y);
                let margin = 1e-12 * norm(x) * norm(y);
                if !n.iter().all(|x| x.is_finite()) || !margin.is_finite() || n[2].abs() <= margin {
                    return Err(Error::ConstraintViolation);
                }
                let sign = n[2].signum();
                if orientation == 0.0 {
                    orientation = sign;
                }
                if sign != orientation {
                    return Err(Error::ConstraintViolation);
                }
                let denominator = [sign * n[2] - margin, sign * n[2] + margin];
                for (k, r) in range.iter_mut().enumerate() {
                    let numerator = -sign * n[k];
                    for a in [numerator - margin, numerator + margin] {
                        for b in denominator {
                            let slope = a / b;
                            if !slope.is_finite() {
                                return Err(Error::Singular);
                            }
                            r[0] = r[0].min(slope);
                            r[1] = r[1].max(slope);
                        }
                    }
                }
            }
        }
    }
    if orientation == 0.0 {
        return Err(Error::ConstraintViolation);
    }
    Ok(range)
}

/// Outward interval native-cell conditioning and constant offset focal safety.
pub mod offset_health;

#[cfg(test)]
mod minimal_net_tests {
    use super::*;
    use crate::nurbs::{Axis, Surface};

    fn net(p: usize, q: usize) -> Vec<[f64; 4]> {
        // Fixed irregular rational net, no symmetry to hide index errors.
        (0..(p + 1) * (q + 1))
            .map(|k| {
                let x = |m: usize| ((k * m + 7) % 23) as f64 / 23.;
                let w = 0.4 + 0.6 * x(5);
                [w * 10. * x(11), w * 10. * x(13), w * 10. * x(17), w]
            })
            .collect()
    }
    fn elevate(net: &[Point], [m, n]: [usize; 2], axis: usize) -> Vec<Point> {
        let (nu, nv) = (
            m + 1 + usize::from(axis == 0),
            n + 1 + usize::from(axis == 1),
        );
        let d = [m, n][axis] + 1;
        let mut out = vec![];
        for j in 0..nv {
            for i in 0..nu {
                let k = [i, j][axis];
                let at = |k: usize| {
                    let (i, j) = if axis == 0 { (k, j) } else { (i, k) };
                    net[j * (m + 1) + i]
                };
                let t = k as f64 / d as f64;
                out.push(std::array::from_fn(|c| {
                    let a = if k > 0 { t * at(k - 1)[c] } else { 0. };
                    let b = if k < d { (1. - t) * at(k)[c] } else { 0. };
                    a + b
                }));
            }
        }
        out
    }

    #[test]
    fn minimal_nets_are_the_same_polynomials_one_degree_lower() {
        for (p, q) in [(1, 1), (2, 3), (5, 5), (12, 5), (7, 12)] {
            let h = net(p, q);
            for axis in 0..2 {
                let full = rational_bezier_derivative_controls(&h, [p, q], 1.7, axis).unwrap();
                let small = minimal_derivative_controls(&h, [p, q], 1.7, axis).unwrap();
                let mut degrees = [2 * p, 2 * q];
                degrees[axis] -= 2;
                assert_eq!(small.len(), (degrees[0] + 1) * (degrees[1] + 1));
                let raised = elevate(&small, degrees, axis);
                assert_eq!(raised.len(), full.len());
                let size = full.iter().flatten().fold(0_f64, |m, x| m.max(x.abs()));
                for (x, y) in raised.iter().flatten().zip(full.iter().flatten()) {
                    assert!((x - y).abs() <= 1e-13 * size, "({p},{q}) {axis}: {x} {y}");
                }
            }
        }
    }

    #[test]
    fn budget_is_unchanged_and_the_fallback_is_only_for_composed_trims() {
        use DerivativeNets::*;
        assert_eq!(MAX_CELL_PAIRS, 65_536);
        assert_eq!(cell_pairs(12, 5, Expanded), Some(66_000));
        assert_eq!(cell_pairs(12, 5, Minimal), Some(56_925));
        assert_eq!(admitted_nets(12, 5, false), None);
        assert_eq!(admitted_nets(12, 5, true), Some((Minimal, 56_925)));
        assert_eq!(cell_pairs(12, 6, Minimal), Some(82_225));
        assert_eq!(admitted_nets(12, 6, true), None);
        // Whatever fitted before keeps its representation and its count.
        for p in 1..=12 {
            for q in 1..=12 {
                let old = 2 * p * (2 * q + 1) * (2 * p + 1) * 2 * q;
                if old <= MAX_CELL_PAIRS {
                    assert_eq!(admitted_nets(p, q, true), Some((Expanded, old)));
                    assert_eq!(admitted_nets(p, q, false), Some((Expanded, old)));
                }
            }
        }
        assert_eq!(cell_pairs(usize::MAX, 5, Minimal), None);
    }

    #[test]
    fn minimal_nets_bound_a_known_normal_and_refuse_a_fold() {
        // x = 10u, y = 20v, z = 3x/10: N.z = 200 before the W^4 factor.
        let axis = |d: usize| Axis::new(d, [vec![0.; d + 1], vec![1.; d + 1]].concat()).unwrap();
        let plane = |fold: f64| {
            let mut q = vec![];
            for j in 0..=5 {
                for i in 0..=12 {
                    let y = 4. * j as f64 + if j == 3 { fold } else { 0. };
                    let x = 10. * i as f64 / 12.;
                    q.push([x, y, 0.3 * x]);
                }
            }
            Surface::new(axis(12), axis(5), q, vec![1.; 78]).unwrap()
        };
        let c = certify_composed_trim_normal(&plane(0.), [0., 0., 1.]).unwrap();
        assert_eq!(c.pairs, 56_925);
        assert!(c.lower_bound <= 200. && c.lower_bound > 199.999);
        assert!(certify_composed_trim_normal(&plane(0.), [0., 0., -1.]).is_err());
        assert!(certify_composed_trim_normal(&plane(30.), [0., 0., 1.]).is_err());
        assert!(certify_rational_surface_normal(&plane(0.), [0., 0., 1.]).is_err());
    }
}
