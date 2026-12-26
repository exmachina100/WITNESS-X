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
    if !jet
        .iter()
        .enumerate()
        .all(|(a, row)| row.iter().take(4 - a).flatten().all(|x| x.is_finite()))
    {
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
    let cov: [[[f64; 2]; 2]; 2] = std::array::from_fn(|i| {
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
    });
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
    if !(1..=3).contains(&order)
        || ![a, b].iter().all(|j| {
            j.iter()
                .enumerate()
                .all(|(i, row)| row.iter().take(4 - i).flatten().all(|x| x.is_finite()))
        })
    {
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
