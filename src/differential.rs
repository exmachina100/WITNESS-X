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
