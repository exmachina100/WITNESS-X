//! Algebraic directional projection of an original native rational curve
//! onto an immutable polynomial graph cell. Not a closest-point solve.
//! Exact Bernstein inverse chart and homogeneous surface pullback preserve
//! the original parameter interval; whole coefficient residuals and
//! independent original-source evaluations gate the returned native curves.
use crate::{
    bernstein_pullback::{choose, compose_bezier_homogeneous},
    distance, norm,
    nurbs::{Axis, IsoCurve, Surface},
    trim::UvCurve,
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DirectionalProjectionChart {
    Affine,
    TriangularQuadraticShear { coefficient: f64 },
    TransposedQuadraticShear { coefficient: f64 },
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProjectionRaySense {
    BothDirections,
    PositiveHeight,
    NegativeHeight,
}
#[derive(Clone, Debug, PartialEq)]
pub struct DirectionalCurveProjection {
    pub chart: DirectionalProjectionChart,
    /// Projected world coordinate order, then the ray/height world axis.
    pub projection_axes: [usize; 3],
    pub original_source_domain: [f64; 2],
    pub original_support_domains: [[f64; 2]; 2],
    pub native_uv: UvCurve,
    pub projected_curve: IsoCurve,
    pub whole_perpendicular_gap_bound_mm: f64,
    pub whole_original_surface_lift_bound_mm: f64,
    /// Conservative signed displacement along height axis, projected minus source.
    pub signed_travel_bounds_mm: [f64; 2],
    pub max_original_perpendicular_gap_mm: f64,
    pub max_original_surface_gap_mm: f64,
    /// Measured derivatives scaled to the original normalized parameter.
    pub max_chain_rule_tangent_gap_mm: f64,
    pub max_original_perpendicular_tangent_gap_mm: f64,
    pub independent_stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub enum DirectionalProjectionError {
    InvalidInput,
    UnsupportedChart {
        feature: &'static str,
        coefficient_gap_mm: f64,
    },
    OutsideChart {
        max_normalized_hull_violation: f64,
    },
    CompositionBudget {
        required_degree: usize,
        maximum_degree: usize,
    },
    Denominator {
        minimum_normalized_weight: f64,
    },
    DirectionRefusal {
        signed_travel_bounds_mm: [f64; 2],
    },
    Tolerance {
        perpendicular_bound_mm: f64,
        surface_lift_bound_mm: f64,
        target_mm: f64,
    },
    IndependentResidual {
        station: usize,
        position_gap_mm: f64,
        tangent_gap_mm: f64,
    },
    Geometry(Error),
}
impl From<Error> for DirectionalProjectionError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
type R<T> = Result<T, DirectionalProjectionError>;
fn unsupported(feature: &'static str, gap: f64) -> DirectionalProjectionError {
    DirectionalProjectionError::UnsupportedChart {
        feature,
        coefficient_gap_mm: gap,
    }
}
struct Chart {
    axes: [usize; 3],
    origin: Point,
    extents: [f64; 2],
    kind: DirectionalProjectionChart,
}
impl Chart {
    fn new(s: &Surface, axes: [usize; 3]) -> R<Self> {
        let (u, v) = s.axes();
        let p = u.degree();
        let q = v.degree();
        if u.pole_count() != p + 1
            || v.pole_count() != q + 1
            || s.weights().iter().any(|&w| w != 1.)
        {
            return Err(unsupported(
                "single-span polynomial source support",
                s.poles().len() as f64,
            ));
        }
        let origin = s.poles()[0];
        let extents = [
            s.poles()[p][axes[0]] - origin[axes[0]],
            s.poles()[q * (p + 1)][axes[1]] - origin[axes[1]],
        ];
        if extents.iter().any(|x| !x.is_finite() || x.abs() <= 1e-8) {
            return Err(unsupported(
                "nondegenerate axis-aligned projection extent",
                0.,
            ));
        }
        let mut chart = Self {
            axes,
            origin,
            extents,
            kind: DirectionalProjectionChart::Affine,
        };
        let gap = |k: f64, transpose: bool| {
            let mut max = 0.0_f64;
            for j in 0..=q {
                for i in 0..=p {
                    let mut a = i as f64 / p as f64;
                    let mut b = j as f64 / q as f64;
                    if transpose && q >= 2 {
                        a += k * (j * (q - j)) as f64 / (q * (q - 1)) as f64;
                    }
                    if !transpose && p >= 2 {
                        b += k * (i * (p - i)) as f64 / (p * (p - 1)) as f64;
                    }
                    let x = s.poles()[j * (p + 1) + i];
                    for (d, f) in [a, b].into_iter().enumerate() {
                        let expected = origin[axes[d]] + extents[d] * f;
                        max = max.max((x[axes[d]] - expected).abs());
                    }
                }
            }
            max
        };
        let mut best = gap(0., false);
        if best == 0. {
            return Ok(chart);
        }
        for transpose in [false, true] {
            let degree = if transpose { q } else { p };
            if degree < 2 {
                continue;
            }
            let k = if transpose {
                chart.map(s.poles()[p + 1])[0]
            } else {
                chart.map(s.poles()[1])[1]
            } * degree as f64;
            if !k.is_finite() || k.abs() > 0.5 || k == 0. {
                continue;
            }
            let r = gap(k, transpose);
            best = best.min(r);
            if r == 0. {
                chart.kind = if transpose {
                    DirectionalProjectionChart::TransposedQuadraticShear { coefficient: k }
                } else {
                    DirectionalProjectionChart::TriangularQuadraticShear { coefficient: k }
                };
                return Ok(chart);
            }
        }
        Err(unsupported(
            "exact affine or triangular quadratic projection coefficient identity",
            best,
        ))
    }
    fn map(&self, p: Point) -> [f64; 2] {
        std::array::from_fn(|k| (p[self.axes[k]] - self.origin[self.axes[k]]) / self.extents[k])
    }
}
fn multiply(a: &[f64], b: &[f64]) -> Vec<f64> {
    let m = a.len() - 1;
    let n = b.len() - 1;
    let mut r = vec![0.; m + n + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] += x * y * choose(m, i) * choose(n, j) / choose(m + n, i + j);
        }
    }
    r
}
fn inverse_path(source: &IsoCurve, chart: &Chart) -> R<(Vec<[f64; 2]>, Vec<f64>)> {
    let uv: Vec<_> = source.poles().iter().map(|&p| chart.map(p)).collect();
    let w = source.weights();
    let (k, transpose) = match chart.kind {
        DirectionalProjectionChart::Affine => return Ok((uv, w.to_vec())),
        DirectionalProjectionChart::TriangularQuadraticShear { coefficient } => {
            (coefficient, false)
        }
        DirectionalProjectionChart::TransposedQuadraticShear { coefficient } => (coefficient, true),
    };
    let a: Vec<_> = uv.iter().zip(w).map(|(p, w)| p[0] * w).collect();
    let b: Vec<_> = uv.iter().zip(w).map(|(p, w)| p[1] * w).collect();
    let mut u = multiply(&a, w);
    let mut v = multiply(&b, w);
    let input = if transpose { &b } else { &a };
    let complement: Vec<_> = w.iter().zip(input).map(|(w, x)| w - x).collect();
    let bend = multiply(input, &complement);
    for (x, y) in (if transpose { &mut u } else { &mut v })
        .iter_mut()
        .zip(bend)
    {
        *x -= k * y;
    }
    let den = multiply(w, w);
    let points = u
        .into_iter()
        .zip(v)
        .zip(&den)
        .map(|((u, v), w)| [u / w, v / w])
        .collect();
    Ok((points, den))
}
fn normalize_weights(w: &[f64]) -> R<Vec<f64>> {
    let max = w.iter().copied().fold(0., f64::max);
    let min = w.iter().copied().fold(f64::INFINITY, f64::min) / max;
    if !max.is_finite() || max <= 0. || !min.is_finite() || min < 1e-6 {
        return Err(DirectionalProjectionError::Denominator {
            minimum_normalized_weight: min,
        });
    }
    Ok(w.iter().map(|w| w / max).collect())
}
fn hull(points: &[[f64; 2]]) -> R<()> {
    let outside = points
        .iter()
        .flatten()
        .map(|&x| (-x).max(x - 1.).max(0.))
        .fold(0., f64::max);
    if outside > 0. || points.iter().flatten().any(|x| !x.is_finite()) {
        return Err(DirectionalProjectionError::OutsideChart {
            max_normalized_hull_violation: outside,
        });
    }
    Ok(())
}
fn homogeneous(c: &IsoCurve, origin: Point) -> Vec<[f64; 4]> {
    c.poles()
        .iter()
        .zip(c.weights())
        .map(|(p, &w)| {
            [
                (p[0] - origin[0]) * w,
                (p[1] - origin[1]) * w,
                (p[2] - origin[2]) * w,
                w,
            ]
        })
        .collect()
}
struct Comparison {
    full: f64,
    perpendicular: f64,
    signed: [f64; 2],
}
/// Compare two exact rational homogeneous paths on one normalized native
/// interval, using positive Bernstein product denominator and a floating
/// arithmetic guard. Signed travel is A minus B along the declared axis.
fn compare(a: &[[f64; 4]], b: &[[f64; 4]], axes: [usize; 3], scale: f64) -> R<Comparison> {
    let am = a.iter().map(|h| h[3]).fold(0., f64::max);
    let bm = b.iter().map(|h| h[3]).fold(0., f64::max);
    if !(am.is_finite() && bm.is_finite() && am > 0. && bm > 0.) {
        return Err(DirectionalProjectionError::Denominator {
            minimum_normalized_weight: 0.,
        });
    }
    let this: Vec<_> = a.iter().map(|x| x.map(|y| y / am)).collect();
    let that: Vec<_> = b.iter().map(|x| x.map(|y| y / bm)).collect();
    let m = this.len() - 1;
    let n = that.len() - 1;
    let mut den = vec![0.; m + n + 1];
    let mut num = vec![[0.; 3]; m + n + 1];
    for (i, x) in this.iter().enumerate() {
        for (j, y) in that.iter().enumerate() {
            let f = choose(m, i) * choose(n, j) / choose(m + n, i + j);
            den[i + j] += f * x[3] * y[3];
            for k in 0..3 {
                num[i + j][k] += f * (x[k] * y[3] - y[k] * x[3]);
            }
        }
    }
    let dmin = den.iter().copied().fold(f64::INFINITY, f64::min);
    if !dmin.is_finite() || dmin <= 0. || num.iter().flatten().any(|x| !x.is_finite()) {
        return Err(DirectionalProjectionError::Denominator {
            minimum_normalized_weight: dmin,
        });
    }
    let margin = (4096. * f64::EPSILON * ((m + n + 1) as f64).powi(2) * scale / dmin).next_up();
    let mut full = 0.0_f64;
    let mut perp = 0.0_f64;
    let mut signed = [f64::INFINITY, f64::NEG_INFINITY];
    for (p, w) in num.into_iter().zip(den) {
        let p = p.map(|x| x / w);
        full = full.max(norm(p));
        perp = perp.max(p[axes[0]].hypot(p[axes[1]]));
        signed[0] = signed[0].min(p[axes[2]]);
        signed[1] = signed[1].max(p[axes[2]]);
    }
    if !margin.is_finite()
        || !full.is_finite()
        || !perp.is_finite()
        || signed.iter().any(|x| !x.is_finite())
    {
        return Err(unsupported(
            "finite whole rational coefficient bound",
            f64::MAX,
        ));
    }
    Ok(Comparison {
        full: (full + margin).next_up(),
        perpendicular: (perp + margin).next_up(),
        signed: [
            (signed[0] - margin).next_down(),
            (signed[1] + margin).next_up(),
        ],
    })
}
fn axis(d: usize, [a, b]: [f64; 2]) -> Result<Axis, Error> {
    Axis::new(d, [vec![a; d + 1], vec![b; d + 1]].concat())
}
/// Project an original rational Bezier curve along the declared world
/// height axis onto the unique inverse chart of an original polynomial
/// support. A single admitted cell, exact coefficient chart identity,
/// positive denominators and degree <=12 editable world lift are mandatory.
/// The output is not a fitted curve or a nearest-point projection.
pub fn project_curve_directionally(
    source: &IsoCurve,
    support: &Surface,
    axes: [usize; 3],
    sense: ProjectionRaySense,
    tolerance_mm: f64,
) -> R<DirectionalCurveProjection> {
    if axes.iter().any(|&k| k >= 3)
        || axes[0] == axes[1]
        || axes[0] == axes[2]
        || axes[1] == axes[2]
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
        || source.axis().pole_count() != source.axis().degree() + 1
    {
        return Err(DirectionalProjectionError::InvalidInput);
    }
    let chart = Chart::new(support, axes)?;
    let (points, weights) = inverse_path(source, &chart)?;
    hull(&points)?;
    let weights = normalize_weights(&weights)?;
    let (u, v) = support.axes();
    let domains = [u.domain(), v.domain()];
    let du = points.len() - 1;
    let required = du * (u.degree() + v.degree());
    if required > 12 {
        return Err(DirectionalProjectionError::CompositionBudget {
            required_degree: required,
            maximum_degree: 12,
        });
    }
    let source_domain = source.axis().domain();
    let native_uv = UvCurve::new(
        axis(du, source_domain)?,
        points
            .iter()
            .map(|p| {
                std::array::from_fn(|k| domains[k][0] + (domains[k][1] - domains[k][0]) * p[k])
            })
            .collect(),
        weights,
    )?;
    // Recompose the actual stored native pcurve, not a pre-mapping path.
    let normalized: Vec<_> = native_uv
        .poles()
        .iter()
        .map(|p| std::array::from_fn(|k| (p[k] - domains[k][0]) / (domains[k][1] - domains[k][0])))
        .collect();
    hull(&normalized)?;
    let origin = chart.origin;
    let composed =
        compose_bezier_homogeneous(support, &normalized, native_uv.weights(), [0.; 2], origin)?;
    let weights: Vec<_> = composed.iter().map(|h| h[3]).collect();
    let weights = normalize_weights(&weights)?;
    let projected_curve = IsoCurve::new(
        axis(required, source_domain)?,
        composed
            .iter()
            .map(|h| std::array::from_fn(|k| origin[k] + h[k] / h[3]))
            .collect(),
        weights,
    )?;
    let actual = homogeneous(&projected_curve, origin);
    let original = homogeneous(source, origin);
    let scale = source
        .poles()
        .iter()
        .chain(support.poles())
        .chain(projected_curve.poles())
        .flatten()
        .map(|p| p.abs())
        .fold(1., f64::max);
    let lift = compare(&actual, &composed, axes, scale)?;
    let direction = compare(&actual, &original, axes, scale)?;
    if lift.full > tolerance_mm || direction.perpendicular > tolerance_mm {
        return Err(DirectionalProjectionError::Tolerance {
            perpendicular_bound_mm: direction.perpendicular,
            surface_lift_bound_mm: lift.full,
            target_mm: tolerance_mm,
        });
    }
    if (sense == ProjectionRaySense::PositiveHeight && direction.signed[0] < 0.)
        || (sense == ProjectionRaySense::NegativeHeight && direction.signed[1] > 0.)
    {
        return Err(DirectionalProjectionError::DirectionRefusal {
            signed_travel_bounds_mm: direction.signed,
        });
    }
    let mut max_surface = 0.0_f64;
    let mut max_perp = 0.0_f64;
    let mut max_chain = 0.0_f64;
    let mut max_tangent = 0.0_f64;
    let extent = source_domain[1] - source_domain[0];
    for station in 0..=64 {
        let t = if station == 64 {
            source_domain[1]
        } else {
            source_domain[0] + extent * station as f64 / 64.
        };
        let a = source.jet_ordered(t, 1)?;
        let b = projected_curve.jet_ordered(t, 1)?;
        let p = native_uv.jet(t)?;
        let j = support.jet_ordered(p[0][0], p[0][1], 1)?;
        let surface_gap = distance(b[0], j[0][0]);
        let perp = (b[0][axes[0]] - a[0][axes[0]]).hypot(b[0][axes[1]] - a[0][axes[1]]);
        let chain = norm(std::array::from_fn(|k| {
            (b[1][k] - j[1][0][k] * p[1][0] - j[0][1][k] * p[1][1]) * extent
        }));
        let tangent = ((b[1][axes[0]] - a[1][axes[0]]) * extent)
            .hypot((b[1][axes[1]] - a[1][axes[1]]) * extent);
        if surface_gap > lift.full
            || perp > direction.perpendicular
            || chain > 1e-7
            || tangent > 1e-7
            || [surface_gap, perp, chain, tangent]
                .iter()
                .any(|x| !x.is_finite())
        {
            return Err(DirectionalProjectionError::IndependentResidual {
                station,
                position_gap_mm: surface_gap.max(perp),
                tangent_gap_mm: chain.max(tangent),
            });
        }
        max_surface = max_surface.max(surface_gap);
        max_perp = max_perp.max(perp);
        max_chain = max_chain.max(chain);
        max_tangent = max_tangent.max(tangent);
    }
    Ok(DirectionalCurveProjection {
        chart: chart.kind,
        projection_axes: axes,
        original_source_domain: source_domain,
        original_support_domains: domains,
        native_uv,
        projected_curve,
        whole_perpendicular_gap_bound_mm: direction.perpendicular,
        whole_original_surface_lift_bound_mm: lift.full,
        signed_travel_bounds_mm: direction.signed,
        max_original_perpendicular_gap_mm: max_perp,
        max_original_surface_gap_mm: max_surface,
        max_chain_rule_tangent_gap_mm: max_chain,
        max_original_perpendicular_tangent_gap_mm: max_tangent,
        independent_stations: 65,
    })
}
