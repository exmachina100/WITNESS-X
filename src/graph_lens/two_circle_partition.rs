//! Two strictly disjoint closed circles on original quartic graph supports.
//! Direct exact product coefficient identity, exact rational native curves,
//! and actual complementary FreeTrimRegion partitions (not solid Booleans).
use super::{
    ellipse_multicell::half_arcs,
    slab_partial::{exact_add, exact_mul, exact_sub},
};
use crate::{
    cross, distance,
    intersection::{validate_paired_pcurves, PairedPcurveLoop, PairedPcurveSegment, PcurveError},
    norm,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, TrimLocation, UvCurve},
    Error,
};
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphCircleFootprint {
    pub center: [f64; 2],
    pub radius_mm: f64,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GraphTwoCircleSpec {
    pub circles: [GraphCircleFootprint; 2],
    /// Height difference multiplier of the product of raw squared-distance
    /// minus squared-radius factors; units mm^-3.
    pub height_factor_per_mm3: f64,
}
#[derive(Clone, Debug, PartialEq)]
pub struct TwoCircleOriginalPartition {
    pub disks: [FreeTrimRegion; 2],
    pub outside: FreeTrimRegion,
}
#[derive(Clone, Debug, PartialEq)]
pub struct TwoCircleGraphPartition {
    pub paired_loops: [PairedPcurveLoop; 2],
    pub a: TwoCircleOriginalPartition,
    pub b: TwoCircleOriginalPartition,
    pub separation_axis: usize,
    pub minimum_world_separation_mm: f64,
    pub transverse_gradient_lower_bounds: [f64; 2],
    pub native_winding: [i8; 2],
    pub max_independent_original_gap_mm: f64,
    pub max_independent_circle_residual: f64,
    pub independent_min_crossing_angle_deg: f64,
    pub independent_stations: usize,
}
#[derive(Clone, Debug, PartialEq)]
pub enum TwoCircleGraphError {
    InvalidInput,
    UnsupportedProjection {
        side: usize,
        feature: &'static str,
        residual: f64,
    },
    InexactArithmetic,
    BoundaryContact {
        circle: usize,
    },
    OverlapOrTangent {
        separation_mm: f64,
    },
    CoefficientMismatch {
        pole: [usize; 2],
        actual: f64,
        expected: f64,
    },
    Geometry(Error),
    Arc {
        circle: usize,
        cause: super::MultiCellEllipseError,
    },
    Pcurve {
        circle: usize,
        segment: usize,
        cause: PcurveError,
    },
    Closure {
        circle: usize,
        join: usize,
        gap: f64,
    },
    IndependentResidual {
        circle: usize,
        segment: usize,
        gap_mm: f64,
        circle_residual: f64,
    },
    InvalidRegion {
        side: usize,
        region: usize,
        source: Error,
    },
    RegionClassification {
        side: usize,
        circle: usize,
    },
}
impl From<Error> for TwoCircleGraphError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
type R<T> = Result<T, TwoCircleGraphError>;
fn add(a: f64, b: f64) -> R<f64> {
    exact_add(a, b).ok_or(TwoCircleGraphError::InexactArithmetic)
}
fn sub(a: f64, b: f64) -> R<f64> {
    exact_sub(a, b).ok_or(TwoCircleGraphError::InexactArithmetic)
}
fn mul(a: f64, b: f64) -> R<f64> {
    exact_mul(a, b).ok_or(TwoCircleGraphError::InexactArithmetic)
}
fn div(a: f64, b: f64) -> R<f64> {
    let q = a / b;
    if !q.is_finite() || exact_mul(q, b) != Some(a) {
        Err(TwoCircleGraphError::InexactArithmetic)
    } else {
        Ok(q)
    }
}
struct Chart {
    world: [[f64; 2]; 2],
    native: [[f64; 2]; 2],
}
impl Chart {
    fn new(s: &Surface, side: usize) -> R<Self> {
        let (u, v) = s.axes();
        let bad = |feature, residual| TwoCircleGraphError::UnsupportedProjection {
            side,
            feature,
            residual,
        };
        if u.degree() != 4
            || v.degree() != 4
            || u.pole_count() != 5
            || v.pole_count() != 5
            || s.weights().iter().any(|&w| w != 1.)
        {
            return Err(bad(
                "unit single-span biquartic graph",
                s.poles().len() as f64,
            ));
        }
        let world = [
            [s.poles()[0][0], s.poles()[4][0]],
            [s.poles()[0][1], s.poles()[20][1]],
        ];
        if world.iter().any(|p| p[1] <= p[0]) {
            return Err(bad("positive affine world XY chart", 0.));
        }
        for j in 0..5 {
            for i in 0..5 {
                let x = add(
                    world[0][0],
                    mul(sub(world[0][1], world[0][0])?, i as f64 / 4.)?,
                )?;
                let y = add(
                    world[1][0],
                    mul(sub(world[1][1], world[1][0])?, j as f64 / 4.)?,
                )?;
                let p = s.poles()[j * 5 + i];
                if p[0] != x || p[1] != y {
                    return Err(bad(
                        "exact affine XY coefficient net",
                        (p[0] - x).abs().max((p[1] - y).abs()),
                    ));
                }
            }
        }
        Ok(Self {
            world,
            native: [u.domain(), v.domain()],
        })
    }
    fn uv(&self, p: [f64; 2]) -> R<[f64; 2]> {
        let f = |k: usize| {
            add(
                self.native[k][0],
                mul(
                    sub(p[k], self.world[k][0])?,
                    div(
                        sub(self.native[k][1], self.native[k][0])?,
                        sub(self.world[k][1], self.world[k][0])?,
                    )?,
                )?,
            )
        };
        Ok([f(0)?, f(1)?])
    }
    fn width(&self, k: usize) -> f64 {
        self.native[k][1] - self.native[k][0]
    }
}
fn factor(c: GraphCircleFootprint, world: [[f64; 2]; 2]) -> R<[[f64; 3]; 3]> {
    let mut squares = [[0.; 3]; 2];
    for k in 0..2 {
        let a = sub(world[k][0], c.center[k])?;
        let b = sub(world[k][1], c.center[k])?;
        squares[k] = [mul(a, a)?, mul(a, b)?, mul(b, b)?];
    }
    let rr = mul(c.radius_mm, c.radius_mm)?;
    let mut out = [[0.; 3]; 3];
    for (j, row) in out.iter_mut().enumerate() {
        for (i, x) in row.iter_mut().enumerate() {
            *x = sub(add(squares[0][i], squares[1][j])?, rr)?;
        }
    }
    Ok(out)
}
/// Exact Bernstein product, retaining integer binomial numerators until
/// the single final division. Every arithmetic operation must be exact.
fn product(f: [[f64; 3]; 3], g: [[f64; 3]; 3], scale: f64) -> R<[[f64; 5]; 5]> {
    let c2 = [1., 2., 1.];
    let c4 = [1., 4., 6., 4., 1.];
    let mut out = [[0.; 5]; 5];
    for (j, row) in f.iter().enumerate() {
        for (i, &a) in row.iter().enumerate() {
            for (l, row) in g.iter().enumerate() {
                for (k, &b) in row.iter().enumerate() {
                    let factor = mul(mul(c2[i], c2[k])?, mul(c2[j], c2[l])?)?;
                    out[j + l][i + k] = add(out[j + l][i + k], mul(mul(a, b)?, factor)?)?;
                }
            }
        }
    }
    for (j, row) in out.iter_mut().enumerate() {
        for (i, x) in row.iter_mut().enumerate() {
            *x = div(mul(*x, scale)?, mul(c4[i], c4[j])?)?;
        }
    }
    Ok(out)
}
fn rectangle(s: &Surface) -> Result<Vec<UvCurve>, Error> {
    let [u0, u1] = s.axes().0.domain();
    let [v0, v1] = s.axes().1.domain();
    let p = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]];
    let axis = Axis::new(1, vec![0., 0., 1., 1.])?;
    (0..4)
        .map(|i| UvCurve::new(axis.clone(), vec![p[i], p[(i + 1) % 4]], vec![1.; 2]))
        .collect()
}
fn partition(
    s: &Surface,
    ch: &Chart,
    rings: [Vec<UvCurve>; 2],
    spec: GraphTwoCircleSpec,
    side: usize,
) -> R<TwoCircleOriginalPartition> {
    let disk0 = FreeTrimRegion::new(s.clone(), rings[0].clone(), vec![]).map_err(|source| {
        TwoCircleGraphError::InvalidRegion {
            side,
            region: 0,
            source,
        }
    })?;
    let disk1 = FreeTrimRegion::new(s.clone(), rings[1].clone(), vec![]).map_err(|source| {
        TwoCircleGraphError::InvalidRegion {
            side,
            region: 1,
            source,
        }
    })?;
    let outside =
        FreeTrimRegion::new(s.clone(), rectangle(s)?, rings.to_vec()).map_err(|source| {
            TwoCircleGraphError::InvalidRegion {
                side,
                region: 2,
                source,
            }
        })?;
    let disks = [disk0, disk1];
    for i in 0..2 {
        let p = ch.uv(spec.circles[i].center)?;
        if disks[i].classify(p)? != TrimLocation::Inside
            || disks[1 - i].classify(p)? != TrimLocation::Outside
            || outside.classify(p)? != TrimLocation::Outside
        {
            return Err(TwoCircleGraphError::RegionClassification { side, circle: i });
        }
    }
    Ok(TwoCircleOriginalPartition { disks, outside })
}
/// Directly prove the original biquartic height difference equals the
/// specified product of two circles separated by a strict bounding-box
/// gap along at least one world axis. Construct two closed rational paired
/// native intersection loops and both complementary actual trim regions
/// on each original support. No arbitrary loop topology or solid Boolean.
pub fn partition_two_circle_graphs(
    a: &Surface,
    b: &Surface,
    spec: GraphTwoCircleSpec,
    tolerance_mm: f64,
) -> R<TwoCircleGraphPartition> {
    use TwoCircleGraphError::*;
    if !spec.height_factor_per_mm3.is_finite()
        || spec.height_factor_per_mm3 == 0.
        || !(0. < tolerance_mm && tolerance_mm <= 0.01)
        || spec.circles.iter().any(|c| {
            c.center.iter().any(|x| !x.is_finite()) || !c.radius_mm.is_finite() || c.radius_mm <= 0.
        })
    {
        return Err(InvalidInput);
    }
    let pa = Chart::new(a, 0)?;
    let pb = Chart::new(b, 1)?;
    if pa.world != pb.world {
        return Err(UnsupportedProjection {
            side: 1,
            feature: "exact common world rectangle",
            residual: 1.,
        });
    }
    let mut bounds = [[[0.; 2]; 2]; 2];
    for (i, c) in spec.circles.iter().enumerate() {
        for k in 0..2 {
            bounds[i][k] = [
                sub(c.center[k], c.radius_mm)?,
                add(c.center[k], c.radius_mm)?,
            ];
            if !(pa.world[k][0] < bounds[i][k][0] && bounds[i][k][1] < pa.world[k][1]) {
                return Err(BoundaryContact { circle: i });
            }
        }
    }
    let gap = |k: usize| -> R<f64> {
        Ok(sub(bounds[1][k][0], bounds[0][k][1])?.max(sub(bounds[0][k][0], bounds[1][k][1])?))
    };
    let gaps = [gap(0)?, gap(1)?];
    let axis = usize::from(gaps[1] > gaps[0]);
    let separation = gaps[axis];
    if separation <= 1e-8 {
        return Err(OverlapOrTangent {
            separation_mm: separation,
        });
    }
    let f = factor(spec.circles[0], pa.world)?;
    let g = factor(spec.circles[1], pa.world)?;
    let p = product(f, g, spec.height_factor_per_mm3)?;
    for (j, row) in p.iter().enumerate() {
        for (i, &expected) in row.iter().enumerate() {
            let actual = sub(a.poles()[j * 5 + i][2], b.poles()[j * 5 + i][2])?;
            if actual != expected {
                return Err(CoefficientMismatch {
                    pole: [i, j],
                    actual,
                    expected,
                });
            }
        }
    }
    let gradient = |i: usize| -> R<f64> {
        // Q_other>=gap*(2*r_other+gap), and |grad Q_here|=2*r_here.
        let other = mul(
            separation,
            add(mul(2., spec.circles[1 - i].radius_mm)?, separation)?,
        )?;
        let x = mul(
            mul(spec.height_factor_per_mm3.abs(), other)?,
            mul(2., spec.circles[i].radius_mm)?,
        )?
        .next_down();
        if !x.is_finite() || x <= 0. {
            Err(InexactArithmetic)
        } else {
            Ok(x)
        }
    };
    let gradients = [gradient(0)?, gradient(1)?];
    let mut loops = Vec::new();
    let mut max_gap = 0.0_f64;
    let mut max_circle = 0.0_f64;
    let mut min_angle = 90.0_f64;
    for (circle, &[[xl, xh], [yl, yh]]) in bounds.iter().enumerate() {
        let [cx, cy] = spec.circles[circle].center;
        let radius = spec.circles[circle].radius_mm;
        let ends = [[xh, cy], [cx, yh], [xl, cy], [cx, yl]];
        let corners = [[xh, yh], [xl, yh], [xl, yl], [xh, yl]];
        let mut segments = Vec::new();
        let mut parameter = 0.;
        for q in 0..4 {
            let w = if q % 2 == 0 {
                [1., 1., 2.]
            } else {
                [2., 1., 1.]
            };
            let (parts, weights) = half_arcs([ends[q], corners[q], ends[(q + 1) % 4]], w)
                .map_err(|cause| Arc { circle, cause })?;
            for j in 0..2 {
                let segment = segments.len();
                let duration = if (q % 2 == 0 && j == 0) || (q % 2 == 1 && j == 1) {
                    1.
                } else {
                    175. / 256.
                };
                let t = parameter;
                let end = add(t, duration)?;
                parameter = end;
                let ax = Axis::new(2, vec![t, t, t, end, end, end])?;
                let ca = UvCurve::new(
                    ax.clone(),
                    parts[j].iter().map(|&p| pa.uv(p)).collect::<R<Vec<_>>>()?,
                    weights[j].to_vec(),
                )?;
                let cb = UvCurve::new(
                    ax,
                    parts[j].iter().map(|&p| pb.uv(p)).collect::<R<Vec<_>>>()?,
                    weights[j].to_vec(),
                )?;
                let evidence =
                    validate_paired_pcurves(a, b, &ca, &cb, tolerance_mm).map_err(|cause| {
                        Pcurve {
                            circle,
                            segment,
                            cause,
                        }
                    })?;
                for k in 0..=64 {
                    let f = if k == 64 {
                        end
                    } else {
                        t + duration * k as f64 / 64.
                    };
                    let ua = ca.jet(f)?[0];
                    let ub = cb.jet(f)?[0];
                    let x = a.jet_ordered(ua[0], ua[1], 1)?;
                    let y = b.jet_ordered(ub[0], ub[1], 1)?;
                    let gap = distance(x[0][0], y[0][0]);
                    let residual = (((x[0][0][0] - cx) / radius).powi(2)
                        + ((x[0][0][1] - cy) / radius).powi(2)
                        - 1.)
                        .abs();
                    if gap > evidence.lift_gap_bound_mm || residual > 1e-10 {
                        return Err(IndependentResidual {
                            circle,
                            segment,
                            gap_mm: gap,
                            circle_residual: residual,
                        });
                    }
                    max_gap = max_gap.max(gap);
                    max_circle = max_circle.max(residual);
                    let n1 = cross(x[1][0], x[0][1]);
                    let n2 = cross(y[1][0], y[0][1]);
                    let len = norm(n1) * norm(n2);
                    let angle = (norm(cross(n1, n2)) / len)
                        .clamp(0., 1.)
                        .asin()
                        .to_degrees();
                    if !angle.is_finite() || angle <= 0. {
                        return Err(InexactArithmetic);
                    }
                    min_angle = min_angle.min(angle);
                }
                segments.push(PairedPcurveSegment {
                    a: ca,
                    b: cb,
                    evidence,
                });
            }
        }
        let mut max_join = 0.0_f64;
        for i in 0..segments.len() {
            let next = &segments[(i + 1) % segments.len()];
            for (l, r, ch) in [
                (&segments[i].a, &next.a, &pa),
                (&segments[i].b, &next.b, &pb),
            ] {
                if l.poles().last() != r.poles().first() {
                    return Err(Closure {
                        circle,
                        join: i,
                        gap: f64::INFINITY,
                    });
                }
                let x = l.jet(l.axis().domain()[1])?[1];
                let y = r.jet(r.axis().domain()[0])?[1];
                let gap = ((x[0] - y[0]) / ch.width(0)).hypot((x[1] - y[1]) / ch.width(1));
                if !gap.is_finite() || gap > 1e-10 {
                    return Err(Closure {
                        circle,
                        join: i,
                        gap,
                    });
                }
                max_join = max_join.max(gap);
            }
        }
        loops.push(PairedPcurveLoop {
            max_lift_gap_bound_mm: segments
                .iter()
                .map(|s| s.evidence.lift_gap_bound_mm)
                .fold(0., f64::max),
            max_sample_gap_mm: segments
                .iter()
                .map(|s| s.evidence.max_sample_gap_mm)
                .fold(0., f64::max),
            segments,
            closure_adjustment_mm: 0.,
            normalized_closure_adjustment: 0.,
            max_join_derivative_gap: max_join,
        });
    }
    let paired_loops: [PairedPcurveLoop; 2] = loops.try_into().map_err(|_| InvalidInput)?;
    // Ordered counterclockwise rational world circles, positive affine
    // native maps, strict separation. The actual outside region stores
    // those identical rings as holes (opposite region sense).
    let a = partition(
        a,
        &pa,
        std::array::from_fn(|i| {
            paired_loops[i]
                .segments
                .iter()
                .map(|p| p.a.clone())
                .collect()
        }),
        spec,
        0,
    )?;
    let b = partition(
        b,
        &pb,
        std::array::from_fn(|i| {
            paired_loops[i]
                .segments
                .iter()
                .map(|p| p.b.clone())
                .collect()
        }),
        spec,
        1,
    )?;
    Ok(TwoCircleGraphPartition {
        paired_loops,
        a,
        b,
        separation_axis: axis,
        minimum_world_separation_mm: separation,
        transverse_gradient_lower_bounds: gradients,
        native_winding: [1, 1],
        max_independent_original_gap_mm: max_gap,
        max_independent_circle_residual: max_circle,
        independent_min_crossing_angle_deg: min_angle,
        independent_stations: 2 * 8 * 65,
    })
}
