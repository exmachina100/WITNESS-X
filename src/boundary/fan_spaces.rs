//! Bounded exact fixed-weight rational knot-space propagation over the actual fan seam
//! graph. No fitting, no reparameterization of original native domains.
use crate::{
    network::{Edge, EdgeRef, NetworkError, Seam},
    nurbs::{Axis, Surface},
    refine::{insert_knot, Direction},
    spline_network::TransverseMap,
    Error,
};
const MAX_POLES: usize = 2048;
const MAX_AXIS_POLES: usize = 24;
const MAX_SPANS: usize = 4;
const AFFINE_EPS: f64 = 64. * f64::EPSILON;
fn axis(s: &Surface, d: Direction) -> &Axis {
    let (u, v) = s.axes();
    if d == Direction::U {
        u
    } else {
        v
    }
}
fn along(e: Edge) -> Direction {
    if matches!(e, Edge::UMin | Edge::UMax) {
        Direction::V
    } else {
        Direction::U
    }
}
pub(super) fn admitted_fixed_weights(s: &Surface) -> bool {
    let max = s.weights().iter().copied().fold(0.0_f64, f64::max);
    max.is_finite()
        && max > 0.
        && s.weights()
            .iter()
            .all(|&w| w.is_finite() && w / max >= 1e-6)
        && [s.axes().0, s.axes().1].into_iter().all(|a| {
            a.degree() <= 6
                && a.pole_count() <= MAX_AXIS_POLES
                && a.knots().windows(2).filter(|w| w[0] < w[1]).count() <= MAX_SPANS
        })
}
/// Only call for a mathematically known unit polynomial refinement or pullback.
pub(super) fn canonical_unit(s: Surface) -> Result<Surface, Error> {
    if s.weights().iter().all(|&w| w == 1.) {
        return Ok(s);
    }
    if s.weights().iter().any(|w| (*w - 1.).abs() > 1e-12) {
        return Err(Error::ConstraintViolation);
    }
    Surface::new(
        s.axes().0.clone(),
        s.axes().1.clone(),
        s.poles().to_vec(),
        vec![1.; s.poles().len()],
    )
}
#[derive(Clone, Copy)]
struct Knot {
    native: f64,
    normalized: f64,
    multiplicity: usize,
}
fn interior(a: &Axis, reverse: bool) -> Vec<Knot> {
    let [lo, hi] = a.domain();
    let mut r: Vec<Knot> = Vec::new();
    for &t in a.knots().iter().filter(|&&t| lo < t && t < hi) {
        if let Some(last) = r.last_mut().filter(|k| k.native == t) {
            last.multiplicity += 1;
        } else {
            let f = (t - lo) / (hi - lo);
            r.push(Knot {
                native: t,
                normalized: if reverse { 1. - f } else { f },
                multiplicity: 1,
            });
        }
    }
    r
}
fn find_near(a: &Axis, k: Knot, rev: bool) -> Result<Option<Knot>, NetworkError> {
    let mut found = None;
    for v in interior(a, rev) {
        let gap = (v.normalized - k.normalized).abs();
        if gap <= AFFINE_EPS {
            if found.is_some() {
                return Err(NetworkError::Unsupported);
            }
            found = Some(v);
        } else if gap <= 1e-12 {
            return Err(NetworkError::Unsupported);
        }
    }
    Ok(found)
}
#[derive(Clone, Copy)]
struct AxisBinding {
    patch: usize,
    direction: Direction,
    reverse: bool,
}
fn propagate(
    surfaces: &mut [Surface],
    from: AxisBinding,
    to: AxisBinding,
    total: &mut usize,
) -> Result<bool, NetworkError> {
    let AxisBinding {
        patch: source,
        direction: sd,
        reverse: srev,
    } = from;
    let AxisBinding {
        patch: target,
        direction: td,
        reverse: trev,
    } = to;
    let knots = interior(axis(&surfaces[source], sd), srev);
    let mut changed = false;
    for k in knots {
        let a = axis(&surfaces[target], td);
        let found = find_near(a, k, trev)?;
        let [lo, hi] = a.domain();
        let t = found.map_or(
            {
                lo + (hi - lo)
                    * if trev {
                        1. - k.normalized
                    } else {
                        k.normalized
                    }
            },
            |v| v.native,
        );
        let count = found.map_or(0, |v| v.multiplicity);
        for _ in count..k.multiplicity {
            let old = &surfaces[target];
            let next = insert_knot(old, td, t).map_err(NetworkError::Geometry)?;
            let next = if old.weights().iter().all(|&w| w == 1.) {
                canonical_unit(next).map_err(NetworkError::Geometry)?
            } else {
                next
            };
            *total = *total - old.poles().len() + next.poles().len();
            if *total > MAX_POLES || !admitted_fixed_weights(&next) {
                return Err(NetworkError::InvalidInput);
            }
            surfaces[target] = next;
            changed = true;
        }
    }
    Ok(changed)
}
/// Degree elevation is already performed by the joint fan solver. Propagate
/// only along connected seam axes, including reversed external source bases.
/// Positive requested continuity also requires nominal continuity at every
/// along knot, even if a particular source happens to cancel a crease.
pub(super) fn align_fan_spaces(
    mut surfaces: Vec<Surface>,
    seams: &[Seam],
) -> Result<Vec<Surface>, NetworkError> {
    let mut total = surfaces.iter().map(|s| s.poles().len()).sum::<usize>();
    if total > MAX_POLES || surfaces.iter().any(|s| !admitted_fixed_weights(s)) {
        return Err(NetworkError::InvalidInput);
    }
    for _ in 0..=surfaces.len() * 2 {
        let mut changed = false;
        for seam in seams {
            let a = seam.a.patch;
            let b = seam.b.patch;
            let da = along(seam.a.edge);
            let db = along(seam.b.edge);
            if axis(&surfaces[a], da).degree() != axis(&surfaces[b], db).degree() {
                return Err(NetworkError::InvalidInput);
            }
            let from = AxisBinding {
                patch: a,
                direction: da,
                reverse: false,
            };
            let to = AxisBinding {
                patch: b,
                direction: db,
                reverse: seam.reverse,
            };
            changed |= propagate(&mut surfaces, from, to, &mut total)?;
            changed |= propagate(&mut surfaces, to, from, &mut total)?;
        }
        if !changed {
            for seam in seams {
                for r in [seam.a, seam.b] {
                    let a = axis(&surfaces[r.patch], along(r.edge));
                    if interior(a, false)
                        .iter()
                        .any(|k| k.multiplicity + seam.order > a.degree())
                    {
                        return Err(NetworkError::Unsupported);
                    }
                }
            }
            return Ok(surfaces);
        }
    }
    Err(NetworkError::Validation)
}
/// Include the previous 33 stations unchanged for single-span cases. On
/// multispan edges add every original knot and independent interior samples
/// of each nonempty span (in the candidate's traversal orientation).
pub(super) fn audit_fractions(axes: &[(&Axis, bool)], stations: usize) -> Vec<f64> {
    let mut f: Vec<_> = (0..stations)
        .map(|k| k as f64 / (stations - 1) as f64)
        .collect();
    for &(a, rev) in axes {
        if interior(a, false).is_empty() {
            continue;
        }
        let mut k = vec![0., 1.];
        k.extend(interior(a, rev).iter().map(|v| v.normalized));
        k.sort_by(f64::total_cmp);
        for w in k.windows(2) {
            f.extend([
                w[0],
                w[1],
                w[0] + (w[1] - w[0]) * 0.137,
                w[0] + (w[1] - w[0]) * 0.473,
                w[0] + (w[1] - w[0]) * 0.817,
            ]);
        }
    }
    f.sort_by(f64::total_cmp);
    f.dedup();
    f
}

/// Quantitative preflight of the exact zero-shear homogeneous denominator
/// coefficient identities used by the fixed-weight network. The normalized
/// mismatch divides the signed sum by the sum of absolute terms; it is not
/// a distance in mm. Nonzero shear remains checked by the native solver.
pub(super) fn denominator_residual(
    surfaces: &[Surface],
    seam: &Seam,
    map: TransverseMap,
) -> Result<Option<f64>, NetworkError> {
    let a = &surfaces[seam.a.patch];
    let b = &surfaces[seam.b.patch];
    if a.weights().iter().all(|&w| w == 1.) && b.weights().iter().all(|&w| w == 1.) {
        return Ok(None);
    }
    if !seam.widths.iter().all(|w| (1e-3..=1e3).contains(w))
        || !(1e-3..=1e3).contains(&map.scale)
        || !(-1.0..=1.0).contains(&map.acceleration)
    {
        return Ok(None);
    }
    let rows =
        |r: EdgeRef, width: f64, compose: bool| -> Result<Vec<[[f64; 2]; 3]>, NetworkError> {
            let s = &surfaces[r.patch];
            let along_dir = along(r.edge);
            let transverse_dir = if along_dir == Direction::U {
                Direction::V
            } else {
                Direction::U
            };
            let ax = axis(s, transverse_dir);
            let [lo, hi] = ax.domain();
            let at_max = matches!(r.edge, Edge::UMax | Edge::VMax);
            let factor = (hi - lo) / width * if at_max { -1. } else { 1. };
            let mut basis = ax
                .basis_jet(if at_max { hi } else { lo })
                .map_err(NetworkError::Geometry)?;
            for v in &mut basis {
                for (k, x) in v.iter_mut().enumerate() {
                    *x *= factor.powi(k as i32);
                }
                if compose {
                    v[2] = map.scale.powi(2) * v[2] + map.acceleration * v[1];
                    v[1] *= -map.scale;
                }
            }
            let nu = s.axes().0.pole_count();
            Ok((0..axis(s, along_dir).pole_count())
                .map(|j| {
                    std::array::from_fn(|k| {
                        basis
                            .iter()
                            .enumerate()
                            .map(|(i, c)| {
                                let idx = if along_dir == Direction::U {
                                    i * nu + j
                                } else {
                                    j * nu + i
                                };
                                c[k] * s.weights()[idx]
                            })
                            .fold([0., 0.], |[sum, abs], x| [sum + x, abs + x.abs()])
                    })
                })
                .collect())
        };
    let ra = rows(seam.a, seam.widths[0], false)?;
    let mut rb = rows(seam.b, seam.widths[1], true)?;
    if seam.reverse {
        rb.reverse();
    }
    if ra.len() != rb.len() {
        return Ok(None);
    }
    let ratio = ra[0][0][0] / rb[0][0][0];
    if !ratio.is_finite() || ratio <= 0. {
        return Ok(None);
    }
    let mut max = 0.0_f64;
    for (a, b) in ra.iter().zip(rb) {
        for k in 0..=seam.order {
            let residual =
                (a[k][0] - ratio * b[k][0]).abs() / (a[k][1] + ratio * b[k][1]).max(1e-12);
            max = max.max(residual);
        }
    }
    Ok(Some(max))
}
