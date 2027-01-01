//! Bounded common-U multispan projected monotonicity certificate.
//! Exact scalar homogeneous Boehm extraction is certificate-only: the
//! original rational tensor axis, weights and source rows remain untouched.
use super::{exact_add, exact_mul, exact_sub, Axis, NativeRationalLoftError, Positive, R};
use NativeRationalLoftError::{InexactArithmetic, UnprovedSectionMonotonicity, UnsupportedSection};

const MAX_U_SPANS: usize = 8;
const MAX_ORIGINAL_U_POLES: usize = 48;
const MAX_EXTRACTED_U_POLES: usize = 49;

pub(super) fn profile(axis: &Axis) -> R<Vec<[f64; 2]>> {
    let p = axis.degree();
    if !(3..=6).contains(&p) || axis.pole_count() > MAX_ORIGINAL_U_POLES {
        return Err(UnsupportedSection { index: 0 });
    }
    let k = axis.knots();
    let spans: Vec<_> = k
        .windows(2)
        .filter(|w| w[0] < w[1])
        .map(|w| [w[0], w[1]])
        .collect();
    if !(2..=MAX_U_SPANS).contains(&spans.len())
        || p * spans.len() + 1 > MAX_EXTRACTED_U_POLES
        || spans[..spans.len() - 1]
            .iter()
            .any(|cell| k.iter().filter(|&&t| t == cell[1]).count() > p - 2)
    {
        return Err(UnsupportedSection { index: 0 });
    }
    Ok(spans)
}

type H = [f64; 2]; // scalar projected homogeneous numerator, common weight

fn blend(a: H, b: H, alpha: f64, beta: f64) -> R<H> {
    let mut q = [0.; 2];
    for (k, v) in q.iter_mut().enumerate() {
        let x = exact_mul(a[k], beta).ok_or(InexactArithmetic)?;
        let y = exact_mul(b[k], alpha).ok_or(InexactArithmetic)?;
        *v = exact_add(x, y).ok_or(InexactArithmetic)?;
    }
    if q[1] <= 0. || q[1] > 1. {
        return Err(InexactArithmetic);
    }
    Ok(q)
}

fn insert(q: &[H], knots: &mut Vec<f64>, p: usize, t: f64) -> R<Vec<H>> {
    let k = knots
        .partition_point(|u| *u <= t)
        .checked_sub(1)
        .ok_or(InexactArithmetic)?;
    let m = knots.iter().filter(|&&u| u == t).count();
    if m == 0 || m >= p || q.len() >= MAX_EXTRACTED_U_POLES || k < p || k < m {
        return Err(InexactArithmetic);
    }
    let mut out = Vec::with_capacity(q.len() + 1);
    for i in 0..=q.len() {
        let h = if i <= k - p {
            *q.get(i).ok_or(InexactArithmetic)?
        } else if i > k - m {
            *q.get(i - 1).ok_or(InexactArithmetic)?
        } else {
            let lo = *knots.get(i).ok_or(InexactArithmetic)?;
            let hi = *knots.get(i + p).ok_or(InexactArithmetic)?;
            let num = exact_sub(t, lo).ok_or(InexactArithmetic)?;
            let den = exact_sub(hi, lo).ok_or(InexactArithmetic)?;
            if den <= 0. {
                return Err(InexactArithmetic);
            }
            let alpha = num / den;
            if !(0. ..=1.).contains(&alpha) || exact_mul(alpha, den) != Some(num) {
                return Err(InexactArithmetic);
            }
            let beta = exact_sub(1., alpha).ok_or(InexactArithmetic)?;
            blend(q[i - 1], q[i], alpha, beta)?
        };
        out.push(h);
    }
    knots.insert(k + 1, t);
    Ok(out)
}

/// Exact homogeneous numerator pair determinant on every source Bezier
/// cell. All pair values stay positive under the actual V blend because
/// extracted weights are shared and the numerators blend affinely.
/// Each degree-(2p-2) Bernstein derivative coefficient contains at least
/// one positive pair; common rational denominator <=1. Original native
/// span and existing Positive outward bound are preserved.
pub(super) fn projection_lower(
    axis: &Axis,
    cells: &[[f64; 2]],
    projection: &[f64],
    weights: &[f64],
    section: usize,
) -> R<f64> {
    if projection.len() != axis.pole_count() || weights.len() != projection.len() {
        return Err(InexactArithmetic);
    }
    let p = axis.degree();
    let mut knots = axis.knots().to_vec();
    let mut q = projection
        .iter()
        .zip(weights)
        .map(|(&x, &w)| {
            if !w.is_finite() || w <= 0. || w > 1. {
                return Err(InexactArithmetic);
            }
            Ok([exact_mul(x, w).ok_or(InexactArithmetic)?, w])
        })
        .collect::<R<Vec<_>>>()?;
    for cell in &cells[..cells.len() - 1] {
        let t = cell[1];
        while knots.iter().filter(|&&u| u == t).count() < p {
            q = insert(&q, &mut knots, p, t)?;
        }
    }
    if q.len() != p * cells.len() + 1 {
        return Err(InexactArithmetic);
    }
    let mut bound = f64::INFINITY;
    for (i, cell) in cells.iter().enumerate() {
        let span = exact_sub(cell[1], cell[0]).ok_or(InexactArithmetic)?;
        if span <= 0. {
            return Err(InexactArithmetic);
        }
        let h = &q[i * p..=i * p + p];
        let mut lowest = f64::INFINITY;
        for (k, a) in h.iter().enumerate() {
            for b in &h[..k] {
                let left = exact_mul(a[0], b[1]).ok_or(InexactArithmetic)?;
                let right = exact_mul(b[0], a[1]).ok_or(InexactArithmetic)?;
                let d = exact_sub(left, right).ok_or(InexactArithmetic)?;
                if d <= 0. {
                    return Err(UnprovedSectionMonotonicity { index: section });
                }
                lowest = lowest.min(d);
            }
        }
        let cell_bound = Positive::exact(lowest)
            .div_exact((1_u32 << (2 * p - 2)) as f64)
            .div_exact(span)
            .lo;
        if !cell_bound.is_finite() || cell_bound <= 0. {
            return Err(InexactArithmetic);
        }
        bound = bound.min(cell_bound);
    }
    if !bound.is_finite() || bound <= 0. {
        return Err(InexactArithmetic);
    }
    Ok(bound)
}
