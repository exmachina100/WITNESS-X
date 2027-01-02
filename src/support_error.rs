//! Resolution-independent CAD: a proved bound for the deviation of two
//! rational supports over their whole common chart.
//!
//! With S = A/W and T = B/V in homogeneous form the deviation is
//!   S - T = (A V - B W) / (W V).
//! On each cell between the knots of both supports numerator and denominator
//! are Bernstein polynomials. All weights are positive, so all denominator
//! coefficients d_i are, and S - T is a convex combination of the vectors
//! n_i / d_i. Their greatest length bounds the cell. Cells are halved where
//! that is not enough. The same quotient at a cell corner is the deviation at
//! that parameter, and only such a value can prove that a limit is exceeded.
//!
//! The numerator is formed as (A - B) V + B (V - W). That is the same
//! polynomial, but equal parts cancel in the stored numbers first, before
//! they meet any rounding. All arithmetic is rounded outward from the stored
//! binary64 poles, weights and knots. Nothing is refitted or changed.
use crate::{
    nurbs::{Axis, Surface},
    Point,
};
mod interval;
use interval::{length, I, ZERO};

/// Greatest admitted limit: the position gate of the kernel.
pub const MAX_DEVIATION_MM: f64 = 1e-8;
/// Greatest admitted number of cells of one call.
pub const MAX_SUPPORT_CELLS: usize = 4096;
/// Halvings per direction. Every cell limit is an exact binary64 fraction.
const MAX_HALVINGS: u32 = 48;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SupportErrorOptions {
    /// Deviation to be proved, from 0 to `MAX_DEVIATION_MM`.
    pub limit_mm: f64,
    /// Cells that may be formed, from 1 to `MAX_SUPPORT_CELLS`.
    pub max_cells: usize,
}
impl Default for SupportErrorOptions {
    fn default() -> Self {
        Self {
            limit_mm: MAX_DEVIATION_MM,
            max_cells: MAX_SUPPORT_CELLS,
        }
    }
}

/// A part of the chart and what is proved on it.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SupportErrorCell {
    /// Knot index in U and V at which the span of each support starts.
    pub first_span: [usize; 2],
    pub second_span: [usize; 2],
    /// Neighboring stored knots of either support around the cell.
    pub knots: [[f64; 2]; 2],
    /// Exact limits between those knots, from 0 to 1.
    pub fraction: [[f64; 2]; 2],
    /// No deviation on the cell is larger.
    pub upper_mm: f64,
    /// Positive lower bound of the product of both denominators.
    pub denominator_lower: f64,
}

/// A parameter and the deviation there.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct SupportErrorWitness {
    pub first_span: [usize; 2],
    pub second_span: [usize; 2],
    pub knots: [[f64; 2]; 2],
    /// Exact place between those knots.
    pub fraction: [f64; 2],
    /// The same place as native parameters, rounded.
    pub uv: [f64; 2],
    /// The deviation there is at least this.
    pub lower_mm: f64,
}

/// The greatest deviation is between `witness.lower_mm` and `upper_bound_mm`.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct SupportErrorReport {
    pub limit_mm: f64,
    pub upper_bound_mm: f64,
    /// Positive lower bound of the product of both denominators, for weights
    /// as the supports store them.
    pub denominator_lower: f64,
    pub witness: SupportErrorWitness,
    /// Cells that cover the chart without overlap.
    pub cells: Vec<SupportErrorCell>,
    /// Cells formed, the halved ones included.
    pub cells_used: usize,
}

#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum SupportErrorError {
    InvalidOptions,
    /// The supports have different parameter limits. Parameters are compared
    /// as they are; no map between charts is sought.
    DomainMismatch {
        axis: usize,
    },
    /// The knots of both supports make more cells than allowed.
    CellLimit {
        cells: usize,
        limit: usize,
    },
    /// Intermediate numbers leave the range in which a bound can be given.
    Range,
    /// The deviation at `witness` is proved to be over the limit.
    Exceeded(Box<SupportErrorReport>),
    /// Neither is proved within the budget.
    Unresolved(Box<SupportErrorReport>),
}

type H = [I; 4];

/// Spans of one direction: common knot interval and the span of each support.
struct Span {
    knots: [f64; 2],
    at: [usize; 2],
}
fn common(a: &Axis, b: &Axis) -> Vec<Span> {
    let mut knots = [a.knots(), b.knots()].concat();
    knots.sort_by(f64::total_cmp);
    // By value: both signs of zero are one knot.
    knots.dedup_by(|x, y| x == y);
    let span = |x: &Axis, t: f64| x.knots().partition_point(|k| *k <= t) - 1;
    let pairs = knots.windows(2);
    pairs
        .map(|w| Span {
            knots: [w[0], w[1]],
            at: [span(a, w[0]), span(b, w[0])],
        })
        .collect()
}

/// Bernstein coefficients on [from, to] of the spline piece of knot span r.
/// Entry m is the polar value at m times `to` and otherwise `from`. All its
/// factors are quotients of knot differences from 0 to 1.
fn piece(axis: &Axis, poles: &[H], r: usize, [from, to]: [f64; 2]) -> Vec<H> {
    let (p, k) = (axis.degree(), axis.knots());
    let gap = |a: f64, b: f64| I::point(b) - I::point(a);
    let polar = |m: usize| {
        let mut d = poles[r - p..=r].to_vec();
        for level in 0..p {
            let x = if level < m { to } else { from };
            for j in (level + 1..=p).rev() {
                let i = r - p + j;
                let (lo, hi) = (k[i], k[i + p - level]);
                d[j] = if x == hi {
                    d[j]
                } else if x == lo {
                    d[j - 1]
                } else {
                    let whole = gap(lo, hi);
                    let (s, t) = (gap(x, hi).over(whole), gap(lo, x).over(whole));
                    std::array::from_fn(|c| s * d[j - 1][c] + t * d[j][c])
                };
            }
        }
        d[p]
    };
    (0..=p).map(polar).collect()
}
/// Homogeneous net of a surface on a common cell, U index fastest.
fn net([u, v]: [&Axis; 2], poles: &[H], [us, vs]: [&Span; 2], side: usize) -> Vec<H> {
    let n = u.pole_count();
    let rows: Vec<Vec<H>> = poles
        .chunks(n)
        .enumerate()
        .map(|(j, row)| {
            // Rows without influence are not read below.
            if (vs.at[side] - v.degree()..=vs.at[side]).contains(&j) {
                piece(u, row, us.at[side], us.knots)
            } else {
                vec![[ZERO; 4]; u.degree() + 1]
            }
        })
        .collect();
    let columns: Vec<Vec<H>> = (0..=u.degree())
        .map(|i| {
            let column: Vec<H> = rows.iter().map(|r| r[i]).collect();
            piece(v, &column, vs.at[side], vs.knots)
        })
        .collect();
    (0..=v.degree())
        .flat_map(|j| columns.iter().map(move |c| c[j]))
        .collect()
}

/// Exact: the largest value is C(24, 12).
fn binomial(n: usize, k: usize) -> f64 {
    (0..k).fold(1_u64, |r, i| r * (n - i) as u64 / (i + 1) as u64) as f64
}
/// A tensor Bernstein polynomial, U index fastest.
struct Poly {
    degree: [usize; 2],
    c: Vec<I>,
}
impl Poly {
    fn of(net: &[H], degree: [usize; 2], k: usize) -> Self {
        let c = net.iter().map(|h| h[k]).collect();
        Self { degree, c }
    }
    /// Product times the binomials of its own degree. They are the same in all
    /// terms and in numerator and denominator, so they cancel there.
    fn times(&self, b: &Self) -> Vec<I> {
        let ([p, q], [r, s]) = (self.degree, b.degree);
        let scaled = |x: &Self| -> Vec<I> {
            let [p, q] = x.degree;
            let factor = |k: usize| binomial(p, k % (p + 1)) * binomial(q, k / (p + 1));
            let c = x.c.iter().enumerate();
            c.map(|(k, c)| I::point(factor(k)) * *c).collect()
        };
        let (x, y) = (scaled(self), scaled(b));
        let n = p + r + 1;
        let mut out = vec![ZERO; n * (q + s + 1)];
        for (i, x) in x.iter().enumerate() {
            for (j, y) in y.iter().enumerate() {
                let u = i % (p + 1) + j % (r + 1);
                let v = i / (p + 1) + j / (r + 1);
                out[v * n + u] = out[v * n + u] + *x * *y;
            }
        }
        out
    }
}

/// Numerator and denominator on a part of a common cell.
struct Work {
    net: Vec<H>,
    halvings: [u32; 2],
    cell: SupportErrorCell,
}

/// Both halves of a net in one direction.
fn halves(net: &[H], [p, q]: [usize; 2], axis: usize) -> [Vec<H>; 2] {
    let half = I::point(0.5);
    let (lines, n, step, stride) = if axis == 0 {
        (q, p, 1, p + 1)
    } else {
        (p, q, p + 1, 1)
    };
    let mut out = [net.to_vec(), net.to_vec()];
    for line in 0..=lines {
        let at = |i: usize| line * stride + i * step;
        let mut w: Vec<H> = (0..=n).map(|i| net[at(i)]).collect();
        for level in 0..=n {
            out[0][at(level)] = w[0];
            out[1][at(n - level)] = w[n - level];
            for i in 0..n - level {
                w[i] = std::array::from_fn(|k| half * w[i][k] + half * w[i + 1][k]);
            }
        }
    }
    out
}
/// Length of the deviation vector of one coefficient.
fn deviation(h: &H) -> I {
    length([h[0].over(h[3]), h[1].over(h[3]), h[2].over(h[3])])
}

struct Search {
    degree: [usize; 2],
    witness: Option<SupportErrorWitness>,
}
impl Search {
    /// Bound a cell and look at its corners.
    fn enter(&mut self, mut w: Work) -> Result<Work, SupportErrorError> {
        let least = w.net.iter().map(|h| h[3].lo).fold(f64::INFINITY, f64::min);
        // Positive weights leave zero only to underflow.
        if least <= 0. {
            return Err(SupportErrorError::Range);
        }
        w.cell.denominator_lower = least;
        w.cell.upper_mm = w.net.iter().map(|h| deviation(h).hi).fold(0., f64::max);
        let [p, q] = self.degree;
        for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            let lower_mm = deviation(&w.net[j * q * (p + 1) + i * p]).lo;
            if self.witness.is_none_or(|x| lower_mm > x.lower_mm) {
                let c = &w.cell;
                let fraction = [c.fraction[0][i], c.fraction[1][j]];
                self.witness = Some(SupportErrorWitness {
                    first_span: c.first_span,
                    second_span: c.second_span,
                    knots: c.knots,
                    fraction,
                    uv: [0, 1].map(|k| {
                        let [a, b] = c.knots[k];
                        if fraction[k] == 1. {
                            b
                        } else {
                            a + (b - a) * fraction[k]
                        }
                    }),
                    lower_mm,
                });
            }
        }
        Ok(w)
    }
    fn halve(&mut self, w: &Work, axis: usize) -> Result<[Work; 2], SupportErrorError> {
        let [a, b] = w.cell.fraction[axis];
        let middle = (a + b) / 2.;
        let [low, high] = halves(&w.net, self.degree, axis);
        let mut part = |net, limits| {
            let mut child = Work {
                net,
                halvings: w.halvings,
                cell: w.cell,
            };
            child.cell.fraction[axis] = limits;
            child.halvings[axis] += 1;
            self.enter(child)
        };
        Ok([part(low, [a, middle])?, part(high, [middle, b])?])
    }
}

/// Homogeneous poles relative to an origin.
fn homogeneous(s: &Surface, origin: Point) -> Vec<H> {
    let pole = |(p, w): (&Point, &f64)| {
        let w = I::point(*w);
        let c = |k: usize| (I::point(p[k]) - I::point(origin[k])) * w;
        [c(0), c(1), c(2), w]
    };
    s.poles().iter().zip(s.weights()).map(pole).collect()
}

/// Prove that two rational supports deviate by at most `limit_mm` at every
/// parameter of their common chart.
///
/// The deviation is the distance of the two points with the same U and V. It
/// is never smaller than the distance between the surfaces as sets, and it is
/// large for the same shape in another parameterization. Knots and degrees
/// may differ; the parameter limits must be the same numbers.
pub fn certify_surface_deviation(
    first: &Surface,
    second: &Surface,
    options: &SupportErrorOptions,
) -> Result<SupportErrorReport, SupportErrorError> {
    let limit_mm = options.limit_mm;
    if !(0. ..=MAX_DEVIATION_MM).contains(&limit_mm)
        || !(1..=MAX_SUPPORT_CELLS).contains(&options.max_cells)
    {
        return Err(SupportErrorError::InvalidOptions);
    }
    let axes = [first, second].map(|s| [s.axes().0, s.axes().1]);
    if let Some(axis) = (0..2).find(|k| axes[0][*k].domain() != axes[1][*k].domain()) {
        return Err(SupportErrorError::DomainMismatch { axis });
    }
    let [us, vs] = [0, 1].map(|k| common(axes[0][k], axes[1][k]));
    let count = us.len() * vs.len();
    if count > options.max_cells {
        return Err(SupportErrorError::CellLimit {
            cells: count,
            limit: options.max_cells,
        });
    }

    let origin = first.poles()[0];
    let [a, b] = [first, second].map(|s| homogeneous(s, origin));
    let degrees = axes.map(|x| x.map(Axis::degree));
    // A - B and V - W. With equal axes they are splines themselves, formed
    // from the stored numbers: w (P - Q) + (w - v) (Q - O).
    let split: Option<Vec<H>> = (axes[0] == axes[1]).then(|| {
        let pole = |k: usize| {
            let (p, q) = (first.poles()[k], second.poles()[k]);
            let (w, v) = (I::point(first.weights()[k]), I::point(second.weights()[k]));
            let c = |i: usize| {
                w * (I::point(p[i]) - I::point(q[i]))
                    + (w - v) * (I::point(q[i]) - I::point(origin[i]))
            };
            [c(0), c(1), c(2), v - w]
        };
        (0..a.len()).map(pole).collect()
    });

    let mut search = Search {
        degree: [0, 1].map(|k| degrees[0][k] + degrees[1][k]),
        witness: None,
    };
    let mut leaves: Vec<Work> = vec![];
    for v in &vs {
        for u in &us {
            let x = net(axes[0], &a, [u, v], 0);
            let y = net(axes[1], &b, [u, v], 1);
            let poly = |n: &[H], side: usize, k: usize| Poly::of(n, degrees[side], k);
            let (w, z) = (poly(&x, 0, 3), poly(&y, 1, 3));
            let d = w.times(&z);
            let difference = match &split {
                Some(s) => Some(net(axes[0], s, [u, v], 0)),
                None if degrees[0] == degrees[1] => {
                    let pair = x.iter().zip(&y);
                    let one =
                        |(x, y): (&H, &H)| [x[0] - y[0], x[1] - y[1], x[2] - y[2], y[3] - x[3]];
                    Some(pair.map(one).collect())
                }
                None => None,
            };
            let n: [Vec<I>; 3] = std::array::from_fn(|k| {
                let (l, r) = match &difference {
                    Some(e) => (
                        poly(e, 0, k).times(&z),
                        poly(&y, 1, k).times(&poly(e, 0, 3)),
                    ),
                    None => (
                        poly(&x, 0, k).times(&z),
                        poly(&y, 1, k).times(&w).into_iter().map(|c| -c).collect(),
                    ),
                };
                l.into_iter().zip(r).map(|(l, r)| l + r).collect()
            });
            let [p, q] = search.degree;
            let coefficient = |k: usize| {
                let c = I::point(binomial(p, k % (p + 1)) * binomial(q, k / (p + 1)));
                [n[0][k], n[1][k], n[2][k], d[k]].map(|x| x.over(c))
            };
            leaves.push(search.enter(Work {
                net: (0..d.len()).map(coefficient).collect(),
                halvings: [0; 2],
                cell: SupportErrorCell {
                    first_span: [u.at[0], v.at[0]],
                    second_span: [u.at[1], v.at[1]],
                    knots: [u.knots, v.knots],
                    fraction: [[0., 1.]; 2],
                    upper_mm: 0.,
                    denominator_lower: 0.,
                },
            })?);
        }
    }

    let mut used = count;
    loop {
        let worst = (0..leaves.len())
            .max_by(|a, b| {
                leaves[*a]
                    .cell
                    .upper_mm
                    .total_cmp(&leaves[*b].cell.upper_mm)
            })
            .ok_or(SupportErrorError::Range)?;
        let witness = search.witness.ok_or(SupportErrorError::Range)?;
        let upper = leaves[worst].cell.upper_mm;
        let over = witness.lower_mm > limit_mm;
        let can = used + 2 <= options.max_cells
            && leaves[worst].halvings.iter().any(|h| *h < MAX_HALVINGS);
        if over || upper <= limit_mm || !can {
            if !over && !upper.is_finite() {
                return Err(SupportErrorError::Range);
            }
            let cells: Vec<_> = leaves.iter().map(|w| w.cell).collect();
            let least = cells.iter().map(|c| c.denominator_lower);
            let report = SupportErrorReport {
                limit_mm,
                upper_bound_mm: upper,
                denominator_lower: least.fold(f64::INFINITY, f64::min),
                witness,
                cells,
                cells_used: used,
            };
            return if over {
                Err(SupportErrorError::Exceeded(report.into()))
            } else if upper <= limit_mm {
                Ok(report)
            } else {
                Err(SupportErrorError::Unresolved(report.into()))
            };
        }
        // Halve where the larger half gets smaller, then the smaller half, or
        // else in the direction halved less.
        let w = leaves.swap_remove(worst);
        let first = usize::from(w.halvings[1] < w.halvings[0]);
        let mut best: Option<([f64; 2], [Work; 2])> = None;
        for axis in [first, 1 - first] {
            if w.halvings[axis] == MAX_HALVINGS {
                continue;
            }
            let parts = search.halve(&w, axis)?;
            let [a, b] = [0, 1].map(|k| parts[k].cell.upper_mm);
            let rank = [a.max(b), a.min(b)];
            if best.as_ref().is_none_or(|(r, _)| rank < *r) {
                best = Some((rank, parts));
            }
        }
        let (_, parts) = best.ok_or(SupportErrorError::Range)?;
        leaves.extend(parts);
        used += 2;
    }
}
