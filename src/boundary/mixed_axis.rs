//! Knotted sides and order changes on U edges and V edges at once.
//!
//! The cell march of the parent module cuts in one direction. Here the patch
//! is one tensor spline with cuts in both, so that interior continuity is a
//! property of its two knot vectors. No pole is fitted:
//!
//! - A side of order k prescribes the first k + 1 homogeneous transverse
//!   derivatives along its edge. They are splines in the patch's own knots,
//!   so their coefficients are polar values of the original strips.
//! - The weights are the candidate's. A strip has the same Cartesian jets
//!   under any factor that is constant along the edge, and the patch weights
//!   fix that factor. Weights that do not factor this way are refused.
//! - Everything else, in particular all four boundaries, stays.
//!
//! Sides on different axes meet only in the corner blocks. At a corner with
//! orders k (U edge) and l (V edge) the homogeneous derivatives (a, b) with
//! a <= k and b <= l are given twice, and so are (a, 0) and (0, b) by the
//! locked boundaries. The data are compatible exactly if all of them agree.
//! A strip is affine across its edge in the chart of its face. Two strips of
//! one smooth surface hence agree only if the edge map that crosses a side of
//! order k is, in that chart, linear through order k at the corner.
//!
//! Some contradictions do not depend on any choice of maps and speeds: the
//! tangent planes of both faces and of the two boundaries must be the same,
//! two sides of order 1 or more fix the same twist II(s, t), and a side of
//! order 2 fixes the normal curvature of the boundary that crosses it.
//! `CornerCause` names them.
use super::corner_conflict::unit;
use super::*;
use crate::differential::composed_normal_pairs;

/// Largest pole distance at which doubly given corner data are one datum.
const CORNER_MM: f64 = POSITION_MM;
/// Relative constancy of the weight factor along an edge, as in `extend`.
const WEIGHT: f64 = 1e-10;

/// Invariants of the original data at one corner, where they are defined.
/// Curvatures are per mm along unit tangents of the two boundaries.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct CornerMeasure {
    /// Largest angle between the normals that the boundaries and the faces of
    /// order 1 or more have there.
    pub normal_angle_deg: Option<f64>,
    /// Difference of the twists fixed by both faces.
    pub twist_gap: Option<f64>,
    /// Difference between a face of order 2 and the crossing boundary.
    pub curvature_gap: Option<f64>,
}

/// Why corner data contradict each other.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CornerCause {
    /// Different tangent planes. No choice of maps helps.
    Normal,
    /// Different twists. No choice of maps helps.
    Twist,
    /// A boundary does not have the normal curvature of a face of order 2.
    /// No choice of maps helps.
    Curvature,
    /// Through total order 2 the geometry agrees within the gates, but the
    /// stated maps and speeds do not.
    Parametrization,
    /// Derivatives of total order 3 or 4 differ. Not classified further.
    HigherOrder,
}

/// Agreement of the doubly given data at one corner.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct CornerReport {
    /// The U edge and the V edge that meet there.
    pub corner: [Edge; 2],
    /// Orders of their sides, `None` where the edge has no side.
    pub orders: [Option<usize>; 2],
    /// Largest distance of two values given for one pole. This decides.
    pub pole_gap_mm: f64,
    /// Measured difference of every derivative given twice, as `[a][b]`
    /// inward in U and V per unit edge fraction, with all lower differences
    /// included. Diagnostic only: no gate applies to these numbers.
    pub derivative_gaps_mm: [[Option<f64>; 3]; 3],
    pub measure: CornerMeasure,
}

#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum MixedAxisError {
    /// Every refusal of the single-axis route, with its numbers.
    Knotted(KnottedSideError),
    /// Two sources prescribe different homogeneous derivatives at a corner.
    /// `derivative` names the first pole that differs by more than the gate.
    /// A lower derivative whose own pole is within the gate can carry a part
    /// of the contradiction. It enters `gap_mm` but is not named.
    Corner {
        corner: [Edge; 2],
        side: usize,
        /// The other side, or `None` for the locked candidate boundary.
        against: Option<usize>,
        /// Inward derivatives in U and V, per unit edge fraction.
        derivative: [usize; 2],
        /// Difference of that derivative, from all poles that enter it. The
        /// poles of lower derivatives may differ too, by up to the gate.
        gap_mm: f64,
        /// Difference of the pole it adds, the first one above the gate.
        pole_gap_mm: f64,
        cause: CornerCause,
        measure: CornerMeasure,
    },
    /// The candidate weights are not the strip weights times a factor that is
    /// constant along the edge, through the order of the segment.
    Weights { side: usize, segment: usize },
    /// Two distinct knots of one surface, the candidate (`None`) or a side,
    /// are closer than one event can be told from another. They are neither
    /// merged nor solved. A domain or run end counts as a knot.
    NearKnots {
        side: Option<usize>,
        /// Direction of the patch in which they follow each other.
        direction: Direction,
        fractions: [f64; 2],
    },
}
impl<T: Into<KnottedSideError>> From<T> for MixedAxisError {
    fn from(value: T) -> Self {
        Self::Knotted(value.into())
    }
}

#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct CertifiedMixedAxisSides {
    /// The patch keeps both parameter domains and the weights of the
    /// candidate, refined to its knots.
    pub boundary: TrimMatchedBoundary,
    pub sides: Vec<NeighborSideReport>,
    pub eliminated: Vec<EliminatedKnots>,
    /// Interior lines at constant fractions of U, then of V.
    pub lines: [Vec<InteriorLine>; 2],
    pub corners: Vec<CornerReport>,
    /// Poles of every cell with the strips beside it, in U then V, each at
    /// most `NETWORK_POLES`.
    pub cell_poles: Vec<usize>,
    /// Nonempty knot spans of the returned patch in U and V, counted on its
    /// stored knots.
    pub spans: [usize; 2],
    /// Coefficient pairs the normal guard evaluated on those spans.
    pub normal_pairs: usize,
    /// Largest distance, in edge fractions, between any two of the knots and
    /// order changes that share one line of the patch. Each is within 1e-12
    /// of the line, so two of them can be up to 2e-12 apart. No knot is
    /// moved. The proofs use every surface with its own knots.
    pub line_spread: f64,
}

type Homogeneous = [f64; 4];

fn lift(p: Point, w: f64) -> Homogeneous {
    [p[0] * w, p[1] * w, p[2] * w, w]
}
fn blend(terms: &[(f64, Homogeneous)]) -> Homogeneous {
    std::array::from_fn(|k| terms.iter().map(|(f, h)| f * h[k]).sum())
}
/// Polar value of the polynomial that a spline has on `[t_span, t_span+1]`.
fn polar(knots: &[f64], rows: &[Homogeneous], span: usize, args: &[f64]) -> Homogeneous {
    let p = args.len();
    let mut d: Vec<Homogeneous> = rows[span - p..=span].to_vec();
    for (r, x) in args.iter().enumerate() {
        for j in (r + 1..=p).rev() {
            let i = span - p + j;
            let (a, b) = (knots[i], knots[i + p - r]);
            let f = (x - a) / (b - a);
            d[j] = blend(&[(1. - f, d[j - 1]), (f, d[j])]);
        }
    }
    d[p]
}

/// Homogeneous weight of one pole row at a native parameter.
fn weight_at(axis: &Axis, row: &[f64], x: f64) -> Option<f64> {
    let (k, p) = (axis.knots(), axis.degree());
    let span = (p..row.len()).rfind(|s| k[*s] <= x && k[*s] < k[s + 1])?;
    let rows: Vec<Homogeneous> = row.iter().map(|w| [0., 0., 0., *w]).collect();
    Some(polar(k, &rows, span, &vec![x; p])[3])
}

/// `eliminate`, followed by the removal of whole inner knots. Inverse
/// insertion runs through all poles of a line and loses high continuity to
/// rounding. Here every new pole is the polar value of the nearest cell
/// instead. The gate is the same bound against the original surface.
fn simplify(s: &Surface) -> Result<(Surface, usize, f64), Error> {
    let (mut best, mut count, mut deviation) = eliminate(s)?;
    for t in inner_knots(best.axes().0) {
        let (old, v) = best.axes();
        let (p, n) = (old.degree(), old.pole_count());
        let k = old.knots();
        let knots: Vec<f64> = k.iter().copied().filter(|x| *x != t).collect();
        let origin = best.poles()[0];
        let rows = best.poles().chunks(n).zip(best.weights().chunks(n));
        let (mut poles, mut weights) = (vec![], vec![]);
        for (q, w) in rows {
            let row: Vec<Homogeneous> = q
                .iter()
                .zip(w)
                .map(|(q, w)| lift(std::array::from_fn(|i| q[i] - origin[i]), *w))
                .collect();
            for i in 0..knots.len() - p - 1 {
                let args = &knots[i + 1..=i + p];
                let outside = |j: usize| {
                    let (l, r) = (k[j], k[j + 1]);
                    args.iter().filter(|x| **x < l || **x > r).count()
                };
                let (from, to) = (knots[i], knots[i + p + 1]);
                let span = (p..n)
                    .filter(|j| k[*j] < k[j + 1] && k[*j] >= from && k[j + 1] <= to)
                    .min_by_key(|j| outside(*j))
                    .ok_or(Error::InvalidInput)?;
                let h = polar(k, &row, span, args);
                poles.push(std::array::from_fn(|i| origin[i] + h[i] / h[3]));
                weights.push(h[3]);
            }
        }
        let Ok(next) = Axis::new(p, knots).and_then(|u| Surface::new(u, v.clone(), poles, weights))
        else {
            continue;
        };
        let mut restored = next.clone();
        let original = s.axes().0.knots();
        for x in inner_knots(s.axes().0) {
            let want = original.iter().filter(|k| **k == x).count();
            let have = next.axes().0.knots().iter().filter(|k| **k == x).count();
            for _ in have..want {
                restored = insert_knot(&restored, Direction::U, x)?;
            }
        }
        let bound = surface_deviation_bound(s, &restored)?;
        if bound.is_finite() && bound <= ELIMINATION_MM {
            count = original.len() - next.axes().0.knots().len();
            (best, deviation) = (next, bound);
        }
    }
    Ok((best, count, deviation))
}

fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1., |c, i| c * (n - i) as f64 / (i + 1) as f64)
}

/// Divide a strip by the weight polynomial of its trim curve. `None` unless
/// multiplying again reproduces every homogeneous coefficient.
///
/// A composed strip carries one such factor per degree of the face in both
/// parameters. Along an isoparametric trim only one of the two degrees
/// enters, so the others are common factors without geometry.
fn divide(strip: &Surface, curve: &UvCurve) -> Option<Surface> {
    let (along, across) = strip.axes();
    let [lo, hi] = curve.axis().domain();
    let (n, m) = (along.degree(), curve.weights().len() - 1);
    if n <= m {
        return None;
    }
    let mut cells = vec![];
    for w in along.knots().windows(2).filter(|w| w[0] < w[1]) {
        let cell = restrict_surface(strip, [[w[0], w[1]], across.domain()]).ok()?;
        let ends = [w[0], w[1]].map(|x| (x - lo) / (hi - lo));
        // Scaled Bernstein coefficients of the divisor on this cell.
        let d: Vec<f64> = (0..=m)
            .map(|j| {
                let mut b = curve.weights().to_vec();
                for r in 0..m {
                    let x = ends[usize::from(r < j)];
                    b = b.windows(2).map(|b| b[0] + x * (b[1] - b[0])).collect();
                }
                b[0] * choose(m, j)
            })
            .collect();
        let origin = cell.poles()[0];
        let (mut poles, mut weights) = (vec![], vec![]);
        for (q, w) in cell.poles().chunks(n + 1).zip(cell.weights().chunks(n + 1)) {
            let row: Vec<Homogeneous> = (0..=n)
                .map(|i| {
                    let p = std::array::from_fn(|k| q[i][k] - origin[k]);
                    lift(p, w[i] * choose(n, i))
                })
                .collect();
            // From both ends, which keeps the rounding of each half small.
            let mut c = vec![[0.; 4]; n - m + 1];
            let middle = (n - m) / 2;
            for i in 0..=middle {
                let mut terms = vec![(1., row[i])];
                terms.extend((1..=i.min(m)).map(|j| (-d[j], c[i - j])));
                c[i] = blend(&terms).map(|x| x / d[0]);
            }
            for i in (middle + 1..=n - m).rev() {
                let mut terms = vec![(1., row[i + m])];
                terms.extend((1..=m.min(n - m - i)).map(|j| (-d[m - j], c[i + j])));
                c[i] = blend(&terms).map(|x| x / d[m]);
            }
            for (i, old) in row.iter().enumerate() {
                let range = i.saturating_sub(m)..=i.min(n - m);
                let terms: Vec<_> = range.map(|k| (d[i - k], c[k])).collect();
                let new = blend(&terms);
                let gap = (0..3).map(|k| (new[k] - old[k]).abs()).sum::<f64>() / old[3];
                let same = (new[3] / old[3] - 1.).abs() <= WEIGHT;
                if !(same && gap <= ELIMINATION_MM) {
                    return None;
                }
            }
            for (i, h) in c.iter().enumerate() {
                poles.push(std::array::from_fn(|k| origin[k] + h[k] / h[3]));
                weights.push(h[3] / choose(n - m, i));
            }
        }
        let knots = [vec![w[0]; n - m + 1], vec![w[1]; n - m + 1]].concat();
        let axis = Axis::new(n - m, knots).ok()?;
        cells.push(Surface::new(axis, across.clone(), poles, weights).ok()?);
    }
    join_strips(cells).ok()
}

/// Remove as many common factors from the strips of a side as the candidate
/// weights on that edge show. The choice is only a proposal. Whether the
/// weights agree is decided on coefficients in `prescribe`.
fn without_factors(
    candidate: &Surface,
    m: &NeighborSideMatch<'_>,
    p: Prepared,
    side: usize,
) -> Result<Prepared, MixedAxisError> {
    let turned;
    let stated = if matches!(m.candidate_edge, Edge::UMin | Edge::UMax) {
        turned = exchange(candidate)?;
        &turned
    } else {
        candidate
    };
    let (axis, other) = stated.axes();
    let n = axis.pole_count();
    let last = matches!(m.candidate_edge, Edge::UMax | Edge::VMax);
    let start = if last {
        (other.pole_count() - 1) * n
    } else {
        0
    };
    let border = &stated.weights()[start..start + n];
    let spread = |strips: &[Surface]| -> f64 {
        let mut worst = 0_f64;
        for s in strips {
            let along = s.axes().0;
            let [a, b] = along.domain();
            let [lo, hi] = axis.domain();
            let mut first = None;
            for i in 0..5 {
                let f = a + (b - a) * (0.1 + 0.2 * i as f64);
                let own = weight_at(along, &s.weights()[..along.pole_count()], f);
                let Some((x, y)) = weight_at(axis, border, lo + (hi - lo) * f).zip(own) else {
                    return f64::INFINITY;
                };
                let first = *first.get_or_insert(x / y);
                worst = worst.max((x / y / first - 1.).abs());
            }
        }
        worst
    };
    let mut curves = vec![];
    for (c, piece) in m.segments.iter().zip(admit(m, side)?) {
        curves.push(segment_curve(
            candidate,
            m.candidate_edge,
            &c.segment,
            &piece,
            c.reverse,
            c.uv_offset,
            c.side_interval,
            c.correspondence,
        )?);
    }
    let mut now = p.strips.clone();
    let mut best = (spread(&now), now.clone());
    while let Some(next) = now
        .iter()
        .zip(&curves)
        .map(|(s, c)| divide(s, c))
        .collect::<Option<Vec<_>>>()
    {
        now = next;
        // Equal weights prefer the lower degree.
        let here = spread(&now);
        if here <= best.0.max(WEIGHT) {
            best = (here, now.clone());
        }
    }
    Ok(Prepared {
        strips: best.1,
        ..p
    })
}

/// One direction of the patch in edge fractions.
struct Line {
    degree: usize,
    /// Knots of the patch as edge fractions.
    knots: Vec<f64>,
    cuts: Vec<f64>,
    orders: Vec<usize>,
}
impl Line {
    /// Width of the first or last cell.
    fn end_width(&self, last: bool) -> f64 {
        let n = self.knots.len();
        if last {
            self.knots[n - 1] - self.knots[n - 2 - self.degree]
        } else {
            self.knots[self.degree + 1] - self.knots[0]
        }
    }
    fn breaks(&self) -> Vec<f64> {
        let ends = [0., 1.];
        [&ends[..1], &self.cuts, &ends[1..]].concat()
    }
}

/// Values prescribed for the poles beside one edge: along index, row.
type Rows = std::collections::BTreeMap<(usize, usize), Point>;

/// Homogeneous rows 1..=order of one run, of order 1 or 2, as patch poles.
/// `border` and `weight` give the locked row and the candidate weights of the
/// edge. The first inner knot across it is at least double, because lines
/// have at most C2 at degree 5 or more, so one width scales both rows.
fn prescribe(
    run: &Run,
    speed: f64,
    line: &Line,
    [degree, width]: [f64; 2],
    border: &[Point],
    weight: &dyn Fn(usize, usize) -> f64,
    rows: &mut Vec<((usize, usize), Point)>,
) -> Option<()> {
    let (axis, across) = run.strip.axes();
    let (nu, q) = (axis.pole_count(), across.degree() as f64);
    let own = |v: usize| -> Vec<Homogeneous> {
        (0..nu)
            .map(|u| {
                lift(
                    run.strip.poles()[v * nu + u],
                    run.strip.weights()[v * nu + u],
                )
            })
            .collect()
    };
    // Derivatives across the edge at s = 0, towards the patch. A strip is one
    // Bezier span in s and runs away from the patch.
    let first: Vec<Vec<Homogeneous>> = (0..=run.order.min(across.degree())).map(own).collect();
    let derivative = |r: usize| -> Vec<Homogeneous> {
        (0..nu)
            .map(|u| match r {
                0 => first[0][u],
                1 => {
                    let f = -speed * q;
                    blend(&[(f, first[1][u]), (-f, first[0][u])])
                }
                _ if first.len() > 2 => {
                    let f = speed * speed * q * (q - 1.);
                    blend(&[(f, first[2][u]), (-2. * f, first[1][u]), (f, first[0][u])])
                }
                _ => [0.; 4],
            })
            .collect()
    };
    let source: Vec<_> = (0..=run.order).map(derivative).collect();
    let [a, b] = axis.domain();
    let p = line.degree;
    let mut factor: Option<[f64; 3]> = None;
    for i in 0..line.knots.len() - p - 1 {
        // The cell inside this run and the support of pole i that leaves the
        // fewest arguments outside.
        let args = &line.knots[i + 1..=i + p];
        let outside = |j: usize| {
            let (l, r) = (line.knots[j], line.knots[j + 1]);
            args.iter().filter(|x| **x < l || **x > r).count()
        };
        let Some(cell) = (i..=i + p)
            .filter(|j| line.knots[*j] < line.knots[j + 1])
            .filter(|j| line.knots[*j] >= a - SAME_CUT && line.knots[j + 1] <= b + SAME_CUT)
            .min_by_key(|j| outside(*j))
        else {
            continue;
        };
        let middle = (line.knots[cell] + line.knots[cell + 1]) / 2.;
        let k = axis.knots();
        let span = (p..nu).find(|s| k[*s] <= middle && middle < k[s + 1])?;
        let g: Vec<_> = source.iter().map(|s| polar(k, s, span, args)).collect();
        // Candidate weight derivatives in the same scaling.
        let w = [0, 1, 2].map(|r| if r <= run.order { weight(i, r) } else { 0. });
        let c = [degree / width, degree * (degree - 1.) / (width * width)];
        let dw = [w[0], c[0] * (w[1] - w[0]), c[1] * (w[2] - 2. * w[1] + w[0])];
        let l0 = dw[0] / g[0][3];
        let l1 = (dw[1] - l0 * g[1][3]) / g[0][3];
        let l2 = if run.order > 1 {
            (dw[2] - 2. * l1 * g[1][3] - l0 * g[2][3]) / g[0][3]
        } else {
            0.
        };
        let now = [l0, l1 * width, l2 * width * width];
        let kept = *factor.get_or_insert(now);
        let same = now
            .iter()
            .zip(&kept)
            .all(|(x, y)| (x - y).abs() <= WEIGHT * kept[0] * degree * degree);
        if !(l0 > 0. && l0.is_finite() && same) {
            return None;
        }
        let h0 = lift(border[i], w[0]);
        let h1 = blend(&[(l0, g[1]), (l1, g[0])]);
        let one = blend(&[(1., h0), (1. / c[0], h1)]);
        rows.push(((i, 1), std::array::from_fn(|k| one[k] / w[1])));
        if run.order > 1 {
            let h2 = blend(&[(l0, g[2]), (2. * l1, g[1]), (l2, g[0])]);
            let two = blend(&[(1., h0), (2. / c[0], h1), (1. / c[1], h2)]);
            rows.push(((i, 2), std::array::from_fn(|k| two[k] / w[2])));
        }
    }
    Some(())
}

/// Refine one direction of the candidate to the cuts and their continuity.
fn refine(base: Surface, cuts: &[f64], orders: &[usize]) -> Result<Surface, Error> {
    let mut s = base;
    for (f, order) in cuts.iter().zip(orders) {
        let t = native(s.axes().0, [0., 1.], *f);
        let p = s.axes().0.degree();
        loop {
            let have = s.axes().0.knots().iter().filter(|k| **k == t).count();
            if have + order >= p {
                break;
            }
            s = insert_knot(&s, Direction::U, t)?;
        }
    }
    Ok(s)
}

/// Sorted lines, each named by its first event, and the largest distance
/// between any two events of one line. An event joins the nearest line within
/// `SAME_CUT`.
fn name_lines(events: impl Iterator<Item = f64>) -> (Vec<f64>, f64) {
    // Name, least and greatest event.
    let mut lines: Vec<[f64; 3]> = vec![];
    for f in events {
        let near = lines
            .iter_mut()
            .filter(|l| (l[0] - f).abs() <= SAME_CUT)
            .min_by(|a, b| (a[0] - f).abs().total_cmp(&(b[0] - f).abs()));
        match near {
            Some(l) => *l = [l[0], l[1].min(f), l[2].max(f)],
            None => lines.push([f; 3]),
        }
    }
    lines.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let spread = lines.iter().map(|l| l[2] - l[1]).fold(0., f64::max);
    (lines.iter().map(|l| l[0]).collect(), spread)
}

/// Nonempty spans of the stored knots, however short.
fn spans(axis: &Axis) -> usize {
    axis.knots().windows(2).filter(|w| w[0] < w[1]).count()
}

/// Refuse distinct stored knots of one surface that `SAME_CUT` would name as
/// one event. Strips are stated on edge fractions, the candidate is not.
fn distinct(axis: &Axis, side: Option<usize>, direction: Direction) -> Result<(), MixedAxisError> {
    let [lo, hi] = axis.domain();
    let (origin, width) = if side.is_some() {
        (0., 1.)
    } else {
        (lo, hi - lo)
    };
    for w in axis.knots().windows(2).filter(|w| w[0] < w[1]) {
        if (w[1] - w[0]) / width <= SAME_CUT {
            return Err(MixedAxisError::NearKnots {
                side,
                direction,
                fractions: [w[0], w[1]].map(|k| (k - origin) / width),
            });
        }
    }
    Ok(())
}

fn fractions(axis: &Axis, cuts: &[f64]) -> Vec<f64> {
    let [lo, hi] = axis.domain();
    let named: Vec<(f64, f64)> = cuts
        .iter()
        .map(|f| (native(axis, [0., 1.], *f), *f))
        .collect();
    axis.knots()
        .iter()
        .map(|k| {
            named
                .iter()
                .find(|n| n.0 == *k)
                .map_or((k - lo) / (hi - lo), |n| n.1)
        })
        .collect()
}

/// Solve one patch with knotted sides or order changes on both axes, if the
/// data given twice at the corners agree. The stated orders, maps and speeds
/// are never changed. All proofs are those of `match_certified_knotted_sides`
/// and run on the patch as stated. That function and its refusals do not
/// change.
///
/// Poles beside the edges follow from the data, all others stay. There is no
/// fairness claim.
pub fn match_certified_mixed_axis_sides(
    candidate: &Surface,
    matches: &[NeighborSideMatch<'_>],
    normal_direction: Point,
) -> Result<CertifiedMixedAxisSides, MixedAxisError> {
    let prepared = prepare_all(candidate, matches, normal_direction)?
        .into_iter()
        .zip(matches)
        .enumerate()
        .map(|(side, (p, m))| without_factors(candidate, m, p, side))
        .collect::<Result<Vec<_>, _>>()?;
    let mut eliminated = vec![];
    let mut reduce = |side: Option<usize>, s: &Surface| -> Result<Surface, MixedAxisError> {
        let (reduced, count, deviation_mm) = simplify(s)?;
        if count > 0 {
            eliminated.push(EliminatedKnots {
                side,
                count,
                deviation_mm,
            });
        }
        Ok(reduced)
    };
    let base = reduce(None, candidate)?;
    // [0] has U first, [1] is the same candidate with V first.
    let mut base = exchange(&reduce(None, &exchange(&base)?)?)?;
    let mut runs: [Vec<Run>; 2] = [vec![], vec![]];
    for (side, (m, p)) in matches.iter().zip(&prepared).enumerate() {
        let axis = usize::from(matches!(m.candidate_edge, Edge::UMin | Edge::UMax));
        let mut start = 0;
        for end in m
            .changes()
            .into_iter()
            .map(|j| j + 1)
            .chain([m.segments.len()])
        {
            runs[axis].push(Run {
                side,
                order: m.segments[start].segment.order,
                strip: reduce(Some(side), &joined(m, p, start..end, side)?)?,
            });
            start = end;
        }
    }
    for (axis, d) in [Direction::U, Direction::V].into_iter().enumerate() {
        let along = runs[axis].iter().map(|r| r.strip.axes().0.degree()).max();
        let target = along.unwrap_or(0).max(5);
        while [base.axes().0, base.axes().1][axis].degree() < target {
            base = elevate_degree(&base, d)?;
        }
        let degree = [base.axes().0, base.axes().1][axis].degree();
        for r in &mut runs[axis] {
            while r.strip.axes().0.degree() < degree {
                r.strip = elevate_degree(&r.strip, Direction::U)?;
            }
        }
    }

    // Each direction as a cut in U of the patch stated with it first.
    let exchanged: Vec<NeighborSideMatch<'_>> = matches
        .iter()
        .map(|m| NeighborSideMatch {
            candidate_edge: exchange_edge(m.candidate_edge),
            ..*m
        })
        .collect();
    let mut lines = vec![];
    let mut line_spread = 0_f64;
    for (axis, stated) in [matches, &exchanged[..]].into_iter().enumerate() {
        let own = if axis == 0 {
            base.clone()
        } else {
            exchange(&base)?
        };
        let direction = [Direction::U, Direction::V][axis];
        distinct(own.axes().0, None, direction)?;
        for r in &runs[axis] {
            distinct(r.strip.axes().0, Some(r.side), direction)?;
        }
        let [lo, hi] = own.axes().0.domain();
        let changes = stated
            .iter()
            .filter(|m| matches!(m.candidate_edge, Edge::VMin | Edge::VMax))
            .flat_map(|m| {
                m.changes()
                    .into_iter()
                    .map(|j| m.segments[j].side_interval[1])
            });
        let knots = inner_knots(own.axes().0);
        let knots = knots.into_iter().map(|k| (k - lo) / (hi - lo));
        let faces = runs[axis]
            .iter()
            .flat_map(|r| inner_knots(r.strip.axes().0));
        let (cuts, spread) = name_lines(changes.chain(knots).chain(faces));
        line_spread = line_spread.max(spread);
        if cuts.len() + 1 > MAX_CELLS {
            return Err(KnottedSideError::CellLimit {
                cells: cuts.len() + 1,
                limit: MAX_CELLS,
            }
            .into());
        }
        let orders = cuts
            .iter()
            .map(|f| line_order(&own, stated, &prepared, &runs[axis], *f))
            .collect::<Result<Vec<_>, _>>()?;
        lines.push(Line {
            degree: own.axes().0.degree(),
            knots: vec![],
            cuts,
            orders,
        });
    }

    // All limits before any pole is computed.
    let cells = (lines[0].cuts.len() + 1) * (lines[1].cuts.len() + 1);
    if cells > MAX_CELLS {
        return Err(KnottedSideError::CellLimit {
            cells,
            limit: MAX_CELLS,
        }
        .into());
    }
    let pairs =
        composed_normal_pairs(lines[0].degree, lines[1].degree).ok_or(Error::InvalidInput)? * cells;
    if pairs > NORMAL_PAIRS {
        return Err(KnottedSideError::NormalBudget {
            pairs,
            limit: NORMAL_PAIRS,
        }
        .into());
    }
    let breaks = [lines[0].breaks(), lines[1].breaks()];
    let mut cell_poles = vec![];
    for j in 0..breaks[1].len() - 1 {
        for i in 0..breaks[0].len() - 1 {
            let mut poles = (lines[0].degree + 1) * (lines[1].degree + 1);
            for (axis, k) in [i, j].into_iter().enumerate() {
                let other = [j, i][axis];
                let (a, b) = (breaks[axis][k], breaks[axis][k + 1]);
                for r in &runs[axis] {
                    let last = matches!(matches[r.side].candidate_edge, Edge::VMax | Edge::UMax);
                    let beside = if last { breaks[1 - axis].len() - 2 } else { 0 };
                    let [lo, hi] = r.strip.axes().0.domain();
                    if other == beside && a >= lo - SAME_CUT && b <= hi + SAME_CUT {
                        poles += (lines[axis].degree + 1) * r.strip.axes().1.pole_count();
                    }
                }
            }
            if poles > NETWORK_POLES {
                return Err(KnottedSideError::NetworkBudget {
                    cell: cell_poles.len(),
                    poles,
                    limit: NETWORK_POLES,
                }
                .into());
            }
            cell_poles.push(poles);
        }
    }

    let base = refine(base, &lines[0].cuts, &lines[0].orders)?;
    let base = exchange(&refine(exchange(&base)?, &lines[1].cuts, &lines[1].orders)?)?;
    lines[0].knots = fractions(base.axes().0, &lines[0].cuts);
    lines[1].knots = fractions(base.axes().1, &lines[1].cuts);
    // The limits above hold for the stored knots, not only for named events.
    let spans = [spans(base.axes().0), spans(base.axes().1)];
    if spans != [0, 1].map(|d| lines[d].cuts.len() + 1) {
        return Err(NetworkError::Validation.into());
    }
    let count = [base.axes().0.pole_count(), base.axes().1.pole_count()];

    // Index of the pole at (along, row) beside an edge.
    let index = |edge: Edge, along: usize, row: usize| match edge {
        Edge::VMin => row * count[0] + along,
        Edge::VMax => (count[1] - 1 - row) * count[0] + along,
        Edge::UMin => along * count[0] + row,
        Edge::UMax => along * count[0] + count[0] - 1 - row,
    };
    let mut given: Vec<(usize, Rows)> = vec![];
    for (side, m) in matches.iter().enumerate() {
        let edge = m.candidate_edge;
        let axis = usize::from(matches!(edge, Edge::UMin | Edge::UMax));
        let last = matches!(edge, Edge::UMax | Edge::VMax);
        let other = &lines[1 - axis];
        let border: Vec<Point> = (0..count[axis])
            .map(|i| base.poles()[index(edge, i, 0)])
            .collect();
        let weight = |i: usize, r: usize| base.weights()[index(edge, i, r)];
        let mut all = vec![];
        // Order 0 prescribes the locked boundary only.
        for r in runs[axis].iter().filter(|r| r.side == side && r.order > 0) {
            prescribe(
                r,
                m.greatest(),
                &lines[axis],
                [other.degree as f64, other.end_width(last)],
                &border,
                &weight,
                &mut all,
            )
            .ok_or_else(|| {
                let start = r.strip.axes().0.domain()[0];
                let segment = m.segments.iter().position(|s| s.side_interval[1] > start);
                MixedAxisError::Weights {
                    side,
                    segment: segment.unwrap_or(0),
                }
            })?;
        }
        // Poles shared by two runs were checked by the junction rule.
        let mut rows = Rows::new();
        for (at, p) in all {
            if !p.iter().all(|x| x.is_finite()) {
                return Err(Error::InvalidInput.into());
            }
            rows.entry(at)
                .and_modify(|q| *q = std::array::from_fn(|k| (q[k] + p[k]) / 2.))
                .or_insert(p);
        }
        given.push((side, rows));
    }

    let corners = corner_blocks(candidate, &base, matches, &prepared, &lines, &given, &index)?;
    let mut poles = base.poles().to_vec();
    let mut hits = vec![0_usize; poles.len()];
    for (side, rows) in &given {
        let edge = matches[*side].candidate_edge;
        let axis = usize::from(matches!(edge, Edge::UMin | Edge::UMax));
        for ((along, row), p) in rows {
            if *along == 0 || along + 1 == count[axis] {
                // A locked boundary, already compared.
                continue;
            }
            let at = index(edge, *along, *row);
            hits[at] += 1;
            poles[at] = if hits[at] == 1 {
                *p
            } else {
                std::array::from_fn(|k| (poles[at][k] + p[k]) / 2.)
            };
        }
    }
    let surface = Surface::new(
        base.axes().0.clone(),
        base.axes().1.clone(),
        poles,
        base.weights().to_vec(),
    )?;
    let mut found = [vec![], vec![]];
    for (axis, line) in lines.iter().enumerate() {
        for (f, required) in line.cuts.iter().zip(&line.orders) {
            let continuity = guaranteed([surface.axes().0, surface.axes().1][axis], *f);
            if continuity < *required {
                return Err(KnottedSideError::InteriorContinuity {
                    fraction: *f,
                    required: *required,
                    available: continuity,
                }
                .into());
            }
            found[axis].push(InteriorLine {
                fraction: *f,
                continuity,
            });
        }
    }

    // The guard counts the cells of the stored knots itself.
    let normal = certify_composed_trim_normal(&surface, normal_direction)?;
    if normal.pairs != pairs {
        return Err(NetworkError::Validation.into());
    }
    let protected = protected_gap(candidate, &surface)?;
    let sides = matches
        .iter()
        .zip(prepared)
        .enumerate()
        .map(|(side, (m, p))| prove(&surface, m, p.measures, side))
        .collect::<Result<_, _>>()?;
    Ok(CertifiedMixedAxisSides {
        boundary: TrimMatchedBoundary {
            patch: BoundaryPatch {
                surface,
                projected_normal_lower_bound: normal.lower_bound,
            },
            native_edges: vec![],
            edges: vec![],
            max_protected_edge_gap_mm: protected,
            bridge_regularity: None,
        },
        sides,
        eliminated,
        lines: found,
        corners,
        cell_poles,
        spans,
        normal_pairs: normal.pairs,
        line_spread,
    })
}

/// Coefficients of the first poles in the end derivatives 0, 1 and 2 of a
/// clamped spline, from its actual knots. The sign is inward.
fn end_rows(line: &Line, last: bool) -> [[f64; 3]; 3] {
    let (k, p) = (&line.knots, line.degree);
    // Distance of the i-th knot after the end run from the end.
    let reach = |i: usize| {
        if last {
            k[k.len() - 1] - k[k.len() - 1 - p - i]
        } else {
            k[p + i] - k[0]
        }
    };
    let (p, a, b) = (p as f64, reach(1), reach(2));
    let f = p * (p - 1.) / a;
    [
        [1., 0., 0.],
        [-p / a, p / a, 0.],
        [f / a, -f * (1. / a + 1. / b), f / b],
    ]
}

/// Difference of two Cartesian corner jets with the same weights. `d` holds
/// the differences of the poles. The quotient rule is linear in the
/// homogeneous numerators, so it applies to differences without cancellation
/// and keeps every contribution of a lower derivative.
fn jet_gap(rows: [[[f64; 3]; 3]; 2], w: &[[f64; 3]; 3], d: &[[Point; 3]; 3]) -> [[Point; 3]; 3] {
    let sum = |a: usize, b: usize, value: &dyn Fn(usize, usize) -> f64| -> f64 {
        (0..=a)
            .flat_map(|i| (0..=b).map(move |j| (i, j)))
            .map(|(i, j)| rows[0][a][i] * rows[1][b][j] * value(i, j))
            .sum()
    };
    let mut out = [[[0.; 3]; 3]; 3];
    for a in 0..3 {
        for b in 0..3 {
            let mut h: Point = std::array::from_fn(|k| sum(a, b, &|i, j| w[i][j] * d[i][j][k]));
            for i in 0..=a {
                for j in 0..=b {
                    if i + j > 0 {
                        let c = choose(a, i) * choose(b, j) * sum(i, j, &|x, y| w[x][y]);
                        let lower = out[a - i][b - j];
                        h = std::array::from_fn(|k| h[k] - c * lower[k]);
                    }
                }
            }
            out[a][b] = h.map(|x| x / w[0][0]);
        }
    }
    out
}

/// Compare everything given twice at the four corners.
///
/// Admission compares poles. Derivative differences are measured beside it
/// and decide nothing.
fn corner_blocks(
    candidate: &Surface,
    base: &Surface,
    matches: &[NeighborSideMatch<'_>],
    prepared: &[Prepared],
    lines: &[Line],
    given: &[(usize, Rows)],
    index: &dyn Fn(Edge, usize, usize) -> usize,
) -> Result<Vec<CornerReport>, MixedAxisError> {
    let count = [base.axes().0.pole_count(), base.axes().1.pole_count()];
    let mut reports = vec![];
    for corner in [
        [Edge::UMin, Edge::VMin],
        [Edge::UMax, Edge::VMin],
        [Edge::UMin, Edge::VMax],
        [Edge::UMax, Edge::VMax],
    ] {
        let last = [corner[0] == Edge::UMax, corner[1] == Edge::VMax];
        // Poles counted inward from the corner in U and V.
        let at =
            |a: usize, b: usize| index(corner[1], if last[0] { count[0] - 1 - a } else { a }, b);
        let sides = corner.map(|e| matches.iter().position(|m| m.candidate_edge == e));
        let order = |i: usize| {
            sides[i].map(|s| {
                let own = matches[s].segments;
                // The segment that reaches this corner.
                own[if last[1 - i] { own.len() - 1 } else { 0 }]
                    .segment
                    .order
            })
        };
        let orders = [order(0), order(1)];
        if orders == [None, None] {
            continue;
        }
        // Side 0 gives row a at along b, side 1 row b at along a.
        let value = |i: usize, a: usize, b: usize| -> Option<Point> {
            let (along, row) = if i == 0 { (b, a) } else { (a, b) };
            if row == 0 || row > orders[i]? {
                return None;
            }
            let along = if last[1 - i] {
                count[1 - i] - 1 - along
            } else {
                along
            };
            given[sides[i]?].1.get(&(along, row)).copied()
        };
        let locked = |a: usize, b: usize| (a == 0 || b == 0).then(|| base.poles()[at(a, b)]);
        // All poles as one source states them: its own rows, and the locked
        // boundary where it has none.
        let block = |i: Option<usize>, a: usize, b: usize| -> Option<Point> {
            i.and_then(|i| value(i, a, b)).or_else(|| locked(a, b))
        };
        let end = [end_rows(&lines[0], last[0]), end_rows(&lines[1], last[1])];
        let w = std::array::from_fn(|a| std::array::from_fn(|b| base.weights()[at(a, b)]));
        let residual = |x: usize, y: Option<usize>, [a, b]: [usize; 2]| -> Option<f64> {
            let mut d = [[[0.; 3]; 3]; 3];
            for (i, row) in d.iter_mut().enumerate().take(a + 1) {
                for (j, d) in row.iter_mut().enumerate().take(b + 1) {
                    let (x, y) = (block(Some(x), i, j)?, block(y, i, j)?);
                    *d = std::array::from_fn(|k| x[k] - y[k]);
                }
            }
            let gap = crate::norm(jet_gap(end, &w, &d)[a][b]);
            gap.is_finite().then_some(gap)
        };
        let mut worst = 0_f64;
        let mut gaps = [[None; 3]; 3];
        let mut fault = None;
        for total in 1..=4_usize {
            for (a, row) in gaps.iter_mut().enumerate().take(total + 1) {
                let b = total - a;
                if b > 2 {
                    continue;
                }
                let both = [value(0, a, b), value(1, a, b)];
                let (i, x, other, y) = match (both, locked(a, b)) {
                    ([Some(x), _], Some(y)) => (0, x, None, y),
                    ([_, Some(x)], Some(y)) => (1, x, None, y),
                    ([Some(x), Some(y)], None) => (0, x, Some(1), y),
                    _ => continue,
                };
                let pole = crate::distance(x, y);
                let gap = residual(i, other, [a, b]).filter(|_| pole.is_finite());
                let Some(gap) = gap else {
                    return Err(Error::InvalidInput.into());
                };
                worst = worst.max(pole);
                row[b] = Some(gap);
                if pole > CORNER_MM && fault.is_none() {
                    let other = other.and_then(|o| sides[o]);
                    fault = Some((sides[i].unwrap_or(0), other, [a, b], gap, pole));
                }
            }
        }
        let measure = measure(candidate, prepared, last, sides, orders)?;
        if let Some((side, against, derivative, gap_mm, pole_gap_mm)) = fault {
            return Err(MixedAxisError::Corner {
                corner,
                side,
                against,
                derivative,
                gap_mm,
                pole_gap_mm,
                cause: cause(derivative, &measure),
                measure,
            });
        }
        reports.push(CornerReport {
            corner,
            orders,
            pole_gap_mm: worst,
            derivative_gaps_mm: gaps,
            measure,
        });
    }
    Ok(reports)
}

fn cause(derivative: [usize; 2], m: &CornerMeasure) -> CornerCause {
    let above = |x: Option<f64>, gate: f64| x.is_some_and(|x| x > gate);
    if above(m.normal_angle_deg, 0.1) {
        CornerCause::Normal
    } else if above(m.curvature_gap, 1e-7) {
        CornerCause::Curvature
    } else if above(m.twist_gap, 1e-7) {
        CornerCause::Twist
    } else if derivative[0] + derivative[1] > 2 {
        CornerCause::HigherOrder
    } else {
        CornerCause::Parametrization
    }
}

/// Invariants from the jets of the original boundaries and strips.
fn measure(
    candidate: &Surface,
    prepared: &[Prepared],
    last: [bool; 2],
    sides: [Option<usize>; 2],
    orders: [Option<usize>; 2],
) -> Result<CornerMeasure, MixedAxisError> {
    let (u, v) = candidate.axes();
    let rail = candidate.jet(
        u.domain()[usize::from(last[0])],
        v.domain()[usize::from(last[1])],
    )?;
    let mut out = CornerMeasure::default();
    // Boundary directions as functions of U and V. Their sign does not matter
    // for the curvatures and matters twice for the twist.
    let (Some(s), Some(t)) = (unit(rail[1][0]), unit(rail[0][1])) else {
        return Ok(out);
    };
    let Some(normal) = unit(crate::cross(s, t)) else {
        return Ok(out);
    };
    let bend = |d: Point, dd: Point| dot(dd, normal) / dot(d, d);
    let curvature = [bend(rail[1][0], rail[2][0]), bend(rail[0][1], rail[0][2])];
    let mut twists = [None, None];
    for i in 0..2 {
        let (Some(side), Some(order)) = (sides[i], orders[i]) else {
            continue;
        };
        if order == 0 {
            continue;
        }
        let end = last[1 - i];
        let strips = &prepared[side].strips;
        let strip = &strips[if end { strips.len() - 1 } else { 0 }];
        let g = analyze(&strip.jet(strip.axes().0.domain()[usize::from(end)], 0.)?)?;
        let sign = if dot(g.normal, normal) < 0. { -1. } else { 1. };
        let angle = crate::norm(crate::cross(g.normal, normal))
            .atan2(sign * dot(g.normal, normal))
            .to_degrees();
        out.normal_angle_deg = Some(out.normal_angle_deg.map_or(angle, |a| a.max(angle)));
        let form = |x: Point, y: Point| -> f64 {
            (0..3)
                .flat_map(|i| (0..3).map(move |j| (i, j)))
                .map(|(i, j)| sign * x[i] * y[j] * g.shape_operator[i][j])
                .sum()
        };
        twists[i] = Some(form(s, t));
        if order > 1 {
            // A side on a U edge is crossed by the boundary that runs in U.
            let d = [s, t][i];
            let gap = (form(d, d) - curvature[i]).abs();
            out.curvature_gap = Some(out.curvature_gap.map_or(gap, |g| g.max(gap)));
        }
    }
    if let [Some(a), Some(b)] = twists {
        out.twist_gap = Some((a - b).abs());
    }
    let values = [out.normal_angle_deg, out.twist_gap, out.curvature_gap];
    if values.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::InvalidInput.into());
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(knots: &[f64]) -> Line {
        Line {
            degree: 5,
            knots: knots.to_vec(),
            cuts: vec![],
            orders: vec![],
        }
    }

    #[test]
    fn spread_is_taken_over_all_pairs_of_a_line() {
        let d = 0.8e-12;
        let (a, b, c) = (0.5 - d, 0.5, 0.5 + d);
        for order in [[b, a, c], [b, c, a]] {
            let (lines, spread) = name_lines(order.into_iter().chain([0.75]));
            assert_eq!((lines, spread), (vec![b, 0.75], c - a));
        }
        // A line keeps the name of its first event, as before.
        let (lines, spread) = name_lines([a, b, c].into_iter());
        assert_eq!((lines, spread), (vec![a, c], c - b));
        assert_eq!(name_lines([b, 0.25].into_iter()), (vec![0.25, b], 0.));
    }

    /// End derivatives of a spline with simple and unequal first knots, from
    /// the native jets of a surface with the same axis.
    #[test]
    fn end_rows_follow_every_knot() {
        let mut k = vec![0.; 6];
        k.extend([0.01, 0.07, 0.6, 0.97, 0.995]);
        k.extend([1.; 6]);
        let u = Axis::new(5, k.clone()).unwrap();
        let v = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
        let n = u.pole_count();
        let z = |i: usize| ((i * i * 7) % 11) as f64;
        let q = (0..2 * n).map(|i| [(i % n) as f64, (i / n) as f64, z(i % n)]);
        let s = Surface::new(u, v, q.collect(), vec![1.; 2 * n]).unwrap();
        for last in [false, true] {
            let rows = end_rows(&line(&k), last);
            let j = s.jet_ordered(f64::from(last), 0., 2).unwrap();
            for (a, row) in rows.iter().enumerate() {
                let own: f64 = (0..3)
                    .map(|i| row[i] * z(if last { n - 1 - i } else { i }))
                    .sum();
                let sign = if last && a == 1 { -1. } else { 1. };
                let want = sign * j[a][0][2];
                assert!(
                    (own - want).abs() <= 1e-12 * want.abs().max(1.),
                    "{own} {want}"
                );
            }
        }
    }

    /// With unit weights and unit widths the second difference of an offset
    /// that sits in the first pole alone is minus two times its first one.
    #[test]
    fn lower_offsets_enter_higher_derivatives() {
        let rows = [end_rows(&line(&[[0.; 6], [1.; 6]].concat()), false); 2];
        let mut d = [[[0.; 3]; 3]; 3];
        d[1][0][2] = 1.;
        let g = jet_gap(rows, &[[1.; 3]; 3], &d);
        assert_eq!([g[0][0][2], g[1][0][2], g[2][0][2]], [0., 5., -40.]);
        assert_eq!([g[1][1][2], g[2][2][2]], [-25., -800.]);
        d[1][0][2] = f64::MAX;
        assert!(!jet_gap(rows, &[[1.; 3]; 3], &d)[2][2][2].is_finite());
    }
}
