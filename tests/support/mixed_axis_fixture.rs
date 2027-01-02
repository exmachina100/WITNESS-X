//! Closed-form source with genuine knots and order changes on all four sides.
//!
//! In the plane, x = X(u) and y = Y(v) are rational with denominators
//! 1 + d u (1 - u). Both are linear through second order at both ends. The
//! ground surface is (x + a y^2, y + b x^2, z) with z a sum of products
//! A(x) B(y) of cubic splines. Every face repeats it to second order beside
//! its own edge, and has a knot only in the spline that belongs to that edge.
#![allow(dead_code)]
use witness_x::{
    boundary::{NeighborSegment, NeighborSideMatch, TrimCorrespondence, TrimSideSegment},
    network::Edge,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};

pub const SIZE: [f64; 2] = [100., 80.];
pub const BEND: [f64; 2] = [0.4, -0.3];
pub const HALVES: [[f64; 2]; 2] = [[0., 0.5], [0.5, 1.]];
pub const UP: [f64; 3] = [0., 0., 1.];

/// Sides are indexed [axis of the edge parameter][end]: [0] are `VMin` and
/// `VMax`, [1] are `UMin` and `UMax`.
#[derive(Clone, Copy, Debug)]
pub struct Source {
    pub knot: [[f64; 2]; 2],
    /// Third-derivative jump. Zero stores a redundant knot in the face.
    pub jump: [[f64; 2]; 2],
    pub orders: [[[usize; 2]; 2]; 2],
    /// (a, b, c): c x^a y^b added to the first `UMin` face, near the corner
    /// with `VMin`. All other data and the junctions keep their values.
    pub defect: (usize, usize, f64),
    /// A second one of the same kind.
    pub offset: (usize, usize, f64),
}
pub const SOURCE: Source = Source {
    knot: [[0.25, 0.25], [0.75, 0.3125]],
    jump: [[6e-5, -4e-5], [-9e-5, 0.]],
    orders: [[[2, 1], [1, 2]], [[2, 1], [1, 2]]],
    defect: (0, 0, 0.),
    offset: (0, 0, 0.),
};

/// A cubic with one knot, c0 + c1 x + c2 x^2 + c3 x^3 + jump (x - knot)_+^3.
#[derive(Clone, Copy, Debug)]
pub struct Cubic {
    pub c: [f64; 4],
    pub knot: f64,
    pub jump: f64,
}
pub fn cubic(c: [f64; 4]) -> Cubic {
    Cubic {
        c,
        knot: 0.,
        jump: 0.,
    }
}
impl Cubic {
    pub fn piece(&self, right: bool) -> [f64; 4] {
        let (k, j) = (self.knot, if right { self.jump } else { 0. });
        let c = self.c;
        [
            c[0] - j * k * k * k,
            c[1] + 3. * j * k * k,
            c[2] - 3. * j * k,
            c[3] + j,
        ]
    }
}
/// A product A(x) B(y) for each world coordinate it enters.
pub type Term = (usize, [Cubic; 2]);

/// Parameter maps: numerator and denominator over one half, in powers.
pub fn map(axis: usize, half: usize) -> ([f64; 3], [f64; 3]) {
    let (size, d) = (SIZE[axis], BEND[axis]);
    let c = speed(axis);
    let den = [1., d, -d];
    if half == 0 {
        ([0., c, c * d], den)
    } else {
        // size * D - c (1 - u)(1 + d (1 - u))
        let n = [c * (1. + d), -c * (1. + 2. * d), c * d];
        (std::array::from_fn(|i| size * den[i] - n[i]), den)
    }
}
/// Inward speed per unit edge fraction at both ends.
pub fn speed(axis: usize) -> f64 {
    let d = BEND[axis];
    SIZE[axis] * (1. + d / 4.) / (1. + d / 2.)
}
pub fn at(c: &[f64], x: f64) -> f64 {
    c.iter().rev().fold(0., |s, c| s * x + c)
}
pub fn place(axis: usize, f: f64) -> f64 {
    let (n, d) = map(axis, usize::from(f > 0.5));
    at(&n, f) / at(&d, f)
}

impl Source {
    fn spline(&self, axis: usize, end: usize) -> Cubic {
        let s = SIZE[axis];
        let c = [
            [[20., 0.08, -1e-3, 4e-6], [6., -0.05, 8e-4, -3e-6]],
            [[4., 0.06, -9e-4, 2e-6], [9., 0.03, 5e-4, -4e-6]],
        ][axis][end];
        assert!(s > 0.);
        Cubic {
            c,
            knot: place(axis, self.knot[axis][end]),
            jump: self.jump[axis][end],
        }
    }
    /// All products of the ground surface. The index pair names the side whose
    /// knot the product carries.
    pub fn terms(&self) -> Vec<(Option<[usize; 2]>, Term)> {
        let one = cubic([1., 0., 0., 0.]);
        let id = cubic([0., 1., 0., 0.]);
        let sq = cubic([0., 0., 1., 0.]);
        let times = |mut a: Cubic, s: f64| {
            a.c = a.c.map(|c| c * s);
            a.jump *= s;
            a
        };
        let mut out = vec![
            (None, (0, [id, one])),
            (None, (0, [one, times(sq, 1e-3)])),
            (None, (1, [one, id])),
            (None, (1, [times(sq, -8e-4), one])),
            (None, (2, [times(id, 0.05), one])),
            (None, (2, [times(id, 1e-3), id])),
            (None, (2, [one, times(sq, 2e-3)])),
        ];
        for axis in 0..2 {
            for end in 0..2 {
                // (1 - y / Y)^3 or (y / Y)^3 across the side.
                let s = SIZE[1 - axis];
                let fade = if end == 0 {
                    [1., -3. / s, 3. / (s * s), -1. / (s * s * s)]
                } else {
                    [0., 0., 0., 1. / (s * s * s)]
                };
                let mut pair = [cubic(fade); 2];
                pair[axis] = self.spline(axis, end);
                out.push((Some([axis, end]), (2, pair)));
            }
        }
        out
    }
    /// Distinct interior lines of the patch in one parameter.
    pub fn breaks(&self, axis: usize) -> Vec<f64> {
        let mut b: Vec<f64> = (0..2)
            .filter(|e| self.jump[axis][*e] != 0.)
            .map(|e| self.knot[axis][e])
            .chain([0.5])
            .collect();
        b.sort_by(f64::total_cmp);
        b.dedup();
        b
    }

    /// The exact patch: degree 6 by 6, C2 at every knot, C1 at the halves.
    pub fn exact(&self) -> Surface {
        let axes = [0, 1].map(|axis| {
            let mut k = vec![0.; 7];
            for b in self.breaks(axis) {
                k.extend(vec![b; if b == 0.5 { 5 } else { 4 }]);
            }
            k.extend(vec![1.; 7]);
            k
        });
        // Coefficients of D^3 A(X / D).
        let coefficients = |axis: usize, a: Option<&Cubic>| -> Vec<f64> {
            let k = &axes[axis];
            (0..k.len() - 7)
                .map(|i| {
                    let args = &k[i + 1..=i + 6];
                    let below = k.iter().copied().filter(|b| *b < args[5]);
                    let f = (below.fold(0., f64::max) + args[5]) / 2.;
                    let (n, d) = map(axis, usize::from(f > 0.5));
                    let c = a.map_or([1., 0., 0., 0.], |a| a.piece(place(axis, f) > a.knot));
                    let mut sum = [0.; 7];
                    for (power, c) in c.iter().enumerate() {
                        let mut p = vec![*c];
                        for j in 0..3 {
                            p = times(&p, if j < power { &n } else { &d });
                        }
                        sum.iter_mut().zip(&p).for_each(|(s, p)| *s += p);
                    }
                    blossom(&sum, args)
                })
                .collect()
        };
        let w = [0, 1].map(|a| coefficients(a, None));
        let (nu, nv) = (w[0].len(), w[1].len());
        let mut h = vec![[0.; 3]; nu * nv];
        for (_, (x, [a, b])) in self.terms() {
            let (a, b) = (coefficients(0, Some(&a)), coefficients(1, Some(&b)));
            for j in 0..nv {
                for i in 0..nu {
                    h[j * nu + i][x] += a[i] * b[j];
                }
            }
        }
        let w: Vec<f64> = (0..nu * nv).map(|k| w[0][k % nu] * w[1][k / nu]).collect();
        let q = h.iter().zip(&w).map(|(h, w)| h.map(|x| x / w)).collect();
        let max = w.iter().copied().fold(0., f64::max);
        let w = w.iter().map(|w| w / max).collect();
        let [u, v] = axes.map(|k| Axis::new(6, k).unwrap());
        Surface::new(u, v, q, w).unwrap()
    }

    /// One face beside half `k` of side [axis][end], with native u along the
    /// edge and native v across it.
    pub fn face(&self, axis: usize, end: usize, k: usize) -> FreeTrimRegion {
        let (edge, far) = ([0., SIZE[1 - axis]][end], [-30., 30.][end]);
        let across = [edge + far, edge - far / 3.];
        // Charts run with and against the edge.
        let half = SIZE[axis] / 2.;
        let along = [[-10., half + 9.], [SIZE[axis] + 8., half - 12.]][k];
        let knot = place(axis, self.knot[axis][end]);
        let inside = (along[0].min(along[1])..along[0].max(along[1])).contains(&knot);
        let t = (knot - along[0]) / (along[1] - along[0]);
        let mut ku = vec![0.; 4];
        ku.extend(inside.then_some(t));
        ku.extend([1.; 4]);
        let kv = [[0.; 4], [1.; 4]].concat();
        let line = |r: [f64; 2], a: f64| r[0] + (r[1] - r[0]) * a;
        let (nu, nv) = (ku.len() - 4, 4);
        let mut q = vec![[0.; 3]; nu * nv];
        let order = self.orders[axis][end][k];
        // A defect that starts right above the order of this segment.
        let e = edge;
        let defect = match order {
            0 => [-0.2 * e, 0.2, 0., 0.],
            1 => [4e-3 * e * e, -8e-3 * e, 4e-3, 0.],
            _ => [0.; 4],
        };
        let mut terms = self.terms();
        let mut pair = [cubic([1., 0., 0., 0.]); 2];
        pair[1 - axis] = cubic(defect);
        terms.push((None, (2, pair)));
        for (a, b, c) in [self.defect, self.offset] {
            if [axis, end, k] != [1, 0, 0] || c == 0. {
                continue;
            }
            let mut pair = [cubic([0.; 4]); 2];
            pair[0].c[a] = c;
            // Faded out to first order at the junction if it shares the row.
            let fade = if a < 2 {
                [1., -0.05, 6.25e-4]
            } else {
                [1., 0., 0.]
            };
            (b..4).zip(fade).for_each(|(i, f)| pair[1].c[i] = f);
            terms.push((None, (2, pair)));
        }
        for (owner, (x, term)) in terms {
            if owner.is_some_and(|o| o[0] == axis && o[1] != end) {
                // Of third order at this edge.
                continue;
            }
            let (a, b) = (&term[axis], &term[1 - axis]);
            for j in 0..nv {
                let args: Vec<f64> = kv[j + 1..=j + 3].iter().map(|t| line(across, *t)).collect();
                let b = blossom(&b.piece(end == 1), &args);
                for i in 0..nu {
                    let args = &ku[i + 1..=i + 3];
                    let far = args
                        .iter()
                        .max_by(|x, y| (*x - t).abs().total_cmp(&(*y - t).abs()));
                    let right = line(along, *far.unwrap()) > knot;
                    let args: Vec<f64> = args.iter().map(|t| line(along, *t)).collect();
                    q[j * nu + i][x] += b * blossom(&a.piece(right), &args);
                }
            }
        }
        let surface = Surface::new(
            Axis::new(3, ku).unwrap(),
            Axis::new(3, kv).unwrap(),
            q,
            vec![1.; nu * nv],
        )
        .unwrap();
        let chart = |x: f64| (x - along[0]) / (along[1] - along[0]);
        let ends = [0., 1.].map(|s| chart((k as f64 + s) * half));
        let ends = if reversed(axis, end, k) {
            [ends[1], ends[0]]
        } else {
            ends
        };
        let v = 0.75;
        let corners = [[ends[0], v], [ends[1], v], [ends[1], 0.], [ends[0], 0.]];
        let ring = (0..4)
            .map(|i| segment(corners[i], corners[(i + 1) % 4]))
            .collect();
        FreeTrimRegion::new(surface, ring, vec![]).unwrap()
    }
}
pub fn reversed(axis: usize, end: usize, k: usize) -> bool {
    (axis + end + k) % 2 == 1
}
pub fn segment(a: [f64; 2], b: [f64; 2]) -> UvCurve {
    UvCurve::new(
        Axis::new(1, vec![0., 0., 1., 1.]).unwrap(),
        vec![a, b],
        vec![1.; 2],
    )
    .unwrap()
}
pub fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = vec![0.; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    out
}
/// Symmetric multi-affine form of a polynomial of degree `args.len()`.
pub fn blossom(c: &[f64], args: &[f64]) -> f64 {
    let n = args.len();
    let mut e = vec![1.];
    for a in args {
        e.push(0.);
        for i in (1..e.len()).rev() {
            e[i] += a * e[i - 1];
        }
    }
    let mut choose = 1.;
    let mut sum = 0.;
    for (k, e) in e.iter().enumerate() {
        sum += c.get(k).copied().unwrap_or(0.) * e / choose;
        choose *= (n - k) as f64 / (k + 1) as f64;
    }
    sum
}

/// Original faces of all four sides and the rational maps of the halves.
pub struct Faces {
    pub faces: [[[FreeTrimRegion; 2]; 2]; 2],
    pub maps: [[TrimCorrespondence; 2]; 2],
    orders: [[[usize; 2]; 2]; 2],
}
pub type Segments<'a> = [[[NeighborSegment<'a>; 2]; 2]; 2];
impl Faces {
    pub fn new(s: &Source) -> Self {
        Self {
            faces: [0, 1].map(|a| [0, 1].map(|e| [0, 1].map(|k| s.face(a, e, k)))),
            maps: BEND.map(|d| {
                let (w, y) = (1. + d / 4., 1. / (2. + d));
                [
                    TrimCorrespondence::new(vec![0., y, 1.], vec![1., w, w]).unwrap(),
                    TrimCorrespondence::new(vec![0., 1. - y, 1.], vec![w, w, 1.]).unwrap(),
                ]
            }),
            orders: s.orders,
        }
    }
    pub fn segments(&self) -> Segments<'_> {
        [0, 1].map(|axis| {
            [0, 1].map(|end| {
                [0, 1].map(|k| NeighborSegment {
                    segment: TrimSideSegment {
                        neighbor: &self.faces[axis][end][k],
                        ring: 0,
                        arc: 0,
                        span: [0., 1.],
                        order: self.orders[axis][end][k],
                    },
                    side_interval: HALVES[k],
                    correspondence: &self.maps[axis][k],
                    reverse: reversed(axis, end, k),
                    uv_offset: [0., -0.1],
                    // The across chart spans 40 mm.
                    scale: speed(1 - axis) / 4.,
                })
            })
        })
    }
}
pub fn sides<'a>(s: &'a Segments<'a>, junction_order: usize) -> [NeighborSideMatch<'a>; 4] {
    let edges = [[Edge::VMin, Edge::VMax], [Edge::UMin, Edge::UMax]];
    std::array::from_fn(|i| NeighborSideMatch {
        candidate_edge: edges[i / 2][i % 2],
        segments: &s[i / 2][i % 2],
        junction_order,
    })
}
/// Interior poles moved, all four boundaries kept.
pub fn bent(s: &Surface, amount: f64) -> Surface {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let mut q = s.poles().to_vec();
    for j in 1..nv - 1 {
        for i in 1..nu - 1 {
            q[j * nu + i][2] += amount * (1. + i as f64 / nu as f64 - 0.5 * j as f64 / nv as f64);
        }
    }
    Surface::new(u.clone(), v.clone(), q, s.weights().to_vec()).unwrap()
}
