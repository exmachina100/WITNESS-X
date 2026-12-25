//! X0.4b: bounded, oriented polynomial bicubic patch graph.
//! Hard constraints are assembled from Bernstein control-net identities.
use crate::constraints::{solve, Constraint, SolveError};
use crate::{cross, norm, Error, Patch, Point};
use std::collections::BTreeSet;

const TOL: f64 = 1e-8;
const MAX_PATCHES: usize = 16;
const MAX_EDITS: usize = 512;
const DIFFERENCES: [[f64; 4]; 4] = [
    [1.0, 0.0, 0.0, 0.0],
    [-3.0, 3.0, 0.0, 0.0],
    [6.0, -12.0, 6.0, 0.0],
    [-6.0, 18.0, -18.0, 6.0],
];

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Edge {
    UMin,
    UMax,
    VMin,
    VMax,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct EdgeRef {
    pub patch: usize,
    pub edge: Edge,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Seam {
    pub a: EdgeRef,
    pub b: EdgeRef,
    /// True when edge B's along-edge parameter is 1-t.
    pub reverse: bool,
    /// Parametric continuity order in a shared affine transverse coordinate.
    pub order: usize,
    /// Positive extents of A and B in the shared transverse coordinate.
    pub widths: [f64; 2],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Edit {
    Pole {
        patch: usize,
        u: usize,
        v: usize,
        target: Point,
    },
    Point {
        patch: usize,
        uv: [f64; 2],
        target: Point,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NetworkError {
    InvalidInput,
    Unsupported,
    Solve(SolveError),
    Geometry(Error),
    Validation,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Candidate {
    pub patches: Vec<Patch>,
    pub max_seam_residual: f64,
    pub max_edit_residual: f64,
    pub rank: usize,
}

#[derive(Clone, Debug)]
pub struct Network {
    patches: Vec<Patch>,
    seams: Vec<Seam>,
}

impl EdgeRef {
    fn pole(self, along: usize, inward: usize) -> usize {
        let (u, v) = match self.edge {
            Edge::UMin => (inward, along),
            Edge::UMax => (3 - inward, along),
            Edge::VMin => (along, inward),
            Edge::VMax => (along, 3 - inward),
        };
        16 * self.patch + 4 * v + u
    }

    fn inward_jet(self, patch: &Patch, t: f64, k: usize) -> Result<Point, NetworkError> {
        let (u, v, along_u, sign) = match self.edge {
            Edge::UMin => (0.0, t, true, 1.0_f64),
            Edge::UMax => (1.0, t, true, -1.0_f64),
            Edge::VMin => (t, 0.0, false, 1.0_f64),
            Edge::VMax => (t, 1.0, false, -1.0_f64),
        };
        let jet = patch.jet(u, v).map_err(NetworkError::Geometry)?;
        let p = if along_u { jet[k][0] } else { jet[0][k] };
        Ok(p.map(|x| x * sign.powi(k as i32)))
    }
}

fn bernstein(t: f64) -> [f64; 4] {
    let s = 1.0 - t;
    [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t]
}

fn opposite(k: usize) -> f64 {
    if k.is_multiple_of(2) {
        -1.0
    } else {
        1.0
    }
}

fn separation(a: Point, b: Point) -> f64 {
    norm(std::array::from_fn(|i| a[i] - b[i]))
}

impl Network {
    /// Each patch index is stable in this immutable graph. One seam per edge.
    /// Currently accepts only nonrational bicubic patches and complete edges.
    pub fn new(patches: Vec<Patch>, seams: Vec<Seam>) -> Result<Self, NetworkError> {
        if patches.is_empty() || patches.len() > MAX_PATCHES || seams.len() > 2 * patches.len() {
            return Err(NetworkError::InvalidInput);
        }
        if patches
            .iter()
            .any(|p| p.weights().iter().flatten().any(|w| *w != 1.0))
        {
            return Err(NetworkError::Unsupported);
        }
        let mut used = BTreeSet::new();
        for seam in &seams {
            if seam.a.patch >= patches.len()
                || seam.b.patch >= patches.len()
                || seam.a.patch == seam.b.patch
                || seam.order > 3
                || !seam.widths.iter().all(|w| (1e-3..=1e3).contains(w))
                || !used.insert(seam.a)
                || !used.insert(seam.b)
            {
                return Err(NetworkError::InvalidInput);
            }
        }
        Ok(Self { patches, seams })
    }

    pub fn patches(&self) -> &[Patch] {
        &self.patches
    }

    fn edit_row(&self, edit: Edit) -> Result<Constraint, NetworkError> {
        let (terms, target) = match edit {
            Edit::Pole {
                patch,
                u,
                v,
                target,
            } => {
                if patch >= self.patches.len() || u > 3 || v > 3 {
                    return Err(NetworkError::InvalidInput);
                }
                (vec![(16 * patch + 4 * v + u, 1.0)], target)
            }
            Edit::Point { patch, uv, target } => {
                if patch >= self.patches.len() || !uv.iter().all(|t| (0.0..=1.0).contains(t)) {
                    return Err(NetworkError::InvalidInput);
                }
                let bu = bernstein(uv[0]);
                let bv = bernstein(uv[1]);
                let mut terms = Vec::with_capacity(16);
                for (v, b) in bv.iter().enumerate() {
                    for (u, a) in bu.iter().enumerate() {
                        terms.push((16 * patch + 4 * v + u, a * b));
                    }
                }
                (terms, target)
            }
        };
        if !target.iter().all(|x| x.is_finite()) {
            return Err(NetworkError::InvalidInput);
        }
        Ok(Constraint { terms, target })
    }

    /// Return a separately validated candidate, never mutate the original network.
    pub fn propose(&self, edits: &[Edit]) -> Result<Candidate, NetworkError> {
        if edits.len() > MAX_EDITS {
            return Err(NetworkError::InvalidInput);
        }
        let reference: Vec<Point> = self
            .patches
            .iter()
            .flat_map(|p| p.poles().iter().flatten().copied())
            .collect();
        let mut rows = Vec::new();
        for seam in &self.seams {
            for (k, difference) in DIFFERENCES.iter().enumerate().take(seam.order + 1) {
                let sa = seam.widths[0].powi(k as i32);
                let sb = seam.widths[1].powi(k as i32);
                for along in 0..4 {
                    let b_along = if seam.reverse { 3 - along } else { along };
                    let mut terms = Vec::new();
                    for (d, coefficient) in difference.iter().enumerate().take(k + 1) {
                        terms.push((seam.a.pole(along, d), coefficient / sa));
                        terms.push((seam.b.pole(b_along, d), opposite(k) * coefficient / sb));
                    }
                    rows.push(Constraint {
                        terms,
                        target: [0.0; 3],
                    });
                }
            }
        }
        for &edit in edits {
            rows.push(self.edit_row(edit)?);
        }
        let solution = solve(&reference, &rows).map_err(NetworkError::Solve)?;
        let mut patches = Vec::with_capacity(self.patches.len());
        for chunk in solution.points.chunks(16) {
            let poles = std::array::from_fn(|v| std::array::from_fn(|u| chunk[4 * v + u]));
            let patch = Patch::new(poles, [[1.0; 4]; 4]).map_err(NetworkError::Geometry)?;
            for i in 0..=10 {
                for j in 0..=10 {
                    let jet = patch
                        .jet(i as f64 / 10.0, j as f64 / 10.0)
                        .map_err(NetworkError::Geometry)?;
                    let normal = norm(cross(jet[1][0], jet[0][1]));
                    if !normal.is_finite() || normal <= 1e-8 {
                        return Err(NetworkError::Validation);
                    }
                }
            }
            patches.push(patch);
        }
        let mut max_seam_residual = 0.0_f64;
        for seam in &self.seams {
            for i in 0..=20 {
                let t = i as f64 / 20.0;
                let tb = if seam.reverse { 1.0 - t } else { t };
                for k in 0..=seam.order {
                    let a = seam.a.inward_jet(&patches[seam.a.patch], t, k)?;
                    let b = seam.b.inward_jet(&patches[seam.b.patch], tb, k)?;
                    let sa = seam.widths[0].powi(k as i32);
                    let sb = seam.widths[1].powi(k as i32);
                    let value = separation(a.map(|x| x / sa), b.map(|x| -opposite(k) * x / sb));
                    if !value.is_finite() || value > TOL {
                        return Err(NetworkError::Validation);
                    }
                    max_seam_residual = max_seam_residual.max(value);
                }
            }
        }
        let mut max_edit_residual = 0.0_f64;
        for &edit in edits {
            let (actual, target) = match edit {
                Edit::Pole {
                    patch,
                    u,
                    v,
                    target,
                } => (patches[patch].poles()[v][u], target),
                Edit::Point { patch, uv, target } => (
                    patches[patch]
                        .jet(uv[0], uv[1])
                        .map_err(NetworkError::Geometry)?[0][0],
                    target,
                ),
            };
            let value = separation(actual, target);
            if !value.is_finite() || value > TOL {
                return Err(NetworkError::Validation);
            }
            max_edit_residual = max_edit_residual.max(value);
        }
        Ok(Candidate {
            patches,
            max_seam_residual,
            max_edit_residual,
            rank: solution.rank,
        })
    }
}
