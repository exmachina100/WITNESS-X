//! Witness X0: restricted native rational bicubic mathematics and living panel fixture.
#![forbid(unsafe_code)]

use std::sync::atomic::{AtomicU64, Ordering};

mod bernstein_pullback;
pub mod boundary;
pub mod brep_boolean;
pub mod chronos;
pub mod constraints;
pub mod correspondence;
pub mod cylinder_boolean;
pub mod differential;
pub mod display_mesh;
pub mod enclosure;
pub mod energy;
pub mod exchange;
pub mod extraordinary_subd;
pub mod g2_transition;
pub mod g3_transition;
pub mod genome;
pub mod graph_lens;
pub mod healing;
pub mod iges;
pub mod immunity;
pub mod intersection;
pub mod living;
pub mod mass_properties;
pub mod mesh_export;
pub mod multiverse;
pub mod native_cylindrical_shell_offset;
pub mod negative_space;
pub mod network;
pub mod nurbs;
pub mod open_trim_mesh;
pub mod optimize;
pub mod orthogonal;
pub mod photon;
pub mod projection;
pub mod refine;
pub mod rolling_ball;
pub mod rolling_surface;
pub mod section;
pub mod sewing;
pub mod shell_boolean;
pub mod solid_fillet;
pub mod spline_network;
pub mod step;
/// Legacy strict geometry facade. Parsing and record storage now use `step::StepFile`.
/// New callers should use the canonical STEP interface.
pub mod step_compat;
pub mod subd_conversion;
pub mod support_error;
pub mod trim;
pub mod variable_blend;

pub type Point = [f64; 3];
/// Index [du][dv][xyz]; only total derivative order <= 3 is populated.
pub type Jet = [[Point; 4]; 4];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    InvalidInput,
    Singular,
    ConstraintViolation,
    StaleProposal,
    RevisionExhausted,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Patch {
    poles: [[Point; 4]; 4],
    weights: [[f64; 4]; 4],
}

// Bernstein cubic coefficients in ascending power order, one row per basis function.
const B: [[f64; 4]; 4] = [
    [1.0, -3.0, 3.0, -1.0],
    [0.0, 3.0, -6.0, 3.0],
    [0.0, 0.0, 3.0, -3.0],
    [0.0, 0.0, 0.0, 1.0],
];
const CHOOSE: [[f64; 4]; 4] = [
    [1.0, 0.0, 0.0, 0.0],
    [1.0, 1.0, 0.0, 0.0],
    [1.0, 2.0, 1.0, 0.0],
    [1.0, 3.0, 3.0, 1.0],
];

fn basis(t: f64) -> [[f64; 4]; 4] {
    std::array::from_fn(|order| {
        std::array::from_fn(|i| {
            (order..4)
                .map(|k| {
                    let falling = ((k - order + 1)..=k).product::<usize>() as f64;
                    B[i][k] * falling * t.powi((k - order) as i32)
                })
                .sum()
        })
    })
}

fn norm(p: Point) -> f64 {
    p[0].hypot(p[1]).hypot(p[2])
}
fn distance(a: Point, b: Point) -> f64 {
    norm(std::array::from_fn(|i| a[i] - b[i]))
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

impl Patch {
    /// Rational bicubic (one clamped span in each dimension), poles and weights [v][u].
    pub fn new(poles: [[Point; 4]; 4], weights: [[f64; 4]; 4]) -> Result<Self, Error> {
        if !poles.iter().flatten().flatten().all(|v| v.is_finite())
            || !weights.iter().flatten().all(|w| w.is_finite() && *w > 0.0)
        {
            return Err(Error::InvalidInput);
        }
        let max = weights.iter().flatten().copied().fold(0.0_f64, f64::max);
        let weights = weights.map(|row| row.map(|w| w / max));
        if weights.iter().flatten().any(|w| *w < 1e-12) {
            return Err(Error::InvalidInput);
        }
        Ok(Self { poles, weights })
    }

    pub fn poles(&self) -> &[[Point; 4]; 4] {
        &self.poles
    }
    pub fn weights(&self) -> &[[f64; 4]; 4] {
        &self.weights
    }

    /// Analytic derivatives via homogeneous tensor-product evaluation and quotient recurrence.
    pub fn jet(&self, u: f64, v: f64) -> Result<Jet, Error> {
        if !(0.0..=1.0).contains(&u) || !(0.0..=1.0).contains(&v) {
            return Err(Error::InvalidInput);
        }
        let bu = basis(u);
        let bv = basis(v);
        let mut h = [[[0.0; 4]; 4]; 4];
        for (a, hrow) in h.iter_mut().enumerate() {
            for (b, entry) in hrow.iter_mut().enumerate().take(4 - a) {
                for (j, row) in self.poles.iter().enumerate() {
                    for (i, p) in row.iter().enumerate() {
                        let f = bu[a][i] * bv[b][j] * self.weights[j][i];
                        for (k, coord) in p.iter().enumerate() {
                            entry[k] += f * coord;
                        }
                        entry[3] += f;
                    }
                }
            }
        }
        let w = h[0][0][3];
        if !w.is_finite() || w <= 0.0 {
            return Err(Error::Singular);
        }
        let mut out = [[[0.0; 3]; 4]; 4];
        for total in 0..4 {
            for a in 0..=total {
                let b = total - a;
                let mut p = [h[a][b][0], h[a][b][1], h[a][b][2]];
                for (i, row) in h.iter().enumerate().take(a + 1) {
                    for (j, value) in row.iter().enumerate().take(b + 1) {
                        if i + j == 0 {
                            continue;
                        }
                        let scale = CHOOSE[a][i] * CHOOSE[b][j] * value[3];
                        for (k, coord) in p.iter_mut().enumerate() {
                            *coord -= scale * out[a - i][b - j][k];
                        }
                    }
                }
                out[a][b] = p.map(|x| x / w);
            }
        }
        if !out.iter().flatten().flatten().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        Ok(out)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Panel {
    delta_mm: f64,
    patches: [Patch; 5],
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Report {
    pub seam_position_mm: f64,
    pub seam_derivative: f64,
    pub perimeter_mm: f64,
    pub crown_error_mm: f64,
    pub min_normal_magnitude: f64,
}

// All strips are restrictions of the same polynomial over global s and v in [0, 1].
// x=1000s, y=600v, z=110+300v(1-v)+100s(1-s)+32sv+16*d*s(1-s)*v(1-v).
fn strip(i: usize, d: f64) -> Patch {
    let a = i as f64 / 5.0;
    let h = 0.2;
    let poles = std::array::from_fn(|j| {
        let v = j as f64 / 3.0;
        let qv = v - j as f64 * (j as f64 - 1.0) / 6.0;
        std::array::from_fn(|k| {
            let s = a + h * k as f64 / 3.0;
            let qs = a * (1.0 - a) + h * (1.0 - 2.0 * a) * k as f64 / 3.0
                - h * h * k as f64 * (k as f64 - 1.0) / 6.0;
            [
                1000.0 * s,
                600.0 * v,
                110.0 + 300.0 * qv + 100.0 * qs + 32.0 * s * v + 16.0 * d * qs * qv,
            ]
        })
    });
    Patch {
        poles,
        weights: [[1.0; 4]; 4],
    }
}

impl Panel {
    /// Absolute crown displacement relative to the baseline, restricted to +/- 60 mm.
    pub fn new(delta_mm: f64) -> Result<Self, Error> {
        if !(-60.0..=60.0).contains(&delta_mm) {
            return Err(Error::InvalidInput);
        }
        Ok(Self {
            delta_mm,
            patches: std::array::from_fn(|i| strip(i, delta_mm)),
        })
    }
    pub fn patches(&self) -> &[Patch; 5] {
        &self.patches
    }
    pub fn delta_mm(&self) -> f64 {
        self.delta_mm
    }
    pub fn validate(&self) -> Result<Report, Error> {
        let base = Self::new(0.0)?;
        let mut r = Report {
            seam_position_mm: 0.0,
            seam_derivative: 0.0,
            perimeter_mm: 0.0,
            crown_error_mm: 0.0,
            min_normal_magnitude: f64::INFINITY,
        };
        for k in 0..=20 {
            let t = k as f64 / 20.0;
            for pair in self.patches.windows(2) {
                let left = pair[0].jet(1.0, t)?;
                let right = pair[1].jet(0.0, t)?;
                r.seam_position_mm = r.seam_position_mm.max(distance(left[0][0], right[0][0]));
                for (a, row) in left.iter().enumerate() {
                    for (b, point) in row.iter().enumerate().take(4 - a) {
                        if a + b > 0 {
                            r.seam_derivative =
                                r.seam_derivative.max(distance(*point, right[a][b]));
                        }
                    }
                }
            }
            for (i, p) in self.patches.iter().enumerate() {
                for v in [0.0, 1.0] {
                    r.perimeter_mm = r.perimeter_mm.max(distance(
                        p.jet(t, v)?[0][0],
                        base.patches[i].jet(t, v)?[0][0],
                    ));
                }
                for j in 0..=20 {
                    let jet = p.jet(t, j as f64 / 20.0)?;
                    r.min_normal_magnitude = r
                        .min_normal_magnitude
                        .min(norm(cross(jet[1][0], jet[0][1])));
                }
            }
            for (i, u) in [(0, 0.0), (4, 1.0)] {
                r.perimeter_mm = r.perimeter_mm.max(distance(
                    self.patches[i].jet(u, t)?[0][0],
                    base.patches[i].jet(u, t)?[0][0],
                ));
            }
        }
        let z = self.patches[2].jet(0.5, 0.5)?[0][0][2];
        let z0 = base.patches[2].jet(0.5, 0.5)?[0][0][2];
        r.crown_error_mm = (z - z0 - self.delta_mm).abs();
        if r.seam_position_mm > 1e-8
            || r.seam_derivative > 1e-7
            || r.perimeter_mm > 1e-8
            || r.crown_error_mm > 1e-8
            || !r.min_normal_magnitude.is_finite()
            || r.min_normal_magnitude < 1e-8
        {
            return Err(Error::ConstraintViolation);
        }
        Ok(r)
    }
}

static NEXT_DOCUMENT: AtomicU64 = AtomicU64::new(1);

#[derive(Debug)]
pub struct Document {
    id: u64,
    revision: u64,
    panel: Panel,
}
#[derive(Debug)]
pub struct Proposal {
    document_id: u64,
    base_revision: u64,
    panel: Panel,
    report: Report,
}
impl Proposal {
    pub fn panel(&self) -> &Panel {
        &self.panel
    }
    pub fn report(&self) -> Report {
        self.report
    }
}
impl Document {
    pub fn new() -> Result<Self, Error> {
        let id = NEXT_DOCUMENT
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |id| id.checked_add(1))
            .map_err(|_| Error::RevisionExhausted)?;
        Ok(Self {
            id,
            revision: 0,
            panel: Panel::new(0.0)?,
        })
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    pub fn panel(&self) -> &Panel {
        &self.panel
    }
    pub fn preview_crown(&self, delta_mm: f64) -> Result<Proposal, Error> {
        let panel = Panel::new(delta_mm)?;
        let report = panel.validate()?;
        Ok(Proposal {
            document_id: self.id,
            base_revision: self.revision,
            panel,
            report,
        })
    }
    pub fn commit(&mut self, proposal: Proposal) -> Result<(), Error> {
        if proposal.document_id != self.id || proposal.base_revision != self.revision {
            return Err(Error::StaleProposal);
        }
        let revision = self
            .revision
            .checked_add(1)
            .ok_or(Error::RevisionExhausted)?;
        proposal.panel.validate()?;
        self.panel = proposal.panel;
        self.revision = revision;
        Ok(())
    }
}
