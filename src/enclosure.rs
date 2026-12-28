//! Conservative broad-phase geometry for the embedded curved-enclosure gate.
//!
//! A positive-weight rational B-spline surface is contained in the convex
//! hull of its control points. Its axis-aligned hull is sufficient to reject
//! disjoint pairs, but overlap does not establish an actual intersection,
//! enclosure, or a valid solid.
use crate::{nurbs::Surface, Error, Point};

const MAX_SHELL_FACES: usize = 128;

/// Axis-aligned enclosing box in native world-space millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SurfaceBounds {
    min: Point,
    max: Point,
}

/// Broad-phase result. Candidate includes contact, possible interference
/// and unresolved near pairs; it is never proof of an intersection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BoundsRelation {
    Separated,
    Candidate,
}

fn validate_tolerance(tolerance_mm: f64) -> Result<(), Error> {
    if !tolerance_mm.is_finite() || tolerance_mm < 0.0 {
        return Err(Error::InvalidInput);
    }
    Ok(())
}

impl SurfaceBounds {
    /// Use the full native support, not the sampled or trimmed subset.
    /// The control hull is an exact geometric bound in real arithmetic.
    /// A small outward floating-point margin also protects ordinary
    /// finite-precision evaluations at the box boundary.
    pub fn from_surface(surface: &Surface) -> Result<Self, Error> {
        if surface.poles().is_empty()
            || !surface.poles().iter().flatten().all(|x| x.is_finite())
            || !surface.weights().iter().all(|w| w.is_finite() && *w > 0.0)
        {
            return Err(Error::InvalidInput);
        }
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for p in surface.poles() {
            for (axis, value) in p.iter().enumerate() {
                min[axis] = min[axis].min(*value);
                max[axis] = max[axis].max(*value);
            }
        }
        for (lo, hi) in min.iter_mut().zip(&mut max) {
            let margin = lo.abs().max(hi.abs()) * (64.0 * f64::EPSILON);
            *lo = (*lo - margin).next_down();
            *hi = (*hi + margin).next_up();
        }
        if !min.iter().chain(&max).all(|x| x.is_finite()) {
            // Reject overflow rather than claim a finite enclosing box.
            return Err(Error::InvalidInput);
        }
        Ok(Self { min, max })
    }

    pub fn min(&self) -> Point {
        self.min
    }

    pub fn max(&self) -> Point {
        self.max
    }

    pub fn contains(&self, p: Point) -> bool {
        p.iter()
            .enumerate()
            .all(|(i, x)| x.is_finite() && *x >= self.min[i] && *x <= self.max[i])
    }

    /// An axis gap strictly greater than tolerance proves separation.
    /// Round the gap downward before testing; touching and ambiguous
    /// near pairs must remain candidates for narrow-phase validation.
    pub fn relation(&self, other: &Self, tolerance_mm: f64) -> Result<BoundsRelation, Error> {
        validate_tolerance(tolerance_mm)?;
        let separated = (0..3).any(|i| {
            let gap = (other.min[i] - self.max[i]).max(self.min[i] - other.max[i]);
            gap.next_down() > tolerance_mm
        });
        Ok(if separated {
            BoundsRelation::Separated
        } else {
            BoundsRelation::Candidate
        })
    }
}

/// Deterministic pair indices in lexicographic order, with the same face
/// limit as the admitted STEP shell profile. No pairs are silently dropped.
pub fn candidate_pairs(
    bounds: &[SurfaceBounds],
    tolerance_mm: f64,
) -> Result<Vec<(usize, usize)>, Error> {
    validate_tolerance(tolerance_mm)?;
    if bounds.len() > MAX_SHELL_FACES {
        return Err(Error::InvalidInput);
    }
    let mut pairs = Vec::new();
    for (i, a) in bounds.iter().enumerate() {
        for (j, b) in bounds.iter().enumerate().skip(i + 1) {
            if a.relation(b, tolerance_mm)? == BoundsRelation::Candidate {
                pairs.push((i, j));
            }
        }
    }
    Ok(pairs)
}
