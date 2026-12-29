//! Connected-panel fixed-seam optical optimization.
//! Joint objective is separable because all boundary jets are locked;
//! this is a block-diagonal solve, not a moving-seam coupled nullspace solver.
use super::{preview_multi_pole, MultiPoleEdit, MultiPolePreview, OpticalTarget};
use crate::{
    network::{Edge, EdgeRef, Seam},
    norm,
    nurbs::Surface,
    Error, Point,
};
use std::collections::BTreeSet;

const SEAM_TOL: f64 = 1e-8;
#[derive(Clone, Debug, PartialEq)]
pub struct PhotonPanelEdit {
    pub targets: Vec<OpticalTarget>,
    pub edit: MultiPoleEdit,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ConnectedPhotonPreview {
    pub panels: Vec<MultiPolePreview>,
    pub before_rms: f64,
    pub after_rms: f64,
    /// Whole-edge polynomial coefficient residual maxima, order 0..3.
    /// Unrequested orders are zero. Units are mm / mm^order in the
    /// declared shared affine inward coordinate.
    pub seams_before: Vec<[f64; 4]>,
    pub seams_after: Vec<[f64; 4]>,
}
pub(super) fn transverse_along(s: &Surface, edge: Edge) -> (usize, usize) {
    let (u, v) = s.axes();
    match edge {
        Edge::UMin | Edge::UMax => (u.degree(), v.degree()),
        Edge::VMin | Edge::VMax => (v.degree(), u.degree()),
    }
}
fn pole(s: &Surface, edge: Edge, along: usize, inward: usize) -> Point {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let (i, j) = match edge {
        Edge::UMin => (inward, along),
        Edge::UMax => (nu - 1 - inward, along),
        Edge::VMin => (along, inward),
        Edge::VMax => (along, nv - 1 - inward),
    };
    s.poles()[j * nu + i]
}
fn coeff(s: &Surface, edge: Edge, along: usize, k: usize, width: f64) -> Result<Point, Error> {
    let (p, _) = transverse_along(s, edge);
    if k > p {
        return Err(Error::InvalidInput);
    }
    let mut points = [[0.; 3]; 4];
    for (i, x) in points.iter_mut().take(k + 1).enumerate() {
        *x = pole(s, edge, along, i);
    }
    for r in 0..k {
        for i in 0..k - r {
            points[i] = std::array::from_fn(|d| points[i + 1][d] - points[i][d]);
        }
    }
    let scale = (0..k).fold(1., |acc, i| acc * (p - i) as f64 / width);
    let out = points[0].map(|x| x * scale);
    if !out.iter().all(|x| x.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(out)
}
pub(super) fn polynomial_cell(s: &Surface) -> bool {
    let (u, v) = s.axes();
    [u, v]
        .iter()
        .all(|a| a.pole_count() == a.degree() + 1 && a.degree() <= 12)
        && s.weights().iter().all(|w| *w == s.weights()[0])
}
pub(super) fn seam_report(surfaces: &[Surface], seams: &[Seam]) -> Result<Vec<[f64; 4]>, Error> {
    let mut results = Vec::new();
    for seam in seams {
        let a = &surfaces[seam.a.patch];
        let b = &surfaces[seam.b.patch];
        let (pa, qa) = transverse_along(a, seam.a.edge);
        let (pb, qb) = transverse_along(b, seam.b.edge);
        if qa != qb || seam.order > pa.min(pb) {
            return Err(Error::InvalidInput);
        }
        let mut max = [0.0_f64; 4];
        for (k, gap) in max.iter_mut().enumerate().take(seam.order + 1) {
            for i in 0..=qa {
                let j = if seam.reverse { qa - i } else { i };
                let x = coeff(a, seam.a.edge, i, k, seam.widths[0])?;
                let y = coeff(b, seam.b.edge, j, k, seam.widths[1])?;
                let sign = if k % 2 == 0 { 1. } else { -1. };
                let diff = norm(std::array::from_fn(|d| x[d] - sign * y[d]));
                if !diff.is_finite() || diff > SEAM_TOL {
                    return Err(Error::ConstraintViolation);
                }
                *gap = gap.max(diff);
            }
        }
        results.push(max);
    }
    Ok(results)
}
fn verify_locks(original: &Surface, candidate: &Surface, order: usize) -> Result<(), Error> {
    if original.axes() != candidate.axes() || original.weights() != candidate.weights() {
        return Err(Error::ConstraintViolation);
    }
    let (u, v) = original.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let margin = order + 1;
    for j in 0..nv {
        for i in 0..nu {
            if (i < margin || j < margin || i + margin >= nu || j + margin >= nv)
                && original.poles()[j * nu + i] != candidate.poles()[j * nu + i]
            {
                return Err(Error::ConstraintViolation);
            }
        }
    }
    Ok(())
}

/// Solve a connected polynomial Bezier panel graph at fixed UV point
/// targets. All selected boundary jet orders must be frozen on both sides.
/// Original whole-edge parametric inward derivatives in the shared
/// affine coordinate must already match through order 0–3; no seam healing.
/// Because no support crosses the frozen boundary, independently solving
/// each optical block minimizes the separable joint objective. No partial
/// result is returned if any panel or seam fails.
pub fn preview_connected_panels(
    surfaces: &[Surface],
    seams: &[Seam],
    edits: &[PhotonPanelEdit],
) -> Result<ConnectedPhotonPreview, Error> {
    let n = surfaces.len();
    if !(2..=8).contains(&n)
        || edits.len() != n
        || seams.len() < n - 1
        || seams.len() > 2 * n
        || !surfaces.iter().all(polynomial_cell)
        || edits.iter().map(|e| e.targets.len()).sum::<usize>() > 1024
        || edits.iter().map(|e| e.edit.variables.len()).sum::<usize>() > 64
    {
        return Err(Error::InvalidInput);
    }
    let mut used = BTreeSet::<EdgeRef>::new();
    let mut adj = vec![Vec::new(); n];
    for seam in seams {
        let (a, b) = (seam.a.patch, seam.b.patch);
        if a >= n
            || b >= n
            || a == b
            || seam.order > 3
            || !seam.widths.iter().all(|w| (1e-3..=1e3).contains(w))
            || !used.insert(seam.a)
            || !used.insert(seam.b)
        {
            return Err(Error::InvalidInput);
        }
        if edits[a].edit.boundary_order < seam.order || edits[b].edit.boundary_order < seam.order {
            return Err(Error::ConstraintViolation);
        }
        adj[a].push(b);
        adj[b].push(a);
    }
    let mut seen = BTreeSet::new();
    let mut todo = vec![0usize];
    while let Some(i) = todo.pop() {
        if seen.insert(i) {
            todo.extend(adj[i].iter().copied())
        }
    }
    if seen.len() != n {
        return Err(Error::InvalidInput);
    }
    let seams_before = seam_report(surfaces, seams)?;
    let mut panels = Vec::new();
    for (s, e) in surfaces.iter().zip(edits) {
        let p = preview_multi_pole(s, &e.targets, &e.edit)?;
        verify_locks(s, &p.surface, e.edit.boundary_order)?;
        panels.push(p);
    }
    let candidate: Vec<_> = panels.iter().map(|p| p.surface.clone()).collect();
    let seams_after = seam_report(&candidate, seams)?;
    if seams_before != seams_after {
        return Err(Error::ConstraintViolation);
    }
    let max_weight = edits
        .iter()
        .flat_map(|e| e.targets.iter())
        .map(|t| t.weight)
        .fold(0.0_f64, f64::max);
    if max_weight <= 0. || !max_weight.is_finite() {
        return Err(Error::InvalidInput);
    }
    let (mut before, mut after, mut sum) = (0., 0., 0.);
    for (panel, edit) in panels.iter().zip(edits) {
        for ((a, b), t) in panel
            .before
            .samples
            .iter()
            .zip(&panel.after.samples)
            .zip(&edit.targets)
        {
            let w = t.weight / max_weight;
            if w <= 0. || !w.is_finite() {
                return Err(Error::Singular);
            }
            before += w * a.chord * a.chord;
            after += w * b.chord * b.chord;
            sum += w;
        }
    }
    let before_rms = (before / sum).sqrt();
    let after_rms = (after / sum).sqrt();
    if !before_rms.is_finite() || !after_rms.is_finite() || after_rms > before_rms {
        return Err(Error::ConstraintViolation);
    }
    Ok(ConnectedPhotonPreview {
        panels,
        before_rms,
        after_rms,
        seams_before,
        seams_after,
    })
}
