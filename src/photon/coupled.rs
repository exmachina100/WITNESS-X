//! Coupled moving-seam optical inverse for compatible fixed-weight NURBS networks.
use super::connected::{polynomial_cell, seam_report, transverse_along};
use super::projected::{columns, dot4, hardpoint_error, residual};
use super::{check_sampled_regularity, optical_step, PoleVariable, ProjectedTarget};
use crate::constraints::Factorization;
use crate::network::{Edge, EdgeRef, Seam};
use crate::{
    norm,
    nurbs::{Axis, Surface},
    Error, Point,
};
use std::collections::BTreeSet;

#[derive(Clone, Debug, PartialEq)]
pub struct CoupledEdit {
    pub variables: Vec<PoleVariable>,
    pub targets: Vec<ProjectedTarget>,
    pub hardpoints: Vec<[f64; 2]>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CoupledOptions {
    pub exterior_order: usize,
    /// Weight per squared millimetre of control-net displacement second difference.
    pub fairness_weight: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct CoupledPreview {
    pub surfaces: Vec<Surface>,
    pub before_rms: f64,
    pub after_rms: f64,
    pub after_objective: f64,
    pub edit_fairness_mm2: f64,
    pub seams_after: Vec<[f64; 4]>,
    pub max_hardpoint_error_mm: f64,
    pub accepted_steps: usize,
    pub constraint_rank: usize,
}

pub(super) fn validate_graph(
    surfaces: &[Surface],
    seams: &[Seam],
) -> Result<BTreeSet<EdgeRef>, Error> {
    let n = surfaces.len();
    if !(2..=8).contains(&n)
        || seams.len() < n - 1
        || seams.len() > 2 * n
        || surfaces.iter().any(|s| {
            let (u, v) = s.axes();
            u.pole_count() > 32 || v.pole_count() > 32
        })
    {
        return Err(Error::InvalidInput);
    }
    let mut used = BTreeSet::new();
    let mut adj = vec![Vec::new(); n];
    for s in seams {
        let (a, b) = (s.a.patch, s.b.patch);
        if a >= n
            || b >= n
            || a == b
            || s.order > 3
            || !s.widths.iter().all(|w| (1e-3..=1e3).contains(w))
            || !used.insert(s.a)
            || !used.insert(s.b)
        {
            return Err(Error::InvalidInput);
        }
        adj[a].push(b);
        adj[b].push(a);
    }
    let mut seen = BTreeSet::new();
    let mut todo = vec![0];
    while let Some(i) = todo.pop() {
        if seen.insert(i) {
            todo.extend(adj[i].iter().copied());
        }
    }
    if seen.len() != n {
        return Err(Error::InvalidInput);
    }
    coupled_seam_report(surfaces, seams)?;
    Ok(used)
}

fn edge_index(s: &Surface, edge: Edge, along: usize, inward: usize) -> usize {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let (i, j) = match edge {
        Edge::UMin => (inward, along),
        Edge::UMax => (nu - 1 - inward, along),
        Edge::VMin => (along, inward),
        Edge::VMax => (along, nv - 1 - inward),
    };
    j * nu + i
}

fn exterior_locked(
    s: &Surface,
    p: usize,
    i: usize,
    order: usize,
    used: &BTreeSet<EdgeRef>,
) -> bool {
    let (u, v) = s.axes();
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let (x, y) = (i % nu, i / nu);
    [
        (Edge::UMin, x),
        (Edge::UMax, nu - 1 - x),
        (Edge::VMin, y),
        (Edge::VMax, nv - 1 - y),
    ]
    .iter()
    .any(|(edge, d)| {
        *d <= order
            && !used.contains(&EdgeRef {
                patch: p,
                edge: *edge,
            })
    })
}

type Variable = (usize, PoleVariable);
type Row = Vec<(usize, f64)>;

fn add_term(
    row: &mut Row,
    vars: &[Variable],
    patch: usize,
    index: usize,
    axis: usize,
    coefficient: f64,
) {
    if let Some((i, (_, v))) = vars
        .iter()
        .enumerate()
        .find(|(_, (p, v))| *p == patch && v.pole_index == index && v.axis == axis)
    {
        let c = coefficient * v.max_displacement_mm;
        if c != 0.0 {
            row.push((i, c));
        }
    }
}

fn edge_axes(s: &Surface, edge: Edge) -> (&Axis, &Axis) {
    let (u, v) = s.axes();
    match edge {
        Edge::UMin | Edge::UMax => (u, v),
        Edge::VMin | Edge::VMax => (v, u),
    }
}

fn normalized_knots(a: &Axis, reverse: bool) -> Vec<f64> {
    let [lo, hi] = a.domain();
    let mut k: Vec<_> = a.knots().iter().map(|x| (x - lo) / (hi - lo)).collect();
    if reverse {
        k.reverse();
        for x in &mut k {
            *x = 1.0 - *x;
        }
    }
    k
}

fn compatible_edge(a: &Surface, b: &Surface, seam: &Seam) -> Result<usize, Error> {
    let (ta, aa) = edge_axes(a, seam.a.edge);
    let (tb, ab) = edge_axes(b, seam.b.edge);
    if seam.order > ta.degree().min(tb.degree())
        || aa.degree() != ab.degree()
        || normalized_knots(aa, false) != normalized_knots(ab, seam.reverse)
    {
        return Err(Error::InvalidInput);
    }
    let count = aa.pole_count();
    for i in 0..count {
        let j = if seam.reverse { count - 1 - i } else { i };
        let wa = a.weights()[edge_index(a, seam.a.edge, i, 0)];
        let wb = b.weights()[edge_index(b, seam.b.edge, j, 0)];
        if wa != wb {
            return Err(Error::InvalidInput);
        }
        for l in 1..=seam.order {
            if a.weights()[edge_index(a, seam.a.edge, i, l)] != wa
                || b.weights()[edge_index(b, seam.b.edge, j, l)] != wb
            {
                return Err(Error::InvalidInput);
            }
        }
    }
    Ok(count)
}

// Derivative coefficients in the shared physical inward coordinate.
// A common transverse-constant denominator jet reduces rational seam
// equality to equality of Cartesian coefficients in the shared along basis.
fn edge_terms(s: &Surface, edge: Edge, k: usize, width: f64) -> Result<Vec<(usize, f64)>, Error> {
    let (a, _) = edge_axes(s, edge);
    let [lo, hi] = a.domain();
    let max = matches!(edge, Edge::UMax | Edge::VMax);
    let scale = if max {
        -(hi - lo) / width
    } else {
        (hi - lo) / width
    };
    let basis = a.basis_derivatives(if max { hi } else { lo }, k)?;
    let mut out = Vec::new();
    for (i, v) in basis.iter().enumerate() {
        let l = if max { a.pole_count() - 1 - i } else { i };
        let c = v[k] * scale.powi(k as i32);
        if !c.is_finite() {
            return Err(Error::Singular);
        }
        if c != 0.0 {
            if l > k {
                return Err(Error::InvalidInput);
            }
            out.push((l, c));
        }
    }
    Ok(out)
}

fn edge_value(s: &Surface, edge: Edge, along: usize, terms: &[(usize, f64)]) -> Point {
    std::array::from_fn(|axis| {
        terms
            .iter()
            .map(|(l, c)| c * s.poles()[edge_index(s, edge, along, *l)][axis])
            .sum()
    })
}

fn sample_inward(s: &Surface, edge: Edge, t: f64, k: usize, width: f64) -> Result<Point, Error> {
    let (a, b) = edge_axes(s, edge);
    let [lo, hi] = a.domain();
    let [l, h] = b.domain();
    let along = if t == 0.0 {
        l
    } else if t == 1.0 {
        h
    } else {
        l + t * (h - l)
    };
    let max = matches!(edge, Edge::UMax | Edge::VMax);
    let transverse = if max { hi } else { lo };
    let scale = if max {
        -(hi - lo) / width
    } else {
        (hi - lo) / width
    };
    let p = match edge {
        Edge::UMin | Edge::UMax => s.jet_ordered(transverse, along, k)?[k][0],
        Edge::VMin | Edge::VMax => s.jet_ordered(along, transverse, k)?[0][k],
    };
    Ok(p.map(|x| x * scale.powi(k as i32)))
}

pub(super) fn coupled_seam_report(
    surfaces: &[Surface],
    seams: &[Seam],
) -> Result<Vec<[f64; 4]>, Error> {
    let mut reports = Vec::new();
    for seam in seams {
        let a = &surfaces[seam.a.patch];
        let b = &surfaces[seam.b.patch];
        if polynomial_cell(a) && polynomial_cell(b) {
            reports.extend(seam_report(surfaces, std::slice::from_ref(seam))?);
            continue;
        }
        let count = compatible_edge(a, b, seam)?;
        let mut stations: Vec<_> = (0..=20).map(|i| i as f64 / 20.0).collect();
        stations.extend(normalized_knots(edge_axes(a, seam.a.edge).1, false));
        let mut gaps = [0.0_f64; 4];
        for (k, gap) in gaps.iter_mut().enumerate().take(seam.order + 1) {
            let ca = edge_terms(a, seam.a.edge, k, seam.widths[0])?;
            let cb = edge_terms(b, seam.b.edge, k, seam.widths[1])?;
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            for i in 0..count {
                let j = if seam.reverse { count - 1 - i } else { i };
                let x = edge_value(a, seam.a.edge, i, &ca);
                let y = edge_value(b, seam.b.edge, j, &cb);
                let d = norm(std::array::from_fn(|axis| x[axis] - sign * y[axis]));
                if !d.is_finite() || d > 1e-8 {
                    return Err(Error::ConstraintViolation);
                }
                *gap = gap.max(d);
            }
            for &t in &stations {
                let x = sample_inward(a, seam.a.edge, t, k, seam.widths[0])?;
                let y = sample_inward(
                    b,
                    seam.b.edge,
                    if seam.reverse { 1.0 - t } else { t },
                    k,
                    seam.widths[1],
                )?;
                let d = norm(std::array::from_fn(|axis| x[axis] - sign * y[axis]));
                if !d.is_finite() || d > if k == 0 { 1e-8 } else { 1e-7 } {
                    return Err(Error::ConstraintViolation);
                }
            }
        }
        reports.push(gaps);
    }
    Ok(reports)
}

fn seam_rows(surfaces: &[Surface], seams: &[Seam], vars: &[Variable]) -> Result<Vec<Row>, Error> {
    let mut rows = Vec::new();
    for seam in seams {
        let a = &surfaces[seam.a.patch];
        let b = &surfaces[seam.b.patch];
        let count = if polynomial_cell(a) && polynomial_cell(b) {
            transverse_along(a, seam.a.edge).1 + 1
        } else {
            compatible_edge(a, b, seam)?
        };
        for k in 0..=seam.order {
            let ca = edge_terms(a, seam.a.edge, k, seam.widths[0])?;
            let cb = edge_terms(b, seam.b.edge, k, seam.widths[1])?;
            let sign = if k % 2 == 0 { -1.0 } else { 1.0 };
            for i in 0..count {
                let j = if seam.reverse { count - 1 - i } else { i };
                for axis in 0..3 {
                    let mut row = Vec::new();
                    for &(l, c) in &ca {
                        add_term(
                            &mut row,
                            vars,
                            seam.a.patch,
                            edge_index(a, seam.a.edge, i, l),
                            axis,
                            c,
                        );
                    }
                    for &(l, c) in &cb {
                        add_term(
                            &mut row,
                            vars,
                            seam.b.patch,
                            edge_index(b, seam.b.edge, j, l),
                            axis,
                            sign * c,
                        );
                    }
                    if !row.is_empty() {
                        rows.push(row);
                    }
                }
            }
        }
    }
    Ok(rows)
}

fn fairness_rows(surfaces: &[Surface], vars: &[Variable]) -> Vec<Row> {
    let mut rows = Vec::new();
    for (p, s) in surfaces.iter().enumerate() {
        let (u, v) = s.axes();
        let (nu, nv) = (u.pole_count(), v.pole_count());
        for j in 0..nv {
            for i in 0..nu {
                let index = j * nu + i;
                for stride in [1, nu] {
                    if (stride == 1 && i + 2 >= nu) || (stride == nu && j + 2 >= nv) {
                        continue;
                    }
                    for axis in 0..3 {
                        let mut row = Vec::new();
                        for (l, c) in [1.0, -2.0, 1.0].iter().enumerate() {
                            add_term(&mut row, vars, p, index + l * stride, axis, *c);
                        }
                        if !row.is_empty() {
                            rows.push(row);
                        }
                    }
                }
            }
        }
    }
    rows
}

fn row_value(row: &Row, x: &[f64]) -> f64 {
    row.iter().map(|(i, c)| c * x[*i]).sum()
}

fn fair_value(rows: &[Row], x: &[f64]) -> f64 {
    rows.iter().map(|r| row_value(r, x).powi(2)).sum::<f64>() / rows.len().max(1) as f64
}

fn objective(
    surfaces: &[Surface],
    targets: &[(usize, &ProjectedTarget, f64)],
) -> Result<(f64, Vec<[f64; 4]>), Error> {
    let samples: Vec<_> = targets
        .iter()
        .map(|(p, t, _)| residual(&surfaces[*p], t))
        .collect::<Result<_, _>>()?;
    let value = samples
        .iter()
        .zip(targets)
        .map(|(r, (_, _, w))| w * dot4(*r, *r))
        .sum::<f64>();
    if !value.is_finite() {
        return Err(Error::Singular);
    }
    Ok((value, samples))
}

/// One simultaneous bounded fit with moving seams, fixed exterior and hardpoints.
pub fn preview_coupled_panels(
    surfaces: &[Surface],
    seams: &[Seam],
    edits: &[CoupledEdit],
    options: CoupledOptions,
) -> Result<CoupledPreview, Error> {
    let used = validate_graph(surfaces, seams)?;
    if edits.len() != surfaces.len()
        || options.exterior_order > 3
        || !(0.0..=1e6).contains(&options.fairness_weight)
        || edits.iter().map(|e| e.variables.len()).sum::<usize>() > 64
        || edits.iter().map(|e| e.targets.len()).sum::<usize>() > 1024
        || edits.iter().map(|e| e.hardpoints.len()).sum::<usize>() > 256
    {
        return Err(Error::InvalidInput);
    }
    let mut vars = Vec::new();
    let mut targets = Vec::new();
    for (p, e) in edits.iter().enumerate() {
        let s = &surfaces[p];
        check_sampled_regularity(s)?;
        for v in &e.variables {
            if v.axis >= 3
                || v.pole_index >= s.poles().len()
                || !(0.0..=1000.0).contains(&v.max_displacement_mm)
                || v.max_displacement_mm == 0.0
                || vars.iter().any(|(q, w): &Variable| {
                    *q == p && w.pole_index == v.pole_index && w.axis == v.axis
                })
            {
                return Err(Error::InvalidInput);
            }
            if exterior_locked(s, p, v.pole_index, options.exterior_order, &used) {
                return Err(Error::ConstraintViolation);
            }
            vars.push((p, *v));
        }
        targets.extend(e.targets.iter().map(|t| (p, t, t.weight())));
    }
    let n = vars.len();
    if n == 0 || targets.is_empty() {
        return Err(Error::InvalidInput);
    }
    let max_weight = targets.iter().map(|t| t.2).fold(0.0_f64, f64::max);
    for t in &mut targets {
        t.2 /= max_weight;
        if t.2 == 0.0 {
            return Err(Error::InvalidInput);
        }
    }
    let sum = targets.iter().map(|t| t.2).sum::<f64>();
    for t in &mut targets {
        t.2 /= sum;
    }
    let mut rows = seam_rows(surfaces, seams, &vars)?;
    for (p, e) in edits.iter().enumerate() {
        for uv in &e.hardpoints {
            let s = surfaces[p].pole_sensitivities_ordered(uv[0], uv[1], 0)?;
            for axis in 0..3 {
                let mut row = Vec::new();
                for j in &s {
                    add_term(&mut row, &vars, p, j.index, axis, j.jet[0][0]);
                }
                if !row.is_empty() {
                    rows.push(row);
                }
            }
        }
    }
    let mut proj = Vec::new();
    let rank;
    if rows.is_empty() {
        rank = 0;
        for i in 0..n {
            proj.push(
                (0..n)
                    .map(|j| if i == j { 1.0 } else { 0.0 })
                    .collect::<Vec<_>>(),
            );
        }
    } else {
        let f = Factorization::new(n, &rows).map_err(|_| Error::ConstraintViolation)?;
        rank = f.rank();
        let zero = vec![[0.; 3]; rows.len()];
        for i in 0..n {
            let mut basis = vec![[0.; 3]; n];
            basis[i][0] = 1.;
            proj.push(
                f.project(&basis, &zero)
                    .map_err(|_| Error::ConstraintViolation)?
                    .points
                    .into_iter()
                    .map(|v| v[0])
                    .collect(),
            );
        }
    }
    let fair = fairness_rows(surfaces, &vars);
    let (before, mut samples) = objective(surfaces, &targets)?;
    let mut optical = before;
    let mut current = surfaces.to_vec();
    let mut x = vec![0.; n];
    let mut fairness = 0.;
    let mut total = before;
    let mut steps = 0;
    let mut hardpoint = 0.;
    let mut gaps = coupled_seam_report(surfaces, seams)?;
    if rank == n && before.sqrt() > 1e-12 {
        return Err(Error::ConstraintViolation);
    }
    for _ in 0..32 {
        if optical.sqrt() <= 1e-12 {
            break;
        }
        let mut a = vec![vec![0.; n]; n];
        let mut b = vec![0.; n];
        for ((p, t, w), r) in targets.iter().zip(&samples) {
            let local: Vec<_> = vars
                .iter()
                .filter(|(q, _)| q == p)
                .map(|(_, v)| *v)
                .collect();
            let cj = columns(&current[*p], t, &local)?;
            let mut j = vec![[0.; 4]; n];
            for ((i, _), col) in vars.iter().enumerate().filter(|(_, (q, _))| q == p).zip(cj) {
                j[i] = col;
            }
            let jp: Vec<[f64; 4]> = proj
                .iter()
                .map(|c| std::array::from_fn(|k| c.iter().zip(&j).map(|(x, y)| x * y[k]).sum()))
                .collect();
            for (i, row) in a.iter_mut().enumerate() {
                b[i] -= w * dot4(jp[i], *r);
                for (k, v) in row.iter_mut().enumerate() {
                    *v += w * dot4(jp[i], jp[k]);
                }
            }
        }
        let weight = options.fairness_weight / fair.len().max(1) as f64;
        if weight > 0.0 {
            for row in &fair {
                let r = row_value(row, &x);
                let jp: Vec<_> = proj.iter().map(|c| row_value(row, c)).collect();
                for (i, a_row) in a.iter_mut().enumerate() {
                    b[i] -= weight * jp[i] * r;
                    for (k, v) in a_row.iter_mut().enumerate() {
                        *v += weight * jp[i] * jp[k];
                    }
                }
            }
        }
        let raw = match optical_step(a, b) {
            Ok(s) => s,
            Err(Error::Singular) if steps > 0 => break,
            Err(e) => return Err(e),
        };
        let step: Vec<f64> = (0..n)
            .map(|i| proj.iter().zip(&raw).map(|(c, v)| c[i] * v).sum())
            .collect();
        if !step.iter().all(|v| v.is_finite()) {
            return Err(Error::Singular);
        }
        let mut alpha = 1.0_f64;
        for (d, s) in x.iter().zip(&step) {
            if *s > 0.0 {
                alpha = alpha.min((1.0 - d) / s);
            } else if *s < 0.0 {
                alpha = alpha.min((-1.0 - d) / s);
            }
        }
        if alpha <= 0.0 {
            break;
        }
        if alpha < 1.0 {
            alpha *= 1.0 - 1e-12;
        }
        let mut improved = false;
        for trial in 0..16 {
            let scale = alpha * 0.5_f64.powi(trial);
            let mut poles: Vec<_> = surfaces.iter().map(|s| s.poles().to_vec()).collect();
            let mut actual = Vec::with_capacity(n);
            for (i, (p, v)) in vars.iter().enumerate() {
                let base = surfaces[*p].poles()[v.pole_index][v.axis];
                let value = base + (x[i] + scale * step[i]) * v.max_displacement_mm;
                poles[*p][v.pole_index][v.axis] = value;
                actual.push((value - base) / v.max_displacement_mm);
            }
            if actual == x || actual.iter().any(|d| !d.is_finite() || d.abs() > 1.0) {
                continue;
            }
            let candidate: Vec<_> = surfaces
                .iter()
                .zip(poles)
                .map(|(s, p)| {
                    let (u, v) = s.axes();
                    Surface::new(u.clone(), v.clone(), p, s.weights().to_vec())
                })
                .collect::<Result<_, _>>()?;
            let Ok(next_gaps) = coupled_seam_report(&candidate, seams) else {
                continue;
            };
            let errors = surfaces
                .iter()
                .zip(&candidate)
                .zip(edits)
                .map(|((s, c), e)| hardpoint_error(s, c, &e.hardpoints))
                .collect::<Result<Vec<_>, _>>();
            let Ok(errors) = errors else {
                continue;
            };
            let Ok((value, next_samples)) = objective(&candidate, &targets) else {
                continue;
            };
            let f = fair_value(&fair, &actual);
            let score = value + options.fairness_weight * f;
            if value < optical
                && score < total
                && candidate
                    .iter()
                    .all(|s| check_sampled_regularity(s).is_ok())
            {
                current = candidate;
                x = actual;
                optical = value;
                total = score;
                fairness = f;
                samples = next_samples;
                gaps = next_gaps;
                hardpoint = errors.into_iter().fold(0.0_f64, f64::max);
                steps += 1;
                improved = true;
                break;
            }
        }
        if !improved {
            break;
        }
    }
    if before.sqrt() > 1e-12 && steps == 0 {
        return Err(Error::ConstraintViolation);
    }
    Ok(CoupledPreview {
        surfaces: current,
        before_rms: before.sqrt(),
        after_rms: optical.sqrt(),
        after_objective: total,
        edit_fairness_mm2: fairness,
        seams_after: gaps,
        max_hardpoint_error_mm: hardpoint,
        accepted_steps: steps,
        constraint_rank: rank,
    })
}
