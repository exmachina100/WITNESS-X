//! Fixed-weight optical inverse with linear hardpoint nullspace projection.
use super::*;
use crate::constraints::Factorization;

/// Point and interior finite-bar residuals are dimensionless. Weights explicitly
/// define their relative importance; no implied physical equivalence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ProjectedTarget {
    Point(OpticalTarget),
    Bar(LightBarTarget),
}

impl ProjectedTarget {
    pub(super) fn weight(&self) -> f64 {
        match self {
            Self::Point(t) => t.weight,
            Self::Bar(t) => t.weight,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProjectedPreview {
    pub surface: Surface,
    pub displacements_mm: Vec<f64>,
    pub before_rms: f64,
    pub after_rms: f64,
    pub max_hardpoint_error_mm: f64,
    pub constraint_rank: usize,
    pub accepted_steps: usize,
}

pub(super) fn dot4(a: [f64; 4], b: [f64; 4]) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

pub(super) fn residual(surface: &Surface, target: &ProjectedTarget) -> Result<[f64; 4], Error> {
    match target {
        ProjectedTarget::Point(t) => {
            let r = evaluate_reflection_sample(surface, t.uv, t.light_mm, t.camera_mm)?;
            Ok(std::array::from_fn(|k| {
                if k < 3 {
                    r.reflected[k] - r.view[k]
                } else {
                    0.0
                }
            }))
        }
        ProjectedTarget::Bar(t) => {
            let s = evaluate_light_bar(surface, t.uv, t.camera_mm, &t.bar)?;
            if s.bar_fraction <= 1e-8
                || s.bar_fraction >= 1.0 - 1e-8
                || s.ray_distance_mm <= 1e-8
                || norm(cross(s.mirror_direction, t.bar.direction)) <= 1e-8
            {
                return Err(Error::Singular);
            }
            let r = std::array::from_fn(|k| {
                if k == 0 {
                    s.bar_fraction - t.desired_fraction
                } else {
                    (s.ray_point_mm[k - 1] - s.light_point_mm[k - 1]) / t.gap_scale_mm
                }
            });
            if !r.iter().all(|x: &f64| x.is_finite()) {
                return Err(Error::Singular);
            }
            Ok(r)
        }
    }
}

pub(super) fn columns(
    surface: &Surface,
    target: &ProjectedTarget,
    variables: &[PoleVariable],
) -> Result<Vec<[f64; 4]>, Error> {
    match target {
        ProjectedTarget::Point(t) => {
            let jac = reflection_jacobian(surface, t)?;
            Ok(variables
                .iter()
                .map(|p| {
                    jac.iter()
                        .find(|j| j.index == p.pole_index)
                        .map_or([0.0; 4], |j| {
                            std::array::from_fn(|k| {
                                if k < 3 {
                                    j.columns[p.axis][k] * p.max_displacement_mm
                                } else {
                                    0.0
                                }
                            })
                        })
                })
                .collect())
        }
        ProjectedTarget::Bar(t) => {
            let jac = light_bar_jacobian(surface, t)?;
            Ok(variables
                .iter()
                .map(|p| {
                    jac.iter()
                        .find(|j| j.index == p.pole_index)
                        .map_or([0.0; 4], |j| {
                            j.columns[p.axis].map(|x| x * p.max_displacement_mm)
                        })
                })
                .collect())
        }
    }
}

fn objective(
    surface: &Surface,
    targets: &[ProjectedTarget],
    weights: &[f64],
) -> Result<(f64, Vec<[f64; 4]>), Error> {
    let samples: Vec<_> = targets
        .iter()
        .map(|t| residual(surface, t))
        .collect::<Result<_, _>>()?;
    let value = samples
        .iter()
        .zip(weights)
        .map(|(r, w)| w * dot4(*r, *r))
        .sum::<f64>();
    if !value.is_finite() {
        return Err(Error::Singular);
    }
    Ok((value, samples))
}

fn project_matrix(
    surface: &Surface,
    edit: &MultiPoleEdit,
) -> Result<(Vec<Vec<f64>>, usize), Error> {
    let n = edit.variables.len();
    let mut rows = Vec::new();
    for uv in &edit.hardpoints {
        let sensitivities = surface.pole_sensitivities_ordered(uv[0], uv[1], 0)?;
        for axis in 0..3 {
            let terms: Vec<_> = edit
                .variables
                .iter()
                .enumerate()
                .filter_map(|(i, p)| {
                    if p.axis != axis {
                        return None;
                    }
                    let a = sensitivities.iter().find(|j| j.index == p.pole_index)?.jet[0][0]
                        * p.max_displacement_mm;
                    (a != 0.0).then_some((i, a))
                })
                .collect();
            if !terms.is_empty() {
                rows.push(terms);
            }
        }
    }
    if rows.is_empty() {
        return Ok((
            (0..n)
                .map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
                .collect(),
            0,
        ));
    }
    let f = Factorization::new(n, &rows).map_err(|_| Error::ConstraintViolation)?;
    let zero = vec![[0.0; 3]; rows.len()];
    let mut matrix = Vec::with_capacity(n);
    for i in 0..n {
        let mut basis = vec![[0.0; 3]; n];
        basis[i][0] = 1.0;
        let p = f
            .project(&basis, &zero)
            .map_err(|_| Error::ConstraintViolation)?;
        matrix.push(p.points.into_iter().map(|x| x[0]).collect());
    }
    Ok((matrix, f.rank()))
}

pub(super) fn hardpoint_error(
    original: &Surface,
    candidate: &Surface,
    hardpoints: &[[f64; 2]],
) -> Result<f64, Error> {
    let mut error = 0.0_f64;
    for uv in hardpoints {
        let a = original.jet_ordered(uv[0], uv[1], 0)?[0][0];
        let b = candidate.jet_ordered(uv[0], uv[1], 0)?[0][0];
        let d = norm(std::array::from_fn(|k| a[k] - b[k]));
        if !d.is_finite() || d > 1e-8 {
            return Err(Error::ConstraintViolation);
        }
        error = error.max(d);
    }
    Ok(error)
}

/// Simultaneous constrained preview. All hardpoint equations are linear in
/// fixed-weight poles. Project the Jacobian and each step into their nullspace.
/// Global step scaling preserves those equations; independent clipping does not.
pub fn preview_projected_optics(
    surface: &Surface,
    targets: &[ProjectedTarget],
    edit: &MultiPoleEdit,
) -> Result<ProjectedPreview, Error> {
    let n = edit.variables.len();
    if n == 0 || n > 16 || targets.is_empty() || targets.len() > 256 || edit.hardpoints.len() > 256
    {
        return Err(Error::InvalidInput);
    }
    for (i, v) in edit.variables.iter().enumerate() {
        if edit.variables[..i]
            .iter()
            .any(|p| p.pole_index == v.pole_index && p.axis == v.axis)
        {
            return Err(Error::InvalidInput);
        }
        validate_protected_pole(
            surface,
            &ProtectedPoleEdit {
                pole_index: v.pole_index,
                axis: v.axis,
                max_displacement_mm: v.max_displacement_mm,
                boundary_order: edit.boundary_order,
                hardpoints: Vec::new(),
            },
        )?;
    }
    check_sampled_regularity(surface)?;
    let (p, rank) = project_matrix(surface, edit)?;
    let max_weight = targets
        .iter()
        .map(ProjectedTarget::weight)
        .fold(0.0_f64, f64::max);
    let mut weights: Vec<_> = targets.iter().map(|t| t.weight() / max_weight).collect();
    if weights.contains(&0.0) {
        return Err(Error::InvalidInput);
    }
    let total: f64 = weights.iter().sum();
    for w in &mut weights {
        *w /= total;
    }
    let (before, mut samples) = objective(surface, targets, &weights)?;
    let mut after = before;
    let mut current = surface.clone();
    let mut displacements_mm = vec![0.0; n];
    let mut max_hardpoint_error_mm = 0.0_f64;
    let mut accepted_steps = 0;
    let (u, v) = surface.axes();
    if rank == n && before.sqrt() > 1e-12 {
        return Err(Error::ConstraintViolation);
    }
    for _ in 0..32 {
        if after.sqrt() <= 1e-12 {
            break;
        }
        let mut a = vec![vec![0.0; n]; n];
        let mut b = vec![0.0; n];
        for ((target, sample), weight) in targets.iter().zip(&samples).zip(&weights) {
            let j = columns(&current, target, &edit.variables)?;
            // p stores the projected unit vectors (columns).
            let jp: Vec<[f64; 4]> = p
                .iter()
                .map(|col| std::array::from_fn(|k| col.iter().zip(&j).map(|(x, y)| x * y[k]).sum()))
                .collect();
            for (i, row) in a.iter_mut().enumerate() {
                b[i] -= weight * dot4(jp[i], *sample);
                for (k, value) in row.iter_mut().enumerate() {
                    *value += weight * dot4(jp[i], jp[k]);
                }
            }
        }
        let raw = match optical_step(a, b) {
            Ok(s) => s,
            Err(Error::Singular) if accepted_steps > 0 => break,
            Err(e) => return Err(e),
        };
        let step: Vec<f64> = (0..n)
            .map(|i| p.iter().zip(&raw).map(|(col, x)| col[i] * x).sum())
            .collect();
        if !step.iter().all(|x| x.is_finite()) {
            return Err(Error::Singular);
        }
        let mut alpha = 1.0_f64;
        for ((d, variable), s) in displacements_mm.iter().zip(&edit.variables).zip(&step) {
            let x = d / variable.max_displacement_mm;
            if *s > 0.0 {
                alpha = alpha.min((1.0 - x) / s);
            } else if *s < 0.0 {
                alpha = alpha.min((-1.0 - x) / s);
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
            let mut poles = surface.poles().to_vec();
            let mut actual = Vec::with_capacity(n);
            for (i, variable) in edit.variables.iter().enumerate() {
                let base = surface.poles()[variable.pole_index][variable.axis];
                let delta = displacements_mm[i] + scale * step[i] * variable.max_displacement_mm;
                let value = base + delta;
                poles[variable.pole_index][variable.axis] = value;
                actual.push(value - base);
            }
            if actual == displacements_mm
                || actual
                    .iter()
                    .zip(&edit.variables)
                    .any(|(d, p)| !d.is_finite() || d.abs() > p.max_displacement_mm)
            {
                continue;
            }
            let candidate = Surface::new(u.clone(), v.clone(), poles, surface.weights().to_vec())?;
            let Ok(error) = hardpoint_error(surface, &candidate, &edit.hardpoints) else {
                continue;
            };
            let Ok((value, next_samples)) = objective(&candidate, targets, &weights) else {
                continue;
            };
            if value < after && check_sampled_regularity(&candidate).is_ok() {
                current = candidate;
                after = value;
                samples = next_samples;
                displacements_mm = actual;
                max_hardpoint_error_mm = error;
                accepted_steps += 1;
                improved = true;
                break;
            }
        }
        if !improved {
            break;
        }
    }
    if before.sqrt() > 1e-12 && accepted_steps == 0 {
        return Err(Error::ConstraintViolation);
    }
    Ok(ProjectedPreview {
        surface: current,
        displacements_mm,
        before_rms: before.sqrt(),
        after_rms: after.sqrt(),
        max_hardpoint_error_mm,
        constraint_rank: rank,
        accepted_steps,
    })
}
