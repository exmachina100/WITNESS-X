//! X0.4g: bounded projected descent of measured geometric energy.
use crate::energy::patch_energy;
use crate::network::{Candidate, Edit, Network, NetworkError};
use crate::{distance, norm, Patch, Point};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OptimizationOptions {
    pub iterations: usize,
    pub step_mm: f64,
    /// Maximum displacement of any pole from the initial feasible candidate.
    pub max_displacement_mm: f64,
    /// Multiplier length L: objective is bending + L² * variation.
    pub variation_length_mm: f64,
    pub subdivisions: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Termination {
    FullyConstrained,
    NoImprovement,
    IterationLimit,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Optimized {
    pub candidate: Candidate,
    pub energy_history: Vec<f64>,
    pub termination: Termination,
    pub rejected_trials: usize,
}

const DIFFERENCE_MM: f64 = 0.01;

fn patch_objective(patch: &Patch, options: OptimizationOptions) -> Result<f64, NetworkError> {
    let energy = patch_energy(patch, options.subdivisions).map_err(NetworkError::Geometry)?;
    let value = energy.bending + options.variation_length_mm.powi(2) * energy.variation;
    if !value.is_finite() {
        return Err(NetworkError::Validation);
    }
    Ok(value)
}

fn objective(patches: &[Patch], options: OptimizationOptions) -> Result<f64, NetworkError> {
    let mut sum = 0.0;
    for patch in patches {
        sum += patch_objective(patch, options)?;
    }
    if !sum.is_finite() {
        return Err(NetworkError::Validation);
    }
    Ok(sum)
}

fn gradient(patch: &Patch, options: OptimizationOptions) -> Result<[[Point; 4]; 4], NetworkError> {
    let mut result = [[[0.0; 3]; 4]; 4];
    for (v, row) in result.iter_mut().enumerate() {
        for (u, point) in row.iter_mut().enumerate() {
            for (axis, derivative) in point.iter_mut().enumerate() {
                let mut plus = *patch.poles();
                let mut minus = plus;
                plus[v][u][axis] += DIFFERENCE_MM;
                minus[v][u][axis] -= DIFFERENCE_MM;
                let span = plus[v][u][axis] - minus[v][u][axis];
                if !span.is_finite() || span <= 0.0 {
                    return Err(NetworkError::Validation);
                }
                let a = Patch::new(plus, *patch.weights()).map_err(NetworkError::Geometry)?;
                let b = Patch::new(minus, *patch.weights()).map_err(NetworkError::Geometry)?;
                *derivative =
                    (patch_objective(&a, options)? - patch_objective(&b, options)?) / span;
                if !derivative.is_finite() {
                    return Err(NetworkError::Validation);
                }
            }
        }
    }
    Ok(result)
}

fn max_motion(a: &[Patch], b: &[Patch]) -> f64 {
    a.iter()
        .zip(b)
        .flat_map(|(p, q)| p.poles().iter().flatten().zip(q.poles().iter().flatten()))
        .map(|(p, q)| distance(*p, *q))
        .fold(0.0_f64, f64::max)
}

impl Network {
    /// Start from a feasible edit, descend true quadrature energy and reproject
    /// every trial through the existing exact linear hard-constraint solver.
    /// Fixed weights and affine seam constraints only. Never mutate self.
    pub fn optimize(
        &self,
        edits: &[Edit],
        options: OptimizationOptions,
    ) -> Result<Optimized, NetworkError> {
        if self.patches().len() > 8
            || !(1..=8).contains(&options.iterations)
            || !(0.001..=100.0).contains(&options.step_mm)
            || !(0.001..=100.0).contains(&options.max_displacement_mm)
            || !(0.0..=1000.0).contains(&options.variation_length_mm)
            || !(1..=4).contains(&options.subdivisions)
        {
            return Err(NetworkError::InvalidInput);
        }
        let initial = self.propose(edits)?;
        let initial_value = objective(&initial.patches, options)?;
        let fully_locked = initial.rank == initial.patches.len() * 16;
        let mut result = Optimized {
            candidate: initial.clone(),
            energy_history: vec![initial_value],
            termination: Termination::IterationLimit,
            rejected_trials: 0,
        };
        if fully_locked {
            result.termination = Termination::FullyConstrained;
            return Ok(result);
        }
        for _ in 0..options.iterations {
            let gradients = result
                .candidate
                .patches
                .iter()
                .map(|p| gradient(p, options))
                .collect::<Result<Vec<_>, _>>()?;
            let scale = gradients
                .iter()
                .flatten()
                .flatten()
                .map(|p| norm(*p))
                .fold(0.0_f64, f64::max);
            if !scale.is_finite() {
                return Err(NetworkError::Validation);
            }
            if scale <= 1e-14 {
                result.termination = Termination::NoImprovement;
                return Ok(result);
            }
            let old_value = *result
                .energy_history
                .last()
                .ok_or(NetworkError::Validation)?;
            let mut accepted = false;
            for trial in 0..12 {
                let step = options.step_mm * 0.5_f64.powi(trial);
                let trial_patches = result
                    .candidate
                    .patches
                    .iter()
                    .zip(&gradients)
                    .map(|(p, g)| {
                        let poles = std::array::from_fn(|v| {
                            std::array::from_fn(|u| {
                                std::array::from_fn(|axis| {
                                    p.poles()[v][u][axis] - step * (g[v][u][axis] / scale)
                                })
                            })
                        });
                        Patch::new(poles, *p.weights()).map_err(NetworkError::Geometry)
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                let trial_network = Network::new_rational(trial_patches, self.seams().to_vec())?;
                let candidate = match trial_network.propose(edits) {
                    Ok(c) => c,
                    Err(NetworkError::Validation | NetworkError::Geometry(_)) => {
                        result.rejected_trials += 1;
                        continue;
                    }
                    Err(e) => return Err(e),
                };
                if max_motion(&initial.patches, &candidate.patches) > options.max_displacement_mm {
                    result.rejected_trials += 1;
                    continue;
                }
                let value = match objective(&candidate.patches, options) {
                    Ok(v) => v,
                    Err(NetworkError::Geometry(_) | NetworkError::Validation) => {
                        result.rejected_trials += 1;
                        continue;
                    }
                    Err(e) => return Err(e),
                };
                if value < old_value - 1e-12 * old_value.abs().max(1.0) {
                    result.candidate = candidate;
                    result.energy_history.push(value);
                    accepted = true;
                    break;
                }
                result.rejected_trials += 1;
            }
            if !accepted {
                result.termination = Termination::NoImprovement;
                return Ok(result);
            }
        }
        Ok(result)
    }
}
