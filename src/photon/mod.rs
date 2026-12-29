//! Deterministic forward optics on native rational surfaces.
//! Point-source and finite light-centerline correspondence; no visibility or image projection.
use crate::{cross, norm, nurbs::Surface, Error, Point};

pub const MAX_GRID_SAMPLES: usize = 65_536;
const MIN_TANGENT_SINE: f64 = 1e-12;

/// World-space positions in mm, ray directions in unit vectors.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ReflectionSample {
    pub uv: [f64; 2],
    pub point_mm: Point,
    pub normal: Point,
    pub incident: Point,
    pub reflected: Point,
    pub view: Point,
    /// Dimensionless chord distance between reflected and view directions.
    pub residual: f64,
}

fn unit(p: Point) -> Result<Point, Error> {
    if !p.iter().all(|x| x.is_finite()) {
        return Err(Error::InvalidInput);
    }
    let scale = p.iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
    if scale == 0.0 {
        return Err(Error::Singular);
    }
    let scaled = p.map(|x| x / scale);
    let length = norm(scaled);
    Ok(scaled.map(|x| x / length))
}

fn dot(a: Point, b: Point) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Reflect a ray travelling toward a surface; accepts non-unit finite inputs.
pub fn reflected_direction(incident: Point, normal: Point) -> Result<Point, Error> {
    let i = unit(incident)?;
    let n = unit(normal)?;
    let twice_projection = 2.0 * dot(i, n);
    unit(std::array::from_fn(|k| i[k] - twice_projection * n[k]))
}

/// Evaluate fixed point-light and camera positions at one native UV pair.
pub fn evaluate_reflection_sample(
    surface: &Surface,
    uv: [f64; 2],
    light_mm: Point,
    camera_mm: Point,
) -> Result<ReflectionSample, Error> {
    if !light_mm.iter().chain(&camera_mm).all(|x| x.is_finite()) {
        return Err(Error::InvalidInput);
    }
    let jet = surface.jet_ordered(uv[0], uv[1], 1)?;
    let point_mm = jet[0][0];
    // Normalize tangents first to avoid scale-dependent cross product overflow.
    let su = unit(jet[1][0])?;
    let sv = unit(jet[0][1])?;
    let normal_raw = cross(su, sv);
    if norm(normal_raw) <= MIN_TANGENT_SINE {
        return Err(Error::Singular);
    }
    let normal = unit(normal_raw)?;
    let incident = unit(std::array::from_fn(|k| point_mm[k] - light_mm[k]))?;
    let view = unit(std::array::from_fn(|k| camera_mm[k] - point_mm[k]))?;
    let reflected = reflected_direction(incident, normal)?;
    let residual = norm(std::array::from_fn(|k| reflected[k] - view[k])).min(2.0);
    Ok(ReflectionSample {
        uv,
        point_mm,
        normal,
        incident,
        reflected,
        view,
        residual,
    })
}

fn grid_parameter(domain: [f64; 2], index: usize, count: usize) -> f64 {
    if index == 0 {
        return domain[0];
    }
    if index == count - 1 {
        return domain[1];
    }
    let t = index as f64 / (count - 1) as f64;
    (1.0 - t) * domain[0] + t * domain[1]
}

/// Bounded rectangular grid, v-major and u-minor, including endpoints.
/// Any failed sample rejects the entire grid.
pub fn sample_reflection_grid(
    surface: &Surface,
    light_mm: Point,
    camera_mm: Point,
    dimensions: [usize; 2],
) -> Result<Vec<ReflectionSample>, Error> {
    let [nu, nv] = dimensions;
    let count = nu.checked_mul(nv).ok_or(Error::InvalidInput)?;
    if nu < 2 || nv < 2 || count > MAX_GRID_SAMPLES {
        return Err(Error::InvalidInput);
    }
    let (u, v) = surface.axes();
    let mut samples = Vec::with_capacity(count);
    for j in 0..nv {
        for i in 0..nu {
            let uv = [
                grid_parameter(u.domain(), i, nu),
                grid_parameter(v.domain(), j, nv),
            ];
            samples.push(evaluate_reflection_sample(
                surface, uv, light_mm, camera_mm,
            )?);
        }
    }
    Ok(samples)
}

/// Finite studio light centerline in world-space millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LightBar {
    start: Point,
    direction: Point,
    length: f64,
}

fn bounded_position(p: Point) -> bool {
    p.iter().all(|x| x.is_finite() && x.abs() <= 1e100)
}

impl LightBar {
    /// Reject coincident endpoints and positions outside the optical domain.
    pub fn new(start: Point, end: Point) -> Result<Self, Error> {
        if !bounded_position(start) || !bounded_position(end) {
            return Err(Error::InvalidInput);
        }
        let delta = std::array::from_fn(|k| end[k] - start[k]);
        Ok(Self {
            start,
            direction: unit(delta)?,
            length: norm(delta),
        })
    }
}

/// Closest correspondence between the reciprocal mirror ray and light bar.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LightBarSample {
    pub uv: [f64; 2],
    pub point_mm: Point,
    pub normal: Point,
    pub mirror_direction: Point,
    pub bar_fraction: f64,
    pub ray_distance_mm: f64,
    pub ray_point_mm: Point,
    pub light_point_mm: Point,
    pub gap_mm: f64,
}

/// Evaluate geometric centerline correspondence, not physical visibility.
/// Near-parallel ray/bar pairs are rejected as ill-conditioned.
pub fn evaluate_light_bar(
    surface: &Surface,
    uv: [f64; 2],
    camera_mm: Point,
    bar: &LightBar,
) -> Result<LightBarSample, Error> {
    if !bounded_position(camera_mm) {
        return Err(Error::InvalidInput);
    }
    let jet = surface.jet_ordered(uv[0], uv[1], 1)?;
    let point_mm = jet[0][0];
    if !bounded_position(point_mm) {
        return Err(Error::InvalidInput);
    }
    let su = unit(jet[1][0])?;
    let sv = unit(jet[0][1])?;
    let raw = cross(su, sv);
    if norm(raw) <= MIN_TANGENT_SINE {
        return Err(Error::Singular);
    }
    let normal = unit(raw)?;
    let toward_surface = std::array::from_fn(|k| point_mm[k] - camera_mm[k]);
    let d = reflected_direction(toward_surface, normal)?;
    let w = std::array::from_fn(|k| bar.start[k] - point_mm[k]);
    // Orthogonal projection removes the unconstrained ray coordinate.
    let b_perp = cross(d, bar.direction);
    let sine = norm(b_perp);
    if sine <= MIN_TANGENT_SINE {
        return Err(Error::Singular);
    }
    let w_perp = cross(d, w);
    let mut along = (-dot(w_perp, b_perp) / (sine * sine)).clamp(0.0, bar.length);
    let mut t = dot(w, d) + along * dot(bar.direction, d);
    // If the nearest infinite-line point is behind the ray, the optimum
    // is on its origin boundary. Minimize distance to the segment there.
    if t < 0.0 {
        along = (-dot(w, bar.direction)).clamp(0.0, bar.length);
        t = 0.0;
    }
    let ray_point_mm = std::array::from_fn(|k| point_mm[k] + t * d[k]);
    let light_point_mm = std::array::from_fn(|k| bar.start[k] + along * bar.direction[k]);
    let gap_mm = norm(std::array::from_fn(|k| ray_point_mm[k] - light_point_mm[k]));
    Ok(LightBarSample {
        uv,
        point_mm,
        normal,
        mirror_direction: d,
        bar_fraction: along / bar.length,
        ray_distance_mm: t,
        ray_point_mm,
        light_point_mm,
        gap_mm,
    })
}

/// A fixed native UV specular target under point illumination.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OpticalTarget {
    uv: [f64; 2],
    light_mm: Point,
    camera_mm: Point,
    weight: f64,
}

impl OpticalTarget {
    pub fn new(
        uv: [f64; 2],
        light_mm: Point,
        camera_mm: Point,
        weight: f64,
    ) -> Result<Self, Error> {
        if !uv.iter().all(|x| x.is_finite())
            || !bounded_position(light_mm)
            || !bounded_position(camera_mm)
            || !weight.is_finite()
            || weight <= 0.0
        {
            return Err(Error::InvalidInput);
        }
        Ok(Self {
            uv,
            light_mm,
            camera_mm,
            weight,
        })
    }
}

/// Directional residual in dimensionless unit-vector coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TargetSample {
    pub residual: Point,
    pub chord: f64,
    pub angle_rad: f64,
}

/// Deterministic target report in input order.
#[derive(Clone, Debug, PartialEq)]
pub struct TargetReport {
    pub samples: Vec<TargetSample>,
    pub mean_squared_chord: f64,
    pub rms_chord: f64,
    pub max_chord: f64,
    pub max_angle_rad: f64,
}

/// Positive-weight normalized mean squared chord. Never return a partial report.
pub fn evaluate_targets(
    surface: &Surface,
    targets: &[OpticalTarget],
) -> Result<TargetReport, Error> {
    if targets.is_empty() || targets.len() > MAX_GRID_SAMPLES {
        return Err(Error::InvalidInput);
    }
    let max_weight = targets.iter().map(|t| t.weight).fold(0.0_f64, f64::max);
    let mut report = TargetReport {
        samples: Vec::with_capacity(targets.len()),
        mean_squared_chord: 0.0,
        rms_chord: 0.0,
        max_chord: 0.0,
        max_angle_rad: 0.0,
    };
    let mut weight_sum = 0.0;
    for t in targets {
        let weight = t.weight / max_weight;
        if weight == 0.0 {
            return Err(Error::InvalidInput);
        }
        let r = evaluate_reflection_sample(surface, t.uv, t.light_mm, t.camera_mm)?;
        let residual = std::array::from_fn(|k| r.reflected[k] - r.view[k]);
        let chord = r.residual;
        let angle_rad = norm(cross(r.reflected, r.view)).atan2(dot(r.reflected, r.view));
        report.samples.push(TargetSample {
            residual,
            chord,
            angle_rad,
        });
        report.mean_squared_chord += weight * chord * chord;
        weight_sum += weight;
        report.max_chord = report.max_chord.max(chord);
        report.max_angle_rad = report.max_angle_rad.max(angle_rad);
    }
    report.mean_squared_chord /= weight_sum;
    report.rms_chord = report.mean_squared_chord.sqrt();
    Ok(report)
}

/// Sparse pole Jacobian, columns indexed by the Cartesian pole coordinate.
/// Each column gives the derivative of R-V in inverse millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ReflectionJacobian {
    pub index: usize,
    pub columns: [Point; 3],
}

fn unit_derivative(x: Point, dx: Point) -> Result<Point, Error> {
    let n = unit(x)?;
    let length = norm(x);
    if !length.is_finite() || length == 0.0 {
        return Err(Error::Singular);
    }
    let projection = dot(n, dx);
    let result: Point = std::array::from_fn(|k| (dx[k] - n[k] * projection) / length);
    if !result.iter().all(|x| x.is_finite()) {
        return Err(Error::Singular);
    }
    Ok(result)
}

/// Analytic fixed-weight, fixed-knot derivative at one native UV pair.
pub fn reflection_jacobian(
    surface: &Surface,
    target: &OpticalTarget,
) -> Result<Vec<ReflectionJacobian>, Error> {
    let t = target;
    let sample = evaluate_reflection_sample(surface, t.uv, t.light_mm, t.camera_mm)?;
    let jet = surface.jet_ordered(t.uv[0], t.uv[1], 1)?;
    let su = unit(jet[1][0])?;
    let sv = unit(jet[0][1])?;
    let raw = cross(su, sv);
    let incident_raw = std::array::from_fn(|k| sample.point_mm[k] - t.light_mm[k]);
    let view_raw = std::array::from_fn(|k| t.camera_mm[k] - sample.point_mm[k]);
    let i = sample.incident;
    let n = sample.normal;
    let projection = dot(i, n);
    let reflected_raw = std::array::from_fn(|k| i[k] - 2.0 * projection * n[k]);
    let sensitivities = surface.pole_sensitivities_ordered(t.uv[0], t.uv[1], 1)?;
    let mut result = Vec::with_capacity(sensitivities.len());
    for p in sensitivities {
        let mut columns = [[0.0; 3]; 3];
        for (axis, column) in columns.iter_mut().enumerate() {
            let mut ds = [0.0; 3];
            let mut du = [0.0; 3];
            let mut dv = [0.0; 3];
            ds[axis] = p.jet[0][0];
            du[axis] = p.jet[1][0];
            dv[axis] = p.jet[0][1];
            let dsu = unit_derivative(jet[1][0], du)?;
            let dsv = unit_derivative(jet[0][1], dv)?;
            let left = cross(dsu, sv);
            let right = cross(su, dsv);
            let dn = unit_derivative(raw, std::array::from_fn(|k| left[k] + right[k]))?;
            let di = unit_derivative(incident_raw, ds)?;
            let dview = unit_derivative(view_raw, ds.map(|x| -x))?;
            let dp = dot(di, n) + dot(i, dn);
            let dr = std::array::from_fn(|k| di[k] - 2.0 * (dp * n[k] + projection * dn[k]));
            let dr = unit_derivative(reflected_raw, dr)?;
            *column = std::array::from_fn(|k| dr[k] - dview[k]);
            if !column.iter().all(|x| x.is_finite()) {
                return Err(Error::Singular);
            }
        }
        result.push(ReflectionJacobian {
            index: p.index,
            columns,
        });
    }
    Ok(result)
}

/// A bounded research preview, not a document commit or continuity certificate.
#[derive(Clone, Debug, PartialEq)]
pub struct InversePreview {
    pub surface: Surface,
    pub displacement_mm: f64,
    pub before: TargetReport,
    pub after: TargetReport,
    pub accepted_steps: usize,
}

fn check_sampled_regularity(surface: &Surface) -> Result<(), Error> {
    let (u, v) = surface.axes();
    for j in 0..9 {
        for i in 0..9 {
            let jet = surface.jet_ordered(
                grid_parameter(u.domain(), i, 9),
                grid_parameter(v.domain(), j, 9),
                1,
            )?;
            let su = unit(jet[1][0])?;
            let sv = unit(jet[0][1])?;
            if norm(cross(su, sv)) <= MIN_TANGENT_SINE {
                return Err(Error::Singular);
            }
        }
    }
    Ok(())
}

/// Optimize one interior pole coordinate with all other poles locked.
/// The open-clamped boundary positions remain unchanged; seam derivatives
/// and full-domain regularity are not certified by this research preview.
pub fn preview_interior_pole(
    surface: &Surface,
    targets: &[OpticalTarget],
    pole_index: usize,
    axis: usize,
    max_displacement_mm: f64,
) -> Result<InversePreview, Error> {
    let (u, v) = surface.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    if axis >= 3
        || pole_index >= surface.poles().len()
        || !max_displacement_mm.is_finite()
        || max_displacement_mm <= 0.0
        || max_displacement_mm > 1000.0
        || targets.is_empty()
        || targets.len() > 256
    {
        return Err(Error::InvalidInput);
    }
    let i = pole_index % nu;
    let j = pole_index / nu;
    if i == 0 || i + 1 == nu || j == 0 || j + 1 == nv {
        return Err(Error::InvalidInput);
    }
    check_sampled_regularity(surface)?;
    let before = evaluate_targets(surface, targets)?;
    let mut current = surface.clone();
    let mut after = before.clone();
    let mut displacement_mm = 0.0_f64;
    let mut accepted_steps = 0;
    let original = surface.poles()[pole_index][axis];
    let max_weight = targets.iter().map(|t| t.weight).fold(0.0_f64, f64::max);
    for _ in 0..32 {
        if after.rms_chord <= 1e-12 {
            break;
        }
        let mut gradient = 0.0;
        let mut curvature = 0.0;
        for (target, sample) in targets.iter().zip(&after.samples) {
            let derivatives = reflection_jacobian(&current, target)?;
            if let Some(pole) = derivatives.iter().find(|p| p.index == pole_index) {
                let column = pole.columns[axis];
                let weight = target.weight / max_weight;
                gradient += weight * dot(column, sample.residual);
                curvature += weight * dot(column, column);
            }
        }
        if !gradient.is_finite() || !curvature.is_finite() {
            return Err(Error::Singular);
        }
        if curvature <= 0.0 {
            break;
        }
        let step = (-gradient / curvature).clamp(-max_displacement_mm, max_displacement_mm);
        if !step.is_finite() {
            return Err(Error::Singular);
        }
        let mut improved = false;
        for trial in 0..16 {
            let scale = 0.5_f64.powi(trial);
            let delta =
                (displacement_mm + scale * step).clamp(-max_displacement_mm, max_displacement_mm);
            let coordinate = original + delta;
            let actual = coordinate - original;
            if actual == displacement_mm || actual.abs() > max_displacement_mm {
                continue;
            }
            let mut poles = surface.poles().to_vec();
            poles[pole_index][axis] = coordinate;
            let candidate = Surface::new(u.clone(), v.clone(), poles, surface.weights().to_vec())?;
            let Ok(report) = evaluate_targets(&candidate, targets) else {
                continue;
            };
            if report.mean_squared_chord < after.mean_squared_chord
                && check_sampled_regularity(&candidate).is_ok()
            {
                current = candidate;
                after = report;
                displacement_mm = actual;
                accepted_steps += 1;
                improved = true;
                break;
            }
        }
        if !improved {
            break;
        }
    }
    if before.rms_chord > 1e-12 && accepted_steps == 0 {
        return Err(Error::ConstraintViolation);
    }
    Ok(InversePreview {
        surface: current,
        displacement_mm,
        before,
        after,
        accepted_steps,
    })
}

/// Conservative protected inverse edit on one pole of a clamped surface.
#[derive(Clone, Debug, PartialEq)]
pub struct ProtectedPoleEdit {
    pub pole_index: usize,
    pub axis: usize,
    pub max_displacement_mm: f64,
    /// Preserve boundary parametric jets through this total order (0–3).
    pub boundary_order: usize,
    /// Native UV points whose world positions must be unchanged.
    pub hardpoints: Vec<[f64; 2]>,
}

/// Admit only edits provably outside all locked boundary pole layers and
/// protected hardpoint support. No soft penalties or tolerance relaxation.
pub fn preview_protected_pole(
    surface: &Surface,
    targets: &[OpticalTarget],
    edit: &ProtectedPoleEdit,
) -> Result<InversePreview, Error> {
    let (u, v) = surface.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    if edit.boundary_order > 3
        || edit.pole_index >= surface.poles().len()
        || edit.hardpoints.len() > 256
        || edit.axis >= 3
        || !edit.max_displacement_mm.is_finite()
        || edit.max_displacement_mm <= 0.0
        || edit.max_displacement_mm > 1000.0
    {
        return Err(Error::InvalidInput);
    }
    let i = edit.pole_index % nu;
    let j = edit.pole_index / nu;
    let margin = edit.boundary_order + 1;
    if i < margin || i + margin >= nu || j < margin || j + margin >= nv {
        return Err(Error::ConstraintViolation);
    }
    let ud = u.domain();
    let vd = v.domain();
    let us = [u.knots()[i], u.knots()[i + u.degree() + 1]];
    let vs = [v.knots()[j], v.knots()[j + v.degree() + 1]];
    for &[a, b] in &edit.hardpoints {
        if !(ud[0]..=ud[1]).contains(&a) || !(vd[0]..=vd[1]).contains(&b) {
            return Err(Error::InvalidInput);
        }
        let boundary = a == ud[0] || a == ud[1] || b == vd[0] || b == vd[1];
        let outside_support = a < us[0] || a > us[1] || b < vs[0] || b > vs[1];
        if !boundary && !outside_support {
            return Err(Error::ConstraintViolation);
        }
    }
    preview_interior_pole(
        surface,
        targets,
        edit.pole_index,
        edit.axis,
        edit.max_displacement_mm,
    )
}

/// Desired position along a finite studio light centerline at fixed UV.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LightBarTarget {
    uv: [f64; 2],
    camera_mm: Point,
    bar: LightBar,
    desired_fraction: f64,
    gap_scale_mm: f64,
    weight: f64,
}

impl LightBarTarget {
    pub fn new(
        uv: [f64; 2],
        camera_mm: Point,
        bar: LightBar,
        desired_fraction: f64,
        gap_scale_mm: f64,
        weight: f64,
    ) -> Result<Self, Error> {
        if !uv.iter().all(|x| x.is_finite())
            || !bounded_position(camera_mm)
            || !(0.0..=1.0).contains(&desired_fraction)
            || !(1e-12..=1e100).contains(&gap_scale_mm)
            || !weight.is_finite()
            || weight <= 0.0
        {
            return Err(Error::InvalidInput);
        }
        Ok(Self {
            uv,
            camera_mm,
            bar,
            desired_fraction,
            gap_scale_mm,
            weight,
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BarTargetSample {
    pub correspondence: LightBarSample,
    pub fraction_error: f64,
    pub normalized_gap: f64,
    pub squared_error: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct BarTargetReport {
    pub samples: Vec<BarTargetSample>,
    pub mean_squared_error: f64,
    pub rms_error: f64,
    pub max_gap_mm: f64,
    pub max_fraction_error: f64,
}

/// Evaluate finite-bar target position and scaled geometric gap separately.
/// This is not a visibility test or a differentiable inverse-bar solver.
pub fn evaluate_light_bar_targets(
    surface: &Surface,
    targets: &[LightBarTarget],
) -> Result<BarTargetReport, Error> {
    if targets.is_empty() || targets.len() > MAX_GRID_SAMPLES {
        return Err(Error::InvalidInput);
    }
    let max_weight = targets.iter().map(|t| t.weight).fold(0.0_f64, f64::max);
    let mut result = BarTargetReport {
        samples: Vec::with_capacity(targets.len()),
        mean_squared_error: 0.0,
        rms_error: 0.0,
        max_gap_mm: 0.0,
        max_fraction_error: 0.0,
    };
    let mut weight_sum = 0.0;
    for t in targets {
        let weight = t.weight / max_weight;
        if weight == 0.0 {
            return Err(Error::InvalidInput);
        }
        let correspondence = evaluate_light_bar(surface, t.uv, t.camera_mm, &t.bar)?;
        let fraction_error = correspondence.bar_fraction - t.desired_fraction;
        let normalized_gap = correspondence.gap_mm / t.gap_scale_mm;
        let squared_error = fraction_error * fraction_error + normalized_gap * normalized_gap;
        if !squared_error.is_finite() {
            return Err(Error::Singular);
        }
        result.mean_squared_error += weight * squared_error;
        weight_sum += weight;
        result.max_gap_mm = result.max_gap_mm.max(correspondence.gap_mm);
        result.max_fraction_error = result.max_fraction_error.max(fraction_error.abs());
        result.samples.push(BarTargetSample {
            correspondence,
            fraction_error,
            normalized_gap,
            squared_error,
        });
    }
    result.mean_squared_error /= weight_sum;
    if !result.mean_squared_error.is_finite() {
        return Err(Error::Singular);
    }
    result.rms_error = result.mean_squared_error.sqrt();
    Ok(result)
}
