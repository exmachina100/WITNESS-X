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
