//! Native four-boundary rational surface construction.
//! The admitted Coons patch has compatible opposite bases and matching
//! homogeneous corners. This is not an N-sided, guided or G1/G2 fill.
use crate::{
    differential::certify_rational_surface_normal,
    nurbs::{Axis, IsoCurve, Surface},
    Error,
};

type HPoint = [f64; 4];

#[derive(Clone, Debug, PartialEq)]
pub struct BoundaryPatch {
    pub surface: Surface,
    /// Conservative native projected-normal bound for the admitted direction.
    pub projected_normal_lower_bound: f64,
}

fn homogeneous(curve: &IsoCurve, scale: f64) -> Result<Vec<HPoint>, Error> {
    if !scale.is_finite() || scale <= 0.0 {
        return Err(Error::InvalidInput);
    }
    curve
        .poles()
        .iter()
        .zip(curve.weights())
        .map(|(p, w)| {
            let weight = w * scale;
            let h = [p[0] * weight, p[1] * weight, p[2] * weight, weight];
            if weight > 0.0 && h.iter().all(|x| x.is_finite()) {
                Ok(h)
            } else {
                Err(Error::InvalidInput)
            }
        })
        .collect()
}

/// The spline coefficients of the normalized linear parameter are the
/// normalized Greville abscissae. Exact in real arithmetic for any
/// admitted clamped polynomial spline basis.
fn greville(axis: &Axis, i: usize) -> f64 {
    let [start, end] = axis.domain();
    axis.knots()[i + 1..=i + axis.degree()]
        .iter()
        .map(|k| (k - start) / (end - start))
        .sum::<f64>()
        / axis.degree() as f64
}

/// The four inputs' orientations are bottom and top in increasing U,
/// left and right in increasing V. Opposite axes must agree exactly.
/// Corner coordinates and scaled homogeneous corners must agree exactly;
/// there is no implicit geometric healing or tolerance widening.
///
/// The homogeneous Coons blend preserves the full four input rational
/// curves under the admitted positive uniform per-curve weight scales.
/// A nonpositive output weight or projected-normal admission failure
/// rejects construction. The sources are not changed.
pub fn coons_patch(
    bottom: &IsoCurve,
    top: &IsoCurve,
    left: &IsoCurve,
    right: &IsoCurve,
    normal_direction: crate::Point,
) -> Result<BoundaryPatch, Error> {
    if bottom.axis() != top.axis() || left.axis() != right.axis() {
        return Err(Error::InvalidInput);
    }
    let nu = bottom.axis().pole_count();
    let nv = left.axis().pole_count();
    let u_last = nu - 1;
    let v_last = nv - 1;
    if bottom.poles()[0] != left.poles()[0]
        || bottom.poles()[u_last] != right.poles()[0]
        || top.poles()[0] != left.poles()[v_last]
        || top.poles()[u_last] != right.poles()[v_last]
    {
        return Err(Error::ConstraintViolation);
    }

    // Each curve has independently normalized weights. A positive
    // homogeneous rescaling changes no curve geometry. Fix the bottom
    // scale and propagate it around the loop; inconsistent cycles fail.
    let b = homogeneous(bottom, 1.0)?;
    let l = homogeneous(left, b[0][3] / left.weights()[0])?;
    let r = homogeneous(right, b[u_last][3] / right.weights()[0])?;
    let t = homogeneous(top, l[v_last][3] / top.weights()[0])?;
    if b[0] != l[0] || b[u_last] != r[0] || t[0] != l[v_last] || t[u_last] != r[v_last] {
        return Err(Error::ConstraintViolation);
    }

    let corners = [b[0], b[u_last], t[0], t[u_last]];
    let mut poles = Vec::with_capacity(nu * nv);
    let mut weights = Vec::with_capacity(nu * nv);
    for j in 0..nv {
        let v = greville(left.axis(), j);
        for i in 0..nu {
            let u = greville(bottom.axis(), i);
            // Explicit boundary copying avoids spurious arithmetic
            // cancellation at edges, including the four shared corners.
            let h = if j == 0 {
                b[i]
            } else if j == v_last {
                t[i]
            } else if i == 0 {
                l[j]
            } else if i == u_last {
                r[j]
            } else {
                let q = [(1.0 - u) * (1.0 - v), u * (1.0 - v), (1.0 - u) * v, u * v];
                std::array::from_fn(|k| {
                    (1.0 - v) * b[i][k] + v * t[i][k] + (1.0 - u) * l[j][k] + u * r[j][k]
                        - corners.iter().zip(q).map(|(c, f)| c[k] * f).sum::<f64>()
                })
            };
            let w = h[3];
            if !h.iter().all(|x| x.is_finite()) || w <= 0.0 {
                return Err(Error::ConstraintViolation);
            }
            let p = std::array::from_fn(|k| h[k] / w);
            if !p.iter().all(|x: &f64| x.is_finite()) {
                return Err(Error::InvalidInput);
            }
            poles.push(p);
            weights.push(w);
        }
    }

    let surface = Surface::new(bottom.axis().clone(), left.axis().clone(), poles, weights)?;
    let regularity = certify_rational_surface_normal(&surface, normal_direction)?;
    Ok(BoundaryPatch {
        surface,
        projected_normal_lower_bound: regularity.lower_bound,
    })
}
