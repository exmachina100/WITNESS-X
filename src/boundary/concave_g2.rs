//! Scalar height solve on the existing, certified bilinear projected diagonals.
//! Exact polynomial edge identities, including the second tangential chart jet.
use super::concave_smooth::{diagonal_map, outer_jet, project, unsupported, ConcaveSmoothError};
use crate::{
    constraints::{solve_hybrid_components, Constraint},
    network::NetworkError,
    nurbs::Surface,
    Point,
};

pub(super) fn solve(
    surfaces: &[Surface],
    pairs: &[[usize; 2]],
    axes: [usize; 2],
    normal: Point,
    max_input_angle: f64,
    width: f64,
) -> Result<Vec<Surface>, ConcaveSmoothError> {
    let height = (0..3)
        .find(|k| !axes.contains(k))
        .ok_or(unsupported("projection axes"))?;
    let mut reference = Vec::new();
    let mut offsets = vec![0];
    let mut free = Vec::new();
    let mut fixed = Vec::new();
    for s in surfaces {
        let nu = s.axes().0.pole_count();
        let nv = s.axes().1.pole_count();
        if nv != 7 || s.axes().1.degree() != 6 {
            return Err(unsupported("sextic radial rows required"));
        }
        for (i, p) in s.poles().iter().enumerate() {
            fixed.push(p[height]);
            if (1..=3).contains(&(i / nu)) {
                free.push(Some(reference.len()));
                reference.push([p[height], 0., 0.]);
            } else {
                free.push(None);
            }
        }
        offsets.push(free.len());
    }
    let mut rows = Vec::new();
    let mut add = |terms: Vec<(usize, f64)>| -> Result<(), ConcaveSmoothError> {
        let mut target = 0.;
        let mut reduced = Vec::new();
        for (i, c) in terms {
            if c == 0. {
                continue;
            }
            if let Some(j) = free[i] {
                reduced.push((j, c));
            } else {
                target -= c * fixed[i];
            }
        }
        if reduced.is_empty() {
            if target.abs() > 1e-8 {
                return Err(unsupported("fixed height conflict"));
            }
        } else {
            rows.push(Constraint {
                terms: reduced,
                target: [target, 0., 0.],
            });
        }
        Ok(())
    };
    let index =
        |s: usize, u: usize, v: usize| offsets[s] + v * surfaces[s].axes().0.pole_count() + u;
    // G0 on all intra-region spokes; complete Bernstein coefficient equalities.
    for r in 0..surfaces.len() / 3 {
        for i in 0..3 {
            let a = 3 * r + i;
            let b = 3 * r + (i + 1) % 3;
            for v in 0..7 {
                add(vec![
                    (index(a, surfaces[a].axes().0.pole_count() - 1, v), 1.),
                    (index(b, 0, v), -1.),
                ])?;
            }
        }
    }
    let dot = |a: Point, b: Point| a.into_iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
    for (d, &[a, b]) in pairs.iter().enumerate() {
        let x = &surfaces[a];
        let y = &surfaces[b];
        if x.axes().0.degree() != 1 || y.axes().0.degree() != 1 {
            return Err(unsupported("linear diagonal required"));
        }
        let (map, shears) = diagonal_map(x, y, axes, normal, width, d)?;
        let scale = map.scale;
        for (k, &shear) in shears.iter().enumerate() {
            let sig = shear * width;
            let j = 1 - k;
            let xa = outer_jet(x, k as f64, 2)?;
            let yb = outer_jet(y, j as f64, 2)?;
            let [u0, u1] = y.axes().0.domain();
            let t = project(yb[1][0].map(|p| -p * (u1 - u0)), axes);
            let yt_v = project(yb[1][1].map(|p| -p * (u1 - u0)), axes);
            // Along degree 1, so Y_tt=0. Solve projected 2nd-order chart
            // identity X_vv = scale² Y_vv -2scale sigma Y_tv + tau Y_t.
            let rhs: Point = std::array::from_fn(|i| {
                project(xa[0][2], axes)[i] - scale * scale * project(yb[0][2], axes)[i]
                    + 2. * scale * sig * yt_v[i]
            });
            let tau = dot(rhs, t) / dot(t, t);
            if !tau.is_finite()
                || tau.abs() > 1e3
                || crate::distance(rhs, t.map(|v| v * tau)) > 1e-8
            {
                return Err(unsupported("projected second chart identity incompatible"));
            }
            let mut first = vec![
                (index(a, k, 1), 6.),
                (index(a, k, 0), -6.),
                (index(b, j, 1), 6. * scale),
                (index(b, j, 0), -6. * scale),
            ];
            // normalized reverse Y_t = Y(0)-Y(1)
            first.extend([(index(b, 0, 0), -sig), (index(b, 1, 0), sig)]);
            add(first)?;
            let mut second = vec![
                (index(a, k, 2), 30.),
                (index(a, k, 1), -60.),
                (index(a, k, 0), 30.),
                (index(b, j, 2), -30. * scale * scale),
                (index(b, j, 1), 60. * scale * scale),
                (index(b, j, 0), -30. * scale * scale),
            ];
            // Y_tv = 6*(Y(0,1)-Y(0,0)-Y(1,1)+Y(1,0)).
            let c = 12. * scale * sig;
            second.extend([
                (index(b, 0, 1), c),
                (index(b, 0, 0), -c - tau),
                (index(b, 1, 1), -c),
                (index(b, 1, 0), c + tau),
            ]);
            add(second)?;
        }
    }
    let solution = solve_hybrid_components(&reference, &rows).map_err(|cause| {
        ConcaveSmoothError::Network {
            cause: NetworkError::Solve(cause),
            max_input_diagonal_angle_deg: max_input_angle,
        }
    })?;
    surfaces
        .iter()
        .enumerate()
        .map(|(i, s)| {
            let mut p = s.poles().to_vec();
            for (j, v) in p.iter_mut().enumerate() {
                if let Some(k) = free[offsets[i] + j] {
                    v[height] = solution.points[k][0];
                }
            }
            Ok(Surface::new(
                s.axes().0.clone(),
                s.axes().1.clone(),
                p,
                s.weights().to_vec(),
            )?)
        })
        .collect()
}
