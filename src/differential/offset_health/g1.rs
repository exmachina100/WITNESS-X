//! Opt-in exact geometric G1 native cubic sheet on a bounded rectangular
//! J13 overlay. Existing bilinear and original offset APIs stay unchanged.
use super::*;

pub struct ConformingG1OffsetEdge {
    pub vertices: [usize; 2],
    /// One original-native cubic edge, positive U or V orientation.
    pub controls: [Point; 4],
}
pub struct ConformingG1OffsetFace {
    pub uv: NativeUvBox,
    pub surface: Surface,
    pub max_deviation_mm: f64,
    pub focal_factor_lower: f64,
    /// Cyclic bottom, right, top, left, using the shared cubic edges.
    pub boundary: [OffsetSheetEdgeUse; 4],
}
pub struct ConformingG1OffsetSheet {
    pub vertices: Vec<OffsetSheetVertex>,
    pub edges: Vec<ConformingG1OffsetEdge>,
    pub faces: Vec<ConformingG1OffsetFace>,
    pub checked_boxes: usize,
    pub max_deviation_mm: f64,
    pub projected_margin_lower: f64,
    /// Common exact binary64 dyadic lattice on candidate controls only.
    pub quantum_mm: f64,
}

type E = ConformingOffsetError;
#[derive(Clone, Copy)]
struct Proposal {
    uv: [f64; 2],
    p: Point,
    tangent: [Point; 2],
}
#[derive(Clone, Copy)]
struct GridVertex {
    p: [i64; 3],
    tangent: [[i64; 3]; 2],
}
fn midpoint_interval(x: I) -> f64 {
    x.lo + (x.hi - x.lo) * 0.5
}
fn charge(checked: &mut usize, cap: usize) -> Result<(), E> {
    if *checked >= cap {
        return Err(E::BudgetExhausted);
    }
    *checked += 1;
    Ok(())
}
fn candidate_grid(proposals: &[Proposal]) -> Result<(f64, Vec<GridVertex>), E> {
    let max = proposals
        .iter()
        .flat_map(|p| p.p.into_iter().chain(p.tangent.into_iter().flatten()))
        .try_fold(1.0_f64, |m, x| x.is_finite().then_some(m.max(x.abs())))
        .ok_or(E::NumericRange)?;
    let exp = ((max.to_bits() >> 52) & 0x7ff) as i32 - 1023;
    let quantum = 2.0_f64.powi((exp - 45).max(-40));
    let quant = |point: Point| -> Result<[i64; 3], E> {
        let mut out = [0; 3];
        for k in 0..3 {
            let x = (point[k] / quantum).round();
            if !x.is_finite() || x.abs() >= (1_i64 << 49) as f64 {
                return Err(E::NumericRange);
            }
            out[k] = x as i64;
        }
        Ok(out)
    };
    let result = proposals
        .iter()
        .map(|p| {
            Ok(GridVertex {
                p: quant(p.p)?,
                tangent: [quant(p.tangent[0])?, quant(p.tangent[1])?],
            })
        })
        .collect::<Result<Vec<_>, E>>()?;
    Ok((quantum, result))
}
fn control(v: GridVertex, su: i64, sv: i64, q: f64) -> Result<Point, E> {
    let mut p = [0.; 3];
    for k in 0..3 {
        // Each integer sum and conversion are exact (strictly <2^51).
        // q is a normal power of two >=2^-40, so scaling is exact unless
        // nonfinite; candidate geometry is never rounded a second time.
        let x = v.p[k]
            .checked_add(v.tangent[0][k].checked_mul(su).ok_or(E::NumericRange)?)
            .and_then(|a| a.checked_add(v.tangent[1][k].checked_mul(sv)?))
            .ok_or(E::NumericRange)?;
        if x.unsigned_abs() >= (1_u64 << 51) {
            return Err(E::NumericRange);
        }
        p[k] = x as f64 * q;
        if !p[k].is_finite() {
            return Err(E::NumericRange);
        }
    }
    Ok(p)
}
fn cubic_derivatives(p: &[Point; 16], uv: NativeUvBox) -> R<([I; 3], [I; 3])> {
    let width = [
        I::point(uv[0][1])?.sub(I::point(uv[0][0])?)?,
        I::point(uv[1][1])?.sub(I::point(uv[1][0])?)?,
    ];
    let mut u = [I::ZERO; 3];
    let mut v = [I::ZERO; 3];
    for k in 0..3 {
        let derivative = |a: usize, b: usize, axis: usize| {
            I::point(p[b][k])?
                .sub(I::point(p[a][k])?)?
                .scale(3.)?
                .div_pos(width[axis])
        };
        u[k] = derivative(0, 1, 0)?;
        v[k] = derivative(0, 4, 1)?;
        for j in 0..4 {
            for i in 0..3 {
                let a = j * 4 + i;
                u[k] = u[k].hull(derivative(a, a + 1, 0)?);
            }
        }
        for j in 0..3 {
            for i in 0..4 {
                let a = j * 4 + i;
                v[k] = v[k].hull(derivative(a, a + 4, 1)?);
            }
        }
    }
    Ok((u, v))
}
fn cubic_cell_bound(
    source: &Surface,
    node: Node,
    distance: f64,
    p: &[Point; 16],
    derivatives: ([I; 3], [I; 3]),
) -> R<Option<(f64, f64)>> {
    let Some(health) = certify(source, node, distance)? else {
        return Ok(None);
    };
    let (_, tu, tv) = offset_interval(&original_jets(source, node)?, distance)?;
    let mut errors = [0.0_f64; 3];
    for (j, v) in node.uv[1].into_iter().enumerate() {
        for (i, u) in node.uv[0].into_iter().enumerate() {
            let mut n = node;
            n.uv = [[u, u], [v, v]];
            let (x, _, _) = offset_interval(&original_jets(source, n)?, distance)?;
            for k in 0..3 {
                let e = x[k].sub(I::point(p[12 * j + 3 * i][k])?)?;
                errors[k] = errors[k].max(e.lo.abs().max(e.hi.abs()));
            }
        }
    }
    let widths = [
        I::point(node.uv[0][1])?.sub(I::point(node.uv[0][0])?)?,
        I::point(node.uv[1][1])?.sub(I::point(node.uv[1][0])?)?,
    ];
    let (du, dv) = derivatives;
    let mut bounds = [I::ZERO; 3];
    for k in 0..3 {
        let ru = tu[k].sub(du[k])?;
        let rv = tv[k].sub(dv[k])?;
        bounds[k] = I::point(errors[k])?
            .add(widths[0].scale(0.5)?.scale(ru.lo.abs().max(ru.hi.abs()))?)?
            .add(widths[1].scale(0.5)?.scale(rv.lo.abs().max(rv.hi.abs()))?)?;
    }
    Ok(Some((
        norm_square(bounds)?.sqrt_nonnegative()?.hi,
        health.focal_factor_lower,
    )))
}

/// Bounded geometric G1 refit, not exact native-C1 fitting of the true
/// field. One-sided true derivatives propose shared tangent shifts; exact
/// common lattice controls enforce C1 in the uniform grid-index coordinate.
/// In original UV the transverse derivatives may have positive width ratio,
/// hence geometric G1. No exact preservation of a discontinuous true
/// derivative, G2/G3 patch seam or general B-rep claim.
pub fn refit_surface_normal_offset_g1(
    source: &Surface,
    spec: OffsetHealthSpec,
    tolerance_mm: f64,
) -> Result<ConformingG1OffsetSheet, E> {
    // Retain existing J13 local focal, whole original true-field projection,
    // synchronized cut coverage and old independently verified C0 profile.
    let old = refit_surface_normal_offset_conforming(source, spec, tolerance_mm)?;
    let mut cuts = [Vec::new(), Vec::new()];
    for v in &old.vertices {
        for (k, c) in cuts.iter_mut().enumerate() {
            c.push(v.uv[k]);
        }
    }
    for cut in &mut cuts {
        cut.sort_by(f64::total_cmp);
        cut.dedup_by(|a, b| *a == *b);
    }
    let [nx, ny] = cuts.each_ref().map(Vec::len);
    if nx < 2 || ny < 2 || nx.checked_mul(ny) != Some(old.vertices.len()) {
        return Err(E::NumericRange);
    }
    let uv = [[cuts[0][0], cuts[0][nx - 1]], [cuts[1][0], cuts[1][ny - 1]]];
    let projector = projection_at(source, center(uv), spec.distance_mm)
        .ok_or(E::TrueFieldProjectionUnresolved)?;
    let mut checked = old.checked_boxes;
    let width = |axis: usize, k: usize| {
        let c = &cuts[axis];
        let before = if k > 0 {
            c[k] - c[k - 1]
        } else {
            f64::INFINITY
        };
        let after = if k + 1 < c.len() {
            c[k + 1] - c[k]
        } else {
            f64::INFINITY
        };
        before.min(after)
    };
    let mut proposals = Vec::with_capacity(old.vertices.len());
    for j in 0..ny {
        for i in 0..nx {
            let a = j * nx + i;
            let uv0 = [cuts[0][i], cuts[1][j]];
            if old.vertices[a].uv != uv0 {
                return Err(E::NumericRange);
            }
            let mut tangent = [[0.; 3]; 2];
            let mut count = 0.;
            // Incident original one-sided derivatives only propose directions;
            // averaging is never a positive exact-source derivative certificate.
            for cj in j.saturating_sub(1)..=(j.min(ny - 2)) {
                for ci in i.saturating_sub(1)..=(i.min(nx - 2)) {
                    charge(&mut checked, spec.max_boxes)?;
                    let box_uv = [
                        [cuts[0][ci], cuts[0][ci + 1]],
                        [cuts[1][cj], cuts[1][cj + 1]],
                    ];
                    let nodes = region_nodes(source, box_uv);
                    if nodes.len() != 1 {
                        return Err(E::NumericRange);
                    }
                    let mut node = nodes[0];
                    node.uv = uv0.map(|x| [x, x]);
                    let (_, du, dv) = original_jets(source, node)
                        .and_then(|j| offset_interval(&j, spec.distance_mm))
                        .map_err(|_| E::NumericRange)?;
                    for (axis, h) in [du, dv].into_iter().enumerate() {
                        for (k, x) in h.into_iter().enumerate() {
                            tangent[axis][k] += midpoint_interval(x);
                        }
                    }
                    count += 1.;
                }
            }
            if count == 0. {
                return Err(E::NumericRange);
            }
            for (axis, t) in tangent.iter_mut().enumerate() {
                let w = width(axis, [i, j][axis]) / (3. * count);
                for x in t {
                    *x *= w;
                }
            }
            proposals.push(Proposal {
                uv: uv0,
                p: old.vertices[a].point,
                tangent,
            });
        }
    }
    let (quantum, grid) = candidate_grid(&proposals)?;
    let vertices = proposals
        .iter()
        .zip(&grid)
        .map(|(p, g)| {
            Ok(OffsetSheetVertex {
                uv: p.uv,
                point: control(*g, 0, 0, quantum)?,
            })
        })
        .collect::<Result<Vec<_>, E>>()?;
    let mut edges = Vec::with_capacity(old.edges.len());
    for &[a, b] in &old.edges {
        let horizontal = vertices[a].uv[1] == vertices[b].uv[1];
        let (su, sv) = if horizontal { (1, 0) } else { (0, 1) };
        edges.push(ConformingG1OffsetEdge {
            vertices: [a, b],
            controls: [
                vertices[a].point,
                control(grid[a], su, sv, quantum)?,
                control(grid[b], -su, -sv, quantum)?,
                vertices[b].point,
            ],
        });
    }
    let mut faces = Vec::with_capacity(old.faces.len());
    let mut max_deviation_mm = 0.0_f64;
    let mut projected_margin_lower = f64::INFINITY;
    for j in 0..ny - 1 {
        for i in 0..nx - 1 {
            let fi = j * (nx - 1) + i;
            let uv = [[cuts[0][i], cuts[0][i + 1]], [cuts[1][j], cuts[1][j + 1]]];
            let old_face = &old.faces[fi];
            if old_face.tile.uv != uv {
                return Err(E::NumericRange);
            }
            let mut poles = [[0.; 3]; 16];
            let side = [0, 1, -1, 0];
            for (r, &sv) in side.iter().enumerate() {
                for (c, &su) in side.iter().enumerate() {
                    let vi = (j + usize::from(r >= 2)) * nx + i + usize::from(c >= 2);
                    poles[4 * r + c] = control(grid[vi], su, sv, quantum)?;
                }
            }
            // Exact candidate edge and transverse control identities follow
            // from shared integer vertex/tangent shifts with zero mixed twist.
            for (use_edge, indices) in old_face.boundary.iter().zip([
                [0, 1, 2, 3],
                [3, 7, 11, 15],
                [15, 14, 13, 12],
                [12, 8, 4, 0],
            ]) {
                let mut controls = edges[use_edge.edge].controls;
                if use_edge.reversed {
                    controls.reverse();
                }
                if indices.map(|k| poles[k]) != controls {
                    return Err(E::NumericRange);
                }
            }
            charge(&mut checked, spec.max_boxes)?;
            // Four original one-sided corner enclosures, charged separately.
            for _ in 0..4 {
                charge(&mut checked, spec.max_boxes)?;
            }
            let nodes = region_nodes(source, uv);
            if nodes.len() != 1 {
                return Err(E::NumericRange);
            }
            let derivatives = cubic_derivatives(&poles, uv)
                .map_err(|_| E::CandidateProjectionUnresolved { uv })?;
            let margin = projected_margin(projector, derivatives.0, derivatives.1)
                .ok()
                .filter(|x| *x > 0.)
                .ok_or(E::CandidateProjectionUnresolved { uv })?;
            let (bound, focal) =
                cubic_cell_bound(source, nodes[0], spec.distance_mm, &poles, derivatives)
                    .ok()
                    .flatten()
                    .filter(|(x, _)| *x <= tolerance_mm)
                    .ok_or(E::CandidateResidualUnresolved { uv })?;
            let axis = |r: [f64; 2]| Axis::new(3, [vec![r[0]; 4], vec![r[1]; 4]].concat());
            let surface = Surface::new(
                axis(uv[0]).map_err(|_| E::NumericRange)?,
                axis(uv[1]).map_err(|_| E::NumericRange)?,
                poles.to_vec(),
                vec![1.; 16],
            )
            .map_err(|_| E::NumericRange)?;
            max_deviation_mm = max_deviation_mm.max(bound);
            projected_margin_lower = projected_margin_lower.min(margin);
            faces.push(ConformingG1OffsetFace {
                uv,
                surface,
                max_deviation_mm: bound,
                focal_factor_lower: focal,
                boundary: old_face.boundary,
            });
        }
    }
    Ok(ConformingG1OffsetSheet {
        vertices,
        edges,
        faces,
        checked_boxes: checked,
        max_deviation_mm,
        projected_margin_lower,
        quantum_mm: quantum,
    })
}
