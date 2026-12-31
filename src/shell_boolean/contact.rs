//! Explicit regularized solid-contact lane alongside the strict transverse solver.
use super::*;

mod contained;

fn admitted_options(options: ShellBooleanOptions) -> bool {
    options.tolerance_mm.is_finite()
        && (options.intersection.trace.curves.tolerance_mm..=0.01).contains(&options.tolerance_mm)
        && (1..=1 << 24).contains(&options.coverage_budget)
}

fn positive(s: &NativeHoledTrimShell, operand: usize, tolerance: f64) -> R<ShellMeasure> {
    let m = measure_shell(s)?;
    if !m.volume_mm3.is_finite() || m.volume_mm3 <= 0. {
        return Err(ShellBooleanError::InvalidOperand {
            operand,
            volume_mm3: m.volume_mm3,
        });
    }
    if s.edges()
        .iter()
        .any(|e| e.evidence.lift_gap_bound_mm > tolerance)
    {
        return Err(ShellBooleanError::InvalidInput);
    }
    Ok(m)
}

fn coincident(a: &NativeHoledTrimShell, b: &NativeHoledTrimShell) -> bool {
    // Exact support, trim and orientation bijection, independent of IDs
    // and face order. Embedded outward operands remain a precondition.
    a.faces().len() == b.faces().len()
        && a.faces().iter().all(|f| {
            b.faces()
                .iter()
                .filter(|g| f.region == g.region && f.reversed == g.reversed)
                .count()
                == 1
        })
        && b.faces().iter().all(|g| {
            a.faces()
                .iter()
                .filter(|f| f.region == g.region && f.reversed == g.reversed)
                .count()
                == 1
        })
}

// A bijection of exact oriented trimmed support faces proves equal
// embedded boundary and interior, not merely overlap of support hulls.
// The caller also checks both outward, positive closed operands and
// original paired-lift sewing. This is stronger than sampled containment.
fn signed_coincident(a: &NativeHoledTrimShell, b: &NativeHoledTrimShell) -> bool {
    if a.faces().len() != b.faces().len() {
        return false;
    }
    let mut used = BTreeSet::new();
    let mut signed = false;
    for face in a.faces() {
        let mut matches = b.faces().iter().enumerate().filter_map(|(j, other)| {
            flush_contact::same_oriented_face_chart(face, other).map(|reversed| (j, reversed))
        });
        let Some((j, reversed)) = matches.next() else {
            return false;
        };
        if matches.next().is_some() || !used.insert(j) {
            return false;
        }
        signed |= reversed;
    }
    signed
}

/// A coordinate plane is certified by equality of *all* support poles.
/// Positive rational weights then keep every evaluated point in the plane.
fn plane(face: &NativeSewFace) -> Option<(usize, f64)> {
    let p = face.region.surface().poles();
    (0..3)
        .find(|&k| p.iter().all(|q| q[k] == p[0][k]))
        .map(|k| (k, p[0][k]))
}

/// Prove that the entire other boundary is in the prescribed closed
/// halfspace and only meets the plane along the given complete cap edges.
/// For a rational clamped chart with positive weights, every basis value
/// is nonnegative. Strictly-sided poles except one complete boundary row
/// or column imply that the zero set is precisely that domain edge. We
/// require the corresponding original trim arc to cover the entire edge.
fn one_side(shell: &NativeHoledTrimShell, cap: usize, k: usize, h: f64, above: bool) -> bool {
    let ids: BTreeSet<_> = shell.faces()[cap].arcs.iter().map(|a| a.edge_id).collect();
    let strict = |q: f64| if above { q > h } else { q < h };
    shell.faces().iter().enumerate().all(|(i, f)| {
        if i == cap {
            return true;
        }
        let s = f.region.surface();
        let common: Vec<_> = f
            .arcs
            .iter()
            .enumerate()
            .filter(|(_, a)| ids.contains(&a.edge_id))
            .collect();
        if common.is_empty() {
            return s.poles().iter().all(|p| strict(p[k]));
        }
        let [(arc, _)] = common.as_slice() else {
            return false;
        };
        let Some(c) = f.region.loops().iter().flatten().nth(*arc) else {
            return false;
        };
        if c.axis().degree() != 1 || c.poles().len() != 2 {
            return false;
        }
        let domain = [s.axes().0.domain(), s.axes().1.domain()];
        let [p, q] = [c.poles()[0], c.poles()[1]];
        let Some((axis, side)) = (0..2).find_map(|axis| {
            let other = 1 - axis;
            (0..2).find_map(|side| {
                let h = domain[axis][side];
                (p[axis] == h
                    && q[axis] == h
                    && ((p[other] == domain[other][0] && q[other] == domain[other][1])
                        || (q[other] == domain[other][0] && p[other] == domain[other][1])))
                    .then_some((axis, side))
            })
        }) else {
            return false;
        };
        let counts = [s.axes().0.pole_count(), s.axes().1.pole_count()];
        s.poles().iter().enumerate().all(|(idx, point)| {
            let uv = [idx % counts[0], idx / counts[0]];
            let zero_row = uv[axis] == if side == 0 { 0 } else { counts[axis] - 1 };
            if zero_row {
                point[k] == h
            } else {
                strict(point[k])
            }
        })
    })
}

/// A rational surface lies inside its positive-weight control hull.
/// A closed embedded solid lies between the extreme coordinate planes
/// of its boundary. Touching extrema therefore prove zero common volume,
/// including partial face, edge or corner contact, without classifying
/// point tangencies by sampling.
fn volume_separated(a: &NativeHoledTrimShell, b: &NativeHoledTrimShell) -> bool {
    let bounds = |s: &NativeHoledTrimShell, k: usize| {
        s.faces()
            .iter()
            .flat_map(|f| f.region.surface().poles())
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
                [lo.min(p[k]), hi.max(p[k])]
            })
    };
    (0..3).any(|k| {
        let [al, ah] = bounds(a, k);
        let [bl, bh] = bounds(b, k);
        ah <= bl || bh <= al
    })
}

fn common_cap(a: &NativeHoledTrimShell, b: &NativeHoledTrimShell) -> Option<[usize; 2]> {
    for (i, fa) in a.faces().iter().enumerate() {
        let Some((k, h)) = plane(fa) else {
            continue;
        };
        for (j, fb) in b.faces().iter().enumerate() {
            if fa.region != fb.region || fa.reversed == fb.reversed {
                continue;
            }
            if (one_side(a, i, k, h, false) && one_side(b, j, k, h, true))
                || (one_side(a, i, k, h, true) && one_side(b, j, k, h, false))
            {
                return Some([i, j]);
            }
        }
    }
    None
}

fn bind(map: &mut BTreeMap<u64, u64>, a: u64, b: u64) -> R<()> {
    if map.get(&b).is_some_and(|&v| v != a) || map.iter().any(|(&k, &v)| k != b && v == a) {
        return Err(ShellBooleanError::InvalidInput);
    }
    map.insert(b, a);
    Ok(())
}

fn allocate(map: &mut BTreeMap<(usize, u64), u64>, key: (usize, u64)) -> u64 {
    let next = map.len() as u64 + 1;
    *map.entry(key).or_insert(next)
}

fn join(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    caps: [usize; 2],
    tolerance: f64,
) -> R<NativeSolid> {
    let (ca, cb) = (&a.faces()[caps[0]], &b.faces()[caps[1]]);
    let (mut common_edges, mut common_vertices) = (BTreeMap::new(), BTreeMap::new());
    if ca.arcs.len() != cb.arcs.len() {
        return Err(ShellBooleanError::InvalidInput);
    }
    // Identical original pcurves give exact directed endpoint
    // correspondence, not an approximate spatial nearest-neighbour match.
    for (ea, eb) in ca.arcs.iter().zip(&cb.arcs) {
        bind(&mut common_edges, ea.edge_id, eb.edge_id)?;
        for (va, vb) in ea.vertices.into_iter().zip(eb.vertices) {
            bind(&mut common_vertices, va, vb)?;
        }
    }
    let mut edges = BTreeMap::new();
    let mut vertices = BTreeMap::new();
    let mut faces = Vec::new();
    let mut sources = BTreeMap::new();
    for (operand, s) in [a, b].into_iter().enumerate() {
        for (index, f) in s.faces().iter().enumerate() {
            if index == caps[operand] {
                continue;
            }
            let mut generated = f.clone();
            generated.id = faces.len() as u64 + 1;
            for arc in &mut generated.arcs {
                let key = |id, map: &BTreeMap<u64, u64>| {
                    if operand == 1 {
                        map.get(&id).map_or((1, id), |&v| (0, v))
                    } else {
                        (0, id)
                    }
                };
                arc.edge_id = allocate(&mut edges, key(arc.edge_id, &common_edges));
                arc.vertices = arc
                    .vertices
                    .map(|v| allocate(&mut vertices, key(v, &common_vertices)));
            }
            sources.insert(
                generated.id,
                NativeBooleanSourceFace {
                    operand,
                    face_id: f.id,
                },
            );
            faces.push(generated);
        }
    }
    let shell = sew_closed_native_boolean_region_shell(&faces, tolerance)
        .map_err(ShellBooleanError::Sewing)?;
    NativeSolid::new(vec![(shell, sources)])
}

/// Regularized volumetric Boolean for exact coincident shells and fully
/// matching, contained or certified crossing convex coordinate-planar cap contacts,
/// with fallback to the strict
/// transverse Boolean for other operands. Surface-only intersections are
/// empty. No tolerance inflation, support refit, tessellation or guessed
/// overlap. Curved crossing-cap unions, general tangent contacts, curved
/// interfaces, edge crossings and uncertified overlap remain strict refusals.
pub fn boolean_shells_regularized(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    operation: NativeBooleanOperation,
    options: ShellBooleanOptions,
) -> R<NativeSolid> {
    if !admitted_options(options) {
        return Err(ShellBooleanError::InvalidInput);
    }
    use NativeBooleanOperation::*;
    let tolerance = options.tolerance_mm;
    if coincident(a, b) {
        positive(a, 0, tolerance)?;
        positive(b, 1, tolerance)?;
        return match operation {
            Union | Intersection => NativeSolid::single(a.clone(), 0),
            Difference => NativeSolid::new(vec![]),
        };
    }
    if let Some(caps) = common_cap(a, b) {
        let va = positive(a, 0, tolerance)?.volume_mm3;
        let vb = positive(b, 1, tolerance)?.volume_mm3;
        return match operation {
            Intersection => NativeSolid::new(vec![]),
            Difference => NativeSolid::single(a.clone(), 0),
            Union => {
                let solid = join(a, b, caps, tolerance)?;
                let v = solid.measure().volume_mm3;
                if !v.is_finite() || (v - va - vb).abs() > 1e-6 * va.max(vb) {
                    return Err(ShellBooleanError::InconsistentVolume { volume_mm3: v });
                }
                Ok(solid)
            }
        };
    }
    if operation == Union {
        if let Some(out) = contained::union(a, b, tolerance)? {
            return Ok(out);
        }
    }
    if operation != Union && volume_separated(a, b) {
        positive(a, 0, tolerance)?;
        positive(b, 1, tolerance)?;
        return match operation {
            Intersection => NativeSolid::new(vec![]),
            Difference => NativeSolid::single(a.clone(), 0),
            Union => unreachable!("excluded above"),
        };
    }
    let first = boolean_shells(a, b, operation, options);
    if matches!(&first, Err(ShellBooleanError::Unresolved { .. })) {
        if signed_coincident(a, b) {
            positive(a, 0, tolerance)?;
            positive(b, 1, tolerance)?;
            return match operation {
                Union | Intersection => NativeSolid::single(a.clone(), 0),
                Difference => NativeSolid::new(vec![]),
            };
        }
        if let Ok(Some(solid)) = signed_chart_retry(a, b, operation, &options) {
            return Ok(solid);
        }
    }
    first
}
