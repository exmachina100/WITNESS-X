//! J04: Booleans of bodies with flush faces, shared edges and corners.
//! Exact volumes and areas; grid cases are checked by counting cells.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{self, Difference, Intersection, Union},
    sewing::NativeHoledTrimShell,
    shell_boolean::{
        boolean_shells_regularized, NativeSolid, ShellBooleanError, ShellBooleanOptions,
    },
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;

const OPS: [NativeBooleanOperation; 3] = [Union, Intersection, Difference];

fn attempt(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    op: NativeBooleanOperation,
) -> Result<NativeSolid, ShellBooleanError> {
    boolean_shells_regularized(a, b, op, ShellBooleanOptions::default())
}
fn run(
    name: &str,
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    op: NativeBooleanOperation,
) -> NativeSolid {
    let before = (a.clone(), b.clone());
    let r = attempt(a, b, op).unwrap_or_else(|e| {
        let e = format!("{e:?}").chars().take(700).collect::<String>();
        panic!("{name} {op:?}: {e}")
    });
    assert_eq!(before, (a.clone(), b.clone()));
    r
}
/// Volumes of A, B and their overlap fix all three results. Swapping the
/// operands must agree as well.
fn check(
    name: &str,
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    va: f64,
    vb: f64,
    common: f64,
) -> [NativeSolid; 3] {
    let exact = [va + vb - common, common, va - common];
    let out = OPS.map(|op| run(name, a, b, op));
    for ((r, e), op) in out.iter().zip(exact).zip(OPS) {
        let v = r.measure().volume_mm3;
        println!(
            "FLUSH {name} {op:?} volume={v:.12} error={:.2e}",
            (v - e).abs()
        );
        assert!((v - e).abs() < 1e-6, "{name} {op:?}: {v} {e}");
        assert_eq!(r.shells().is_empty(), e == 0., "{name} {op:?}");
    }
    let swapped = [va + vb - common, common, vb - common];
    for (op, e) in OPS.iter().zip(swapped) {
        let v = run(name, b, a, *op).measure().volume_mm3;
        assert!((v - e).abs() < 1e-6, "{name} swapped {op:?}: {v} {e}");
    }
    out
}
fn genus(r: &NativeSolid) -> Vec<usize> {
    r.shells().iter().map(|s| s.genus()).collect()
}

#[test]
fn stacked_and_partly_shared_faces_join_or_separate_exactly() {
    for m in [UNIT, skew()] {
        let a = boxed(&m, [0.; 3], [1.; 3]);
        // Identical shared outline; smaller patch inside; crossing outlines.
        let b = boxed(&m, [0., 0., 1.], [1., 1., 1.5]);
        let r = check("full face", &a, &b, 1., 0.5, 0.);
        assert_eq!(genus(&r[0]), [0]);
        assert!((r[0].measure().area_mm2 - 8.).abs() < 1e-9);
        assert!((r[2].measure().area_mm2 - 6.).abs() < 1e-9);
        let b = boxed(&m, [0.2, 0.3, 1.], [0.7, 0.9, 1.8]);
        let r = check("patch", &a, &b, 1., 0.24, 0.);
        assert_eq!(
            (genus(&r[0]), r[0].shells()[0].faces().len()),
            (vec![0], 11)
        );
        let b = boxed(&m, [0.4, 0.3, 1.], [1.6, 1.7, 1.8]);
        let r = check("offset", &a, &b, 1., 1.2 * 1.4 * 0.8, 0.);
        assert_eq!(genus(&r[0]), [0]);
        let b = boxed(&m, [1., -0.5, 0.25], [2., 1.5, 0.75]);
        check("side strip", &a, &b, 1., 1., 0.);
    }
}

#[test]
fn flush_overlaps_cut_and_join_exactly() {
    for m in [UNIT, skew()] {
        let a = boxed(&m, [0.; 3], [1.; 3]);
        let b = boxed(&m, [0.2, 0.2, 0.], [0.7, 0.8, 1.4]);
        let r = check("flush base", &a, &b, 1., 0.42, 0.3);
        assert_eq!(genus(&r[2]), [1]);
        // Corner block with three flush faces and shared edges.
        let b = boxed(&m, [0.; 3], [0.5, 0.6, 0.7]);
        let r = check("corner", &a, &b, 1., 0.21, 0.21);
        assert_eq!(genus(&r[2]), [0]);
        // Slot flush with three faces, then a groove that splits the body.
        let b = boxed(&m, [0.3, 0., 0.5], [0.6, 1., 1.]);
        check("slot", &a, &b, 1., 0.15, 0.15);
        let b = boxed(&m, [0.3, 0., 0.], [0.6, 1., 1.]);
        let r = check("split", &a, &b, 1., 0.3, 0.3);
        assert_eq!(r[2].shells().len(), 2);
        // Overlap in one direction, flush on the four long sides.
        let b = boxed(&m, [0.4, 0., 0.], [1.7, 1., 1.]);
        check("extend", &a, &b, 1., 1.3, 0.6);
        check("identical", &a, &a.clone(), 1., 1., 1.);
    }
}

#[test]
fn round_bosses_and_bores_sit_flush_on_flat_faces() {
    let r = 0.23_f64;
    for m in [UNIT, skew()] {
        let a = boxed(&m, [0.; 3], [1.; 3]);
        let area = PI * r * r;
        let b = cylinder(&m, [0.45, 0.55], r, [1., 1.7], 0.3);
        let q = check("boss", &a, &b, 1., area * 0.7, 0.);
        assert_eq!(genus(&q[0]), [0]);
        let b = cylinder(&m, [0.45, 0.55], r, [0., 1.], 0.3);
        let q = check("bore", &a, &b, 1., area, area);
        assert_eq!(genus(&q[2]), [1]);
        let b = cylinder(&m, [0.45, 0.55], r, [0.4, 1.], 0.3);
        check("counterbore", &a, &b, 1., area * 0.6, area * 0.6);
        // The boss overhangs an edge: circle and line cross in one plane.
        let b = cylinder(&m, [0.9, 0.5], r, [1., 1.4], 0.3);
        check("overhang", &a, &b, 1., area * 0.4, 0.);
    }
}

#[test]
fn curved_block_accepts_tools_flush_with_its_flat_sides() {
    for m in [UNIT, skew()] {
        let a = block(&m);
        let v = column([0., 1.], [0., 1.], 0.);
        // Flush with the base, then with base and one spline-topped wall.
        for (x, y, z) in [
            ([0.15, 0.7], [0.22, 0.81], 0.),
            ([0., 0.55], [0.22, 0.81], 0.),
            ([0., 0.55], [0., 0.62], 0.3),
        ] {
            let b = boxed(&m, [x[0], y[0], z], [x[1], y[1], 2.5]);
            let vb = (x[1] - x[0]) * (y[1] - y[0]) * (2.5 - z);
            check("curved", &a, &b, v, vb, column(x, y, z));
        }
        let b = boxed(&m, [0., 0., -0.5], [1., 1., 0.]);
        check("plinth", &a, &b, v, 0.5, 0.);
    }
}

#[test]
fn a_cut_can_be_filled_again_with_the_same_tool() {
    for m in [UNIT, skew()] {
        let a = block(&m);
        let v = column([0., 1.], [0., 1.], 0.);
        let tools = [
            boxed(&m, [0.15, 0.22, 0.5], [0.7, 0.81, 2.5]),
            cylinder(&m, [0.45, 0.55], 0.27, [0.4, 2.4], 0.3),
        ];
        for b in tools {
            let common = run("refill", &a, &b, Intersection);
            let cut = run("refill", &a, &b, Difference);
            let plug = &common.shells()[0];
            let back = run("refill", &cut.shells()[0], plug, Union);
            let e = (back.measure().volume_mm3 - v).abs();
            println!("FLUSH refill error={e:.2e}");
            assert!(e < 1e-6 && genus(&back) == [0]);
            assert!(run("refill", &cut.shells()[0], plug, Intersection)
                .shells()
                .is_empty());
            let whole = run("refill", &cut.shells()[0], &b, Union);
            let vb = witness_x::shell_boolean::measure_shell(&b)
                .unwrap()
                .volume_mm3;
            let all = v + vb - common.measure().volume_mm3;
            assert!((whole.measure().volume_mm3 - all).abs() < 1e-6);
        }
    }
}

#[test]
fn an_edge_lying_in_a_face_is_resolved_from_its_wedge() {
    // A bar turned by 45 degrees, its upper edge exactly in the top face.
    let a = boxed(&UNIT, [0.; 3], [1.; 3]);
    let h = 0.5_f64.sqrt();
    let m: Frame = [[1., 0., 0.], [0., h, h], [0., -h, h]];
    let s = 0.3;
    let at = |y: f64, z: f64| [h * (y + z), h * (z - y)];
    let c = at(0.5, 1.);
    let b = boxed(&m, [0.2, c[0] - s, c[1] - s], [0.8, c[0], c[1]]);
    let v = 0.6 * s * s;
    let r = run("bar", &a, &b, Intersection).measure().volume_mm3;
    assert!((r - v).abs() < 1e-9);
    // The union only gains an imprinted line; the pocket would open to the
    // outside along that single line, which is not a solid.
    assert!(attempt(&a, &b, Difference).is_err());
    // Diagonal plane of the bar in the top face: half in, half out.
    let c = at(0.5, 1. + s * h);
    let b = boxed(&m, [0.2, c[0] - s, c[1] - s], [0.8, c[0], c[1]]);
    check("half bar", &a, &b, 1., v, v / 2.);
}

#[test]
fn grid_boxes_match_cell_counting_for_every_contact_kind() {
    let mut state = 0x1234_5678_9abc_def1_u64;
    let mut pick = |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 20) % n
    };
    let n = std::env::var("WX_RANDOM_CASES").map_or(24, |n| n.parse::<usize>().unwrap());
    let (mut accepted, mut refused) = (0, 0);
    let mut bad = vec![];
    for case in 0..n {
        let mut span = || {
            let l = pick(4) as usize;
            [l, l + 1 + pick(4 - l as u64) as usize]
        };
        let (a, b): ([[usize; 2]; 3], [[usize; 2]; 3]) =
            ([span(), span(), span()], [span(), span(), span()]);
        let op = OPS[case % 3];
        let m = if case % 2 == 0 { UNIT } else { skew() };
        let solid = |r: [[usize; 2]; 3]| {
            let q = |k: usize| r.map(|x| x[k] as f64 * 0.25);
            boxed(&m, q(0), q(1))
        };
        // Cells 0..4 with an empty margin on every side.
        let full = |i: isize, j: isize, k: isize| {
            let has = |r: [[usize; 2]; 3]| {
                [i, j, k]
                    .iter()
                    .zip(r)
                    .all(|(&c, x)| c >= x[0] as isize && c < x[1] as isize)
            };
            match op {
                Union => has(a) || has(b),
                Intersection => has(a) && has(b),
                Difference => has(a) && !has(b),
            }
        };
        let (mut cells, mut sides, mut singular) = (0, 0, false);
        for i in -1..=4 {
            for j in -1..=4 {
                for k in -1..=4 {
                    let here = full(i, j, k);
                    cells += usize::from(here);
                    for (x, y, z) in [(1, 0, 0), (0, 1, 0), (0, 0, 1)] {
                        sides += usize::from(here != full(i + x, j + y, k + z));
                    }
                    // Two diagonal cells across an edge, or a corner whose
                    // filled or empty cells are not connected by faces.
                    let at: Vec<bool> = (0..8)
                        .map(|c| full(i + (c & 1), j + (c >> 1 & 1), k + (c >> 2)))
                        .collect();
                    for value in [true, false] {
                        let set: Vec<usize> = (0..8).filter(|&c| at[c] == value).collect();
                        let mut seen: Vec<usize> = set.iter().take(1).copied().collect();
                        let mut q = 0;
                        while q < seen.len() {
                            for bit in [1, 2, 4] {
                                let c = seen[q] ^ bit;
                                if at[c] == value && !seen.contains(&c) {
                                    seen.push(c);
                                }
                            }
                            q += 1;
                        }
                        singular |= seen.len() != set.len();
                    }
                }
            }
        }
        let (volume, area) = (cells as f64 / 64., sides as f64 / 16.);
        match attempt(&solid(a), &solid(b), op) {
            Ok(r) => {
                let q = r.measure();
                assert!(
                    (q.volume_mm3 - volume).abs() < 1e-9,
                    "case {case} {op:?} {a:?} {b:?} volume {} {volume}",
                    q.volume_mm3
                );
                assert!(
                    (q.area_mm2 - area).abs() < 1e-9,
                    "case {case} {op:?} {a:?} {b:?} area {} {area}",
                    q.area_mm2
                );
                assert!(
                    !singular,
                    "case {case} {op:?} {a:?} {b:?} accepted a singular result"
                );
                accepted += 1;
            }
            Err(_) if singular => refused += 1,
            Err(e) => bad.push((case, op, a, b, e)),
        }
    }
    println!(
        "FLUSH grid accepted={accepted} singular refused={refused} other refused={}",
        bad.len()
    );
    for r in &bad {
        println!(
            "  {}",
            format!("{r:?}").chars().take(330).collect::<String>()
        );
    }
    assert!(bad.is_empty());
}

/// Volume, area and whether the filled cells touch only along an edge or at
/// a corner. Six cells per axis with an empty margin.
fn count(cells: &[bool; 216]) -> (f64, f64, bool) {
    let full = |p: [usize; 3]| cells[p[0] + 6 * p[1] + 36 * p[2]];
    let (mut volume, mut sides, mut singular) = (0, 0, false);
    for (c, &here) in cells.iter().enumerate() {
        let p = [c % 6, c / 6 % 6, c / 36];
        volume += usize::from(here);
        for k in 0..3 {
            if p[k] < 5 {
                let mut q = p;
                q[k] += 1;
                sides += usize::from(full(p) != full(q));
            }
        }
        if p.contains(&5) {
            continue;
        }
        let at: Vec<bool> = (0..8)
            .map(|c| full(std::array::from_fn(|k| p[k] + (c >> k & 1))))
            .collect();
        for value in [true, false] {
            let set: Vec<usize> = (0..8).filter(|&c| at[c] == value).collect();
            let mut seen: Vec<usize> = set.iter().take(1).copied().collect();
            let mut q = 0;
            while q < seen.len() {
                for bit in [1, 2, 4] {
                    let c = seen[q] ^ bit;
                    if at[c] == value && !seen.contains(&c) {
                        seen.push(c);
                    }
                }
                q += 1;
            }
            singular |= seen.len() != set.len();
        }
    }
    (volume as f64 / 64., sides as f64 / 16., singular)
}

#[test]
fn chains_of_flush_cuts_and_joins_stay_exact() {
    // Every result is the next operand, so faces become L-shaped, holed and
    // coplanar with their own neighbours.
    let mut state = 0xfeed_5eed_0bad_cafe_u64;
    let mut pick = |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 20) % n
    };
    let n = std::env::var("WX_RANDOM_CASES").map_or(8, |n| n.parse::<usize>().unwrap());
    let (mut accepted, mut refused, mut ends) = (0, 0, 0);
    let mut bad = vec![];
    for case in 0..n {
        let m = if case % 2 == 0 { UNIT } else { skew() };
        let mut body = boxed(&m, [0.; 3], [1.; 3]);
        let mut cells = [false; 216];
        let inside = |c: usize, r: [[usize; 2]; 3]| {
            let p = [c % 6, c / 6 % 6, c / 36];
            (0..3).all(|k| p[k] > r[k][0] && p[k] <= r[k][1])
        };
        for (c, x) in cells.iter_mut().enumerate() {
            *x = inside(c, [[0, 4]; 3]);
        }
        let mut history = vec![];
        for _ in 0..5 {
            let r: [[usize; 2]; 3] = std::array::from_fn(|_| {
                let l = pick(4) as usize;
                [l, l + 1 + pick(4 - l as u64) as usize]
            });
            let op = [Difference, Difference, Union, Intersection][pick(4) as usize];
            if op == Intersection && r.iter().any(|x| x[1] - x[0] < 3) {
                continue;
            }
            history.push((op, r));
            let q = |k: usize| r.map(|x| x[k] as f64 * 0.25);
            let mut next = cells;
            for (c, x) in next.iter_mut().enumerate() {
                let b = inside(c, r);
                *x = match op {
                    Union => *x || b,
                    Intersection => *x && b,
                    Difference => *x && !b,
                };
            }
            let (volume, area, singular) = count(&next);
            match attempt(&body, &boxed(&m, q(0), q(1)), op) {
                Ok(s) => {
                    let v = s.measure();
                    assert!((v.volume_mm3 - volume).abs() < 1e-9, "{case} {history:?}");
                    assert!((v.area_mm2 - area).abs() < 1e-9, "{case} {history:?}");
                    assert!(!singular, "{case} {history:?} accepted a singular result");
                    accepted += 1;
                    if s.shells().len() != 1 {
                        ends += 1;
                        break;
                    }
                    body = s.shells()[0].clone();
                    cells = next;
                }
                // Another tool is tried on the unchanged body.
                Err(_) if singular => refused += 1,
                Err(e) => {
                    bad.push((case, history, e));
                    break;
                }
            }
        }
    }
    println!(
        "FLUSH chains steps={accepted} singular refused={refused} ended={ends} other refused={}",
        bad.len()
    );
    for r in &bad {
        println!(
            "  {}",
            format!("{r:?}").chars().take(600).collect::<String>()
        );
    }
    assert!(bad.is_empty());
}

#[test]
fn nearly_flush_faces_are_right_within_tolerance_or_refused() {
    // Gaps, overlaps and tilts from far below to far above the 1e-6 mm
    // sewing tolerance. The answer may treat a gap below tolerance as closed
    // but may never be wrong by more than that.
    let a = boxed(&UNIT, [0.; 3], [1.; 3]);
    let (mut accepted, mut refused) = (0, 0);
    let mut sizes = std::collections::BTreeMap::new();
    for size in [
        1e-15, 1e-12, 1e-9, 1e-8, 1e-7, 3e-7, 9e-7, 1.1e-6, 2e-6, 5e-6, 1e-5, 1e-4, 1e-3,
    ] {
        for sign in [-1., 1.] {
            for tilt in [false, true] {
                let e: f64 = size * sign;
                let m: Frame = if tilt {
                    // About the x axis through the origin.
                    let (s, c) = e.sin_cos();
                    [[1., 0., 0.], [0., c, s], [0., -s, c]]
                } else {
                    UNIT
                };
                let z = if tilt { 1. } else { 1. + e };
                for (x, y) in [([0., 1.], [0., 1.]), ([0.2, 0.7], [-0.4, 0.6])] {
                    let b = boxed(&m, [x[0], y[0], z], [x[1], y[1], z + 0.5]);
                    let vb = 0.5 * (x[1] - x[0]) * (y[1] - y[0]);
                    // Overlap is at most size times the shared area.
                    for (op, v) in OPS.into_iter().zip([1. + vb, 0., 1.]) {
                        match attempt(&a, &b, op) {
                            Ok(r) => {
                                let gap = (r.measure().volume_mm3 - v).abs();
                                assert!(gap <= 1.01 * size + 2e-6, "{e:e} {tilt} {op:?} {gap:e}");
                                accepted += 1;
                            }
                            Err(r) => {
                                assert!(size > 4e-7, "{e:e} {tilt} {op:?} {r:?}");
                                refused += 1;
                                *sizes.entry(format!("{size:e} tilt={tilt}")).or_insert(0) += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    println!("FLUSH near accepted={accepted} refused={refused} {sizes:?}");
    assert!(accepted > refused);
}

#[test]
fn results_that_are_not_solids_are_refused() {
    let a = boxed(&UNIT, [0.; 3], [1.; 3]);
    let edge = boxed(&UNIT, [1., 1., 0.], [2., 2., 1.]);
    let corner = boxed(&UNIT, [1.; 3], [2.; 3]);
    for (name, b) in [("edge", &edge), ("corner", &corner)] {
        // Joined only along a line or at a point.
        assert!(attempt(&a, b, Union).is_err(), "{name}");
        assert!(run(name, &a, b, Intersection).shells().is_empty());
        let v = run(name, &a, b, Difference).measure().volume_mm3;
        assert!((v - 1.).abs() < 1e-9, "{name}");
    }
    // Smooth tangency is not a flush face. From inside it stays refused;
    // from outside it may only be answered exactly.
    for turn in [0., 0.3] {
        for c in [0.25, 1.25] {
            let b = cylinder(&UNIT, [c, 0.5], 0.25, [0.3, 1.5], turn);
            for op in OPS {
                match attempt(&a, &b, op) {
                    Err(_) => {}
                    Ok(r) => {
                        assert!(c > 1. && op != Union, "tangent {c} {turn} {op:?}");
                        let v = if op == Difference { 1. } else { 0. };
                        assert!((r.measure().volume_mm3 - v).abs() < 1e-9);
                    }
                }
            }
        }
    }
}
