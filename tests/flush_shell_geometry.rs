//! End-to-end Booleans of general closed native shells against exact volumes.
//! Operands are only surfaces, outlines and shared edge identities; no cut,
//! seed, classification or correspondence is supplied.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{self, Difference, Intersection, Union},
    sewing::NativeHoledTrimShell,
    shell_boolean::{
        boolean_shells_flush as boolean_shells, measure_shell, NativeSolid, ShellBooleanError,
        ShellBooleanOptions, SolidShellDocument,
    },
};

#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;

fn volume(s: &NativeHoledTrimShell) -> f64 {
    measure_shell(s).unwrap().volume_mm3
}
fn run(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    op: NativeBooleanOperation,
) -> NativeSolid {
    let before = (a.clone(), b.clone());
    let r = boolean_shells(a, b, op, ShellBooleanOptions::default())
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    assert_eq!(before, (a.clone(), b.clone()));
    for s in r.shells() {
        assert!(s
            .edges()
            .iter()
            .all(|e| e.evidence.lift_gap_bound_mm <= 1e-6));
    }
    r
}
/// All three operations against one exact overlap volume.
fn check(
    name: &str,
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    va: f64,
    vb: f64,
    common: f64,
) -> [NativeSolid; 3] {
    assert!(
        (volume(a) - va).abs() < 1e-12 * va.max(1.),
        "{name} A {} {va}",
        volume(a)
    );
    assert!(
        (volume(b) - vb).abs() < 1e-12 * vb.max(1.),
        "{name} B {} {vb}",
        volume(b)
    );
    let out = [Union, Intersection, Difference].map(|op| run(a, b, op));
    let exact = [va + vb - common, common, va - common];
    for (r, e) in out.iter().zip(exact) {
        let v = r.measure().volume_mm3;
        println!(
            "BOOL {name} volume={v:.12} exact={e:.12} error={:.2e}",
            (v - e).abs()
        );
        assert!((v - e).abs() < 1e-7, "{name}: {v} {e}");
    }
    out
}
fn topology(r: &NativeSolid) -> Vec<(usize, usize)> {
    r.shells()
        .iter()
        .map(|s| (s.faces().len(), s.genus()))
        .collect()
}
fn block_volume() -> f64 {
    column([0., 1.], [0., 1.], 0.)
}

#[test]
fn skew_plane_removes_an_exact_tetrahedral_corner() {
    // A box whose one face lies on x+y+z=t near the cube corner.
    let t = 0.7;
    let n = 3_f64.sqrt().recip();
    let m: Frame = {
        let z = [n; 3];
        let h = 0.5_f64.sqrt();
        let x = [h, -h, 0.];
        [x, cross(z, x), z]
    };
    let a = boxed(&UNIT, [0.; 3], [1.; 3]);
    let b = boxed(&m, [-2.1, -1.9, -1.7], [1.8, 2.2, t * n]);
    let vb = 3.9 * 4.1 * (1.7 + t * n);
    let r = check("tetra", &a, &b, 1., vb, t.powi(3) / 6.);
    assert_eq!(topology(&r[1]), [(4, 0)]);
    assert_eq!(topology(&r[2]), [(7, 0)]);
}

#[test]
fn square_post_makes_a_pocket_and_a_through_hole_in_a_curved_block() {
    let (x, y) = ([0.15, 0.7], [0.22, 0.81]);
    for m in [UNIT, skew()] {
        let a = block(&m);
        let base = (x[1] - x[0]) * (y[1] - y[0]);
        let b = boxed(&m, [x[0], y[0], 0.5], [x[1], y[1], 2.5]);
        let r = check(
            "pocket",
            &a,
            &b,
            block_volume(),
            base * 2.,
            column(x, y, 0.5),
        );
        assert_eq!(topology(&r[0]), [(11, 0)]);
        assert_eq!(topology(&r[1]), [(6, 0)]);
        assert_eq!(topology(&r[2]), [(11, 0)]);
        let b = boxed(&m, [x[0], y[0], -0.6], [x[1], y[1], 2.5]);
        let r = check(
            "through",
            &a,
            &b,
            block_volume(),
            base * 3.1,
            column(x, y, 0.),
        );
        assert_eq!(topology(&r[0]), [(16, 0)]);
        assert_eq!(topology(&r[2]), [(10, 1)]);
    }
}

#[test]
fn round_tool_cuts_the_curved_top_with_an_exact_volume() {
    // Centered on the knot corner, so each quarter integrates in closed form.
    let r = 0.27_f64;
    let bowl = (C[0] + C[1]) * PI * r.powi(4) / 4.;
    for m in [UNIT, skew()] {
        let a = block(&m);
        for (z, genus) in [(0.5, 0), (-0.3, 1)] {
            let b = cylinder(&m, [K, K], r, [z, 2.4], 0.3);
            let depth = if genus == 0 { 0.5 } else { 1. };
            let out = check(
                "round",
                &a,
                &b,
                block_volume(),
                PI * r * r * (2.4 - z),
                PI * r * r * depth + bowl,
            );
            assert_eq!(out[2].shells()[0].genus(), genus);
        }
    }
}

#[test]
fn overlapping_corner_cuts_edges_of_both_bodies() {
    let (lo, hi) = ([0.6, 0.55, 0.7], [1.5, 1.7, 2.6]);
    for m in [UNIT, skew()] {
        let (a, b) = (block(&m), boxed(&m, lo, hi));
        let out = check(
            "corner",
            &a,
            &b,
            block_volume(),
            (0..3).map(|k| hi[k] - lo[k]).product(),
            column([lo[0], 1.], [lo[1], 1.], lo[2]),
        );
        assert!(out
            .iter()
            .all(|r| r.shells().len() == 1 && r.shells()[0].genus() == 0));
    }
}

#[test]
fn results_are_valid_operands_for_further_operations() {
    let a = block(&UNIT);
    let (x, y) = ([0.12, 0.33], [0.15, 0.82]);
    let first = run(
        &a,
        &boxed(&UNIT, [x[0], y[0], 0.5], [x[1], y[1], 2.5]),
        Difference,
    );
    let v1 = block_volume() - column(x, y, 0.5);
    let r = 0.14;
    let c = [0.72, 0.7];
    let second = run(
        &first.shells()[0],
        &cylinder(&UNIT, c, r, [-0.5, 3.], 0.3),
        Difference,
    );
    // Disc wholly on the upper quadratic pieces.
    let disc = PI * r * r * (1. + C[1] * ((c[0] - K).powi(2) + (c[1] - K).powi(2) + r * r / 2.));
    let v = second.measure().volume_mm3;
    println!("BOOL chain error={:.2e}", (v - v1 + disc).abs());
    assert!((v - v1 + disc).abs() < 1e-7);
    assert_eq!(second.shells()[0].genus(), 1);
    // A box that crosses the earlier pocket's own cut edges.
    let (p, q): ([f64; 2], [f64; 2]) = ([0.05, 0.25], [0.38, 0.6]);
    let third = run(
        &second.shells()[0],
        &boxed(&UNIT, [p[0], p[1], 0.8], [q[0], q[1], 2.7]),
        Difference,
    );
    let extra = column([p[0], x[0]], [p[1], q[1]], 0.8) + column([x[1], q[0]], [p[1], q[1]], 0.8);
    let v3 = third.measure().volume_mm3;
    println!("BOOL chain3 error={:.2e}", (v3 - v + extra).abs());
    assert!((v3 - v + extra).abs() < 1e-7);
}

#[test]
fn separate_nested_and_touching_bodies_are_told_apart() {
    let a = block(&skew());
    let va = block_volume();
    let far = boxed(&skew(), [2., 0., 0.], [3., 1., 1.]);
    let u = run(&a, &far, Union);
    assert_eq!(u.shells().len(), 2);
    assert!((u.measure().volume_mm3 - va - 1.).abs() < 1e-11);
    assert!(run(&a, &far, Intersection).shells().is_empty());
    assert!((run(&a, &far, Difference).measure().volume_mm3 - va).abs() < 1e-11);
    let inner = cylinder(&skew(), [0.5, 0.45], 0.2, [0.3, 0.7], 0.1);
    let vi = PI * 0.04 * 0.4;
    assert!((run(&a, &inner, Union).measure().volume_mm3 - va).abs() < 1e-11);
    assert!((run(&a, &inner, Intersection).measure().volume_mm3 - vi).abs() < 1e-11);
    let hollow = run(&a, &inner, Difference);
    assert_eq!(hollow.shells().len(), 2);
    assert!((hollow.measure().volume_mm3 - va + vi).abs() < 1e-11);
    assert!(run(&inner, &a, Difference).shells().is_empty());
    // Coplanar bases are one shared face, not an ambiguous overlap.
    let flush = boxed(&skew(), [0.2, 0.2, 0.], [0.6, 0.6, 0.5]);
    for (op, v) in [(Union, va), (Intersection, 0.08), (Difference, va - 0.08)] {
        assert!((run(&a, &flush, op).measure().volume_mm3 - v).abs() < 1e-9);
    }
}

#[test]
fn document_previews_commits_undoes_and_refuses_stale_proposals() {
    let mut d = SolidShellDocument::new(block(&UNIT)).unwrap();
    let start = d.solid().clone();
    let post = |x: f64| boxed(&UNIT, [x, 0.2, 0.6], [x + 0.2, 0.7, 2.4]);
    let o = ShellBooleanOptions::default();
    let p = d.preview_flush(&post(0.1), Difference, o).unwrap();
    let q = d.preview_flush(&post(0.6), Difference, o).unwrap();
    assert_eq!((d.solid(), d.revision()), (&start, 0));
    let made = p.solid().clone();
    d.commit(p).unwrap();
    assert_eq!((d.solid(), d.revision()), (&made, 1));
    assert!(matches!(
        d.commit(q),
        Err(ShellBooleanError::StaleRevision { .. })
    ));
    assert_eq!(d.solid(), &made);
    d.undo().unwrap();
    assert_eq!((d.solid(), d.revision()), (&start, 2));
    d.redo().unwrap();
    assert_eq!((d.solid(), d.revision()), (&made, 3));
    let failed = d.preview_flush(
        // Smooth tangency with the wall x = 0.
        &cylinder(&UNIT, [0.25, 0.5], 0.25, [0.3, 0.5], 0.3),
        Difference,
        o,
    );
    assert!(failed.is_err());
    assert_eq!((d.solid(), d.revision()), (&made, 3));
    // Every output face names its exact original support.
    for (i, shell) in d.solid().shells().iter().enumerate() {
        for f in shell.faces() {
            assert!(d.solid().face_source(i, f.id).is_some());
        }
    }
}

fn case_count() -> usize {
    // More placements on request; the committed gate stays fast.
    std::env::var("WX_RANDOM_CASES").map_or(48, |n| n.parse().unwrap())
}

/// Fixed-seed placements: every accepted result must have the exact volume.
/// Refusals are allowed only as typed errors, and are counted.
#[test]
fn random_placements_are_exact_or_refused_never_wrong() {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut random = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        lo + (hi - lo) * (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let (mut accepted, mut refused, mut worst) = (0, vec![], 0.0_f64);
    for case in 0..case_count() {
        let m: Frame = {
            let (s, c) = random(0., 2. * PI).sin_cos();
            let (t, d) = random(0., PI).sin_cos();
            [[c, s, 0.], [-s * d, c * d, t], [s * t, -c * t, d]]
        };
        let a = block(&m);
        let mut span = || {
            let l = random(-0.3, 0.85);
            [l, l + random(0.12, 0.9)]
        };
        let (x, y) = (span(), span());
        let z = random(-0.4, 0.95);
        let b = boxed(&m, [x[0], y[0], z], [x[1], y[1], 2.6]);
        // Empty when a range misses the block entirely.
        let clip = |r: [f64; 2]| [r[0].clamp(0., 1.), r[1].clamp(0., 1.)];
        let common = column(clip(x), clip(y), z.max(0.));
        let vb = (x[1] - x[0]) * (y[1] - y[0]) * (2.6 - z);
        let (op, exact) = match case % 3 {
            0 => (Union, block_volume() + vb - common),
            1 => (Intersection, common),
            _ => (Difference, block_volume() - common),
        };
        match boolean_shells(&a, &b, op, ShellBooleanOptions::default()) {
            Ok(r) => {
                let e = (r.measure().volume_mm3 - exact).abs();
                assert!(e < 1e-7, "case {case} {op:?} error {e:e}");
                worst = worst.max(e);
                accepted += 1;
            }
            Err(e) => refused.push((case, x, y, z, e)),
        }
    }
    println!(
        "BOOL random accepted={accepted} refused={} worst={worst:.2e}",
        refused.len()
    );
    for r in &refused {
        println!(
            "  {}",
            format!("{r:?}").chars().take(420).collect::<String>()
        );
    }
    assert!(refused.is_empty(), "{} refusals", refused.len());
}

/// Integral of f(x) + f(y) over a disc by smooth quadrature split at the
/// knot, independent of any surface evaluation.
fn disc_integral(c: [f64; 2], r: f64) -> f64 {
    let one = |c: f64| {
        let k = ((K - c) / r).clamp(-1., 1.).asin();
        let term = |t: f64| f(c + r * t.sin()) * 2. * r * r * t.cos().powi(2);
        [[-PI / 2., k], [k, PI / 2.]]
            .iter()
            .map(|[a, b]| {
                const N: usize = 400;
                let h = (b - a) / N as f64;
                (0..=N)
                    .map(|i| {
                        let w = if i == 0 || i == N {
                            1.
                        } else {
                            [2., 4.][i % 2]
                        };
                        w * term(a + h * i as f64) * h / 3.
                    })
                    .sum::<f64>()
            })
            .sum::<f64>()
    };
    one(c[0]) + one(c[1])
}

#[test]
fn random_round_tools_are_exact_or_refused_never_wrong() {
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut random = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        lo + (hi - lo) * (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let (mut accepted, mut refused, mut worst) = (0, vec![], 0.0_f64);
    for case in 0..case_count() / 3 {
        let m: Frame = {
            let (s, c) = random(0., 2. * PI).sin_cos();
            let (t, d) = random(0., PI).sin_cos();
            [[c, s, 0.], [-s * d, c * d, t], [s * t, -c * t, d]]
        };
        let r = random(0.03, 0.42);
        let c = [random(r + 0.01, 0.99 - r), random(r + 0.01, 0.99 - r)];
        let z = random(-0.4, 0.95);
        let turn = random(0., PI / 2.);
        let (a, b) = (block(&m), cylinder(&m, c, r, [z, 2.5], turn));
        let common = PI * r * r * (1. - z.max(0.)) + disc_integral(c, r);
        let vb = PI * r * r * (2.5 - z);
        let (op, exact) = match case % 3 {
            0 => (Union, block_volume() + vb - common),
            1 => (Intersection, common),
            _ => (Difference, block_volume() - common),
        };
        match boolean_shells(&a, &b, op, ShellBooleanOptions::default()) {
            Ok(q) => {
                let e = (q.measure().volume_mm3 - exact).abs();
                assert!(
                    e < 1e-7,
                    "case {case} {op:?} c={c:?} r={r} z={z} error {e:e}"
                );
                assert_eq!(
                    q.shells()[0].genus(),
                    usize::from(op == Difference && z < 0.)
                );
                worst = worst.max(e);
                accepted += 1;
            }
            Err(e) => refused.push((case, c, r, z, turn, e)),
        }
    }
    println!(
        "BOOL round random accepted={accepted} refused={} worst={worst:.2e}",
        refused.len()
    );
    for r in &refused {
        println!(
            "  {}",
            format!("{r:?}").chars().take(420).collect::<String>()
        );
    }
    assert!(refused.is_empty(), "{} refusals", refused.len());
}

#[test]
fn random_flush_round_tools_are_exact_or_refused_never_wrong() {
    // Turned bores and bosses whose end lies in the base plane of the
    // curved block, then the bore filled again with the same tool.
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut random = |lo: f64, hi: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        lo + (hi - lo) * (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let (mut accepted, mut refused, mut worst) = (0, vec![], 0.0_f64);
    let va = block_volume();
    for case in 0..(case_count() / 3).div_ceil(2) {
        let m: Frame = {
            let (s, c) = random(0., 2. * PI).sin_cos();
            let (t, d) = random(0., PI).sin_cos();
            [[c, s, 0.], [-s * d, c * d, t], [s * t, -c * t, d]]
        };
        let r = random(0.03, 0.42);
        let turn = random(0., PI / 2.);
        let kind = case % 4;
        // A boss below the base may hang over its outline.
        let edge = if kind == 0 { 0.4 * r } else { r + 0.01 };
        let c = [random(edge, 1. - edge), random(edge, 1. - edge)];
        let z = match kind {
            0 => [-random(0.1, 0.8), 0.],
            1 => [0., random(0.1, 0.9)],
            _ => [0., 2.5],
        };
        let area = PI * r * r;
        let vb = area * (z[1] - z[0]);
        let common = match kind {
            0 => 0.,
            1 => vb,
            _ => area + disc_integral(c, r),
        };
        let (a, b) = (block(&m), cylinder(&m, c, r, z, turn));
        let o = ShellBooleanOptions::default();
        let mut judge = |q: &Result<NativeSolid, ShellBooleanError>, exact: f64| match q {
            Ok(q) => {
                let e = (q.measure().volume_mm3 - exact).abs();
                assert!(e < 1e-7, "case {case} c={c:?} r={r} z={z:?} error {e:e}");
                worst = worst.max(e);
                accepted += 1;
            }
            Err(e) => refused.push((case, c, r, z, turn, e.clone())),
        };
        judge(&boolean_shells(&a, &b, Union, o), va + vb - common);
        judge(&boolean_shells(&a, &b, Intersection, o), common);
        let cut = boolean_shells(&a, &b, Difference, o);
        judge(&cut, va - common);
        if let Ok(cut) = &cut {
            judge(
                &boolean_shells(&cut.shells()[0], &b, Union, o),
                va + vb - common,
            );
        }
    }
    println!(
        "BOOL flush round accepted={accepted} refused={} worst={worst:.2e}",
        refused.len()
    );
    for r in &refused {
        println!(
            "  {}",
            format!("{r:?}").chars().take(420).collect::<String>()
        );
    }
    assert!(refused.is_empty(), "{} refusals", refused.len());
}

#[test]
fn degenerate_contacts_are_exact_or_refused_by_type() {
    let cube = boxed(&UNIT, [0.; 3], [1.; 3]);
    // Exact union, intersection and difference; None must be refused.
    type Case = (&'static str, NativeHoledTrimShell, [Option<f64>; 3]);
    let cases: [Case; 9] = [
        (
            "shared face",
            boxed(&UNIT, [1., 0., 0.], [2., 1., 1.]),
            [Some(2.), Some(0.), Some(1.)],
        ),
        (
            "partly shared face",
            boxed(&UNIT, [1., 0.2, 0.3], [2., 1.4, 0.8]),
            [Some(1.6), Some(0.), Some(1.)],
        ),
        (
            "shared edge",
            boxed(&UNIT, [1., 1., 0.], [2., 2., 1.]),
            [None, Some(0.), Some(1.)],
        ),
        (
            "shared corner",
            boxed(&UNIT, [1.; 3], [2.; 3]),
            [None, Some(0.), Some(1.)],
        ),
        ("identical", cube.clone(), [Some(1.), Some(1.), Some(0.)]),
        (
            "flush overlap",
            boxed(&UNIT, [0.2, 0.2, 0.], [0.7, 0.8, 1.4]),
            [Some(1.12), Some(0.3), Some(0.7)],
        ),
        (
            "crossing edges",
            boxed(&UNIT, [0.5, 0.5, 1. - 1e-13], [1.5, 1.5, 2.]),
            [Some(2.), Some(0.), Some(1.)],
        ),
        (
            "grazing tool",
            cylinder(&UNIT, [0.25, 0.5], 0.25, [0.3, 1.5], 0.),
            [None; 3],
        ),
        (
            "grazing outside",
            cylinder(&UNIT, [1.25, 0.5], 0.25, [0.3, 1.5], 0.3),
            [None; 3],
        ),
    ];
    for (name, b, exact) in cases {
        for (op, exact) in [Union, Intersection, Difference].into_iter().zip(exact) {
            let r = boolean_shells(&cube, &b, op, ShellBooleanOptions::default());
            match (r, exact) {
                (Ok(r), Some(v)) => {
                    let e = (r.measure().volume_mm3 - v).abs();
                    assert!(e < 1e-9, "{name} {op:?} {e:e}");
                }
                (Err(e), None) => println!(
                    "REFUSED {name} {op:?}: {}",
                    format!("{e:?}").chars().take(60).collect::<String>()
                ),
                (r, _) => panic!("{name} {op:?} {:?}", r.map(|r| r.measure())),
            }
        }
    }
    // An inside-out operand has negative volume.
    let mut faces = cube.faces().to_vec();
    faces.iter_mut().for_each(|f| f.reversed = !f.reversed);
    let bad = witness_x::sewing::sew_closed_native_region_shell(&faces, 1e-9).unwrap();
    assert!(matches!(
        boolean_shells(&cube, &bad, Union, ShellBooleanOptions::default()),
        Err(ShellBooleanError::InvalidOperand { operand: 1, .. })
    ));
}
