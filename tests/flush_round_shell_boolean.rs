//! Regularized Booleans: exact volumes for every degenerate contact, and
//! random round tools flush with a curved block.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{Difference, Intersection, Union},
    sewing::NativeHoledTrimShell,
    shell_boolean::{
        boolean_shells, boolean_shells_regularized, NativeSolid, ShellBooleanError,
        ShellBooleanOptions, SolidShellDocument,
    },
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;

fn case_count() -> usize {
    // More placements on request; the committed gate stays fast.
    std::env::var("WX_RANDOM_CASES").map_or(48, |n| n.parse().unwrap())
}

fn block_volume() -> f64 {
    column([0., 1.], [0., 1.], 0.)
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
            let r = boolean_shells_regularized(&cube, &b, op, ShellBooleanOptions::default());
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
        boolean_shells_regularized(&cube, &bad, Union, ShellBooleanOptions::default()),
        Err(ShellBooleanError::InvalidOperand { operand: 1, .. })
    ));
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
        judge(
            &boolean_shells_regularized(&a, &b, Union, o),
            va + vb - common,
        );
        judge(&boolean_shells_regularized(&a, &b, Intersection, o), common);
        let cut = boolean_shells_regularized(&a, &b, Difference, o);
        judge(&cut, va - common);
        if let Ok(cut) = &cut {
            judge(
                &boolean_shells_regularized(&cut.shells()[0], &b, Union, o),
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
fn strict_and_regularized_previews_stay_separate() {
    let o = ShellBooleanOptions::default();
    let cube = boxed(&UNIT, [0.; 3], [1.; 3]);
    let tool = boxed(&UNIT, [0.2, 0.2, 0.], [0.7, 0.8, 1.4]);
    assert!(boolean_shells(&cube, &tool, Difference, o).is_err());
    let mut d = SolidShellDocument::new(cube).unwrap();
    assert!(d.preview(&tool, Difference, o).is_err());
    let p = d.preview_regularized(&tool, Difference, o).unwrap();
    let stale = p.clone();
    d.commit(p).unwrap();
    assert!((d.solid().measure().volume_mm3 - 0.7).abs() < 1e-9);
    assert!(matches!(
        d.commit(stale),
        Err(ShellBooleanError::StaleRevision { .. })
    ));
    d.undo().unwrap();
    assert!((d.solid().measure().volume_mm3 - 1.).abs() < 1e-9);
}
