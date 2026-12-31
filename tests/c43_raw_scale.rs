//! Standalone synthetic C43 true-scale rational Boolean fixtures.
use witness_x::{
    brep_boolean::NativeBooleanOperation::{self, Difference, Intersection, Union},
    nurbs::Surface,
    orthogonal::{Box3, OrthogonalSolid},
    sewing::{sew_closed_native_region_shell, NativeHoledTrimShell, NativeSewArc, NativeSewFace},
    shell_boolean::{boolean_shells_flush, measure_shell, NativeSolid, ShellBooleanOptions},
    trim::{FreeTrimRegion, UvCurve},
};
#[path = "fixtures/shell_solids.rs"]
mod shell_solids;
use shell_solids::*;
#[path = "fixtures/raw_scale_occt.rs"]
mod raw_scale_occt;
use raw_scale_occt::{Reference, ANY_WAY, SEEDED};
fn app_sew(parts: Vec<(Surface, Loop)>, center: P) -> NativeHoledTrimShell {
    let mut points: Vec<P> = vec![];
    let mut edges: Vec<[u64; 2]> = vec![];
    let faces: Vec<_> = parts
        .into_iter()
        .enumerate()
        .map(|(i, (s, outer))| {
            let at = |uv: [f64; 2]| s.jet_ordered(uv[0], uv[1], 1).unwrap();
            let mut vertex = |p: P| {
                let k = points.iter().position(|q| dist(*q, p) < 1e-7);
                k.unwrap_or_else(|| {
                    points.push(p);
                    points.len() - 1
                }) as u64
                    + 1
            };
            let arcs = outer
                .iter()
                .map(|c| {
                    let q = c.poles();
                    let v = [vertex(at(q[0])[0][0]), vertex(at(q[q.len() - 1])[0][0])];
                    let key = [v[0].min(v[1]), v[0].max(v[1])];
                    let e = edges.iter().position(|x| *x == key).unwrap_or_else(|| {
                        edges.push(key);
                        edges.len() - 1
                    });
                    NativeSewArc {
                        edge_id: e as u64 + 1,
                        vertices: v,
                    }
                })
                .collect();
            let mut mid = [0.; 2];
            for c in &outer {
                for (m, x) in mid.iter_mut().zip(c.poles()[0]) {
                    *m += x / outer.len() as f64;
                }
            }
            let j = at(mid);
            NativeSewFace {
                id: i as u64 + 1,
                reversed: dot(cross(j[1][0], j[0][1]), sub(j[0][0], center)) < 0.,
                region: FreeTrimRegion::new(s, outer, vec![]).unwrap(),
                arcs,
            }
        })
        .collect();
    sew_closed_native_region_shell(&faces, 1e-6).unwrap()
}

fn add(a: P, b: P) -> P {
    std::array::from_fn(|k| a[k] + b[k])
}
fn scale(a: P, s: f64) -> P {
    a.map(|x| x * s)
}
fn unit(a: P) -> P {
    let n = a[0].hypot(a[1]).hypot(a[2]);
    a.map(|x| x / n)
}
fn round(
    start: P,
    direction: P,
    radii: [f64; 2],
    length: f64,
    factor: f64,
) -> NativeHoledTrimShell {
    let z = unit(direction);
    let h = if z[0].abs() < 0.9 {
        [1., 0., 0.]
    } else {
        [0., 1., 0.]
    };
    let n = unit(z);
    let x = unit(cross(cross(n, h), n));
    let y = cross(z, x);
    let point = |h: f64, uv: [f64; 2]| -> P {
        scale(
            add(
                add(add(start, scale(x, uv[0])), scale(y, uv[1])),
                scale(z, h),
            ),
            factor,
        )
    };
    const RING: [[f64; 2]; 8] = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
    ];
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let mut faces = vec![];
    for q in 0..4 {
        let poles = [0., length]
            .into_iter()
            .zip(radii)
            .flat_map(|(h, r)| (0..3).map(move |k| point(h, RING[(2 * q + k) % 8].map(|x| x * r))))
            .collect();
        let s = Surface::new(
            axis(2, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            poles,
            vec![1., w, 1., 1., w, 1.],
        )
        .unwrap();
        let o = outline(&s, &[], &[]);
        faces.push((s, o));
    }
    for (r, h) in radii.into_iter().zip([0., length]) {
        let b = 1.25 * r;
        let s = Surface::new(
            axis(1, 0., &[], 1.),
            axis(1, 0., &[], 1.),
            [[-b, -b], [b, -b], [-b, b], [b, b]]
                .map(|uv| point(h, uv))
                .to_vec(),
            vec![1.; 4],
        )
        .unwrap();
        let o = (0..4)
            .map(|q| {
                let uv = |k: usize| RING[(2 * q + k) % 8].map(|x| 0.5 + 0.4 * x);
                UvCurve::new(
                    axis(2, 0., &[], 1.),
                    vec![uv(0), uv(1), uv(2)],
                    vec![1., w, 1.],
                )
                .unwrap()
            })
            .collect();
        faces.push((s, o));
    }
    app_sew(faces, point(0.5 * length, [0.; 2]))
}
fn app_box(hi: P, factor: f64) -> NativeHoledTrimShell {
    let hi = hi.map(|x| x * factor);
    let a = OrthogonalSolid::from_boxes(&[Box3::new([0.; 3], hi).unwrap()]).unwrap();
    let faces = a
        .faces()
        .iter()
        .map(|f| {
            let s = f.surface().unwrap();
            let o = outline(&s, &[], &[]);
            (s, o)
        })
        .collect();
    app_sew(faces, hi.map(|x| x * 0.5))
}

fn map(s: &NativeHoledTrimShell, factor: f64, tol: f64) -> NativeHoledTrimShell {
    let mut faces = s.faces().to_vec();
    for f in &mut faces {
        let old = f.region.surface();
        let new = Surface::new(
            old.axes().0.clone(),
            old.axes().1.clone(),
            old.poles().iter().map(|p| p.map(|v| v * factor)).collect(),
            old.weights().to_vec(),
        )
        .unwrap();
        let mut loops = f.region.loops().to_vec();
        f.region = FreeTrimRegion::new(new, loops.remove(0), loops).unwrap();
    }
    sew_closed_native_region_shell(&faces, tol).unwrap()
}
fn any_way() -> (NativeHoledTrimShell, NativeHoledTrimShell) {
    (
        app_box(
            [237.84123778073993, 79.00705297735499, 154.29011799555127],
            1.,
        ),
        round(
            [83.29164119493467, 59.192601013833006, 27.189312940032725],
            [
                -0.31902814782969835,
                -0.6037271872263001,
                -0.8151573497437281,
            ],
            [34.222957061221884, 27.880957642674993],
            29.474751996463826,
            1.,
        ),
    )
}
const OPS: [NativeBooleanOperation; 3] = [Union, Difference, Intersection];
fn result(
    a: &NativeHoledTrimShell,
    b: &NativeHoledTrimShell,
    op: NativeBooleanOperation,
) -> (NativeSolid, f64) {
    let before = (a.clone(), b.clone());
    let options = ShellBooleanOptions::default();
    let r = boolean_shells_flush(a, b, op, options).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    assert_eq!(before, (a.clone(), b.clone()));
    let mut edge = 0_f64;
    for (i, shell) in r.shells().iter().enumerate() {
        for f in shell.faces() {
            let src = r.face_source(i, f.id).unwrap();
            assert_eq!(r.face_source_shell(i, f.id), Some(0));
            let orig = [a, b][src.operand]
                .faces()
                .iter()
                .find(|f| f.id == src.face_id)
                .unwrap();
            assert_eq!(f.region.surface(), orig.region.surface());
        }
        for e in shell.edges() {
            edge = edge.max(e.evidence.lift_gap_bound_mm);
        }
    }
    assert!(edge <= options.tolerance_mm);
    (r, edge)
}
fn reference(r: &NativeSolid, expect: Reference, factor: f64) {
    let m = r.measure();
    let actual_v = m.volume_mm3 / factor.powi(3);
    let actual_a = m.area_mm2 / factor.powi(2);
    let actual_c = m.centroid_mm.map(|v| v / factor);
    assert!((actual_v - expect.volume).abs() <= 5e-8 * expect.volume.abs().max(1.));
    assert!((actual_a - expect.area).abs() <= 5e-8 * expect.area.abs().max(1.));
    // Actual OCCT adaptive mass center and native numerical mass integrals.
    // Raw scale uses the unchanged physical mm target; normalized control
    // is explicitly only a diagnostic normalized control.
    let center_tol = if factor == 1. { 1e-6 } else { 2e-4 };
    assert!(
        dist(actual_c, expect.center) <= center_tol,
        "center {:?} != {:?}",
        actual_c,
        expect.center
    );
    assert_eq!(r.shells().len(), expect.shells);
    assert_eq!(
        r.shells()
            .iter()
            .map(|s| s.euler_characteristic())
            .sum::<isize>(),
        expect.euler
    );
    assert_eq!(
        r.shells().iter().map(|s| s.genus()).sum::<usize>(),
        expect.genus
    );
}
fn row(label: &str, size: f64, op: NativeBooleanOperation, r: &NativeSolid, edge: f64) {
    let m = r.measure();
    let prefix = if label.starts_with("replay") {
        "RAW_SCALE_REFINED"
    } else if label.starts_with("round") {
        "RAW_SCALE_ROUND"
    } else {
        "RAW_SCALE"
    };
    println!("{prefix} {{\"case\":\"{label}\",\"size\":{size},\"operation\":\"{op:?}\",\"volume_mm3\":{},\"area_mm2\":{},\"centroid_mm\":{:?},\"shells\":{},\"euler\":{},\"genus\":{},\"max_edge_bound_mm\":{edge}}}",
        m.volume_mm3,m.area_mm2,m.centroid_mm,r.shells().len(),r.shells().iter().map(|s|s.euler_characteristic()).sum::<isize>(),r.shells().iter().map(|s|s.genus()).sum::<usize>());
}
fn identities(a: &NativeHoledTrimShell, b: &NativeHoledTrimShell, v: [f64; 3]) {
    let va = measure_shell(a).unwrap().volume_mm3;
    let vb = measure_shell(b).unwrap().volume_mm3;
    let [u, d, i] = v;
    assert!((d + i - va).abs() <= 1e-7 * va);
    assert!((u - d - vb).abs() <= 1e-7 * va.max(vb));
}
#[test]
fn actual_app_any_way_raw_reproduces() {
    let (a, b) = any_way();
    for factor in [1., 1. / 256.] {
        let aa = map(&a, factor, 1e-6);
        let bb = map(&b, factor, 1e-6);
        let mut v = [0.; 3];
        for (k, op) in OPS.into_iter().enumerate() {
            let (s, edge) = result(&aa, &bb, op);
            v[k] = s.measure().volume_mm3;
            reference(&s, ANY_WAY[k], factor);
            if factor == 1. {
                row("any_way", 1., op, &s, edge);
            } else {
                println!("normalized app control (not physical budget) {op:?} factor={factor} local edge={edge:e}");
            }
        }
        identities(&aa, &bb, v);
    }
}
#[test]
fn public_direct_large_world_pair_retains_legacy_guard() {
    use witness_x::intersection::{validate_paired_pcurves, PcurveError};
    let s = Surface::new(
        axis(1, 0., &[], 1.),
        axis(1, 0., &[], 1.),
        vec![
            [1024., 2048., -1024.],
            [1124., 2048., -1024.],
            [1024., 2148., -1024.],
            [1124., 2148., -1024.],
        ],
        vec![1.; 4],
    )
    .unwrap();
    let c = UvCurve::new(
        axis(3, 0., &[], 1.),
        vec![[0.1, 0.5], [0.3, 0.5], [0.7, 0.5], [0.9, 0.5]],
        vec![1., 0.75, 0.8, 1.],
    )
    .unwrap();
    assert!(matches!(
        validate_paired_pcurves(&s, &s, &c, &c, 1e-7),
        Err(PcurveError::Tolerance { .. })
    ));
    let shifted = UvCurve::new(
        c.axis().clone(),
        c.poles().iter().map(|p| [p[0], p[1] + 2e-9]).collect(),
        c.weights().to_vec(),
    )
    .unwrap();
    assert!(validate_paired_pcurves(&s, &s, &c, &shifted, 1e-7).is_err());
}

struct Rnd(u64);
impl Rnd {
    fn next(&mut self, a: f64, b: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        a + (b - a) * (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}
fn seeded_first_two(size: f64) -> [(NativeHoledTrimShell, NativeHoledTrimShell); 2] {
    let mut r = Rnd(0x9e37_79b9_7f4a_7c15);
    std::array::from_fn(|i| {
        let s: P = std::array::from_fn(|_| size * r.next(20., 300.));
        let radius = size * r.next(2., 60.);
        let foot = s.map(|x| r.next(0., x));
        let direction = std::array::from_fn(|_| r.next(-1., 1.));
        let h = size * r.next(10., 400.);
        let top = if i % 3 == 0 {
            radius * r.next(0.3, 1.)
        } else {
            radius
        };
        (app_box(s, 1.), round(foot, direction, [radius, top], h, 1.))
    })
}
#[test]
fn actual_seeded_multi_scale_probe() {
    for (scale_index, size) in [0.1, 1., 5.].into_iter().enumerate() {
        for (case, (a, b)) in seeded_first_two(size).into_iter().enumerate() {
            let mut v = [0.; 3];
            for (k, op) in OPS.into_iter().enumerate() {
                let (s, edge) = result(&a, &b, op);
                v[k] = s.measure().volume_mm3;
                reference(&s, SEEDED[scale_index][case][k], 1.);
                row(
                    if case == 0 { "seed0" } else { "seed1" },
                    size,
                    op,
                    &s,
                    edge,
                );
            }
            identities(&a, &b, v);
        }
    }
}

#[test]
fn actual_replay_more_oblique_raw_cases() {
    let cases = [
        (
            [223.82141644058353, 98.54381753011008, 36.89118958848259],
            [54.167558987416086, 60.343124836430874, 15.096594583121684],
            [
                0.26407970042128026,
                0.16444032906745365,
                -0.5059124540073483,
            ],
            [8.648051764616415, 5.067278870069016],
            291.69539468556223,
        ),
        (
            [159.65522100252525, 80.08774030778365, 147.1083859634325],
            [95.52786588132557, 62.79492084215725, 57.67337161517155],
            [
                0.004229838839220346,
                0.19791245084863585,
                -0.9336734993494686,
            ],
            [31.73136283571252, 31.73136283571252],
            381.3961678460111,
        ),
        (
            [201.0204822941356, 284.3312361781791, 87.4526897585562],
            [90.02389445400655, 181.53536166102904, 32.75090206204627],
            [
                -0.18066713704180537,
                -0.231990575051092,
                0.48920745344351446,
            ],
            [21.437780302761727, 21.437780302761727],
            338.4611724668299,
        ),
        (
            [69.70734101070448, 230.0355518576258, 205.687516533556],
            [23.221224311871595, 130.54700727157808, 101.99974733551184],
            [-0.9989588719412021, -0.248431538280389, 0.8187436986094261],
            [8.334636445458836, 8.334636445458836],
            286.5141867701021,
        ),
    ];
    let expected: [[Reference; 3]; 4] = [
        [
            Reference {
                volume: 853699.0012123694,
                area: 79335.95460700446,
                center: [111.96119328174159, 51.50785381295631, 13.000800729076515],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 809624.3362702451,
                area: 68819.51285222893,
                center: [112.17782750319624, 49.20266222048455, 18.499032410740455],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 4055.7400798025924,
                area: 1446.489438272413,
                center: [58.58720428049046, 63.09520280830863, 7.7781471920795715],
                shells: 1,
                euler: 2,
                genus: 0,
            },
        ],
        [
            Reference {
                volume: 2957005.89195997,
                area: 163447.07753824856,
                center: [85.87919336676231, 64.51268377022079, -7.109863061158591],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 1750571.6701198907,
                area: 100055.39734549254,
                center: [78.64721854409235, 38.44441338010245, 76.80845903525459],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 130418.8030975858,
                area: 15029.076218052676,
                center: [95.67165040028246, 61.51288880217031, 29.873175942213592],
                shells: 1,
                euler: 2,
                genus: 0,
            },
        ],
        [
            Reference {
                volume: 5395006.757188919,
                area: 235955.86130055942,
                center: [95.07153888545433, 139.06520605218557, 55.59539086927436],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 4906333.740472025,
                area: 207559.4256741552,
                center: [100.90953070955983, 141.68602584627743, 43.42402703254351],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 92147.37127328356,
                area: 11725.07549785443,
                center: [79.25029823603555, 167.70123098895792, 59.82308460486455],
                shells: 1,
                euler: 2,
                genus: 0,
            },
        ],
        [
            Reference {
                volume: 3354088.472671269,
                area: 168711.04214822478,
                center: [32.65441239716166, 114.77799058349522, 104.47222298486078],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 3291561.223142944,
                area: 156909.0920582621,
                center: [34.90046617175146, 114.99244679089534, 102.82519943610022],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 6672.383927329816,
                area: 2106.6960474172633,
                center: [11.76884765828228, 127.51292145595191, 111.9990359112842],
                shells: 1,
                euler: 2,
                genus: 0,
            },
        ],
    ];
    for (i, (bx, foot, dir, rr, h)) in cases.into_iter().enumerate() {
        let a = app_box(bx, 1.);
        let b = round(foot, dir, rr, h, 1.);
        // The previously refused synthetic case is now an independently
        // checked rational-section result. Keep its reference and assert
        // the same topology and physical tolerance, not a blanket success.
        let mut volumes = [0.; 3];
        for (k, op) in OPS.into_iter().enumerate() {
            let (r, edge) = result(&a, &b, op);
            reference(&r, expected[i][k], 1.);
            volumes[k] = r.measure().volume_mm3;
            row(
                ["replay69", "replay70", "round-oblique-73", "replay80"][i],
                1.,
                op,
                &r,
                edge,
            );
            if i == 2 {
                round_chart_metrics(3, op, &r);
            }
        }
        identities(&a, &b, volumes);
    }
}

fn round_chart_metrics(i: usize, op: NativeBooleanOperation, r: &NativeSolid) {
    let mut max_arcs = 0;
    let mut rational_cubic = 0;
    let mut rational_quadratic = 0;
    for shell in r.shells() {
        for face in shell.faces() {
            for ring in face.region.loops() {
                max_arcs = max_arcs.max(ring.len());
                for c in ring {
                    if c.weights().iter().any(|w| *w != 1.) {
                        rational_cubic += usize::from(c.axis().degree() == 3);
                        rational_quadratic += usize::from(c.axis().degree() == 2);
                    }
                }
            }
        }
    }
    println!("ROUND_CHART case={i} operation={op:?} max_arcs={max_arcs} rational_cubic={rational_cubic} rational_quadratic={rational_quadratic}");
    assert!(max_arcs <= 32, "unexpected return to excessive arc count");
    assert!(
        rational_cubic > 0 && rational_quadratic > 0,
        "rational section charts not preserved"
    );
}

#[test]
fn synthetic_rational_round_sections_close_through_boxes() {
    // Independent, standalone analytic oblique cylinder/frustum fixtures.
    // The preceding source refuses all nine operations as typed arrangement
    // errors. The new bounded chart takes a full angular quarter per span.
    let cases = [
        (
            [600., 600., 100.],
            [300., 300., -50.],
            [0.2, 0.3, 1.],
            [100., 100.],
            300.,
        ),
        (
            [1000., 1000., 500.],
            [500., 500., -100.],
            [0.4, 0.3, 1.],
            [150., 150.],
            1000.,
        ),
        (
            [2500., 2500., 200.],
            [1250., 1250., -500.],
            [0.3, 0.2, 1.],
            [300., 200.],
            1400.,
        ),
    ];
    let expected: [[Reference; 3]; 3] = [
        [
            Reference {
                volume: 42085219.16158319,
                area: 1077745.0603197326,
                center: [304.7330484956883, 307.0995727435391, 59.20596370360304],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 32660441.200813822,
                area: 959999.9999999489,
                center: [297.9549824335436, 296.93247365032386, 50.00000000000104],
                shells: 1,
                euler: 0,
                genus: 1,
            },
            Reference {
                volume: 3339558.7991862632,
                area: 133582.35196745087,
                center: [320.00000000005207, 329.9999999999855, 50.00000000001928],
                shells: 1,
                euler: 2,
                genus: 0,
            },
        ],
        [
            Reference {
                volume: 531171251.8436761,
                area: 4398930.029212158,
                center: [513.3904553201897, 510.0428414901425, 262.93673955210414],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 460485417.13790685,
                area: 4368802.773379485,
                center: [487.9864999089987, 490.9898749317494, 250.0000000000074],
                shells: 1,
                euler: 0,
                genus: 1,
            },
            Reference {
                volume: 39514582.862099856,
                area: 684919.436276319,
                center: [639.9999999999826, 604.9999999999883, 249.99999999996228],
                shells: 1,
                euler: 2,
                genus: 0,
            },
        ],
        [
            Reference {
                volume: 1485257469.1151156,
                area: 16338801.8071163,
                center: [1277.114369940134, 1268.0762466267572, 94.7802865057953],
                shells: 1,
                euler: 2,
                genus: 0,
            },
            Reference {
                volume: 1206702920.4968214,
                area: 14407867.41478056,
                center: [1243.7711434966818, 1245.8474289977903, 100.07136085952067],
                shells: 1,
                euler: 0,
                genus: 1,
            },
            Reference {
                volume: 43297079.503182314,
                area: 774322.9448451969,
                center: [1423.6001462490003, 1365.7334308327033, 98.01115090037786],
                shells: 1,
                euler: 2,
                genus: 0,
            },
        ],
    ];
    for (i, (bx, foot, dir, rr, h)) in cases.into_iter().enumerate() {
        let a = app_box(bx, 1.);
        let b = round(foot, dir, rr, h, 1.);
        let mut volumes = [0.; 3];
        for (k, op) in OPS.into_iter().enumerate() {
            let (r, edge) = result(&a, &b, op);
            reference(&r, expected[i][k], 1.);
            volumes[k] = r.measure().volume_mm3;
            row(
                [
                    "round-cylinder-small",
                    "round-cylinder-large",
                    "round-frustum-large",
                ][i],
                1.,
                op,
                &r,
                edge,
            );
            round_chart_metrics(i, op, &r);
        }
        identities(&a, &b, volumes);
    }
}
