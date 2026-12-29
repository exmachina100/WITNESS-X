use witness_x::{
    graph_lens::{partition_two_circle_graphs, GraphCircleFootprint, GraphTwoCircleSpec},
    iges::{export_iges_two_circle_trim_pair, import_iges, import_iges_two_circle_trim_pair},
    nurbs::{Axis, Surface},
    trim::TrimLocation,
};
const RADIUS: f64 = 15. / 4.;
const SCALE: f64 = 36. / 16777216.;
fn specification(c: f64) -> GraphTwoCircleSpec {
    GraphTwoCircleSpec {
        circles: [
            GraphCircleFootprint {
                center: [-c, 0.],
                radius_mm: RADIUS,
            },
            GraphCircleFootprint {
                center: [c, 0.],
                radius_mm: RADIUS,
            },
        ],
        height_factor_per_mm3: SCALE,
    }
}
fn axis([a, b]: [f64; 2]) -> Axis {
    Axis::new(4, [vec![a; 5], vec![b; 5]].concat()).unwrap()
}
fn pair(center: f64, perturb: f64) -> (Surface, Surface) {
    let square3 = [768., 0., -256., 0., 768.];
    let fourth = [65536., -65536., 65536., -65536., 65536.];
    let k = center * center - RADIUS * RADIUS;
    let make = |second: bool| {
        let mut p = Vec::new();
        for j in 0..5 {
            for i in 0..5 {
                let nine_product = 9. * (fourth[i] + fourth[j])
                    + 2. * square3[i] * square3[j]
                    + 3. * (2. * k - 4. * center * center) * square3[i]
                    + 6. * k * square3[j]
                    + 9. * k * k;
                let diff = nine_product * 4. / 16777216.;
                let base = 0.03125 * (i * j) as f64 + 0.0625 * ((i * 7 + j * 3) % 5) as f64;
                let z = if second {
                    base - diff + if i == 1 && j == 1 { perturb } else { 0. }
                } else {
                    base
                };
                p.push([-16. + 8. * i as f64, -16. + 8. * j as f64, z]);
            }
        }
        let (u, v) = if second {
            (axis([20., 36.]), axis([-8., 0.]))
        } else {
            (axis([-16., 16.]), axis([-16., 16.]))
        };
        Surface::new(u, v, p, vec![1.; 25]).unwrap()
    };
    (make(false), make(true))
}
#[test]
fn original_two_circle_trim_pair_iges_exact_reconstruction() {
    let spec = specification(8.);
    let (a, b) = pair(8., 0.);
    let original = partition_two_circle_graphs(&a, &b, spec, 1e-5).unwrap();
    let text =
        export_iges_two_circle_trim_pair(&a, &b, spec).expect("actual native C16 trim pair export");
    let parsed = import_iges_two_circle_trim_pair(&text, spec).unwrap();
    assert_eq!(parsed.partition, original);
    assert_eq!(parsed.independent_samples, 1056);
    assert!(parsed.max_composed_bound_mm <= 1e-8 && parsed.max_sample_gap_mm <= 1e-8);
    assert_ne!(parsed.root_ids[0], parsed.root_ids[1]);
    for (r, centers) in [
        (&parsed.partition.a.outside, [[-8., 0.], [8., 0.]]),
        (&parsed.partition.b.outside, [[24., -4.], [32., -4.]]),
    ] {
        assert_eq!(r.loops().len(), 3);
        for p in centers {
            assert_eq!(r.classify(p).unwrap(), TrimLocation::Outside);
        }
    }
    assert!(import_iges(&text).is_err()); // no bare-support leakage
    let wrong = text.replace("2HMM", "2HIN");
    assert!(import_iges_two_circle_trim_pair(&wrong, spec).is_err());
    let mut lines: Vec<_> = text.lines().map(str::to_string).collect();
    let param = lines
        .iter_mut()
        .find(|l| l.as_bytes()[72] == b'P' && l.starts_with("142,"))
        .unwrap();
    param.replace_range(4..5, "1"); // creation flag no longer intersection
    assert!(import_iges_two_circle_trim_pair(&(lines.join("\n") + "\n"), spec).is_err());
    assert!(import_iges_two_circle_trim_pair(&text, specification(7.)).is_err());
    assert!(export_iges_two_circle_trim_pair(&a, &pair(8., 0.125).1, spec).is_err());
    println!(
        "IGES C16 native composed bound {:.12e} independent {} max gap {:.12e}",
        parsed.max_composed_bound_mm, parsed.independent_samples, parsed.max_sample_gap_mm
    );
}
