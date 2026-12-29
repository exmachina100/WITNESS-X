use witness_x::{
    graph_lens::{build_graph_slab, EmbeddedGraphSlab},
    mass_properties::{
        graph_slab_mass_properties, orthogonal_mass_properties, MassPropertiesError,
        MassPropertiesOptions,
    },
    nurbs::{Axis, Surface},
    orthogonal::{BooleanOp, Box3, OrthogonalSolid},
    refine::{reparameterize, UvAffineMap},
};
fn slab(axes: [usize; 3], shift: [f64; 3], reverse: bool) -> EmbeddedGraphSlab {
    let axis = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let make = |top: bool| {
        let p = (0..3)
            .flat_map(|j| {
                (0..3).map(move |i| {
                    let mut p = shift;
                    p[axes[0]] += i as f64 - 1.;
                    p[axes[1]] += 2. * (j as f64 - 1.);
                    if top {
                        p[axes[2]] += 2. + [1., -1., 1.][i];
                    }
                    p
                })
            })
            .collect();
        let s = Surface::new(axis.clone(), axis.clone(), p, vec![1.; 9]).unwrap();
        if reverse {
            reparameterize(
                &s,
                &UvAffineMap::new([[0., 1.]; 2], [[2., 6.], [-4., 4.]], false, [true, false])
                    .unwrap(),
            )
            .unwrap()
        } else {
            s
        }
    };
    build_graph_slab(&make(false), &make(true), axes, 1e-8).unwrap()
}
#[test]
fn curved_graph_slab_analytic_mass_and_true_area_bounds() {
    let volume = 56. / 3.;
    let cz = 83. / 70.;
    let sx = 104. / 15.;
    let sy = 224. / 9.;
    let sz = 3736. / 105. - volume * cz * cz;
    let inertia = [sy + sz, sx + sz, sx + sy];
    let area = 8. + 24. + 28. / 3. + 4. * (5.0_f64.sqrt() + 2.0_f64.asinh() / 2.);
    for (axes, shift, reverse) in [
        ([0, 1, 2], [0., 0., 0.], false),
        ([1, 0, 2], [10., -7., 3.], true),
    ] {
        let slab = slab(axes, shift, reverse);
        let report = graph_slab_mass_properties(&slab, MassPropertiesOptions::default()).unwrap();
        assert!(report.volume_mm3.contains(volume));
        assert!(report.volume_mm3.width() < 1e-8);
        assert!(report.area_mm2.contains(area));
        assert!(report.area_mm2.width() <= MassPropertiesOptions::default().area_width_mm2);
        for k in 0..3 {
            let expected = shift[axes[k]] + if k == 2 { cz } else { 0. };
            assert!(report.centroid_mm[axes[k]].contains(expected), "{report:?}");
            assert!(report.centroid_mm[axes[k]].width() < 1e-8);
            assert!(
                report.central_inertia_mm5[axes[k]][axes[k]].contains(inertia[k]),
                "{k} {report:?}"
            );
            assert!(report.central_inertia_mm5[axes[k]][axes[k]].width() < 1e-6);
        }
        for (i, row) in report.central_inertia_mm5.iter().enumerate() {
            for (j, bound) in row.iter().enumerate() {
                if i != j {
                    assert!(bound.contains(0.));
                }
            }
        }
        println!(
            "reversed={reverse} volume={:?} area={:?} centroid={:?} inertia={:?} depth={}",
            report.volume_mm3,
            report.area_mm2,
            report.centroid_mm,
            report.central_inertia_mm5,
            report.area_subdivision_depth
        );
    }
    let too_strict = MassPropertiesOptions {
        area_width_mm2: 1e-14,
        max_area_subdivision_depth: 0,
    };
    assert!(matches!(
        graph_slab_mass_properties(&slab([0, 1, 2], [0.; 3], false), too_strict),
        Err(MassPropertiesError::AreaTolerance { .. })
    ));
}
fn cube(min: [f64; 3], max: [f64; 3]) -> OrthogonalSolid {
    OrthogonalSolid::from_boxes(&[Box3::new(min, max).unwrap()]).unwrap()
}
#[test]
fn actual_orthogonal_cavity_and_disconnected_body_mass() {
    let outer = cube([0., 0., 0.], [4., 6., 8.]);
    let cavity = cube([1., 2., 3.], [3., 4., 5.]);
    let solid = outer.boolean(&cavity, BooleanOp::Difference).unwrap();
    let report = orthogonal_mass_properties(&solid, MassPropertiesOptions::default()).unwrap();
    assert_eq!((solid.body_count(), solid.shell_count()), (1, 2));
    assert!(report.volume_mm3.contains(184.));
    assert!(report.area_mm2.contains(232.));
    for (k, c) in [2., 3., 4.].into_iter().enumerate() {
        assert!(report.centroid_mm[k].contains(c));
    }
    for (k, expected) in [(36. + 64.), (16. + 64.), (16. + 36.)]
        .into_iter()
        .enumerate()
    {
        let i = 192. * expected / 12. - 8. * 8. / 12.;
        assert!(report.central_inertia_mm5[k][k].contains(i));
    }
    let disconnected = OrthogonalSolid::from_boxes(&[
        Box3::new([-3., -1., -1.], [-1., 1., 1.]).unwrap(),
        Box3::new([1., -1., -1.], [3., 1., 1.]).unwrap(),
    ])
    .unwrap();
    let multi =
        orthogonal_mass_properties(&disconnected, MassPropertiesOptions::default()).unwrap();
    assert_eq!(disconnected.body_count(), 2);
    assert!(multi.volume_mm3.contains(16.) && multi.area_mm2.contains(48.));
    assert!(multi.centroid_mm.iter().all(|c| c.contains(0.)));
    assert!(multi.central_inertia_mm5[0][0].contains(16. * 8. / 12.));
    assert!(multi.central_inertia_mm5[1][1].contains(16. * 8. / 12. + 16. * 4.));
    assert!(multi.central_inertia_mm5[2][2].contains(16. * 8. / 12. + 16. * 4.));
    println!(
        "cavity volume={:?} area={:?} centroid={:?} inertia={:?}",
        report.volume_mm3, report.area_mm2, report.centroid_mm, report.central_inertia_mm5
    );
    assert_eq!(
        orthogonal_mass_properties(
            &OrthogonalSolid::from_boxes(&[]).unwrap(),
            MassPropertiesOptions::default()
        ),
        Err(MassPropertiesError::InvalidInput)
    );
}
