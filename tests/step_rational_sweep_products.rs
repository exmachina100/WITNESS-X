use witness_x::{
    graph_lens::{sweep_native_rational_section, NativeRationalSweepSpec, SweepOrientation},
    nurbs::{Axis, IsoCurve},
    step::{export_rational_sweep_sheet_products, Schema, StepFile, SweepSheetProductSpec},
};
#[test]
fn actual_rational_sweep_open_sheet_product_roundtrip_and_refusal() {
    let c = IsoCurve::new(
        Axis::new(2, vec![-3., -3., -3., 7., 7., 7.]).unwrap(),
        vec![[3., 0., 2.], [3., 3., 2.], [0., 3., 2.]],
        vec![0.5, 0.5, 1.],
    )
    .unwrap();
    let r = IsoCurve::new(
        Axis::new(3, vec![4., 4., 4., 4., 9., 9., 9., 9.]).unwrap(),
        vec![[4., 2., 5.], [5., -3., 3.], [2., 0., 0.], [1., -2., -1.]],
        vec![1., 0.75, 0.5, 1.],
    )
    .unwrap();
    let q = sweep_native_rational_section(
        &c,
        &r,
        NativeRationalSweepSpec {
            orientation: SweepOrientation::FixedFrameTranslation,
            rail_gauge_axis: 2,
            rail_gauge_sign: -1,
            section_projection: [-1, 1, 0],
            position_tolerance_mm: 1e-8,
            first_jet_tolerance_mm_per_native_parameter: 1e-8,
            second_jet_tolerance_mm_per_native_parameter_squared: 1e-8,
        },
    )
    .unwrap();
    let spec = [SweepSheetProductSpec {
        identifier: "WX-Q",
        sweep: &q,
    }];
    for schema in [Schema::Ap242, Schema::Ap214] {
        let ex = export_rational_sweep_sheet_products(&spec, schema).unwrap();
        let p = StepFile::parse(&ex.text)
            .unwrap()
            .rational_sweep_sheet_products()
            .unwrap();
        assert_eq!(p.len(), 1);
        assert_eq!(p[0].sweep.region.surface(), q.region.surface());
        assert_eq!(
            p[0].sweep.boundaries.start_section,
            q.boundaries.start_section
        );
        assert_eq!(
            p[0].sweep.boundaries.rail_at_section_start,
            q.boundaries.rail_at_section_start
        );
        assert!(!p[0].shell.is_closed());
        assert_eq!(p[0].shell.boundary_cycles().len(), 1);
        for i in 0..31 {
            let u = -3. + 10. * i as f64 / 30.;
            for j in 0..17 {
                let v = 4. + 5. * j as f64 / 16.;
                assert_eq!(
                    p[0].sweep.region.surface().jet_ordered(u, v, 2).unwrap(),
                    q.region.surface().jet_ordered(u, v, 2).unwrap()
                );
            }
        }
        let hidden = ex.text.replace(
            "ENDSEC;\nEND-ISO-10303-21;",
            "#99999=CARTESIAN_POINT('',(1.,2.,3.));\nENDSEC;\nEND-ISO-10303-21;",
        );
        assert!(StepFile::parse(&hidden)
            .unwrap()
            .rational_sweep_sheet_products()
            .is_err());
        let changed = ex.text.replacen("OPEN_SHELL", "CLOSED_SHELL", 1);
        assert!(StepFile::parse(&changed)
            .unwrap()
            .rational_sweep_sheet_products()
            .is_err());
        let wrong_units = ex
            .text
            .replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT(.CENTI.,.METRE.)");
        assert!(StepFile::parse(&wrong_units)
            .unwrap()
            .rational_sweep_sheet_products()
            .is_err());
    }
    assert!(export_rational_sweep_sheet_products(&spec, Schema::Ap203).is_err());
    assert!(export_rational_sweep_sheet_products(
        &[
            SweepSheetProductSpec {
                identifier: "WX-Q",
                sweep: &q
            },
            SweepSheetProductSpec {
                identifier: "WX-Q",
                sweep: &q
            },
        ],
        Schema::Ap242
    )
    .is_err());
}
