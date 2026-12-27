//! WX-K100 EXCHANGE-006: exact multi-span STEP boundary comparison.
use std::time::Instant;
use witness_x::step::StepFile;

const FIXTURE: &str = r#"ISO-10303-21;HEADER;FILE_DESCRIPTION(('multi-span pcurve'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));
#3=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));
#4=CARTESIAN_POINT('',(0.00000000000000000E+0,0.00000000000000000E+0,0.00000000000000000E+0));
#5=CARTESIAN_POINT('',(0.00000000000000000E+0,2.50000000000000000E+0,0.00000000000000000E+0));
#6=CARTESIAN_POINT('',(0.00000000000000000E+0,7.50000000000000000E+0,0.00000000000000000E+0));
#7=CARTESIAN_POINT('',(0.00000000000000000E+0,1.00000000000000000E+1,0.00000000000000000E+0));
#8=CARTESIAN_POINT('',(2.50000000000000000E+0,0.00000000000000000E+0,0.00000000000000000E+0));
#9=CARTESIAN_POINT('',(2.50000000000000000E+0,2.50000000000000000E+0,2.50000000000000000E-1));
#10=CARTESIAN_POINT('',(2.50000000000000000E+0,7.50000000000000000E+0,7.50000000000000000E-1));
#11=CARTESIAN_POINT('',(2.50000000000000000E+0,1.00000000000000000E+1,1.00000000000000000E+0));
#12=CARTESIAN_POINT('',(7.50000000000000000E+0,0.00000000000000000E+0,0.00000000000000000E+0));
#13=CARTESIAN_POINT('',(7.50000000000000000E+0,2.50000000000000000E+0,7.50000000000000000E-1));
#14=CARTESIAN_POINT('',(7.50000000000000000E+0,7.50000000000000000E+0,2.25000000000000000E+0));
#15=CARTESIAN_POINT('',(7.50000000000000000E+0,1.00000000000000000E+1,3.00000000000000000E+0));
#16=CARTESIAN_POINT('',(1.00000000000000000E+1,0.00000000000000000E+0,0.00000000000000000E+0));
#17=CARTESIAN_POINT('',(1.00000000000000000E+1,2.50000000000000000E+0,1.00000000000000000E+0));
#18=CARTESIAN_POINT('',(1.00000000000000000E+1,7.50000000000000000E+0,3.00000000000000000E+0));
#19=CARTESIAN_POINT('',(1.00000000000000000E+1,1.00000000000000000E+1,4.00000000000000000E+0));
#20=B_SPLINE_SURFACE_WITH_KNOTS('',2,2,((#4,#5,#6,#7),(#8,#9,#10,#11),(#12,#13,#14,#15),(#16,#17,#18,#19)),.UNSPECIFIED.,.F.,.F.,.F.,(3,1,3),(3,1,3),(0.,0.5,1.),(0.,0.5,1.),.UNSPECIFIED.);
#21=CARTESIAN_POINT('',(0.00000000000000000E+0,0.00000000000000000E+0));
#22=CARTESIAN_POINT('',(2.50000000000000000E-1,2.50000000000000000E-1));
#23=CARTESIAN_POINT('',(1.00000000000000000E+0,1.00000000000000000E+0));
#24=B_SPLINE_CURVE_WITH_KNOTS('',1,(#21,#22,#23),.UNSPECIFIED.,.F.,.F.,(2,1,2),(2.,2.5,4.),.UNSPECIFIED.);
#25=DEFINITIONAL_REPRESENTATION('',(#24),#3);
#26=PCURVE('',#20,#25);
#27=CARTESIAN_POINT('',(0.00000000000000000E+0,0.00000000000000000E+0,0.00000000000000000E+0));
#28=CARTESIAN_POINT('',(3.75000000000000000E+0,3.75000000000000000E+0,0.00000000000000000E+0));
#29=CARTESIAN_POINT('',(8.75000000000000000E+0,8.75000000000000000E+0,3.00000000000000000E+0));
#30=CARTESIAN_POINT('',(1.00000000000000000E+1,1.00000000000000000E+1,4.00000000000000000E+0));
#31=B_SPLINE_CURVE_WITH_KNOTS('',2,(#27,#28,#29,#30),.UNSPECIFIED.,.F.,.F.,(3,1,3),(-3.,3.,5.),.UNSPECIFIED.);
#32=SURFACE_CURVE('',#31,(#26),.CURVE_3D.);
#33=VERTEX_POINT('',#27);
#34=VERTEX_POINT('',#30);
#35=EDGE_CURVE('',#33,#34,#32,.T.);
ENDSEC;END-ISO-10303-21;"#;

fn main() {
    let mut times = Vec::new();
    let mut max_bound = 0.0_f64;
    let mut max_error = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for _ in 0..16 {
            let f = StepFile::parse(FIXTURE).unwrap();
            let p = f.nurbs_pcurve(26, 35).unwrap();
            assert_eq!(p.surface_id(), 20);
            assert_eq!(
                p.partitions(),
                &[[0., 0.25], [0.25, 0.5], [0.5, 0.75], [0.75, 1.]]
            );
            assert_eq!(p.composition_degree(), 4);
            max_bound = max_bound.max(p.position_bound_mm());
            assert!(max_bound <= 1e-8);
            for i in 0..=32 {
                let t = i as f64 / 32.0;
                let expected = [
                    [10. * t, 10. * t, 4. * t * t],
                    [10., 10., 8. * t],
                    [0., 0., 8.],
                    [0.; 3],
                ];
                let actual = p.jet(t, 3).unwrap();
                for (a, b) in actual.iter().zip(expected) {
                    for (&x, y) in a.iter().zip(b) {
                        max_error = max_error.max((x - y).abs());
                    }
                }
                assert!(max_error <= 1e-8);
            }
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-EXCHANGE-006 status=pass imports=16 samples=528 intervals=64 order=3 warmups=3 trials=10");
    println!("max_position_bound_mm={max_bound:.12e} max_analytic_jet_error={max_error:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} external_cad_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
