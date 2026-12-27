//! WX-K100 EXCHANGE-005: rational native pcurve composition on a nonplanar support.
use std::time::Instant;
use witness_x::step::StepFile;

const FIXTURE:&str="ISO-10303-21;HEADER;FILE_DESCRIPTION(('rational pcurve'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));
#3=CARTESIAN_POINT('',(0.,0.,0.));
#4=CARTESIAN_POINT('',(0.,10.,0.));
#5=CARTESIAN_POINT('',(10.,0.,0.));
#6=CARTESIAN_POINT('',(10.,10.,4.));
#7=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#3,#4),(#5,#6)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);
#8=(GEOMETRIC_REPRESENTATION_CONTEXT(2) REPRESENTATION_CONTEXT('',''));
#9=CARTESIAN_POINT('',(0.,0.));
#10=CARTESIAN_POINT('',(1.,1.));
#11=(BOUNDED_CURVE() B_SPLINE_CURVE(1,(#9,#10),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((2,2),(2.,4.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((0.5,1.)) REPRESENTATION_ITEM(''));
#12=DEFINITIONAL_REPRESENTATION('',(#11),#8);
#13=PCURVE('',#7,#12);
#14=CARTESIAN_POINT('',(5.,5.,0.));
#15=(BOUNDED_CURVE() B_SPLINE_CURVE(2,(#3,#14,#6),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS((3,3),(-3.,5.),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((0.25,0.5,1.)) REPRESENTATION_ITEM(''));
#16=SURFACE_CURVE('',#15,(#13),.CURVE_3D.);
#17=VERTEX_POINT('',#3);
#18=VERTEX_POINT('',#6);
#19=EDGE_CURVE('',#17,#18,#16,.T.);
ENDSEC;END-ISO-10303-21;";

fn main() {
    let mut times = Vec::new();
    let mut max_bound = 0.0_f64;
    let mut max_residual = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for _ in 0..16 {
            let f = StepFile::parse(FIXTURE).unwrap();
            let p = f.nurbs_pcurve(13, 19).unwrap();
            max_bound = max_bound.max(p.position_bound_mm());
            assert!(max_bound <= 1e-8);
            assert_eq!(p.surface_id(), 7);
            assert_eq!(p.edge_id(), 19);
            assert_eq!(p.composition_degree(), 2);
            for i in 0..=32 {
                let t = i as f64 / 32.0;
                let d = 1.0 + t;
                let r = 2.0 * t / d;
                let dr = 2.0 / d.powi(2);
                let d2 = -4.0 / d.powi(3);
                let d3 = 12.0 / d.powi(4);
                let expected = [
                    [10.0 * r, 10.0 * r, 4.0 * r * r],
                    [10.0 * dr, 10.0 * dr, 8.0 * r * dr],
                    [10.0 * d2, 10.0 * d2, 8.0 * (dr * dr + r * d2)],
                    [10.0 * d3, 10.0 * d3, 8.0 * (3.0 * dr * d2 + r * d3)],
                ];
                let actual = p.jet(t, 3).unwrap();
                for (a, b) in actual.iter().zip(expected) {
                    for (&x, y) in a.iter().zip(b) {
                        max_residual = max_residual.max((x - y).abs());
                    }
                }
                assert!(max_residual <= 1e-8);
            }
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-EXCHANGE-005 status=pass imports=16 samples=528 order=3 warmups=3 trials=10");
    println!("max_position_bound_mm={max_bound:.12e} max_analytic_jet_error={max_residual:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} external_cad_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
