//! WX-K100 EXCHANGE-002: elementary support and oriented edge geometry.
use std::time::Instant;
use witness_x::differential::analyze;
use witness_x::step::StepFile;

fn fixture(r: f64) -> String {
    format!("ISO-10303-21;HEADER;FILE_DESCRIPTION(('analytic edge fixture'),'2;1');FILE_NAME('fixture.stp','',(''),(''),'WX','WX','');FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));ENDSEC;DATA;
#1=(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));
#2=GLOBAL_UNIT_ASSIGNED_CONTEXT((#1));
#3=CARTESIAN_POINT('',(0.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#3,$,$);
#5=CYLINDRICAL_SURFACE('',#4,{r:.17E});
#6=CARTESIAN_POINT('',(6.,0.,0.));
#7=CARTESIAN_POINT('',(0.,8.,0.));
#8=VERTEX_POINT('',#3);
#9=VERTEX_POINT('',#6);
#10=VERTEX_POINT('',#7);
#11=DIRECTION('',(1.,0.,0.));
#12=VECTOR('',#11,2.);
#13=LINE('',#3,#12);
#14=DIRECTION('',(-6.,8.,0.));
#15=VECTOR('',#14,10.);
#16=LINE('',#6,#15);
#17=DIRECTION('',(0.,1.,0.));
#18=VECTOR('',#17,8.);
#19=LINE('',#3,#18);
#20=EDGE_CURVE('',#8,#9,#13,.T.);
#21=EDGE_CURVE('',#9,#10,#16,.T.);
#22=EDGE_CURVE('',#8,#10,#19,.T.);
#23=ORIENTED_EDGE('',*,*,#20,.T.);
#24=ORIENTED_EDGE('',*,*,#21,.T.);
#25=ORIENTED_EDGE('',*,*,#22,.F.);
#26=EDGE_LOOP('',(#23,#24,#25));
ENDSEC;END-ISO-10303-21;")
}
fn main() {
    let mut times = Vec::new();
    let mut radial = 0.0_f64;
    let mut curvature = 0.0_f64;
    let mut edge_error = 0.0_f64;
    for trial in 0..13 {
        let start = Instant::now();
        for i in 0..32 {
            let r = 100.0 + i as f64;
            let f = StepFile::parse(&fixture(r)).unwrap();
            let surface = f.analytic_surface(5).unwrap();
            let chain = f.edge_loop(26).unwrap();
            assert_eq!(chain.edges()[2].vertices(), [10, 8]);
            let mut perimeter = 0.0;
            for e in chain.edges() {
                let j = e.jet(0.5, 3).unwrap();
                perimeter += j[1][0].hypot(j[1][1]).hypot(j[1][2]);
                assert_eq!(j[2], [0.0; 3]);
            }
            edge_error = edge_error.max((perimeter - 24.0).abs());
            assert!(edge_error <= 1e-8);
            for k in 0..=32 {
                let u = std::f64::consts::TAU * k as f64 / 32.0;
                let j = surface.jet(u, 15.0, 3).unwrap();
                radial = radial.max((j[0][0][0].hypot(j[0][0][1]) - r).abs());
                let c = analyze(&j).unwrap().principal;
                curvature = curvature.max((c[0] + 1.0 / r).abs()).max(c[1].abs());
                assert_eq!(j[0][0][2], 15.0);
                assert!(radial <= 1e-8 && curvature <= 1e-12);
            }
        }
        if trial >= 3 {
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
    }
    times.sort_by(f64::total_cmp);
    println!("fixture=WX-K100-EXCHANGE-002 status=pass files=32 analytic_samples=1056 oriented_edges=96 warmups=3 trials=10");
    println!("radial_error_mm={radial:.12e} curvature_error={curvature:.12e} perimeter_error_mm={edge_error:.12e}");
    println!(
        "median_ms={:.6} p95_ms={:.6} external_cad_comparison=untested",
        (times[4] + times[5]) * 0.5,
        times[9]
    );
}
