//! Actual legacy AP203/AP214 linked curved geometry fixture, with original source-unit points.
use std::{fmt::Write, path::Path};
use witness_x::{
    graph_lens::{build_graph_slab, EmbeddedGraphSlab},
    nurbs::{Axis, Surface},
    step::{export_graph_slab, StepFile},
};
fn slab(h: f64) -> EmbeddedGraphSlab {
    let a = Axis::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let make = |upper: bool| {
        Surface::new(
            a.clone(),
            a.clone(),
            (0..3)
                .flat_map(|j| {
                    (0..3).map(move |i| {
                        [
                            i as f64,
                            j as f64,
                            [0., 0., 4.][j] / 8. + if upper { h + i as f64 / 8. } else { 0. },
                        ]
                    })
                })
                .collect(),
            vec![1.; 9],
        )
        .unwrap()
    };
    build_graph_slab(&make(false), &make(true), [0, 1, 2], 1e-8).unwrap()
}
// Native source geometry in the declared source length unit; replace
// the AP242 product metadata with actual legacy context/formation/
// definition links and explicit legacy units, not just a schema label.
fn fixture(source: &EmbeddedGraphSlab, ap203: bool) -> (String, u64, u64) {
    let x = export_graph_slab(source).unwrap();
    let rep = x.solid_id + 1;
    let (schema, protocol, year, context, definition, formation) = if ap203 {
        (
            "CONFIG_CONTROL_DESIGN",
            "config_control_design",
            1994,
            "MECHANICAL_CONTEXT",
            "DESIGN_CONTEXT",
            "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('R8','revision',#1004,.MADE.)",
        )
    } else {
        (
            "AUTOMOTIVE_DESIGN",
            "automotive_design",
            2003,
            "PRODUCT_CONTEXT",
            "PRODUCT_DEFINITION_CONTEXT",
            "PRODUCT_DEFINITION_FORMATION('R9','revision',#1004)",
        )
    };
    let mut text = x
        .text
        .lines()
        .filter(|l| {
            if let Some(id) = l
                .strip_prefix('#')
                .and_then(|s| s.split_once('='))
                .and_then(|(n, _)| n.parse::<u64>().ok())
            {
                id <= rep
            } else {
                true
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        .replace("AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF", schema);
    let old = text
        .lines()
        .find(|l| l.starts_with(&format!("#{rep}=")))
        .unwrap()
        .to_owned();
    text = text.replace(
        &old,
        &old.replace(
            &format!("(#{})", x.solid_id),
            &format!("(#{},#1023)", x.solid_id),
        ),
    );
    let mut records=format!(
        "#1001=APPLICATION_CONTEXT('mechanical design');\n         #1002=APPLICATION_PROTOCOL_DEFINITION('international standard','{protocol}',{year},#1001);\n         #1003={context}('part',#1001,'mechanical');\n         #1004=PRODUCT('CURVED-01','Original curved panel','source',(#1003));\n         #1005={formation};\n         #1006={definition}('part definition',#1001,'design');\n         #1007=PRODUCT_DEFINITION('design','',#1005,#1006);\n         #1008=PRODUCT_DEFINITION_SHAPE('','',#1007);\n         #1009=SHAPE_DEFINITION_REPRESENTATION(#1008,#{rep});\n         #1020=CARTESIAN_POINT('',(0.,0.,0.));\n         #1021=DIRECTION('',(0.,0.,1.));\n         #1022=DIRECTION('',(1.,0.,0.));\n         #1023=AXIS2_PLACEMENT_3D('',#1020,#1021,#1022);\n"
    );
    let uncertainty = text
        .lines()
        .find(|l| l.starts_with("#6="))
        .unwrap()
        .to_owned();
    if ap203 {
        text = text.replace(
            "GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3))",
            "GLOBAL_UNIT_ASSIGNED_CONTEXT((#1012,#2,#3))",
        );
        text=text.replace(&uncertainty,"#6=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.00001),#1012,'distance_accuracy_value','');");
        records+="#1010=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n#1011=(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1));\n#1012=(CONVERSION_BASED_UNIT('INCH',#1011) LENGTH_UNIT() NAMED_UNIT(#1010));\n";
    } else {
        text = text.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT(.CENTI.,.METRE.)");
        text=text.replace(&uncertainty,"#6=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.00001),#1,'distance_accuracy_value','');");
    }
    text = text.replace(
        "ENDSEC;\nEND-ISO-10303-21;",
        &format!("{records}ENDSEC;\nEND-ISO-10303-21;"),
    );
    (text, x.solid_id, rep)
}
fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    assert!(args.len() == 3 && args[1] == "--emit");
    let dir = Path::new(&args[2]);
    std::fs::create_dir_all(dir).unwrap();
    let mut manifest =
        "file,profile,scale_mm,volume_min_mm3,volume_max_mm3,analytic_volume_mm3\n".to_string();
    let mut samples = "file,face,station,x,y,z\n".to_string();
    for (ap203, complex) in [(true, true), (true, false), (false, false)] {
        let h = if ap203 { 2. } else { 3. };
        let source = slab(h);
        let (mut text, _, _) = fixture(&source, ap203);
        if ap203 && !complex {
            text = text.replace(
                "#1011=(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1));",
                "#1011=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);",
            );
        }
        let r = StepFile::parse(&text)
            .unwrap()
            .legacy_curved_graph_product(1009, [0, 1, 2])
            .unwrap();
        let scale = if ap203 { 25.4_f64 } else { 10. };
        let exact = (4. * h + 0.5) * scale.powi(3);
        let [lo, hi] = r.solid.volume_bounds_mm3();
        assert!(lo <= exact && exact <= hi);
        let profile = if ap203 {
            if complex {
                "AP203-inch-complex"
            } else {
                "AP203-inch-simple"
            }
        } else {
            "AP214-cm"
        };
        let file = format!("{profile}.stp");
        std::fs::write(dir.join(&file), text).unwrap();
        writeln!(
            manifest,
            "{file},{profile},{scale:.17e},{lo:.17e},{hi:.17e},{exact:.17e}"
        )
        .unwrap();
        for f in source.shell().faces() {
            let s = f.region.surface();
            let [u0, u1] = s.axes().0.domain();
            let [v0, v1] = s.axes().1.domain();
            let stations = std::iter::once([0.5, 0.5]).chain((0..5).flat_map(|i| {
                (0..5).map(move |j| [(i as f64 + 0.37) / 5., (j as f64 + 0.63) / 5.])
            }));
            for (n, [u, v]) in stations.enumerate() {
                // Original raw source supports; independent conversion
                // of all world coordinates with declared length scale.
                let p = s
                    .jet_ordered(u0 + (u1 - u0) * u, v0 + (v1 - v0) * v, 0)
                    .unwrap()[0][0]
                    .map(|q| q * scale);
                writeln!(
                    samples,
                    "{file},{},{n},{:.17e},{:.17e},{:.17e}",
                    f.id, p[0], p[1], p[2]
                )
                .unwrap();
            }
        }
    }
    std::fs::write(dir.join("manifest.csv"), manifest).unwrap();
    std::fs::write(dir.join("samples.csv"), samples).unwrap();
    println!("Emitted three actual linked legacy curved STEP files (AP203 explicit complex/simple inch, AP214 cm), 468 original source-world stations");
}
