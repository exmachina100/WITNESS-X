use witness_x::{
    graph_lens::{build_graph_slab, EmbeddedGraphSlab},
    nurbs::{Axis, Surface},
    step::{export_graph_slab, LegacyFormationSource, Schema, StepFile},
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
#[test]
fn actual_legacy_product_curved_native_source_and_world_units() {
    for ap203 in [true, false] {
        let source = slab(if ap203 { 2. } else { 3. });
        let (text, solid_id, rep) = fixture(&source, ap203);
        let f = StepFile::parse(&text).unwrap();
        let r = f.legacy_curved_graph_product(1009, [0, 1, 2]).unwrap();
        assert_eq!(
            r.identity.schema,
            if ap203 { Schema::Ap203 } else { Schema::Ap214 }
        );
        assert_eq!(
            (
                r.identity.link_id,
                r.identity.product_id,
                r.identity.formation_id,
                r.identity.product_definition_id,
                r.identity.product_definition_shape_id,
                r.identity.representation_id,
                r.identity.context_id,
                r.identity.length_unit_id,
                r.identity.solid_id,
                r.identity.protocol_id
            ),
            (
                1009,
                1004,
                1005,
                1007,
                1008,
                rep,
                4,
                if ap203 { 1012 } else { 1 },
                solid_id,
                1002
            )
        );
        assert_eq!(r.identity.placement_ids, [1023]);
        assert_eq!(r.identity.product_identifier, "CURVED-01");
        assert_eq!(
            r.identity.formation_source,
            if ap203 {
                Some(LegacyFormationSource::Made)
            } else {
                None
            }
        );
        let scale = if ap203 { 25.4 } else { 10. };
        assert_eq!(r.identity.length_scale_mm, scale);
        assert!((r.identity.uncertainty_mm.unwrap() - 1e-5 * scale).abs() < 1e-15);
        assert!(r.solid.enclosure_verified());
        assert_eq!(
            (
                r.faces.len(),
                r.edges.len(),
                r.vertices.len(),
                r.pcurves.len()
            ),
            (6, 12, 8, 24)
        );
        let exact = if ap203 { 8.5 } else { 12.5 } * scale.powi(3);
        let [lo, hi] = r.solid.volume_bounds_mm3();
        assert!(lo <= exact && exact <= hi);
        let mut gap = 0.0_f64;
        for orig in source.shell().faces() {
            let target = r
                .solid
                .shell()
                .faces()
                .iter()
                .find(|q| q.id == orig.id)
                .unwrap();
            assert_eq!(orig.region.loops(), target.region.loops());
            assert_eq!(orig.arcs, target.arcs);
            assert_eq!(
                target.region.surface(),
                f.nurbs_face(r.faces[&orig.id]).unwrap().surface()
            );
            let s = orig.region.surface();
            let [ul, uh] = s.axes().0.domain();
            let [vl, vh] = s.axes().1.domain();
            for j in 0..17 {
                let u = ul + (uh - ul) * (j as f64 + 0.31) / 17.;
                let v = vl + (vh - vl) * (j as f64 + 0.67) / 17.;
                let p = s.jet_ordered(u, v, 0).unwrap()[0][0].map(|p| p * scale);
                let q = target.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                gap = gap.max(
                    p.into_iter()
                        .zip(q)
                        .fold(0.0_f64, |m, (p, q)| m.hypot(p - q)),
                );
            }
        }
        assert!(gap < 1e-10);
        assert!(f.legacy_product_brep(1009).is_err());
        if ap203 {
            let simple = text.replace(
                "#1011=(LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1));",
                "#1011=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);",
            );
            assert_ne!(simple, text);
            let s = StepFile::parse(&simple)
                .unwrap()
                .legacy_curved_graph_product(1009, [0, 1, 2])
                .unwrap();
            assert_eq!(s, r);
        }

        println!("LEGACY CURVED {:?}: volume analytic {exact:e} bound width {:e}, source-world gap {gap:e}",r.identity.schema,hi-lo);
    }
}
#[test]
fn legacy_curved_wrong_product_context_and_original_edge_refuse() {
    let (text, solid, _) = fixture(&slab(2.), true);
    for (old, new) in [
        ("'config_control_design',1994", "'automotive_design',2003"),
        (
            "DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)",
            "DIMENSIONAL_EXPONENTS(0.,1.,0.,0.,0.,0.,0.)",
        ),
        (
            "#1020=CARTESIAN_POINT('',(0.,0.,0.));",
            "#1020=CARTESIAN_POINT('',(1.,0.,0.));",
        ),
    ] {
        assert_ne!(old, new);
        let changed = text.replace(old, new);
        assert_ne!(changed, text);
        assert!(StepFile::parse(&changed)
            .unwrap()
            .legacy_curved_graph_product(1009, [0, 1, 2])
            .is_err());
    }
    let dupe = text.replace(
        "#1020=CARTESIAN_POINT",
        &format!(
            "#1030=SHAPE_DEFINITION_REPRESENTATION(#1008,#{});\n#1020=CARTESIAN_POINT",
            solid + 1
        ),
    );
    assert!(StepFile::parse(&dupe)
        .unwrap()
        .legacy_curved_graph_product(1009, [0, 1, 2])
        .is_err());
    let f = StepFile::parse(&text).unwrap();
    let r = f.legacy_curved_graph_product(1009, [0, 1, 2]).unwrap();
    let line = |id: u64| {
        text.lines()
            .find(|l| l.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let edge = f.edge(r.edges[&14]).unwrap();
    let geom = line(edge.curve_id())
        .split_once('=')
        .unwrap()
        .1
        .split_once('#')
        .unwrap()
        .1
        .split(',')
        .next()
        .unwrap()
        .parse::<u64>()
        .unwrap();
    let points = line(geom)
        .split_once("(#")
        .unwrap()
        .1
        .split(')')
        .next()
        .unwrap();
    let p = points
        .split(',')
        .nth(1)
        .unwrap()
        .trim_start_matches('#')
        .parse::<u64>()
        .unwrap();
    let old = line(p);
    let xyz = old
        .split_once("('',(")
        .unwrap()
        .1
        .split(')')
        .next()
        .unwrap();
    let mut coords = xyz.split(',').map(str::to_owned).collect::<Vec<_>>();
    coords[2] = format!("{:.17E}", coords[2].parse::<f64>().unwrap() + 2e-10 / 25.4);
    let damaged =
        StepFile::parse(&text.replace(old, &old.replace(xyz, &coords.join(",")))).unwrap();
    assert!(damaged.topological_shell(solid - 1).is_ok());
    assert!(damaged
        .legacy_curved_graph_product(1009, [0, 1, 2])
        .is_err());
}
