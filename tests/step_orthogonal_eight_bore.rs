//! Exact successor to C39's original eight-bore source; no smaller substitute.
use witness_x::{
    orthogonal::{BooleanOp, Box3, OrthogonalSolid, PointLocation},
    step::{export_orthogonal, StepError, StepFile},
};

fn original(holes: usize) -> OrthogonalSolid {
    // Same source geometry and one Difference as examples/wx_k100_scaling.rs.
    let length = 4. * holes as f64 + 1.;
    let blank =
        OrthogonalSolid::from_boxes(&[Box3::new([0., 0., 0.], [length, 4., 4.]).unwrap()]).unwrap();
    let tools = (0..holes)
        .map(|i| {
            let x = 4. * i as f64 + 1.;
            Box3::new([x, 1., -1.], [x + 2., 3., 5.]).unwrap()
        })
        .collect::<Vec<_>>();
    let tools = OrthogonalSolid::from_boxes(&tools).unwrap();
    assert_eq!(tools.body_count(), holes);
    blank
        .boolean(&tools, BooleanOp::Difference)
        .unwrap()
        .compact()
        .unwrap()
}

fn check_original(s: &OrthogonalSolid, holes: usize) {
    let length = 4. * holes as f64 + 1.;
    assert!((s.volume_mm3() - (16. * length - 16. * holes as f64)).abs() <= 1e-8);
    assert!((s.area_mm2() - (16. * length + 32. + 24. * holes as f64)).abs() <= 1e-8);
    assert_eq!((s.body_count(), s.shell_count()), (1, 1));
    let t = s.topology().unwrap();
    assert_eq!(t.shells[0].genus, holes);
    assert_eq!(t.shells[0].euler_characteristic, 2 - 2 * holes as isize);
    assert_eq!(t.edges.len(), 2 * t.faces.len());
    for i in 0..holes {
        let x = 4. * i as f64;
        for (p, expected) in [
            ([x + 2., 2., 2.], PointLocation::Outside),
            ([x + 0.5, 2., 2.], PointLocation::Inside),
            ([x + 2., 0.5, 2.], PointLocation::Inside),
            ([x + 1., 2., 2.], PointLocation::Boundary),
        ] {
            assert_eq!(s.classify(p).unwrap(), expected);
        }
    }
    assert_eq!(s.classify([-0.5, 2., 2.]).unwrap(), PointLocation::Outside);
}

fn eight_step() -> String {
    let source = original(8);
    check_original(&source, 8);
    let t = source.topology().unwrap();
    assert!(t.faces.len() > 128, "test must retain oversized C39 source");
    eprintln!(
        "C39 original: {}F {}E {}V, V={} mm3, A={} mm2, genus={}",
        t.faces.len(),
        t.edges.len(),
        t.vertices.len(),
        source.volume_mm3(),
        source.area_mm2(),
        t.shells[0].genus
    );
    let text = export_orthogonal(&source)
        .expect("original C39 eight-bore source must export, not be replaced");
    assert_eq!(
        text.as_bytes(),
        include_bytes!("../fixtures/orthogonal_eight_bore_successor/c39-eight-bore.stp")
    );
    text
}

fn parse_solid(text: &str) -> (StepFile, u64) {
    let file = StepFile::parse(text).unwrap();
    assert_eq!(file.solid_ids().len(), 1);
    let id = file.solid_ids()[0];
    (file, id)
}

fn replace_record(text: &str, kind: &str, edit: impl FnOnce(&str) -> String) -> String {
    let line = text
        .lines()
        .find(|l| l.contains(kind))
        .expect("original record");
    text.replacen(line, &edit(line), 1)
}

fn alter_refs(record: &str, edit: impl FnOnce(&mut Vec<String>)) -> String {
    let (prefix, rest) = record.split_once("('',(").unwrap();
    let (list, suffix) = rest.split_once(')').unwrap();
    let mut refs = list.split(',').map(str::to_owned).collect::<Vec<_>>();
    edit(&mut refs);
    format!("{prefix}('',({}){suffix}", refs.join(","))
}

#[test]
fn original_c39_eight_bore_roundtrip() {
    let text = eight_step();
    let (f, id) = parse_solid(&text);
    let source = original(8);
    let rebuilt = f
        .solid(id)
        .expect("large exact orthogonal closed shell must be admitted");
    assert_eq!(rebuilt, source);
    check_original(&rebuilt, 8);
    assert_eq!(export_orthogonal(&rebuilt).unwrap(), text);
    assert_eq!(export_orthogonal(&source).unwrap(), text);
    assert_eq!(f.shell_ids().len(), 1);
    // Existing generic and mixed profiles stay capped at 128.
    assert!(f.shell(f.shell_ids()[0]).is_err());
    assert!(f.topological_shell(f.shell_ids()[0]).is_err());
    if let Some(dir) = std::env::var_os("WITNESS_X_EIGHT_BORE_EVIDENCE_DIR") {
        let dir = std::path::PathBuf::from(dir);
        std::fs::create_dir_all(&dir).unwrap();
        // Keep the actual original native face inventory separate from the
        // generated exchange bytes; the independent oracle compares each
        // complete original planar rectangle, not a sampling proxy.
        let t = source.topology().unwrap();
        let quads = t
            .faces
            .iter()
            .map(|f| f.map(|i| t.vertices[i]))
            .collect::<Vec<_>>();
        let source_json = format!("{{\"holes\":8,\"faces\":{},\"edges\":{},\"vertices\":{},\"genus\":{},\"volume_mm3\":{},\"area_mm2\":{},\"quads\":{:?}}}\n", t.faces.len(), t.edges.len(), t.vertices.len(), t.shells[0].genus, source.volume_mm3(), source.area_mm2(), quads);
        std::fs::write(dir.join("original-native-geometry.json"), source_json).unwrap();
        std::fs::write(dir.join("c39-eight-bore.stp"), text).unwrap();
    }
}

#[test]
fn oversized_duplicate_missing_and_bad_loop_refused() {
    let text = eight_step();
    let duplicate = replace_record(&text, "=CLOSED_SHELL", |l| {
        alter_refs(l, |v| v[1] = v[0].clone())
    });
    let missing = replace_record(&text, "=CLOSED_SHELL", |l| {
        alter_refs(l, |v| {
            v.pop();
        })
    });
    let bad_loop = replace_record(&text, "=EDGE_LOOP", |l| {
        alter_refs(l, |v| v.push(v[0].clone()))
    });
    let reversed = replace_record(&text, "=ORIENTED_EDGE", |l| {
        if l.ends_with(".T.);") {
            l.replace(".T.);", ".F.);")
        } else {
            l.replace(".F.);", ".T.);")
        }
    });
    assert_ne!(reversed, text);
    for candidate in [duplicate, missing, bad_loop, reversed] {
        let (f, id) = parse_solid(&candidate);
        assert!(f.solid(id).is_err(), "malformed large source must refuse");
    }
}

#[test]
fn oversized_bound_and_void_profile_refused() {
    let text = eight_step();
    let over = replace_record(&text, "=CLOSED_SHELL", |l| {
        alter_refs(l, |v| v.resize(2049, v[0].clone()))
    });
    let (f, id) = parse_solid(&over);
    assert!(
        matches!(f.solid(id), Err(StepError::Limit)),
        "closed-quad budget preflight must refuse before repeated face traversal"
    );
    // A BREP_WITH_VOIDS record must not route its oversized outer shell
    // through the new no-void admission. Existing generic cap stays intact.
    let parsed_void = replace_record(&text, "=MANIFOLD_SOLID_BREP", |l| {
        let (prefix, tail) = l.split_once("=MANIFOLD_SOLID_BREP('',").unwrap();
        let sid = tail.strip_suffix(");").unwrap();
        format!("{prefix}=BREP_WITH_VOIDS('',{sid},(#999999));\n#999999=ORIENTED_CLOSED_SHELL('',*,{sid},.F.);")
    });
    let (f, id) = parse_solid(&parsed_void);
    assert!(f.solid(id).is_err());
    let original = original(8);
    let cavity =
        OrthogonalSolid::from_boxes(&[Box3::new([0.25, 1., 1.], [0.75, 3., 3.]).unwrap()]).unwrap();
    let with_void = original.boolean(&cavity, BooleanOp::Difference).unwrap();
    let t = with_void.topology().unwrap();
    assert_eq!(t.shells.len(), 2);
    assert!(t.shells.iter().any(|s| s.faces.len() > 128));
    assert!(matches!(
        export_orthogonal(&with_void),
        Err(StepError::Limit)
    ));
}

#[test]
fn oversized_entity_work_budget_refused() {
    let text = eight_step();
    // Keep the actual valid source geometry unchanged, but attach unrelated
    // legal records to exceed the derived F*entity-count work budget without
    // exceeding the global parser's 100k entities / 16MiB limits.
    let mut extra = String::new();
    use std::fmt::Write as _;
    for i in 0..82_000_u64 {
        writeln!(
            &mut extra,
            "#{}=APPLICATION_CONTEXT('unrelated');",
            1_000_000 + i
        )
        .unwrap();
    }
    let text = text.replacen(
        "ENDSEC;\nEND-ISO-10303-21;",
        &format!("{extra}ENDSEC;\nEND-ISO-10303-21;"),
        1,
    );
    let (file, id) = parse_solid(&text);
    assert!(matches!(file.solid(id), Err(StepError::Limit)));
}

// Independent raw valid rectangular box with 35 distinct X coordinates.
// The native grid builder intentionally cannot construct that profile;
// produce genuine reciprocal STEP quads without bypassing its admission.
fn oversized_grid_step() -> String {
    use std::collections::BTreeMap;
    use std::fmt::Write as _;
    type P = [i32; 3];
    struct W {
        text: String,
        id: usize,
    }
    impl W {
        fn add(&mut self, record: String) -> usize {
            self.id += 1;
            writeln!(&mut self.text, "#{}={record};", self.id).unwrap();
            self.id
        }
        fn triplet(&mut self, kind: &str, p: P) -> usize {
            self.add(format!("{kind}('',({},{},{}))", p[0], p[1], p[2]))
        }
    }
    fn d(a: P, b: P) -> P {
        std::array::from_fn(|i| b[i] - a[i])
    }
    let source = eight_step();
    let prefix = source.split_once("#5=").unwrap().0;
    let mut w = W {
        text: prefix.to_owned(),
        id: 4,
    };
    let mut quads = vec![
        [[0, 0, 0], [0, 0, 1], [0, 1, 1], [0, 1, 0]],
        [[34, 0, 0], [34, 1, 0], [34, 1, 1], [34, 0, 1]],
    ];
    for i in 0..34 {
        let j = i + 1;
        quads.extend([
            [[i, 0, 0], [j, 0, 0], [j, 0, 1], [i, 0, 1]],
            [[i, 1, 0], [i, 1, 1], [j, 1, 1], [j, 1, 0]],
            [[i, 0, 0], [i, 1, 0], [j, 1, 0], [j, 0, 0]],
            [[i, 0, 1], [j, 0, 1], [j, 1, 1], [i, 1, 1]],
        ]);
    }
    let mut vertices = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut faces = Vec::new();
    for q in quads {
        for p in q {
            vertices.entry(p).or_insert_with(|| {
                let point = w.triplet("CARTESIAN_POINT", p);
                let v = w.add(format!("VERTEX_POINT('',#{point})"));
                (point, v)
            });
        }
        let a = d(q[0], q[1]);
        let b = d(q[0], q[3]);
        let n = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        let norm = w.triplet("DIRECTION", n);
        let axis = w.triplet("DIRECTION", a);
        let place = w.add(format!(
            "AXIS2_PLACEMENT_3D('',#{},#{norm},#{axis})",
            vertices[&q[0]].0
        ));
        let plane = w.add(format!("PLANE('',#{place})"));
        let mut oriented = Vec::new();
        for (a, b) in q.into_iter().zip(q.into_iter().cycle().skip(1)) {
            let (lo, hi) = (a.min(b), a.max(b));
            let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                let dir = w.triplet("DIRECTION", d(lo, hi));
                let v = w.add(format!("VECTOR('',#{dir},1.)"));
                let line = w.add(format!("LINE('',#{},#{v})", vertices[&lo].0));
                w.add(format!(
                    "EDGE_CURVE('',#{},#{},#{line},.T.)",
                    vertices[&lo].1, vertices[&hi].1
                ))
            });
            let o = w.add(format!(
                "ORIENTED_EDGE('',*,*,#{edge},.{}.)",
                if a == lo { "T" } else { "F" }
            ));
            oriented.push(format!("#{o}"));
        }
        let l = w.add(format!("EDGE_LOOP('',({}))", oriented.join(",")));
        let b = w.add(format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        let f = w.add(format!("ADVANCED_FACE('',(#{b}),#{plane},.T.)"));
        faces.push(format!("#{f}"));
    }
    assert_eq!((faces.len(), edges.len(), vertices.len()), (138, 276, 140));
    let shell = w.add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
    let id = w.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let rep = w.add(format!("ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{id}),#4)"));
    let app = w.add("APPLICATION_CONTEXT('managed model based 3d engineering')".into());
    w.add(format!("APPLICATION_PROTOCOL_DEFINITION('international standard','ap242_managed_model_based_3d_engineering',2014,#{app})"));
    let pc = w.add(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
    let p = w.add(format!(
        "PRODUCT('GRID-BOUND','Exact over-grid rectangle','',(#{pc}))"
    ));
    let pf = w.add(format!("PRODUCT_DEFINITION_FORMATION('1','',#{p})"));
    let dc = w.add(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
    ));
    let pd = w.add(format!("PRODUCT_DEFINITION('design','',#{pf},#{dc})"));
    let ds = w.add(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
    w.add(format!("SHAPE_DEFINITION_REPRESENTATION(#{ds},#{rep})"));
    w.text.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    w.text
}

#[test]
fn over_native_grid_cut_limit_refused() {
    let text = oversized_grid_step();
    assert_eq!(
        text.as_bytes(),
        include_bytes!("../fixtures/orthogonal_eight_bore_successor/valid-over-grid-refused.stp")
    );
    let (f, id) = parse_solid(&text);
    assert!(matches!(f.solid(id), Err(StepError::Limit)));
    if let Some(dir) = std::env::var_os("WITNESS_X_EIGHT_BORE_EVIDENCE_DIR") {
        let dir = std::path::PathBuf::from(dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("valid-over-grid-refused.stp"), text).unwrap();
    }
}

#[test]
fn new_large_product_hierarchy_and_units_refuse_malformed_sources() {
    let text = eight_step();
    // Remove the actual product root, alter its selected representation, mix
    // product context into representation, or declare wrong length/angle or
    // spatial dimension. None may be accepted via bare shell fallback.
    let missing_root = replace_record(&text, "=SHAPE_DEFINITION_REPRESENTATION", |_| String::new());
    let bad_link = replace_record(&text, "=SHAPE_DEFINITION_REPRESENTATION", |l| {
        let (prefix, body) = l.split_once('(').unwrap();
        let (a, _) = body.split_once(',').unwrap();
        format!("{prefix}({a},#4);")
    });
    let bad_context = replace_record(&text, "=PRODUCT_CONTEXT", |l| {
        let (prefix, _) = l.split_once('(').unwrap();
        format!("{prefix}('',#4,'mechanical');")
    });
    let wrong_unit = text.replacen(".MILLI.,.METRE.", ".CENTI.,.METRE.", 1);
    let wrong_angle = text.replacen("$,.RADIAN.", "$,.DEGREE.", 1);
    let wrong_dimension = text.replacen(
        "GEOMETRIC_REPRESENTATION_CONTEXT(3)",
        "GEOMETRIC_REPRESENTATION_CONTEXT(2)",
        1,
    );
    let wrong_solid_angle = text.replacen("$,.STERADIAN.", "$,.RADIAN.", 1);
    let wrong_protocol = text.replacen("',2014,#", "',2024,#", 1);
    let wrong_axis = replace_record(&text, "=DIRECTION", |l| {
        let (prefix, _) = l.split_once('=').unwrap();
        format!("{prefix}=DIRECTION('',(1.,1.,1.));")
    });
    for candidate in [
        missing_root,
        bad_link,
        bad_context,
        wrong_unit,
        wrong_angle,
        wrong_dimension,
        wrong_solid_angle,
        wrong_protocol,
        wrong_axis,
    ] {
        assert_ne!(candidate, text);
        let (f, id) = parse_solid(&candidate);
        assert!(
            f.solid(id).is_err(),
            "invalid hierarchy/unit cannot use a bare oversized shell fallback"
        );
    }
}

#[test]
fn oversized_complex_component_work_budget_refused() {
    let text = eight_step();
    // Each unrelated entity is a legal bounded complex instance of 64
    // distinct unknown components. The parser preserves them. Counting
    // only entities underestimates the repeated original unit/context
    // scan work by a factor approaching the parser's component cap.
    use std::fmt::Write as _;
    let complex = (0..64)
        .map(|i| format!("UNRELATED_{i}()"))
        .collect::<Vec<_>>()
        .join(" ");
    let mut extra = String::new();
    for i in 0..1300_u64 {
        writeln!(&mut extra, "#{}=({complex});", 2_000_000 + i).unwrap();
    }
    let text = text.replacen(
        "ENDSEC;\nEND-ISO-10303-21;",
        &format!("{extra}ENDSEC;\nEND-ISO-10303-21;"),
        1,
    );
    let (file, id) = parse_solid(&text);
    assert!(
        matches!(file.solid(id), Err(StepError::Limit)),
        "bound actual complex component scans, not only entity count"
    );
}

#[test]
fn old_small_and_void_step_bytes_are_exactly_retained() {
    let cube = OrthogonalSolid::from_boxes(&[Box3::new([0.; 3], [4.; 3]).unwrap()]).unwrap();
    let interior = OrthogonalSolid::from_boxes(&[Box3::new([1.; 3], [3.; 3]).unwrap()]).unwrap();
    let void = cube.boolean(&interior, BooleanOp::Difference).unwrap();
    // Exact baseline writer fixtures extracted from the unchanged 15d483e
    // emitter against unchanged native geometry, checked byte-for-byte.
    for (solid, bytes) in [
        (
            original(1),
            &include_bytes!("../fixtures/orthogonal_eight_bore_successor/c39-one.stp")[..],
        ),
        (
            original(2),
            &include_bytes!("../fixtures/orthogonal_eight_bore_successor/c39-two.stp")[..],
        ),
        (
            original(4),
            &include_bytes!("../fixtures/orthogonal_eight_bore_successor/c39-four.stp")[..],
        ),
        (
            cube,
            &include_bytes!("../fixtures/orthogonal_eight_bore_successor/cube.stp")[..],
        ),
        (
            void,
            &include_bytes!("../fixtures/orthogonal_eight_bore_successor/void.stp")[..],
        ),
    ] {
        let actual = export_orthogonal(&solid).unwrap();
        assert_eq!(actual.as_bytes(), bytes);
        assert!(!actual.contains("SHAPE_DEFINITION_REPRESENTATION"));
        let (f, id) = parse_solid(&actual);
        assert_eq!(f.solid(id).unwrap(), solid.compact().unwrap());
    }
}
