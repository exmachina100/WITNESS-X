use witness_x::{
    graph_lens::{build_graph_slab, EmbeddedGraphSlab},
    nurbs::{Axis, Surface},
    step::{export_mapped_graph_products, GraphProductPlacement, MappedGraphProductSpec, StepFile},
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
#[test]
fn two_actual_independent_curved_products_and_rigid_native_placements_roundtrip() {
    let a = slab(2.);
    let b = slab(3.);
    let inputs = [
        MappedGraphProductSpec {
            identifier: "BODY-A",
            name: "Panel #A's",
            revision: "R1",
            solid: &a,
            placement: GraphProductPlacement {
                translation_mm: [10., -4., 2.],
                quarter_turns: 0,
            },
        },
        MappedGraphProductSpec {
            identifier: "BODY-B",
            name: "Panel B",
            revision: "R2",
            solid: &b,
            placement: GraphProductPlacement {
                translation_mm: [-8., 7., -1.],
                quarter_turns: 1,
            },
        },
    ];
    let x = export_mapped_graph_products(&inputs).unwrap();
    let f = StepFile::parse(&x.text).unwrap();
    let r = f.mapped_graph_products().unwrap();
    assert_eq!(r.len(), 2);
    assert_eq!(
        r.iter().map(|p| p.identifier.as_str()).collect::<Vec<_>>(),
        ["BODY-A", "BODY-B"]
    );
    assert_ne!(r[0].identity.product_id, r[1].identity.product_id);
    assert_ne!(r[0].identity.context_id, r[1].identity.context_id);
    assert_ne!(r[0].identity.length_unit_id, r[1].identity.length_unit_id);
    assert_ne!(r[0].identity.local_solid_id, r[1].identity.local_solid_id);
    assert_ne!(r[0].identity.mapping_id, r[1].identity.mapping_id);
    assert_eq!(f.length_scale_mm().unwrap(), 1.);
    for (i, p) in r.iter().enumerate() {
        assert_eq!(p.name, inputs[i].name);
        assert_eq!(p.revision, inputs[i].revision);
        assert_eq!(p.placement, inputs[i].placement);
        assert_eq!(p.identity, x.products[i]);
        assert_eq!(&p.local, inputs[i].solid);
        assert!(p.placed.enclosure_verified());
        assert_eq!(
            (
                p.placed.shell().faces().len(),
                p.placed.shell().edges().len(),
                p.placed.shell().vertex_count()
            ),
            (6, 12, 8)
        );
        assert_eq!(
            (
                p.identity.faces.len(),
                p.identity.edges.len(),
                p.identity.vertices.len(),
                p.identity.pcurves.len()
            ),
            (6, 12, 8, 24)
        );
        let volume = if i == 0 { 8.5 } else { 12.5 };
        for bounds in [p.local.volume_bounds_mm3(), p.placed.volume_bounds_mm3()] {
            assert!(bounds[0] <= volume && volume <= bounds[1]);
        }
        let mut max_gap = 0.0_f64;
        for a in p.local.shell().faces() {
            let b = p
                .placed
                .shell()
                .faces()
                .iter()
                .find(|f| f.id == a.id)
                .unwrap();
            assert_eq!(a.arcs, b.arcs);
            assert_eq!(a.reversed, b.reversed);
            assert_eq!(a.region.loops(), b.region.loops());
            let support = a.region.surface();
            let [ul, uh] = support.axes().0.domain();
            let [vl, vh] = support.axes().1.domain();
            for j in 0..9 {
                let u = ul + (uh - ul) * (j as f64 + 0.37) / 9.;
                let v = vl + (vh - vl) * (j as f64 + 0.61) / 9.;
                let q = support.jet_ordered(u, v, 0).unwrap()[0][0];
                let target = if i == 0 {
                    [q[0] + 10., q[1] - 4., q[2] + 2.]
                } else {
                    [-q[1] - 8., q[0] + 7., q[2] - 1.]
                };
                let actual = b.region.surface().jet_ordered(u, v, 0).unwrap()[0][0];
                max_gap = max_gap.max(
                    target
                        .into_iter()
                        .zip(actual)
                        .fold(0.0_f64, |m, (a, b)| m.hypot(a - b)),
                );
            }
        }
        assert!(max_gap < 1e-12);
        println!("MAPPED PRODUCT {} actual placed six-face shell analytic volume {volume} source world gap {max_gap:e}",p.identifier);
    }
}
#[test]
fn malformed_mapped_product_scope_and_transform_refuse() {
    let a = slab(2.);
    let b = slab(3.);
    let mut inputs = [
        MappedGraphProductSpec {
            identifier: "BODY-A",
            name: "A",
            revision: "R1",
            solid: &a,
            placement: GraphProductPlacement {
                translation_mm: [10., -4., 2.],
                quarter_turns: 0,
            },
        },
        MappedGraphProductSpec {
            identifier: "BODY-B",
            name: "B",
            revision: "R2",
            solid: &b,
            placement: GraphProductPlacement {
                translation_mm: [-8., 7., -1.],
                quarter_turns: 1,
            },
        },
    ];
    let x = export_mapped_graph_products(&inputs).unwrap();
    let p = &x.products[0];
    let q = &x.products[1];
    let line_of = |id: u64| {
        x.text
            .lines()
            .find(|l| l.starts_with(&format!("#{id}=")))
            .unwrap()
    };
    let operator = line_of(p.target_operator_id);
    let scale = operator.replace("1.00000000000000000E0", "2.00000000000000000E0");
    assert_ne!(operator, scale);
    let map = line_of(p.mapped_item_id);
    let crossed = map.replace(&format!("#{}", p.mapping_id), &format!("#{}", q.mapping_id));
    let unit = line_of(p.length_unit_id);
    let mixed = unit.replace(".MILLI.", ".CENTI.");
    let product = line_of(q.product_id);
    let duplicate = product.replace("'BODY-B'", "'BODY-A'");
    for (old, new) in [
        (operator, scale),
        (map, crossed),
        (unit, mixed),
        (product, duplicate),
    ] {
        assert_ne!(old, new);
        let f = StepFile::parse(&x.text.replace(old, &new)).unwrap();
        assert!(f.mapped_graph_products().is_err());
    }
    let f = StepFile::parse(&x.text).unwrap();
    let a = f
        .entity(p.target_operator_id)
        .unwrap()
        .component("CARTESIAN_TRANSFORMATION_OPERATOR_3D")
        .unwrap();
    let witness_x::step::Value::Ref(yd) = a[4] else {
        panic!("explicit y direction")
    };
    let direction = line_of(yd);
    let reflected = direction.replace("1.00000000000000000E0", "-1.00000000000000000E0");
    assert_ne!(direction, reflected);
    assert!(StepFile::parse(&x.text.replace(direction, &reflected))
        .unwrap()
        .mapped_graph_products()
        .is_err());
    let a = f
        .entity(p.mapping_origin_id)
        .unwrap()
        .component("AXIS2_PLACEMENT_3D")
        .unwrap();
    let witness_x::step::Value::Ref(point) = a[1] else {
        panic!("explicit origin")
    };
    let origin = line_of(point);
    let moved = origin.replacen("0.00000000000000000E0", "1.00000000000000000E0", 1);
    assert_ne!(origin, moved);
    assert!(StepFile::parse(&x.text.replace(origin, &moved))
        .unwrap()
        .mapped_graph_products()
        .is_err());

    inputs[0].placement.translation_mm = [1e16, 0., 0.];
    assert!(export_mapped_graph_products(&inputs).is_err());
    inputs[0].placement.translation_mm = [10., -4., 2.];
    inputs[0].placement.quarter_turns = 4;
    assert!(export_mapped_graph_products(&inputs).is_err());
}
