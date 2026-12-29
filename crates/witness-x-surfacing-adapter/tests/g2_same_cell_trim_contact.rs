use witness_x::{
    boundary::trim_edge_jet_strip,
    nurbs::{Axis, Surface},
    trim::{FreeTrimRegion, UvCurve},
};
use witness_x_surfacing_adapter::*;

fn axis(degree: usize, knots: Vec<f64>) -> Axis {
    Axis::new(degree, knots).unwrap()
}
fn data(a: &Axis) -> AxisData {
    AxisData {
        degree: a.degree(),
        knots: a.knots().to_vec(),
    }
}
fn fixture(c2: bool) -> FreeTrimRegion {
    let u = if c2 {
        axis(3, vec![0., 0., 0., 0., 4., 10., 10., 10., 10.])
    } else {
        axis(3, vec![0., 0., 0., 0., 4., 4., 10., 10., 10., 10.])
    };
    let v = axis(3, vec![0., 0., 0., 0., 6., 10., 10., 10., 10.]);
    let greville = |a: &Axis, i: usize| {
        a.knots()[i + 1..=i + a.degree()].iter().sum::<f64>() / a.degree() as f64
    };
    let (nu, nv) = (u.pole_count(), v.pole_count());
    let mut poles = vec![];
    for j in 0..nv {
        for i in 0..nu {
            let x = greville(&u, i);
            let y = greville(&v, j);
            poles.push([
                x,
                y,
                0.07 * ((i * 3) % 5) as f64 + 0.05 * ((j * 7) % 6) as f64 + 0.01 * x * y,
            ]);
        }
    }
    let s = Surface::new(u, v, poles, vec![1.; nu * nv]).unwrap();
    let frame = [[2., 2.], [2., 8.], [1., 8.], [1., 2.]];
    let weight = 0.5;
    let outer = vec![
        UvCurve::new(
            axis(2, vec![0., 0., 0., 1., 1., 1.]),
            vec![frame[0], [8., 5.], frame[1]],
            vec![1., weight, 1.],
        )
        .unwrap(),
        UvCurve::new(
            axis(1, vec![0., 0., 1., 1.]),
            vec![frame[1], frame[2]],
            vec![1.; 2],
        )
        .unwrap(),
        UvCurve::new(
            axis(1, vec![0., 0., 1., 1.]),
            vec![frame[2], frame[3]],
            vec![1.; 2],
        )
        .unwrap(),
        UvCurve::new(
            axis(1, vec![0., 0., 1., 1.]),
            vec![frame[3], frame[0]],
            vec![1.; 2],
        )
        .unwrap(),
    ];
    FreeTrimRegion::new(s, outer, vec![]).unwrap()
}
fn surface_data(s: &Surface) -> SurfaceData {
    SurfaceData {
        u: data(s.axes().0),
        v: data(s.axes().1),
        poles_mm: s.poles().to_vec(),
        weights: s.weights().to_vec(),
    }
}
fn trim_data(c: &UvCurve) -> TrimArcData {
    TrimArcData {
        axis: data(c.axis()),
        poles_uv: c.poles().to_vec(),
        weights: c.weights().to_vec(),
    }
}
#[test]
fn actual_app_g2_exact_same_cell_contact_with_c2_source_knot() {
    let face = fixture(true);
    let immutable = face.clone();
    let curve = &face.loops()[0][0];
    assert_eq!(curve.jet(0.5).unwrap()[0][0], 4.);
    assert_eq!(curve.jet(0.5).unwrap()[1][0], 0.);
    assert!(curve.jet(0.).unwrap()[0][0] < 4. && curve.jet(1.).unwrap()[0][0] < 4.);
    let strip = trim_edge_jet_strip(&face, 0, 0, [0., 1.], [0.25, 0.], 2).unwrap();
    let nu = strip.axes().0.pole_count();
    let row = |j: usize| CurveData {
        axis: data(strip.axes().0),
        poles_mm: strip.poles()[j * nu..(j + 1) * nu].to_vec(),
        weights: strip.weights()[j * nu..(j + 1) * nu].to_vec(),
    };
    let req = FillRequest {
        schema_version: 1,
        base_revision: "native-c2-contact".into(),
        method: FillMethod::RuledTwo,
        boundaries: vec![
            BoundaryInput {
                source_id: "original-rational-selected-arc".into(),
                curve: row(0),
                continuity: Continuity::G2,
                neighbor: Some(NeighborData::Trimmed {
                    face_id: "immutable-source".into(),
                    surface: surface_data(face.surface()),
                    rings: face
                        .loops()
                        .iter()
                        .map(|r| r.iter().map(trim_data).collect())
                        .collect(),
                    ring: 0,
                    arc: 0,
                    native_span: [0., 1.],
                    reverse: false,
                    mapping: NeighborMap::default(),
                    uv_offset: [-0.25, 0.],
                }),
            },
            BoundaryInput {
                source_id: "opposite-rail".into(),
                curve: row(2),
                continuity: Continuity::G0,
                neighbor: None,
            },
        ],
        options: FillOptions {
            normal_direction: [0., 0., -1.],
            ..FillOptions::default()
        },
    };
    let result = fill_surface(&req).unwrap_or_else(|e| panic!("{e:?}"));
    let report = &result.boundaries[0];
    assert!(report.used_auxiliary_jet_strip);
    assert!(report.max_neighbor_gap_mm.unwrap() <= 1e-8);
    assert!(report.max_neighbor_normal_angle_deg.unwrap() <= 0.1);
    assert!(report.max_neighbor_shape_operator_gap.unwrap() <= 1e-7);
    assert!(report.neighbor_sampled_stations > 33);
    let s = result.patches[0].surface.native().unwrap();
    for i in 0..=128 {
        let t = i as f64 / 128.;
        let uv = curve.jet(t).unwrap()[0];
        let a = face.surface().jet_ordered(uv[0], uv[1], 2).unwrap();
        let b = s.jet_ordered(t, 0., 2).unwrap();
        let q = witness_x::differential::compare_ordered(
            &a,
            &b,
            witness_x::differential::NormalAlignment::Opposite,
            2,
        )
        .unwrap();
        assert!(q.position_gap_mm <= 1e-8 && q.normal_angle_deg.unwrap() <= 0.1);
        assert!(q.shape_operator_gap.unwrap() <= 1e-7);
    }
    assert_eq!(face, immutable);
}
#[test]
fn contact_with_original_c1_only_support_still_refuses_g2() {
    let face = fixture(false);
    assert_eq!(face.loops()[0][0].jet(0.5).unwrap()[0][0], 4.);
    assert!(trim_edge_jet_strip(&face, 0, 0, [0., 1.], [-0.25, 0.], 2).is_err());
}
