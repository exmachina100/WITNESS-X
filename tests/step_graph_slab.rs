#[path = "support/graph_slab.rs"]
#[allow(dead_code)]
mod fixture;
use witness_x::{
    graph_lens::build_graph_slab,
    step::{export_graph_slab, StepFile},
};

#[test]
fn forty_six_face_native_step_roundtrips() {
    for case in 0..40 {
        let (a, b, axes) = fixture::step_fixture(case);
        let source = build_graph_slab(&a, &b, axes, 0.001).unwrap();
        let exchange = export_graph_slab(&source).unwrap_or_else(|e| panic!("case {case}: {e:?}"));
        let parsed = StepFile::parse(&exchange.text).unwrap();
        assert_eq!(parsed.uncertainty_mm().unwrap(), Some(1e-8));
        let result = parsed.graph_slab_solid(exchange.solid_id, axes).unwrap();
        assert!(result.enclosure_verified());
        assert_eq!(result.volume_bounds_mm3(), source.volume_bounds_mm3());
        assert_eq!(result.shell(), source.shell());
        assert_eq!(
            (
                exchange.faces.len(),
                exchange.edges.len(),
                exchange.vertices.len(),
                exchange.pcurves.len()
            ),
            (6, 12, 8, 24)
        );
    }
}

#[test]
fn analytic_bulged_box_rejects_orientation_and_wall_damage() {
    for axes in [[0, 1, 2], [2, 0, 1], [1, 0, 2]] {
        let (a, b) = fixture::bulged(axes);
        let source = build_graph_slab(&a, &b, axes, 0.001).unwrap();
        let [lo, hi] = source.volume_bounds_mm3();
        assert!(lo <= 10. / 9. && hi >= 10. / 9.);
        let x = export_graph_slab(&source).unwrap();
        let file = StepFile::parse(&x.text).unwrap();
        let result = file.graph_slab_solid(x.solid_id, axes).unwrap();
        assert_eq!(result, source);
        // Flip exactly one original ADVANCED_FACE sense: invalid shell.
        let wall = x.faces[&3];
        let line = x
            .text
            .lines()
            .find(|s| s.starts_with(&format!("#{wall}=")))
            .unwrap();
        let damaged = if line.ends_with(".T.);") {
            line.replace(".T.);", ".F.);")
        } else {
            line.replace(".F.);", ".T.);")
        };
        let invalid = x.text.replace(line, &damaged);
        assert!(StepFile::parse(&invalid)
            .unwrap()
            .graph_slab_solid(x.solid_id, axes)
            .is_err());
        // Original wall replaced by a graph support, not silently rebuilt.
        let upper = file.nurbs_face(x.faces[&2]).unwrap().surface_id();
        let wall_support = file.nurbs_face(wall).unwrap().surface_id();
        let damaged = line.replace(&format!("#{wall_support},"), &format!("#{upper},"));
        assert_ne!(line, damaged);
        assert!(StepFile::parse(&x.text.replace(line, &damaged))
            .unwrap()
            .graph_slab_solid(x.solid_id, axes)
            .is_err());
    }
}
