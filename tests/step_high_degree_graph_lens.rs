#[path = "support/high_degree_step.rs"]
mod fixture;
use fixture::lens;
use witness_x::step::{export_graph_lens, StepFile};
#[test]
fn forty_high_degree_native_lenses_roundtrip() {
    for i in 0..40 {
        let source = lens(i);
        let out = export_graph_lens(&source).unwrap_or_else(|e| panic!("case {i}: {e:?}"));
        let parsed = StepFile::parse(&out.text).unwrap();
        let round = parsed
            .graph_lens_solid(out.solid_id, source.projection_axes())
            .unwrap();
        assert_eq!(source.volume_bounds_mm3(), round.volume_bounds_mm3());
        assert_eq!(parsed.length_scale_mm().unwrap(), 1.);
        assert_eq!(
            (
                round.shell().faces().len(),
                round.shell().edges().len(),
                round.shell().vertex_count()
            ),
            (2, 4, 4)
        );
        for f in source.shell().faces() {
            let target = round
                .shell()
                .faces()
                .iter()
                .find(|q| q.id == out.faces[&f.id])
                .unwrap();
            assert_eq!(target.region.surface(), f.region.surface());
            for a in &f.arcs {
                let pc = parsed
                    .nurbs_pcurve(out.pcurves[&(f.id, a.edge_id)], out.edges[&a.edge_id])
                    .unwrap();
                assert!(pc.position_bound_mm() <= 0.001);
            }
        }
        if i % 10 == 0 {
            assert_eq!(out, export_graph_lens(&source).unwrap())
        }
    }
}

#[test]
fn higher_degree_interior_or_nonaffine_pcurve_is_refused() {
    use witness_x::step::Value;
    let source = lens(0);
    let out = export_graph_lens(&source).unwrap();
    let parsed = StepFile::parse(&out.text).unwrap();
    let (&(fid, eid), &pc) = out.pcurves.iter().next().unwrap();
    let Value::Ref(rep) = parsed.entity(pc).unwrap().component("PCURVE").unwrap()[2] else {
        panic!("pcurve representation")
    };
    let Value::List(ids) = &parsed
        .entity(rep)
        .unwrap()
        .component("DEFINITIONAL_REPRESENTATION")
        .unwrap()[1]
    else {
        panic!("representation items")
    };
    let Value::Ref(spline) = ids[0] else {
        panic!("spline identity")
    };
    let Value::List(points) = &parsed
        .entity(spline)
        .unwrap()
        .component("B_SPLINE_CURVE_WITH_KNOTS")
        .unwrap()[2]
    else {
        panic!("point refs")
    };
    let Value::Ref(pid) = points[0] else {
        panic!("uv point")
    };
    let line = out
        .text
        .lines()
        .find(|s| s.starts_with(&format!("#{pid}=")))
        .unwrap();
    let surface = source
        .shell()
        .faces()
        .iter()
        .find(|q| q.id == fid)
        .unwrap()
        .region
        .surface();
    let [a, b] = surface.axes().0.domain();
    let [c, d] = surface.axes().1.domain();
    let mutated = out.text.replace(
        line,
        &format!(
            "#{pid}=CARTESIAN_POINT('',({:.17E},{:.17E}));",
            0.5 * (a + b),
            0.5 * (c + d)
        ),
    );
    let file = StepFile::parse(&mutated).unwrap();
    assert!(file.nurbs_pcurve(pc, out.edges[&eid]).is_err());
    assert!(file
        .graph_lens_solid(out.solid_id, source.projection_axes())
        .is_err());
}
