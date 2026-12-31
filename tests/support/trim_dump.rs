//! Exact binary64 dump of certified trim edges for the independent
//! rational reference tool. Not a test target by itself.
use witness_x::{
    boundary::{CorrespondedTrimMatch, SegmentContinuityBound},
    network::Edge,
    nurbs::{Axis, Surface},
};

fn bits(x: &[f64]) -> String {
    let v: Vec<_> = x
        .iter()
        .map(|x| format!("\"{:016x}\"", x.to_bits()))
        .collect();
    format!("[{}]", v.join(","))
}
fn patch(s: &Surface) -> String {
    let (u, v): (&Axis, &Axis) = s.axes();
    format!(
        "{{\"pu\":{},\"pv\":{},\"ku\":{},\"kv\":{},\"poles\":{},\"weights\":{}}}",
        u.degree(),
        v.degree(),
        bits(u.knots()),
        bits(v.knots()),
        bits(&s.poles().concat()),
        bits(s.weights())
    )
}
pub fn case(
    name: &str,
    s: &Surface,
    m: &[CorrespondedTrimMatch<'_>],
    proved: &[SegmentContinuityBound],
) -> String {
    let edges: Vec<_> = m
        .iter()
        .zip(proved)
        .map(|(m, p)| {
            let e = &m.edge;
            assert!(matches!(e.candidate_edge, Edge::VMin | Edge::VMax));
            let arc = &e.neighbor.loops()[e.ring][e.arc];
            format!(
                "{{\"end\":{},\"order\":{},\"reverse\":{},\"support\":{},\"arc_knots\":{},\"arc_poles\":{},\"arc_weights\":{},\"span\":{},\"phi\":{},\"phi_weights\":{},\"proved\":[{:e},{:e},{:e}]}}",
                usize::from(e.candidate_edge == Edge::VMax),
                e.order,
                e.reverse,
                patch(e.neighbor.surface()),
                bits(arc.axis().knots()),
                bits(&arc.poles().concat()),
                bits(arc.weights()),
                bits(&e.span),
                bits(m.correspondence.ordinates()),
                bits(m.correspondence.weights()),
                p.position_mm,
                p.normal_angle_deg.unwrap_or(0.),
                p.shape_operator_gap.unwrap_or(0.)
            )
        })
        .collect();
    format!(
        "{{\"name\":\"{name}\",\"surface\":{},\"edges\":[{}]}}",
        patch(s),
        edges.join(",")
    )
}
/// Writes only when `WITNESS_CORRESPONDENCE_DUMP_DIR` is set.
pub fn write(file: &str, cases: &[String]) {
    if let Ok(dir) = std::env::var("WITNESS_CORRESPONDENCE_DUMP_DIR") {
        let path = std::path::Path::new(&dir).join(file);
        std::fs::write(path, format!("[{}]\n", cases.join(",\n"))).unwrap();
    }
}
