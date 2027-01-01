//! Exact binary64 dump of certified trim edges for the independent
//! rational reference tool. Not a test target by itself.
use witness_x::{
    boundary::{
        CertifiedMixedAxisSides, CertifiedSideReport, CorrespondedSideMatch, CorrespondedTrimMatch,
        NeighborSideMatch, NeighborSideReport, SegmentContinuityBound, TrimCorrespondence,
        TrimSideSegment,
    },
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
#[allow(clippy::too_many_arguments)]
fn record(
    edge: Edge,
    s: &TrimSideSegment<'_>,
    reverse: bool,
    phi: &TrimCorrespondence,
    interval: Option<[f64; 2]>,
    one_sided: bool,
    order: usize,
    p: &SegmentContinuityBound,
) -> String {
    let arc = &s.neighbor.loops()[s.ring][s.arc];
    let mut interval = interval.map_or(String::new(), |i| format!("\"interval\":{},", bits(&i)));
    if matches!(edge, Edge::UMin | Edge::UMax) {
        interval.push_str("\"edge\":\"U\",");
    }
    if one_sided {
        interval.push_str("\"one_sided\":true,");
    }
    format!(
        "{{\"end\":{},\"order\":{},\"reverse\":{},{}\"support\":{},\"arc_knots\":{},\"arc_poles\":{},\"arc_weights\":{},\"span\":{},\"phi\":{},\"phi_weights\":{},\"proved\":[{:e},{:e},{:e}]}}",
        usize::from(matches!(edge, Edge::UMax | Edge::VMax)),
        order,
        reverse,
        interval,
        patch(s.neighbor.surface()),
        bits(arc.axis().knots()),
        bits(&arc.poles().concat()),
        bits(arc.weights()),
        bits(&s.span),
        bits(phi.ordinates()),
        bits(phi.weights()),
        p.position_mm,
        p.normal_angle_deg.unwrap_or(0.),
        p.shape_operator_gap.unwrap_or(0.)
    )
}
fn assemble(name: &str, s: &Surface, edges: &[String]) -> String {
    format!(
        "{{\"name\":\"{name}\",\"surface\":{},\"edges\":[{}]}}",
        patch(s),
        edges.join(",")
    )
}
#[allow(dead_code)]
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
            let segment = TrimSideSegment {
                neighbor: e.neighbor,
                ring: e.ring,
                arc: e.arc,
                span: e.span,
                order: e.order,
            };
            record(
                e.candidate_edge,
                &segment,
                e.reverse,
                m.correspondence,
                None,
                false,
                e.order,
                p,
            )
        })
        .collect();
    assemble(name, s, &edges)
}
/// One record per original segment, with its own edge interval.
#[allow(dead_code)]
pub fn sides(
    name: &str,
    s: &Surface,
    m: &[CorrespondedSideMatch<'_>],
    reports: &[CertifiedSideReport],
) -> String {
    let mut edges = vec![];
    for (m, r) in m.iter().zip(reports) {
        for (c, p) in m.segments.iter().zip(&r.proved) {
            edges.push(record(
                m.candidate_edge,
                &c.segment,
                m.reverse,
                c.correspondence,
                Some(c.side_interval),
                false,
                r.solved_order,
                p,
            ));
        }
    }
    assemble(name, s, &edges)
}
/// One record per original segment at its own order. Surface jets at a
/// junction are to be taken from that segment's side.
#[allow(dead_code)]
pub fn neighbors(
    name: &str,
    s: &Surface,
    m: &[NeighborSideMatch<'_>],
    reports: &[NeighborSideReport],
) -> String {
    let mut edges = vec![];
    for (m, r) in m.iter().zip(reports) {
        for (c, p) in m.segments.iter().zip(&r.proved) {
            edges.push(record(
                m.candidate_edge,
                &c.segment,
                c.reverse,
                c.correspondence,
                Some(c.side_interval),
                true,
                c.segment.order,
                p,
            ));
        }
    }
    assemble(name, s, &edges)
}
/// As `neighbors`, with the claimed continuity of every interior line.
#[allow(dead_code)]
pub fn knotted(
    name: &str,
    s: &Surface,
    m: &[NeighborSideMatch<'_>],
    reports: &[NeighborSideReport],
    lines: &[(f64, usize)],
) -> String {
    let mut out = neighbors(name, s, m, reports);
    let lines: Vec<_> = lines
        .iter()
        .map(|(f, c)| format!("{{\"fraction\":{},\"continuity\":{c}}}", bits(&[*f])))
        .collect();
    out.truncate(out.len() - 1);
    out + &format!(",\"lines\":[{}]}}", lines.join(","))
}
/// As `knotted` for lines cut in V, with the candidate whose four boundaries
/// are protected and the bound reported for them.
#[allow(dead_code)]
pub fn u_edge(
    name: &str,
    candidate: &Surface,
    s: &Surface,
    m: &[NeighborSideMatch<'_>],
    reports: &[NeighborSideReport],
    lines: &[(f64, usize)],
    rail_mm: f64,
) -> String {
    let mut out = knotted(name, s, m, reports, lines);
    out.truncate(out.len() - 1);
    out + &format!(
        ",\"cut\":\"V\",\"candidate\":{},\"rail_mm\":{rail_mm:e}}}",
        patch(candidate)
    )
}
/// One patch with lines in both directions, or the reason of a refusal as
/// (corner ends, derivative, gap). Offsets and speeds are those of the caller.
#[allow(dead_code)]
pub fn mixed_axis(
    name: &str,
    candidate: &Surface,
    m: &[NeighborSideMatch<'_>],
    result: Result<&CertifiedMixedAxisSides, ([usize; 2], [usize; 2], f64)>,
) -> String {
    let mut edges = vec![];
    for (i, m) in m.iter().enumerate() {
        for (k, c) in m.segments.iter().enumerate() {
            let none = SegmentContinuityBound {
                position_mm: 0.,
                normal_angle_deg: None,
                shape_operator_gap: None,
            };
            let proved = result.map_or(none, |r| r.sides[i].proved[k]);
            let mut e = record(
                m.candidate_edge,
                &c.segment,
                c.reverse,
                c.correspondence,
                Some(c.side_interval),
                true,
                c.segment.order,
                &proved,
            );
            e.truncate(e.len() - 1);
            let [a, b] = c.uv_offset;
            edges.push(format!("{e},\"offset\":{}}}", bits(&[a, b, c.scale])));
        }
    }
    let rest = match result {
        Ok(r) => {
            let lines = [0, 1].map(|d| {
                let l = r.lines[d].iter().map(|l| {
                    let f = bits(&[l.fraction]);
                    format!(
                        "{{\"cut\":\"{}\",\"fraction\":{f},\"continuity\":{}}}",
                        ["U", "V"][d],
                        l.continuity
                    )
                });
                l.collect::<Vec<_>>().join(",")
            });
            format!(
                "\"surface\":{},\"lines\":[{}],\"rail_mm\":{:e},\"spans\":{:?},\"normal_pairs\":{},\"line_spread\":{:e}",
                patch(&r.boundary.patch.surface),
                lines.join(","),
                r.boundary.max_protected_edge_gap_mm,
                r.spans,
                r.normal_pairs,
                r.line_spread
            )
        }
        Err((corner, derivative, gap)) => format!(
            "\"refused\":{{\"corner\":{corner:?},\"derivative\":{derivative:?},\"gap_mm\":{gap:e}}}"
        ),
    };
    format!(
        "{{\"name\":\"{name}\",\"candidate\":{},{rest},\"edges\":[{}]}}",
        patch(candidate),
        edges.join(",")
    )
}
/// Writes only when `WITNESS_MIXED_AXIS_DUMP_DIR` is set.
#[allow(dead_code)]
pub fn write_mixed_axis(file: &str, cases: &[String]) {
    write_in("WITNESS_MIXED_AXIS_DUMP_DIR", file, cases);
}
/// Writes only when `WITNESS_U_EDGE_DUMP_DIR` is set.
#[allow(dead_code)]
pub fn write_u_edge(file: &str, cases: &[String]) {
    write_in("WITNESS_U_EDGE_DUMP_DIR", file, cases);
}
/// Writes only when `WITNESS_KNOTTED_SIDE_DUMP_DIR` is set.
#[allow(dead_code)]
pub fn write_knotted(file: &str, cases: &[String]) {
    write_in("WITNESS_KNOTTED_SIDE_DUMP_DIR", file, cases);
}
/// Writes only when `WITNESS_NEIGHBOR_SIDE_DUMP_DIR` is set.
#[allow(dead_code)]
pub fn write_neighbors(file: &str, cases: &[String]) {
    write_in("WITNESS_NEIGHBOR_SIDE_DUMP_DIR", file, cases);
}
/// Writes only when `WITNESS_CORRESPONDENCE_DUMP_DIR` is set.
#[allow(dead_code)]
pub fn write(file: &str, cases: &[String]) {
    write_in("WITNESS_CORRESPONDENCE_DUMP_DIR", file, cases);
}
/// Writes only when `WITNESS_CORRESPONDED_SIDE_DUMP_DIR` is set.
#[allow(dead_code)]
pub fn write_sides(file: &str, cases: &[String]) {
    write_in("WITNESS_CORRESPONDED_SIDE_DUMP_DIR", file, cases);
}
fn write_in(variable: &str, file: &str, cases: &[String]) {
    if let Ok(dir) = std::env::var(variable) {
        let path = std::path::Path::new(&dir).join(file);
        std::fs::write(path, format!("[{}]\n", cases.join(",\n"))).unwrap();
    }
}
