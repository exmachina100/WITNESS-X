//! Bit-exact cases for `tools/oriented_space_reference.py`.
use witness_x::{
    negative_space::{certify_oriented_clearance, ClearanceError, OrientedBox},
    nurbs::Surface,
};

fn bits(x: &[f64]) -> String {
    let x = x.iter().map(|x| format!("\"{:016x}\"", x.to_bits()));
    format!("[{}]", x.collect::<Vec<_>>().join(","))
}

/// One solve with its input and its verdict.
pub fn case(name: &str, s: &Surface, b: &OrientedBox, required: f64) -> String {
    let (verdict, r) = match certify_oriented_clearance(s, b, required) {
        Ok(r) => ("clear", r),
        Err(ClearanceError::Breach(r)) => ("breach", *r),
        Err(ClearanceError::Unresolved(r)) => ("unresolved", *r),
        Err(ClearanceError::Singular { report, .. }) => ("singular", *report),
        Err(e) => panic!("{e:?}"),
    };
    let (u, v) = s.axes();
    format!(
        "{{\"name\":\"{name}\",\"verdict\":\"{verdict}\",\"required\":{},\"center\":{},\"axes\":{},\"half\":{},\
         \"surface\":{{\"pu\":{},\"pv\":{},\"ku\":{},\"kv\":{},\"poles\":{},\"weights\":{}}},\
         \"lower\":{},\"margin\":{},\"cells\":{},\"cell\":{{\"span\":{:?},\"fraction\":{}}},\
         \"nearest\":{{\"span\":{:?},\"fraction\":{},\"upper\":{}}}}}",
        bits(&[required]),
        bits(&b.center_mm()),
        bits(&b.axes().concat()),
        bits(&b.half_extents_mm()),
        u.degree(),
        v.degree(),
        bits(u.knots()),
        bits(v.knots()),
        bits(&s.poles().concat()),
        bits(s.weights()),
        bits(&[r.lower_bound_mm]),
        bits(&[r.lower_margin_mm]),
        r.cells,
        r.cell.span,
        bits(&r.cell.fraction.concat()),
        r.nearest.span,
        bits(&r.nearest.fraction),
        bits(&[r.nearest.distance_upper_mm]),
    )
}

/// Writes only when `WITNESS_ORIENTED_DUMP_DIR` is set.
pub fn write(file: &str, cases: &[String]) {
    if let Some(dir) = std::env::var_os("WITNESS_ORIENTED_DUMP_DIR") {
        let text = format!("[\n{}\n]\n", cases.join(",\n"));
        std::fs::write(std::path::Path::new(&dir).join(file), text).unwrap();
    }
}
