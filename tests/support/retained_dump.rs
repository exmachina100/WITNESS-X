//! Bit-exact cases for `tools/retained_space_reference.py`.
use witness_x::{
    negative_space::{certify_retained_clearance, RetainedClearanceError, RetainedFace},
    nurbs::{Axis, Surface},
    orthogonal::Box3,
    trim::{FreeTrimRegion, TrimmedSurface, UvCurve},
};

fn bits(x: &[f64]) -> String {
    let x = x.iter().map(|x| format!("\"{:016x}\"", x.to_bits()));
    format!("[{}]", x.collect::<Vec<_>>().join(","))
}
fn list(x: impl Iterator<Item = String>) -> String {
    format!("[{}]", x.collect::<Vec<_>>().join(","))
}

/// A face with its arcs as they are stored.
pub trait Face {
    fn surface(&self) -> &Surface;
    fn loops(&self) -> Vec<Vec<UvCurve>>;
    fn face(&self) -> RetainedFace<'_>;
}
impl Face for FreeTrimRegion {
    fn surface(&self) -> &Surface {
        self.surface()
    }
    fn loops(&self) -> Vec<Vec<UvCurve>> {
        self.loops().to_vec()
    }
    fn face(&self) -> RetainedFace<'_> {
        self.into()
    }
}
impl Face for TrimmedSurface {
    fn surface(&self) -> &Surface {
        self.surface()
    }
    fn loops(&self) -> Vec<Vec<UvCurve>> {
        let d = self.domain();
        let line = |a, b| {
            let axis = Axis::new(1, vec![0., 0., 1., 1.]).unwrap();
            UvCurve::new(axis, vec![a, b], vec![1.; 2]).unwrap()
        };
        let ring = |p: &Vec<[f64; 2]>| {
            let n = p.len();
            (0..n).map(|i| line(p[i], p[(i + 1) % n])).collect()
        };
        let outer = d.outer().to_vec();
        std::iter::once(&outer).chain(d.holes()).map(ring).collect()
    }
    fn face(&self) -> RetainedFace<'_> {
        self.into()
    }
}

/// One solve with its input and its verdict.
pub fn case(name: &str, f: &impl Face, b: &Box3, required: f64) -> String {
    let (verdict, r) = match certify_retained_clearance(f.face(), b, required) {
        Ok(r) => ("clear", r),
        Err(RetainedClearanceError::Breach(r)) => ("breach", *r),
        Err(RetainedClearanceError::Unresolved(r)) => ("unresolved", *r),
        Err(RetainedClearanceError::Singular { report, .. }) => ("singular", *report),
        Err(e) => panic!("{e:?}"),
    };
    let s = f.surface();
    let (u, v) = s.axes();
    let arc = |c: &UvCurve| {
        format!(
            "{{\"poles\":{},\"weights\":{}}}",
            bits(&c.poles().concat()),
            bits(c.weights())
        )
    };
    let loops = f.loops();
    let loops = list(loops.iter().map(|r| list(r.iter().map(arc))));
    let nearest = r.nearest.map_or("null".into(), |n| {
        format!(
            "{{\"span\":{:?},\"fraction\":{},\"upper\":{}}}",
            n.span,
            bits(&n.fraction),
            bits(&[n.distance_upper_mm])
        )
    });
    format!(
        "{{\"name\":\"{name}\",\"verdict\":\"{verdict}\",\"required\":{},\"box\":{},\
         \"surface\":{{\"pu\":{},\"pv\":{},\"ku\":{},\"kv\":{},\"poles\":{},\"weights\":{}}},\
         \"loops\":{loops},\"lower\":{},\"margin\":{},\"cells\":{},\"excluded\":{},\
         \"nearest\":{nearest}}}",
        bits(&[required]),
        bits(&[b.min(), b.max()].concat()),
        u.degree(),
        v.degree(),
        bits(u.knots()),
        bits(v.knots()),
        bits(&s.poles().concat()),
        bits(s.weights()),
        bits(&[r.lower_bound_mm]),
        bits(&[r.lower_margin_mm]),
        r.cells,
        r.excluded,
    )
}

/// Writes only when `WITNESS_RETAINED_DUMP_DIR` is set.
pub fn write(file: &str, cases: &[String]) {
    if let Some(dir) = std::env::var_os("WITNESS_RETAINED_DUMP_DIR") {
        let text = format!("[\n{}\n]\n", cases.join(",\n"));
        std::fs::write(std::path::Path::new(&dir).join(file), text).unwrap();
    }
}
