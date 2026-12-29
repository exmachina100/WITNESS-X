//! Bounded IGES 144 two-hole complementary regions on original C16
//! supports. Actual paired type-142 parameter/model curves, not bare surfaces.
use super::*;
use crate::{
    bernstein_pullback::{choose, compose_bezier_homogeneous},
    graph_lens::{partition_two_circle_graphs, GraphTwoCircleSpec, TwoCircleGraphPartition},
    trim::{FreeTrimRegion, UvCurve},
};

const LIMIT: usize = 128;
const POSITION_TOL_MM: f64 = 1e-8;
const C16_LIFT_TOL_MM: f64 = 1e-5;
const DEPENDENT: &str = "00010000";
const PARAMETER: &str = "00010500";

#[derive(Clone, Debug, PartialEq)]
pub struct IgesTwoCircleTrimPair {
    pub partition: TwoCircleGraphPartition,
    pub root_ids: [usize; 2],
    pub max_composed_bound_mm: f64,
    pub independent_samples: usize,
    pub max_sample_gap_mm: f64,
}
#[derive(Default)]
struct Evidence {
    bound: f64,
    samples: usize,
    gap: f64,
}
fn record_add(
    records: &mut Vec<RawRecord>,
    kind: usize,
    status: &str,
    tokens: Vec<String>,
) -> usize {
    let id = 2 * records.len() + 1;
    records.push(RawRecord {
        kind,
        status: status.into(),
        tokens,
    });
    id
}
fn integer_record(
    records: &mut Vec<RawRecord>,
    kind: usize,
    status: &str,
    fields: &[usize],
) -> usize {
    record_add(
        records,
        kind,
        status,
        std::iter::once(kind.to_string())
            .chain(fields.iter().map(ToString::to_string))
            .collect(),
    )
}
fn composite(records: &mut Vec<RawRecord>, status: &str, ids: &[usize]) -> usize {
    let mut fields = vec![ids.len()];
    fields.extend(ids);
    integer_record(records, 102, status, &fields)
}
fn product(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (n, m) = (a.len() - 1, b.len() - 1);
    let mut out = vec![0.; n + m + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] += x * y * choose(n, i) * choose(m, j) / choose(n + m, i + j);
        }
    }
    out
}
fn bound(a: &[[f64; 4]], b: &[[f64; 4]]) -> R<f64> {
    let aw: Vec<_> = a.iter().map(|p| p[3]).collect();
    let bw: Vec<_> = b.iter().map(|p| p[3]).collect();
    let den = product(&aw, &bw);
    let numerators: [(Vec<f64>, Vec<f64>); 3] = std::array::from_fn(|d| {
        let x: Vec<_> = a.iter().map(|p| p[d]).collect();
        let y: Vec<_> = b.iter().map(|p| p[d]).collect();
        (product(&x, &bw), product(&y, &aw))
    });
    let mut worst = 0.0_f64;
    for (i, &w) in den.iter().enumerate() {
        if !w.is_finite() || w <= 0. {
            return Err(IgesError::Malformed);
        }
        let v: Point = std::array::from_fn(|d| {
            let (x, y) = &numerators[d];
            ((x[i] - y[i]).abs() + 256. * f64::EPSILON * (x[i].abs() + y[i].abs())) / w
        });
        let gap = norm(v);
        if !gap.is_finite() {
            return Err(IgesError::Malformed);
        }
        worst = worst.max(gap);
    }
    Ok(worst)
}
fn eval(h: &[[f64; 4]], t: f64) -> R<Point> {
    let mut p = h.to_vec();
    for n in (1..p.len()).rev() {
        for i in 0..n {
            p[i] = std::array::from_fn(|k| p[i][k] * (1. - t) + p[i + 1][k] * t);
        }
    }
    let q = p[0];
    if q[3] <= 0. || q.iter().any(|x| !x.is_finite()) {
        return Err(IgesError::Malformed);
    }
    Ok([q[0] / q[3], q[1] / q[3], q[2] / q[3]])
}
fn xyz_curve(s: &Surface, c: &UvCurve, evidence: &mut Evidence) -> R<Vec<String>> {
    // The native Axis cap remains degree 12. These high-degree model
    // curves are bounded IGES composition records, not newly admitted
    // generic native IsoCurve geometry. Their exact source law and
    // entire homogeneous coefficient correspondence are revalidated.
    if c.axis().degree() != 2
        || c.poles().len() != 3
        || s.axes().0.degree() != 4
        || s.axes().1.degree() != 4
    {
        return Err(IgesError::Unsupported);
    }
    let bounds = [s.axes().0.domain(), s.axes().1.domain()];
    let normalized: Vec<_> = c
        .poles()
        .iter()
        .map(|p| std::array::from_fn(|k| (p[k] - bounds[k][0]) / (bounds[k][1] - bounds[k][0])))
        .collect();
    let h = compose_bezier_homogeneous(s, &normalized, c.weights(), [0.; 2], [0.; 3])?;
    if h.len() != 17 {
        return Err(IgesError::Unsupported);
    }
    let max = h.iter().map(|q| q[3]).fold(0.0_f64, f64::max);
    let weights: Vec<_> = h.iter().map(|q| q[3] / max).collect();
    let points: Vec<Point> = h
        .iter()
        .map(|q| [q[0] / q[3], q[1] / q[3], q[2] / q[3]])
        .collect();
    let serialized: Vec<[f64; 4]> = points
        .iter()
        .zip(&weights)
        .map(|(p, &w)| [p[0] * w, p[1] * w, p[2] * w, w])
        .collect();
    let g = bound(&h, &serialized)?;
    if g > POSITION_TOL_MM {
        return Err(IgesError::Geometry(Error::ConstraintViolation));
    }
    evidence.bound = evidence.bound.max(g);
    let domain = c.axis().domain();
    for i in 0..=32 {
        let t = i as f64 / 32.;
        let original_t = if i == 0 {
            domain[0]
        } else if i == 32 {
            domain[1]
        } else {
            domain[0] + (domain[1] - domain[0]) * t
        };
        let uv = c.jet(original_t)?[0];
        let p = s.jet_ordered(uv[0], uv[1], 0)?[0][0];
        let actual = eval(&serialized, t)?;
        let gap = norm(std::array::from_fn(|k| actual[k] - p[k]));
        if gap > POSITION_TOL_MM {
            return Err(IgesError::Geometry(Error::ConstraintViolation));
        }
        evidence.gap = evidence.gap.max(gap);
        evidence.samples += 1;
    }
    let normal = planar_normal(&points)?;
    let flag = usize::from(normal.is_some());
    let poly = usize::from(polynomial(&weights));
    let mut tokens = vec![
        "126".into(),
        "16".into(),
        "16".into(),
        flag.to_string(),
        "0".into(),
        poly.to_string(),
        "0".into(),
    ];
    tokens.extend(nums([vec![domain[0]; 17], vec![domain[1]; 17]].concat()));
    tokens.extend(nums(weights));
    tokens.extend(nums(points.iter().flatten().copied()));
    tokens.extend(nums(domain));
    tokens.extend(nums(normal.unwrap_or([0.; 3])));
    Ok(tokens)
}
fn trimmed_face(
    records: &mut Vec<RawRecord>,
    region: &FreeTrimRegion,
    evidence: &mut Evidence,
) -> R<usize> {
    let s = region.surface();
    let (kind, tokens) = params(&IgesGeometry::Surface(s.clone()))?;
    let support = record_add(records, kind, DEPENDENT, tokens);
    let [outer, hole_a, hole_b] = region.loops() else {
        return Err(IgesError::Unsupported);
    };
    if outer.len() != 4 || hole_a.len() != 8 || hole_b.len() != 8 {
        return Err(IgesError::Unsupported);
    }
    // C16 full natural rectangular outer ring is inherent in type 128;
    // 144 N1=0, PTO=0 explicitly selects it. Actual inner rings are 142
    // with original UV and composed XYZ forms. Reverse original CCW hole
    // into conventional clockwise inner boundary, both representations.
    let mut boundary_ids = Vec::new();
    for hole in [hole_a, hole_b] {
        let mut param_ids = Vec::new();
        let mut model_ids = Vec::new();
        for c in hole.iter().rev() {
            let c = c.reversed_bezier()?;
            let uv = IsoCurve::new(
                c.axis().clone(),
                c.poles().iter().map(|p| [p[0], p[1], 0.]).collect(),
                c.weights().to_vec(),
            )?;
            let (kind, tokens) = params(&IgesGeometry::Curve(uv))?;
            param_ids.push(record_add(records, kind, PARAMETER, tokens));
            let xyz = xyz_curve(s, &c, evidence)?;
            model_ids.push(record_add(records, 126, DEPENDENT, xyz));
        }
        let uv = composite(records, PARAMETER, &param_ids);
        let xyz = composite(records, DEPENDENT, &model_ids);
        boundary_ids.push(integer_record(
            records,
            142,
            DEPENDENT,
            &[2, support, uv, xyz, 3],
        ));
    }
    Ok(integer_record(
        records,
        144,
        "00000000",
        &[support, 0, 2, 0, boundary_ids[0], boundary_ids[1]],
    ))
}
fn generate(
    a: &Surface,
    b: &Surface,
    spec: GraphTwoCircleSpec,
) -> R<(Vec<RawRecord>, IgesTwoCircleTrimPair)> {
    let partition = partition_two_circle_graphs(a, b, spec, C16_LIFT_TOL_MM)
        .map_err(|_| IgesError::Unsupported)?;
    let mut records = Vec::new();
    let mut evidence = Evidence::default();
    let root_ids = [
        trimmed_face(&mut records, &partition.a.outside, &mut evidence)?,
        trimmed_face(&mut records, &partition.b.outside, &mut evidence)?,
    ];
    Ok((
        records,
        IgesTwoCircleTrimPair {
            partition,
            root_ids,
            max_composed_bound_mm: evidence.bound,
            independent_samples: evidence.samples,
            max_sample_gap_mm: evidence.gap,
        },
    ))
}
fn get_record(records: &[RawRecord], id: usize) -> R<&RawRecord> {
    if id == 0 || id.is_multiple_of(2) {
        return Err(IgesError::Malformed);
    }
    records.get((id - 1) / 2).ok_or(IgesError::Malformed)
}
fn source_surface(records: &[RawRecord], r: &RawRecord) -> R<Surface> {
    let q = ints(&r.tokens)?;
    if q.len() != 7 || q[0] != 144 || q[2] != 0 || q[3] != 2 || q[4] != 0 {
        return Err(IgesError::Unsupported);
    }
    let s = get_record(records, q[1])?;
    if s.kind != 128 || s.status != DEPENDENT {
        return Err(IgesError::Malformed);
    }
    let IgesGeometry::Surface(s) = geometry(128, &s.tokens)? else {
        return Err(IgesError::Malformed);
    };
    Ok(s)
}
fn equal_records(a: &[RawRecord], b: &[RawRecord]) -> R<bool> {
    if a.len() != b.len() {
        return Ok(false);
    }
    for (a, b) in a.iter().zip(b) {
        if a.kind != b.kind || a.status != b.status || a.tokens.len() != b.tokens.len() {
            return Ok(false);
        }
        for (x, y) in a.tokens.iter().zip(&b.tokens) {
            if real(x)? != real(y)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
/// Decode the strict ordered native C16 pair profile. Identify actual
/// source supports through type-144 pointers, independently reconstruct
/// both original circles and complementary native regions, then require
/// exact native parameter/model curve coefficients, referencing order,
/// creation/preference/status and every record. No silent ignored roots.
pub fn import_iges_two_circle_trim_pair(
    text: &str,
    spec: GraphTwoCircleSpec,
) -> R<IgesTwoCircleTrimPair> {
    let raw = read_records(text, LIMIT)?;
    let roots: Vec<_> = raw
        .iter()
        .filter(|r| r.kind == 144 && r.status == "00000000")
        .collect();
    let [a, b] = roots.as_slice() else {
        return Err(IgesError::Unsupported);
    };
    let a = source_surface(&raw, a)?;
    let b = source_surface(&raw, b)?;
    let (expected, imported) = generate(&a, &b, spec)?;
    if !equal_records(&raw, &expected)? {
        return Err(IgesError::Geometry(Error::ConstraintViolation));
    }
    Ok(imported)
}
/// Actual two complementary C16 native regions on original surfaces.
pub fn export_iges_two_circle_trim_pair(
    a: &Surface,
    b: &Surface,
    spec: GraphTwoCircleSpec,
) -> R<String> {
    let (records, original) = generate(a, b, spec)?;
    let text = write_records(&records, LIMIT)?;
    if import_iges_two_circle_trim_pair(&text, spec)? != original {
        return Err(IgesError::Malformed);
    }
    Ok(text)
}
