//! Bounded native IGES 5.3 form-0 open, clamped B-spline geometry (126/128).
//! No B-rep, trimming, transformations, periodic entities or proprietary formats.
use crate::{
    cross, norm,
    nurbs::{Axis, IsoCurve, Surface},
    Error, Point,
};
use std::fmt::Write;

const MAX_ENTITIES: usize = 64;
const MAX_BYTES: usize = 4 * 1024 * 1024;
const MAX_AXIS: usize = 128;
const MAX_DEGREE: usize = 12;
#[derive(Clone, Debug, PartialEq)]
pub enum IgesGeometry {
    Curve(IsoCurve),
    Surface(Surface),
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IgesError {
    Malformed,
    Unsupported,
    Limit,
    Geometry(Error),
}
impl From<Error> for IgesError {
    fn from(e: Error) -> Self {
        Self::Geometry(e)
    }
}
type R<T> = Result<T, IgesError>;

fn axis_valid(a: &Axis) -> bool {
    a.degree() <= MAX_DEGREE && a.pole_count() <= MAX_AXIS
}
fn n(x: f64) -> String {
    format!("{x:.17e}")
}
fn nums(xs: impl IntoIterator<Item = f64>) -> Vec<String> {
    xs.into_iter().map(n).collect()
}
fn polynomial(w: &[f64]) -> bool {
    w.iter().all(|&x| x == w[0])
}
fn planar_normal(p: &[Point]) -> R<Option<Point>> {
    // Exact axis-coordinate planes only; general oblique planar curves
    // are not silently mislabeled. Nonplanarity needs a well-separated
    // scalar-triple-product witness from the actual control net.
    let sub = |a: Point, b: Point| std::array::from_fn(|k| a[k] - b[k]);
    let d: Vec<_> = p.iter().skip(1).map(|&q| sub(q, p[0])).collect();
    let a = d
        .iter()
        .copied()
        .max_by(|a, b| norm(*a).total_cmp(&norm(*b)))
        .ok_or(IgesError::Unsupported)?;
    let b = d
        .iter()
        .copied()
        .max_by(|b, c| norm(cross(a, *b)).total_cmp(&norm(cross(a, *c))))
        .ok_or(IgesError::Unsupported)?;
    let c = cross(a, b);
    let scale = d.iter().map(|&q| norm(q)).fold(0.0_f64, f64::max);
    if !scale.is_finite() || scale == 0. || norm(c) <= scale * scale * 1e-12 {
        return Err(IgesError::Unsupported);
    }
    if let Some(k) = (0..3).find(|&k| p.iter().all(|q| q[k] == p[0][k])) {
        let mut v = [0.; 3];
        v[k] = 1.;
        return Ok(Some(v));
    }
    if d.iter()
        .any(|&q| c.iter().zip(q).map(|(a, b)| a * b).sum::<f64>().abs() > scale.powi(3) * 1e-12)
    {
        return Ok(None);
    }
    Err(IgesError::Unsupported)
}
fn open_surface(s: &Surface) -> bool {
    let (u, v) = s.axes();
    let nu = u.pole_count();
    let nv = v.pole_count();
    let p = s.poles();
    // Distinct clamped corner positions prove the entire pair of
    // opposite boundaries cannot be identical (not regularity proof).
    (p[0] != p[nu - 1] || p[(nv - 1) * nu] != p[nv * nu - 1])
        && (p[0] != p[(nv - 1) * nu] || p[nu - 1] != p[nv * nu - 1])
}
fn params(g: &IgesGeometry) -> R<(usize, Vec<String>)> {
    match g {
        IgesGeometry::Curve(c) => {
            if !axis_valid(c.axis())
                || c.poles()[0] == *c.poles().last().ok_or(IgesError::Malformed)?
            {
                return Err(IgesError::Unsupported);
            }
            let normal = planar_normal(c.poles())?;
            let flag = usize::from(normal.is_some());
            let poly = usize::from(polynomial(c.weights()));
            let mut v = vec![
                "126".into(),
                (c.poles().len() - 1).to_string(),
                c.axis().degree().to_string(),
                flag.to_string(),
                "0".into(),
                poly.to_string(),
                "0".into(),
            ];
            v.extend(nums(c.axis().knots().iter().copied()));
            v.extend(nums(c.weights().iter().copied()));
            v.extend(nums(c.poles().iter().flatten().copied()));
            v.extend(nums(c.axis().domain()));
            v.extend(nums(normal.unwrap_or([0.; 3])));
            Ok((126, v))
        }
        IgesGeometry::Surface(s) => {
            let (u, v) = s.axes();
            if !axis_valid(u) || !axis_valid(v) || !open_surface(s) {
                return Err(IgesError::Unsupported);
            }
            let poly = usize::from(polynomial(s.weights()));
            let mut a = vec![
                "128".into(),
                (u.pole_count() - 1).to_string(),
                (v.pole_count() - 1).to_string(),
                u.degree().to_string(),
                v.degree().to_string(),
                "0".into(),
                "0".into(),
                poly.to_string(),
                "0".into(),
                "0".into(),
            ];
            a.extend(nums(u.knots().iter().chain(v.knots()).copied()));
            a.extend(nums(s.weights().iter().copied()));
            a.extend(nums(s.poles().iter().flatten().copied()));
            a.extend(nums(u.domain()));
            a.extend(nums(v.domain()));
            Ok((128, a))
        }
    }
}
fn pack(fields: &[String], width: usize) -> R<Vec<String>> {
    let mut lines = vec![];
    let mut line = String::new();
    for (i, f) in fields.iter().enumerate() {
        let token = format!("{f}{}", if i + 1 == fields.len() { ';' } else { ',' });
        if !token.is_ascii() || token.len() > width {
            return Err(IgesError::Limit);
        }
        if line.len() + token.len() > width {
            lines.push(std::mem::take(&mut line));
        }
        line.push_str(&token);
    }
    if !line.is_empty() {
        lines.push(line);
    }
    Ok(lines)
}
fn record(out: &mut String, data: &str, section: char, seq: usize) {
    writeln!(out, "{data:<72}{section}{seq:>7}").expect("string write");
}
fn hol(s: &str) -> String {
    format!("{}H{s}", s.len())
}
fn global() -> Vec<String> {
    vec![
        hol(","),
        hol(";"),
        hol("WITNESS X"),
        hol("witness-x.igs"),
        hol("WITNESS X"),
        hol("WITNESS X"),
        "32".into(),
        "38".into(),
        "6".into(),
        "308".into(),
        "15".into(),
        hol("WITNESS X"),
        "1.".into(),
        "2".into(),
        hol("MM"),
        "1".into(),
        "0.001".into(),
        hol("19700101.000000"),
        "1.0e-8".into(),
        "1.0e9".into(),
        hol(""),
        hol(""),
        "11".into(),
        "0".into(),
        hol("19700101.000000"),
        hol(""),
    ]
}
fn dirs(fields: [String; 9]) -> String {
    fields.iter().map(|x| format!("{x:>8}")).collect()
}
fn zero() -> String {
    "0".into()
}

/// Deterministic IGES 5.3 mm document preserving original coefficients,
/// native parameter domains and entity order. Re-import before returning.
pub fn export_iges(geometry: &[IgesGeometry]) -> R<String> {
    if !(1..=MAX_ENTITIES).contains(&geometry.len()) {
        return Err(IgesError::Limit);
    }
    let records = geometry
        .iter()
        .map(|g| {
            let (kind, tokens) = params(g)?;
            Ok(RawRecord {
                kind,
                status: "00000000".into(),
                tokens,
            })
        })
        .collect::<R<Vec<_>>>()?;
    let out = write_records(&records, MAX_ENTITIES)?;
    if import_iges(&out)? != geometry {
        return Err(IgesError::Malformed);
    }
    Ok(out)
}
#[derive(Clone, Debug, PartialEq)]
struct RawRecord {
    kind: usize,
    status: String,
    tokens: Vec<String>,
}
fn write_records(records: &[RawRecord], limit: usize) -> R<String> {
    if !(1..=limit).contains(&records.len()) {
        return Err(IgesError::Limit);
    }
    let mut out = String::new();
    record(&mut out, "Witness X native B-spline geometry", 'S', 1);
    let globals = pack(&global(), 72)?;
    for (i, g) in globals.iter().enumerate() {
        record(&mut out, g, 'G', i + 1);
    }
    let mut p_lines = Vec::new();
    for (i, g) in records.iter().enumerate() {
        let kind = g.kind;
        let chunks = pack(&g.tokens, 64)?;
        let de = 2 * i + 1;
        let first = p_lines.len() + 1;
        record(
            &mut out,
            &dirs([
                kind.to_string(),
                first.to_string(),
                zero(),
                zero(),
                zero(),
                zero(),
                zero(),
                zero(),
                g.status.clone(),
            ]),
            'D',
            de,
        );
        record(
            &mut out,
            &dirs([
                kind.to_string(),
                zero(),
                zero(),
                chunks.len().to_string(),
                zero(),
                zero(),
                zero(),
                "WITNESS".into(),
                zero(),
            ]),
            'D',
            de + 1,
        );
        for chunk in chunks {
            p_lines.push(format!("{chunk:<64}{de:>8}"));
        }
    }
    for (i, line) in p_lines.iter().enumerate() {
        record(&mut out, line, 'P', i + 1);
    }
    record(
        &mut out,
        &format!(
            "S{:>7}G{:>7}D{:>7}P{:>7}",
            1,
            globals.len(),
            2 * records.len(),
            p_lines.len()
        ),
        'T',
        1,
    );
    Ok(out)
}
fn uint(s: &str) -> R<usize> {
    s.trim().parse().map_err(|_| IgesError::Malformed)
}
fn real(s: &str) -> R<f64> {
    let x: f64 = s
        .trim()
        .replace(['D', 'd'], "e")
        .parse()
        .map_err(|_| IgesError::Malformed)?;
    if !x.is_finite() {
        return Err(IgesError::Malformed);
    }
    Ok(x)
}
/// Parse delimiters without splitting embedded delimiter Hollerith values.
fn fields(s: &str) -> R<Vec<String>> {
    let b = s.as_bytes();
    let mut i = 0;
    let mut out = Vec::new();
    loop {
        while i < b.len() && b[i].is_ascii_whitespace() {
            i += 1;
        }
        let start = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        let value = if i > start && i < b.len() && matches!(b[i], b'H' | b'h') {
            let len = uint(&s[start..i])?;
            i += 1;
            let end = i.checked_add(len).ok_or(IgesError::Limit)?;
            let value = s.get(i..end).ok_or(IgesError::Malformed)?.to_string();
            i = end;
            value
        } else {
            i = start;
            while i < b.len() && !matches!(b[i], b',' | b';') {
                i += 1;
            }
            s[start..i].trim().to_string()
        };
        out.push(value);
        while i < b.len() && b[i].is_ascii_whitespace() {
            i += 1;
        }
        match b.get(i) {
            Some(b',') => i += 1,
            Some(b';') => {
                if !s[i + 1..].trim().is_empty() {
                    return Err(IgesError::Malformed);
                }
                return Ok(out);
            }
            _ => return Err(IgesError::Malformed),
        }
        if out.len() > MAX_BYTES / 2 {
            return Err(IgesError::Limit);
        }
    }
}
fn parse_axis(tokens: &[String], n: usize, d: usize) -> R<Axis> {
    if !(1..=MAX_DEGREE).contains(&d) || n < d + 1 || n > MAX_AXIS {
        return Err(IgesError::Unsupported);
    }
    if tokens.len() != n + d + 1 {
        return Err(IgesError::Malformed);
    }
    Ok(Axis::new(
        d,
        tokens.iter().map(|s| real(s)).collect::<R<Vec<_>>>()?,
    )?)
}
fn at<'a>(f: &'a [String], i: &mut usize, count: usize) -> R<&'a [String]> {
    let end = i.checked_add(count).ok_or(IgesError::Limit)?;
    let out = f.get(*i..end).ok_or(IgesError::Malformed)?;
    *i = end;
    Ok(out)
}
fn ints(f: &[String]) -> R<Vec<usize>> {
    f.iter().map(|s| uint(s)).collect()
}
fn reals(f: &[String]) -> R<Vec<f64>> {
    f.iter().map(|s| real(s)).collect()
}
fn points(f: &[String]) -> R<Vec<Point>> {
    f.as_chunks::<3>()
        .0
        .iter()
        .map(|p| Ok([real(&p[0])?, real(&p[1])?, real(&p[2])?]))
        .collect()
}
fn geometry(kind: usize, f: &[String]) -> R<IgesGeometry> {
    if f.first().map(|s| uint(s)) != Some(Ok(kind)) {
        return Err(IgesError::Malformed);
    }
    let mut i = 1;
    let result = match kind {
        126 => {
            let q = ints(at(f, &mut i, 6)?)?;
            let nu = q[0].checked_add(1).ok_or(IgesError::Limit)?;
            let d = q[1];
            if nu > MAX_AXIS || d > MAX_DEGREE || q[2] > 1 || q[3] != 0 || q[4] > 1 || q[5] != 0 {
                return Err(IgesError::Unsupported);
            }
            let u = parse_axis(at(f, &mut i, nu + d + 1)?, nu, d)?;
            let w = reals(at(f, &mut i, nu)?)?;
            let p = points(at(f, &mut i, 3 * nu)?)?;
            let domain = reals(at(f, &mut i, 2)?)?;
            let normal: Point = reals(at(f, &mut i, 3)?)?
                .try_into()
                .map_err(|_| IgesError::Malformed)?;
            if domain != u.domain() || usize::from(polynomial(&w)) != q[4] || p[0] == p[nu - 1] {
                return Err(IgesError::Unsupported);
            }
            let actual = planar_normal(&p)?;
            if usize::from(actual.is_some()) != q[2]
                || actual.is_some_and(|n| n != normal && n.map(|v| -v) != normal)
            {
                return Err(IgesError::Unsupported);
            }
            IgesGeometry::Curve(IsoCurve::new(u, p, w)?)
        }
        128 => {
            let q = ints(at(f, &mut i, 9)?)?;
            let nu = q[0].checked_add(1).ok_or(IgesError::Limit)?;
            let nv = q[1].checked_add(1).ok_or(IgesError::Limit)?;
            let (du, dv) = (q[2], q[3]);
            if nu > MAX_AXIS
                || nv > MAX_AXIS
                || du > MAX_DEGREE
                || dv > MAX_DEGREE
                || q[4] != 0
                || q[5] != 0
                || q[6] > 1
                || q[7] != 0
                || q[8] != 0
            {
                return Err(IgesError::Unsupported);
            }
            let u = parse_axis(at(f, &mut i, nu + du + 1)?, nu, du)?;
            let v = parse_axis(at(f, &mut i, nv + dv + 1)?, nv, dv)?;
            let w = reals(at(f, &mut i, nu * nv)?)?;
            let p = points(at(f, &mut i, 3 * nu * nv)?)?;
            if reals(at(f, &mut i, 2)?)? != u.domain()
                || reals(at(f, &mut i, 2)?)? != v.domain()
                || usize::from(polynomial(&w)) != q[6]
            {
                return Err(IgesError::Unsupported);
            }
            let s = Surface::new(u, v, p, w)?;
            if !open_surface(&s) {
                return Err(IgesError::Unsupported);
            }
            IgesGeometry::Surface(s)
        }
        _ => return Err(IgesError::Unsupported),
    };
    // Optional explicit zero association/property pointers are harmless.
    if i != f.len() && f.get(i..) != Some(&["0".to_string(), "0".to_string()]) {
        return Err(IgesError::Unsupported);
    }
    Ok(result)
}
/// Strict bounded import: ASCII fixed-width records, standard comma/semicolon,
/// scale 1 and mm, no nonzero transform/structure or hidden unsupported data.
pub fn import_iges(input: &str) -> R<Vec<IgesGeometry>> {
    read_records(input, MAX_ENTITIES)?
        .iter()
        .map(|r| {
            if !matches!(r.kind, 126 | 128) || r.status != "00000000" {
                return Err(IgesError::Unsupported);
            }
            geometry(r.kind, &r.tokens)
        })
        .collect()
}
fn read_records(input: &str, limit: usize) -> R<Vec<RawRecord>> {
    if input.len() > MAX_BYTES || !input.is_ascii() {
        return Err(IgesError::Limit);
    }
    let mut sections: [Vec<&str>; 5] = std::array::from_fn(|_| Vec::new());
    let mut previous = 0;
    for line in input.lines() {
        if line.len() != 80 {
            return Err(IgesError::Malformed);
        }
        let section = match &line[72..73] {
            "S" => 0,
            "G" => 1,
            "D" => 2,
            "P" => 3,
            "T" => 4,
            _ => return Err(IgesError::Malformed),
        };
        if section < previous || uint(&line[73..80])? != sections[section].len() + 1 {
            return Err(IgesError::Malformed);
        }
        previous = section;
        sections[section].push(&line[..72]);
    }
    if sections.iter().any(Vec::is_empty)
        || sections[4].len() != 1
        || !sections[2].len().is_multiple_of(2)
        || sections[2].len() / 2 > limit
    {
        return Err(IgesError::Malformed);
    }
    let term = sections[4][0];
    for (i, label) in ["S", "G", "D", "P"].iter().enumerate() {
        if &term[i * 8..i * 8 + 1] != *label
            || uint(&term[i * 8 + 1..i * 8 + 8])? != sections[i].len()
        {
            return Err(IgesError::Malformed);
        }
    }
    let g = fields(&sections[1].iter().map(|s| s.trim_end()).collect::<String>())?;
    if g.len() < 24
        || g[0] != ","
        || g[1] != ";"
        || real(&g[12])? != 1.
        || uint(&g[13])? != 2
        || g[14] != "MM"
    {
        return Err(IgesError::Unsupported);
    }
    let mut out = Vec::new();
    let mut used = vec![false; sections[3].len()];
    for (i, d) in sections[2].as_chunks::<2>().0.iter().enumerate() {
        let a = d[0];
        let b = d[1];
        let kind = uint(&a[..8])?;
        let status = a[64..72].trim();
        if uint(&b[..8])? != kind
            || uint(&b[32..40])? != 0
            || status.len() != 8
            || !status.bytes().all(|b| b.is_ascii_digit())
        {
            return Err(IgesError::Unsupported);
        }
        for k in [2, 5, 6, 7] {
            let x = a[k * 8..k * 8 + 8].trim();
            if !x.is_empty() && x != "0" {
                return Err(IgesError::Unsupported);
            }
        }
        let start = uint(&a[8..16])?
            .checked_sub(1)
            .ok_or(IgesError::Malformed)?;
        let count = uint(&b[24..32])?;
        let end = start.checked_add(count).ok_or(IgesError::Limit)?;
        let rows = sections[3].get(start..end).ok_or(IgesError::Malformed)?;
        if count == 0 {
            return Err(IgesError::Malformed);
        }
        let mut p = String::new();
        for (j, row) in rows.iter().enumerate() {
            if used[start + j] || uint(&row[64..72])? != 2 * i + 1 {
                return Err(IgesError::Malformed);
            }
            used[start + j] = true;
            p.push_str(row[..64].trim_end());
        }
        out.push(RawRecord {
            kind,
            status: status.into(),
            tokens: fields(&p)?,
        });
    }
    if used.iter().any(|x| !*x) {
        return Err(IgesError::Malformed);
    }
    Ok(out)
}

mod trimmed;
pub use trimmed::{
    export_iges_two_circle_trim_pair, import_iges_two_circle_trim_pair, IgesTwoCircleTrimPair,
};
