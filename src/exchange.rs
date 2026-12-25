//! Versioned, bounded exchange of one untrimmed rational surface (WXNS v1).
use crate::nurbs::{Axis, Surface};
use crate::Error;

const HEADER: usize = 16;
const MAX_POLES: usize = 256;
const MAX_DEGREE: usize = 12;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExchangeError {
    Malformed,
    Unsupported,
    InvalidGeometry(Error),
}

/// Canonical little-endian representation. No geometry is sampled or refitted.
pub fn encode(surface: &Surface) -> Vec<u8> {
    let (u, v) = surface.axes();
    let mut out = Vec::with_capacity(
        HEADER + 8 * (u.knots().len() + v.knots().len() + 4 * surface.poles().len()),
    );
    out.extend_from_slice(b"WXNS");
    out.extend_from_slice(&[1, 1, 1, 0, u.degree() as u8, v.degree() as u8]);
    out.extend_from_slice(&(u.pole_count() as u16).to_le_bytes());
    out.extend_from_slice(&(v.pole_count() as u16).to_le_bytes());
    out.extend_from_slice(&[0, 0]);
    for value in u.knots().iter().chain(v.knots()) {
        out.extend_from_slice(&value.to_le_bytes());
    }
    for (p, w) in surface.poles().iter().zip(surface.weights()) {
        for value in [p[0], p[1], p[2], *w] {
            out.extend_from_slice(&value.to_le_bytes());
        }
    }
    out
}

fn dimension(degree: usize, count: usize) -> bool {
    (1..=MAX_DEGREE).contains(&degree) && (degree + 1..=MAX_POLES).contains(&count)
}

/// Reject unknown schemas, malformed payloads and invalid geometry before constructing a surface.
pub fn decode(bytes: &[u8]) -> Result<Surface, ExchangeError> {
    if bytes.len() < HEADER || &bytes[..4] != b"WXNS" {
        return Err(ExchangeError::Malformed);
    }
    if bytes[4..8] != [1, 1, 1, 0] || bytes[14..16] != [0, 0] {
        return Err(ExchangeError::Unsupported);
    }
    let pu = bytes[8] as usize;
    let pv = bytes[9] as usize;
    let nu = u16::from_le_bytes([bytes[10], bytes[11]]) as usize;
    let nv = u16::from_le_bytes([bytes[12], bytes[13]]) as usize;
    if !dimension(pu, nu) || !dimension(pv, nv) {
        return Err(ExchangeError::Malformed);
    }
    let ku = nu + pu + 1;
    let kv = nv + pv + 1;
    let count = nu * nv;
    // Dimension bounds above imply a maximum record size below 2.1 MiB.
    if bytes.len() != HEADER + 8 * (ku + kv + 4 * count) {
        return Err(ExchangeError::Malformed);
    }
    let (chunks, remainder) = bytes[HEADER..].as_chunks::<8>();
    if !remainder.is_empty() {
        return Err(ExchangeError::Malformed);
    }
    let mut values = chunks.iter().copied().map(f64::from_le_bytes);
    let u = Axis::new(pu, values.by_ref().take(ku).collect())
        .map_err(ExchangeError::InvalidGeometry)?;
    let v = Axis::new(pv, values.by_ref().take(kv).collect())
        .map_err(ExchangeError::InvalidGeometry)?;
    let mut poles = Vec::with_capacity(count);
    let mut weights = Vec::with_capacity(count);
    for _ in 0..count {
        let x = values.next().ok_or(ExchangeError::Malformed)?;
        let y = values.next().ok_or(ExchangeError::Malformed)?;
        let z = values.next().ok_or(ExchangeError::Malformed)?;
        let w = values.next().ok_or(ExchangeError::Malformed)?;
        poles.push([x, y, z]);
        weights.push(w);
    }
    if !weights.iter().all(|w| (1e-12..=1.0).contains(w)) || !weights.contains(&1.0) {
        return Err(ExchangeError::InvalidGeometry(Error::InvalidInput));
    }
    Surface::new(u, v, poles, weights).map_err(ExchangeError::InvalidGeometry)
}
