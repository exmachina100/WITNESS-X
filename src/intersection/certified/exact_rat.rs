//! Exact infinite-precision rational (`Q`) evaluation of rational NURBS surfaces
//! and paired cubic Bezier pcurves directly on stored IEEE-754 `f64` poles, weights,
//! and knot vectors.
//!
//! Used exclusively to prove exact real-arithmetic zero normal/world height at
//! isolated singularity roots (`S_A(p_A*) == S_B(p_B*)` and `n_A(p_A*) _|_ T S_B(p_B*)`)
//! and along rank-1 tangential intersection curves (via the Fundamental Theorem of
//! Algebra across `12 * deg_sum + 2` distinct dyadic evaluation nodes), ensuring
//! sub-ULP non-zero offsets are never falsely certified as exact singularities.
use std::cmp::Ordering;

use crate::{
    intersection::PairedPcurveSegment,
    nurbs::{Axis, Surface},
    Error,
};

#[derive(Clone, Debug, PartialEq, Eq)]
struct BigInt {
    sign: i8,
    limbs: Vec<u32>,
}

impl BigInt {
    fn zero() -> Self {
        Self {
            sign: 0,
            limbs: Vec::new(),
        }
    }

    fn one() -> Self {
        Self {
            sign: 1,
            limbs: vec![1],
        }
    }

    fn is_zero(&self) -> bool {
        self.sign == 0
    }

    fn normalize(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
        if self.limbs.is_empty() {
            self.sign = 0;
        }
    }

    fn from_u64(v: u64) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let lo = v as u32;
        let hi = (v >> 32) as u32;
        let limbs = if hi == 0 { vec![lo] } else { vec![lo, hi] };
        Self { sign: 1, limbs }
    }

    fn from_i128(v: i128) -> Self {
        if v == 0 {
            return Self::zero();
        }
        let sign = if v < 0 { -1 } else { 1 };
        let mag = v.unsigned_abs();
        let mut limbs = vec![
            mag as u32,
            (mag >> 32) as u32,
            (mag >> 64) as u32,
            (mag >> 96) as u32,
        ];
        let mut out = Self {
            sign,
            limbs: std::mem::take(&mut limbs),
        };
        out.normalize();
        out
    }

    fn neg(&self) -> Self {
        if self.is_zero() {
            Self::zero()
        } else {
            Self {
                sign: -self.sign,
                limbs: self.limbs.clone(),
            }
        }
    }

    fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
        match a.len().cmp(&b.len()) {
            Ordering::Equal => {
                for i in (0..a.len()).rev() {
                    match a[i].cmp(&b[i]) {
                        Ordering::Equal => continue,
                        non_eq => return non_eq,
                    }
                }
                Ordering::Equal
            }
            non_eq => non_eq,
        }
    }

    fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let n = a.len().max(b.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let av = a.get(i).copied().unwrap_or(0) as u64;
            let bv = b.get(i).copied().unwrap_or(0) as u64;
            let s = av + bv + carry;
            out.push(s as u32);
            carry = s >> 32;
        }
        if carry > 0 {
            out.push(carry as u32);
        }
        out
    }

    fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        let mut out = Vec::with_capacity(a.len());
        let mut borrow = 0i64;
        for (i, &av) in a.iter().enumerate() {
            let bv = b.get(i).copied().unwrap_or(0) as i64;
            let mut d = (av as i64) - bv - borrow;
            if d < 0 {
                d += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u32);
        }
        out
    }

    fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u32; a.len() + b.len()];
        for (i, &av) in a.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &bv) in b.iter().enumerate() {
                let acc = (out[i + j] as u64) + (av as u64) * (bv as u64) + carry;
                out[i + j] = acc as u32;
                carry = acc >> 32;
            }
            out[i + b.len()] = carry as u32;
        }
        out
    }

    fn add(&self, rhs: &Self) -> Self {
        if self.is_zero() {
            return rhs.clone();
        }
        if rhs.is_zero() {
            return self.clone();
        }
        if self.sign == rhs.sign {
            let mut out = Self {
                sign: self.sign,
                limbs: Self::add_mag(&self.limbs, &rhs.limbs),
            };
            out.normalize();
            out
        } else {
            match Self::cmp_mag(&self.limbs, &rhs.limbs) {
                Ordering::Equal => Self::zero(),
                Ordering::Greater => {
                    let mut out = Self {
                        sign: self.sign,
                        limbs: Self::sub_mag(&self.limbs, &rhs.limbs),
                    };
                    out.normalize();
                    out
                }
                Ordering::Less => {
                    let mut out = Self {
                        sign: rhs.sign,
                        limbs: Self::sub_mag(&rhs.limbs, &self.limbs),
                    };
                    out.normalize();
                    out
                }
            }
        }
    }

    fn sub(&self, rhs: &Self) -> Self {
        self.add(&rhs.neg())
    }

    fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = Self {
            sign: self.sign * rhs.sign,
            limbs: Self::mul_mag(&self.limbs, &rhs.limbs),
        };
        out.normalize();
        out
    }

    fn shl_bits(&self, bits: usize) -> Self {
        if self.is_zero() || bits == 0 {
            return self.clone();
        }
        let word_shift = bits / 32;
        let bit_shift = bits % 32;
        let mut limbs = vec![0u32; word_shift + self.limbs.len() + usize::from(bit_shift > 0)];
        if bit_shift == 0 {
            limbs[word_shift..word_shift + self.limbs.len()].copy_from_slice(&self.limbs);
        } else {
            let mut carry = 0u32;
            for (i, &w) in self.limbs.iter().enumerate() {
                limbs[word_shift + i] = (w << bit_shift) | carry;
                carry = w >> (32 - bit_shift);
            }
            if carry > 0 {
                limbs[word_shift + self.limbs.len()] = carry;
            }
        }
        let mut out = Self {
            sign: self.sign,
            limbs,
        };
        out.normalize();
        out
    }

    fn trailing_zeros(&self) -> usize {
        for (i, &w) in self.limbs.iter().enumerate() {
            if w != 0 {
                return i * 32 + (w.trailing_zeros() as usize);
            }
        }
        0
    }

    fn shr_bits(&self, bits: usize) -> Self {
        if self.is_zero() || bits == 0 {
            return self.clone();
        }
        let word_shift = bits / 32;
        if word_shift >= self.limbs.len() {
            return Self::zero();
        }
        let bit_shift = bits % 32;
        let rem_len = self.limbs.len() - word_shift;
        let mut limbs = vec![0u32; rem_len];
        if bit_shift == 0 {
            limbs.copy_from_slice(&self.limbs[word_shift..]);
        } else {
            for i in 0..rem_len {
                let lo = self.limbs[word_shift + i] >> bit_shift;
                let hi = if word_shift + i + 1 < self.limbs.len() {
                    self.limbs[word_shift + i + 1] << (32 - bit_shift)
                } else {
                    0
                };
                limbs[i] = lo | hi;
            }
        }
        let mut out = Self {
            sign: self.sign,
            limbs,
        };
        out.normalize();
        out
    }
}

#[derive(Clone, Debug)]
struct BigRat {
    num: BigInt,
    den: BigInt,
}

fn decompose_f64(x: f64) -> Result<(i128, i32), Error> {
    if !x.is_finite() {
        return Err(Error::Singular);
    }
    if x == 0.0 {
        return Ok((0, 0));
    }
    let bits = x.to_bits();
    let neg = (bits >> 63) != 0;
    let exp_raw = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1u64 << 52) - 1);
    let (mant, exp2) = if exp_raw == 0 {
        (frac, -1074)
    } else {
        (frac | (1u64 << 52), exp_raw - 1075)
    };
    let tz = mant.trailing_zeros() as i32;
    let m_abs = (mant >> tz) as i128;
    let signed_m = if neg { -m_abs } else { m_abs };
    Ok((signed_m, exp2 + tz))
}

impl BigRat {
    fn zero() -> Self {
        Self {
            num: BigInt::zero(),
            den: BigInt::one(),
        }
    }

    fn one() -> Self {
        Self {
            num: BigInt::one(),
            den: BigInt::one(),
        }
    }

    fn reduce2(mut num: BigInt, mut den: BigInt) -> Result<Self, Error> {
        if den.is_zero() {
            return Err(Error::Singular);
        }
        if den.sign < 0 {
            num = num.neg();
            den = den.neg();
        }
        if num.is_zero() {
            return Ok(Self::zero());
        }
        let shift = num.trailing_zeros().min(den.trailing_zeros());
        if shift > 0 {
            num = num.shr_bits(shift);
            den = den.shr_bits(shift);
        }
        Ok(Self { num, den })
    }

    fn from_f64(x: f64) -> Result<Self, Error> {
        let (m, e) = decompose_f64(x)?;
        if m == 0 {
            return Ok(Self::zero());
        }
        if e >= 0 {
            Ok(Self {
                num: BigInt::from_i128(m).shl_bits(e as usize),
                den: BigInt::one(),
            })
        } else {
            Ok(Self {
                num: BigInt::from_i128(m),
                den: BigInt::one().shl_bits((-e) as usize),
            })
        }
    }

    fn add(&self, rhs: &Self) -> Result<Self, Error> {
        if self.num.is_zero() {
            return Ok(rhs.clone());
        }
        if rhs.num.is_zero() {
            return Ok(self.clone());
        }
        let n = self.num.mul(&rhs.den).add(&rhs.num.mul(&self.den));
        let d = self.den.mul(&rhs.den);
        Self::reduce2(n, d)
    }

    fn sub(&self, rhs: &Self) -> Result<Self, Error> {
        if rhs.num.is_zero() {
            return Ok(self.clone());
        }
        let n = self.num.mul(&rhs.den).sub(&rhs.num.mul(&self.den));
        let d = self.den.mul(&rhs.den);
        Self::reduce2(n, d)
    }

    fn mul(&self, rhs: &Self) -> Result<Self, Error> {
        if self.num.is_zero() || rhs.num.is_zero() {
            return Ok(Self::zero());
        }
        Self::reduce2(self.num.mul(&rhs.num), self.den.mul(&rhs.den))
    }

    fn div(&self, rhs: &Self) -> Result<Self, Error> {
        if rhs.num.is_zero() {
            return Err(Error::Singular);
        }
        if self.num.is_zero() {
            return Ok(Self::zero());
        }
        Self::reduce2(self.num.mul(&rhs.den), self.den.mul(&rhs.num))
    }

    fn cmp_f64(&self, bound: f64) -> Result<Ordering, Error> {
        let b = Self::from_f64(bound)?;
        let diff = self.sub(&b)?;
        Ok(match diff.num.sign {
            s if s < 0 => Ordering::Less,
            0 => Ordering::Equal,
            _ => Ordering::Greater,
        })
    }
}

fn clear_denominators(xs: &[BigRat]) -> Vec<BigInt> {
    let n = xs.len();
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut v = xs[i].num.clone();
        if !v.is_zero() {
            for (j, xj) in xs.iter().enumerate() {
                if j != i {
                    v = v.mul(&xj.den);
                }
            }
        }
        out.push(v);
    }
    out
}

/// Exact 1D B-spline basis values `N_{span-deg..=span, deg}(t)` and first derivatives
/// `N'_{span-deg..=span, deg}(t)` over `Q` on active span `knots[span] < knots[span + 1]`.
fn bspline_basis_and_deriv_q(
    axis: &Axis,
    span: usize,
    t: &BigRat,
) -> Result<(Vec<BigInt>, Vec<BigInt>), Error> {
    let deg = axis.degree();
    let knots = axis.knots();
    if deg == 0 {
        return Ok((vec![BigInt::one()], vec![BigInt::zero()]));
    }
    let mut basis = vec![BigRat::one()];
    let mut deriv_rat = vec![BigRat::zero(); deg + 1];
    for p in 1..=deg {
        if p == deg {
            let deg_rat = BigRat {
                num: BigInt::from_u64(deg as u64),
                den: BigInt::one(),
            };
            for (r, br) in basis.iter().enumerate() {
                let i = span + 1 - deg + r;
                let k_lo = BigRat::from_f64(knots[i])?;
                let k_hi = BigRat::from_f64(knots[i + deg])?;
                let den = k_hi.sub(&k_lo)?;
                let term = deg_rat.mul(br)?.div(&den)?;
                deriv_rat[r] = deriv_rat[r].sub(&term)?;
                deriv_rat[r + 1] = deriv_rat[r + 1].add(&term)?;
            }
        }
        let mut next = vec![BigRat::zero(); p + 1];
        for (r, br) in basis.iter().enumerate() {
            let i = span + 1 - p + r;
            let k_lo = BigRat::from_f64(knots[i])?;
            let k_hi = BigRat::from_f64(knots[i + p])?;
            let den = k_hi.sub(&k_lo)?;
            let temp = br.div(&den)?;
            let left = t.sub(&k_lo)?;
            let right = k_hi.sub(t)?;
            next[r] = next[r].add(&right.mul(&temp)?)?;
            next[r + 1] = next[r + 1].add(&left.mul(&temp)?)?;
        }
        basis = next;
    }
    Ok((clear_denominators(&basis), clear_denominators(&deriv_rat)))
}

struct ExactSurfaceJet1 {
    /// Scaled homogeneous position `(X, Y, Z, W)` with `W > 0` and `S = (X/W, Y/W, Z/W)`.
    hom: [BigInt; 4],
    /// Positive-scalar multiples of `dS/du` and `dS/dv` in `Z^3`.
    tu: [BigInt; 3],
    tv: [BigInt; 3],
    /// Positive-scalar multiple of `dS/du x dS/dv` in `Z^3`.
    normal: [BigInt; 3],
}

fn cross_z3(a: &[BigInt; 3], b: &[BigInt; 3]) -> [BigInt; 3] {
    [
        a[1].mul(&b[2]).sub(&a[2].mul(&b[1])),
        a[2].mul(&b[0]).sub(&a[0].mul(&b[2])),
        a[0].mul(&b[1]).sub(&a[1].mul(&b[0])),
    ]
}

fn dot_z3(a: &[BigInt; 3], b: &[BigInt; 3]) -> BigInt {
    a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
}

fn eval_exact_surface_jet1_q(
    surface: &Surface,
    span: [usize; 2],
    u_val: &BigRat,
    v_val: &BigRat,
) -> Result<ExactSurfaceJet1, Error> {
    let (u_ax, v_ax) = surface.axes();
    let [iu, iv] = span;
    if u_val.cmp_f64(u_ax.knots()[iu])? == Ordering::Less
        || u_val.cmp_f64(u_ax.knots()[iu + 1])? == Ordering::Greater
        || v_val.cmp_f64(v_ax.knots()[iv])? == Ordering::Less
        || v_val.cmp_f64(v_ax.knots()[iv + 1])? == Ordering::Greater
    {
        return Err(Error::InvalidInput);
    }
    let (nu_b, dnu_b) = bspline_basis_and_deriv_q(u_ax, iu, u_val)?;
    let (nv_b, dnv_b) = bspline_basis_and_deriv_q(v_ax, iv, v_val)?;

    let du = u_ax.degree();
    let dv = v_ax.degree();
    let u0 = iu - du;
    let v0 = iv - dv;
    let stride = u_ax.pole_count();

    let mut raw_hom: Vec<[(i128, i32); 4]> = Vec::with_capacity((du + 1) * (dv + 1));
    let mut min_exp = 0i32;
    let mut first_nz = true;
    for row in v0..=iv {
        for col in u0..=iu {
            let idx = row * stride + col;
            let (mw, ew) = decompose_f64(surface.weights()[idx])?;
            if mw <= 0 {
                return Err(Error::Singular);
            }
            let p = surface.poles()[idx];
            let mut cell = [(0i128, 0i32); 4];
            for c in 0..3 {
                let (mp, ep) = decompose_f64(p[c])?;
                if mp == 0 {
                    cell[c] = (0, 0);
                } else {
                    let e = ew + ep;
                    if first_nz || e < min_exp {
                        min_exp = e;
                        first_nz = false;
                    }
                    cell[c] = (mw * mp, e);
                }
            }
            if first_nz || ew < min_exp {
                min_exp = ew;
                first_nz = false;
            }
            cell[3] = (mw, ew);
            raw_hom.push(cell);
        }
    }

    let mut hom = [
        BigInt::zero(),
        BigInt::zero(),
        BigInt::zero(),
        BigInt::zero(),
    ];
    let mut hu = [
        BigInt::zero(),
        BigInt::zero(),
        BigInt::zero(),
        BigInt::zero(),
    ];
    let mut hv = [
        BigInt::zero(),
        BigInt::zero(),
        BigInt::zero(),
        BigInt::zero(),
    ];

    for j in 0..=dv {
        for i in 0..=du {
            let cell = raw_hom[j * (du + 1) + i];
            let w_00 = nu_b[i].mul(&nv_b[j]);
            let w_10 = dnu_b[i].mul(&nv_b[j]);
            let w_01 = nu_b[i].mul(&dnv_b[j]);
            for m in 0..4 {
                let (mant, exp2) = cell[m];
                if mant == 0 {
                    continue;
                }
                let p_int = BigInt::from_i128(mant).shl_bits((exp2 - min_exp) as usize);
                if !w_00.is_zero() {
                    hom[m] = hom[m].add(&w_00.mul(&p_int));
                }
                if !w_10.is_zero() {
                    hu[m] = hu[m].add(&w_10.mul(&p_int));
                }
                if !w_01.is_zero() {
                    hv[m] = hv[m].add(&w_01.mul(&p_int));
                }
            }
        }
    }

    if hom[3].sign <= 0 {
        return Err(Error::Singular);
    }
    let tu: [BigInt; 3] = std::array::from_fn(|c| hu[c].mul(&hom[3]).sub(&hom[c].mul(&hu[3])));
    let tv: [BigInt; 3] = std::array::from_fn(|c| hv[c].mul(&hom[3]).sub(&hom[c].mul(&hv[3])));
    let normal = cross_z3(&tu, &tv);
    Ok(ExactSurfaceJet1 {
        hom,
        tu,
        tv,
        normal,
    })
}

fn exact_tangential_contact_at_q(
    a: &Surface,
    span_a: [usize; 2],
    uva: [&BigRat; 2],
    b: &Surface,
    span_b: [usize; 2],
    uvb: [&BigRat; 2],
) -> Result<bool, Error> {
    let ja = eval_exact_surface_jet1_q(a, span_a, uva[0], uva[1])?;
    let jb = eval_exact_surface_jet1_q(b, span_b, uvb[0], uvb[1])?;
    // 1. Non-degenerate surface normals on both supports:
    if ja.normal.iter().all(BigInt::is_zero) || jb.normal.iter().all(BigInt::is_zero) {
        return Ok(false);
    }
    // 2. Exact world coincidence S_A(p_A) == S_B(p_B) in Q^3:
    for c in 0..3 {
        if ja.hom[c].mul(&jb.hom[3]) != jb.hom[c].mul(&ja.hom[3]) {
            return Ok(false);
        }
    }
    // 3. Exact tangent-plane coincidence n_A _|_ T S_B and n_A x n_B == 0 in Q:
    if !dot_z3(&ja.normal, &jb.tu).is_zero() || !dot_z3(&ja.normal, &jb.tv).is_zero() {
        return Ok(false);
    }
    let n_cross = cross_z3(&ja.normal, &jb.normal);
    Ok(n_cross.iter().all(BigInt::is_zero))
}

/// Returns `Ok(true)` if and only if at the exact IEEE-754 coordinate `p_star`,
/// `S_A(p_A*) == S_B(p_B*)` AND `n_A(p_A*)` is parallel to `n_B(p_B*)` in exact
/// infinite-precision rational arithmetic `Q`.
pub(super) fn exact_surface_tangential_contact_f64(
    a: &Surface,
    span_a: [usize; 2],
    uv_a: [f64; 2],
    b: &Surface,
    span_b: [usize; 2],
    uv_b: [f64; 2],
) -> Result<bool, Error> {
    let ua = BigRat::from_f64(uv_a[0])?;
    let va = BigRat::from_f64(uv_a[1])?;
    let ub = BigRat::from_f64(uv_b[0])?;
    let vb = BigRat::from_f64(uv_b[1])?;
    exact_tangential_contact_at_q(a, span_a, [&ua, &va], b, span_b, [&ub, &vb])
}

fn eval_cubic_dyadic_512(p: [f64; 4], k: u64) -> Result<BigRat, Error> {
    let m = 512u64 - k;
    let b0 = m * m * m;
    let b1 = 3 * k * m * m;
    let b2 = 3 * k * k * m;
    let b3 = k * k * k;
    let coeffs = [b0, b1, b2, b3];
    let mut sum = BigRat::zero();
    for (c, &pole) in coeffs.iter().zip(p.iter()) {
        if *c == 0 || pole == 0.0 {
            continue;
        }
        let term = BigRat::from_f64(pole)?.mul(&BigRat {
            num: BigInt::from_u64(*c),
            den: BigInt::one().shl_bits(27), // 512^3 = 2^27
        })?;
        sum = sum.add(&term)?;
    }
    Ok(sum)
}

/// Prove via exact `Q` evaluation at `N = 12 * deg_sum + 2` distinct dyadic nodes
/// `u_k = k / 512` and the Fundamental Theorem of Algebra that along `seg`:
/// 1. `S_A(gamma_A(s)) == S_B(gamma_B(s))` identically for ALL real `s` in `seg`, AND
/// 2. `n_A(gamma_A(s))` is parallel to `n_B(gamma_B(s))` identically for ALL real `s`.
pub(super) fn segment_certified_exact_zero_tangential_q(
    a: &Surface,
    span_a: [usize; 2],
    b: &Surface,
    span_b: [usize; 2],
    cell_bounds: [[f64; 2]; 4],
    seg: &PairedPcurveSegment,
) -> Result<bool, Error> {
    if seg.evidence.max_sample_gap_mm > 1e-12 {
        return Ok(false);
    }
    let pa = seg.a.poles();
    let pb = seg.b.poles();
    if pa.len() != 4 || pb.len() != 4 {
        return Ok(false);
    }
    let deg_sum =
        a.axes().0.degree() + a.axes().1.degree() + b.axes().0.degree() + b.axes().1.degree();
    let needed_nodes = 12 * deg_sum + 2;
    if needed_nodes > 513 {
        return Ok(false);
    }
    for k in 0..(needed_nodes as u64) {
        let ua = eval_cubic_dyadic_512([pa[0][0], pa[1][0], pa[2][0], pa[3][0]], k)?;
        let va = eval_cubic_dyadic_512([pa[0][1], pa[1][1], pa[2][1], pa[3][1]], k)?;
        let ub = eval_cubic_dyadic_512([pb[0][0], pb[1][0], pb[2][0], pb[3][0]], k)?;
        let vb = eval_cubic_dyadic_512([pb[0][1], pb[1][1], pb[2][1], pb[3][1]], k)?;
        for (coord, bounds) in [
            (&ua, cell_bounds[0]),
            (&va, cell_bounds[1]),
            (&ub, cell_bounds[2]),
            (&vb, cell_bounds[3]),
        ] {
            if coord.cmp_f64(bounds[0])? == Ordering::Less
                || coord.cmp_f64(bounds[1])? == Ordering::Greater
            {
                return Ok(false);
            }
        }
        if !exact_tangential_contact_at_q(a, span_a, [&ua, &va], b, span_b, [&ub, &vb])? {
            return Ok(false);
        }
    }
    Ok(true)
}
