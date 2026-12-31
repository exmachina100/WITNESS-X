//! Stack-allocated 192-bit directed-rounded dyadic floating-point (`Bf`),
//! outward-rounded 192-bit interval arithmetic (`BfIv`), exact stored-control-net
//! rational B-spline surface 0/1/2-jets, and 1D degree-7 192-bit Taylor Models
//! (`Taylor8Bf`) with outward remainder enclosures.
//!
//! All evaluations read IEEE-754 `f64` poles, weights, and knot vectors bit-for-bit
//! via `f64::to_bits()` without rounding or refitting, providing ~57.8 decimal digits
//! (`2^-191 ≈ 3.18e-58`) of certified real-algebraic precision for sub-ULP non-zero
//! contact heights, Krawczyk root isolation, and twin-branch / near-miss Monge strip
//! proofs on general non-affine rational NURBS supports.
use std::cmp::Ordering;

use crate::{
    nurbs::{Axis, Surface},
    Error, Point,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum RoundDir {
    Down,
    Up,
    Nearest,
}

/// Signed 192-bit binary floating-point value:
/// - `sign == 0`: exact zero (`limbs == [0; 3]`, `exp2 == 0`);
/// - `sign in {-1, 1}`: normalized so `(limbs[2] >> 63) == 1`, representing the
///   exact dyadic rational `sign * (limbs[0] + limbs[1]*2^64 + limbs[2]*2^128) * 2^exp2`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Bf {
    pub sign: i8,
    pub limbs: [u64; 3],
    pub exp2: i32,
}

fn bit_len_words(words: &[u64]) -> usize {
    for (i, &w) in words.iter().enumerate().rev() {
        if w != 0 {
            return i * 64 + (64 - w.leading_zeros() as usize);
        }
    }
    0
}

fn get_bit_words(words: &[u64], bit: usize) -> bool {
    let wi = bit >> 6;
    if wi >= words.len() {
        false
    } else {
        ((words[wi] >> (bit & 63)) & 1) != 0
    }
}

fn any_low_bits_words(words: &[u64], count: usize) -> bool {
    if count == 0 {
        return false;
    }
    let full = count >> 6;
    let rem = count & 63;
    for &w in words.iter().take(full.min(words.len())) {
        if w != 0 {
            return true;
        }
    }
    if rem > 0 && full < words.len() {
        let mask = (1u64 << rem) - 1;
        if (words[full] & mask) != 0 {
            return true;
        }
    }
    false
}

fn shl_words_to_192(words: &[u64], shift: usize) -> [u64; 3] {
    let mut out = [0u64; 3];
    let word_shift = shift >> 6;
    let bit_shift = shift & 63;
    for (dst_i, slot) in out.iter_mut().enumerate() {
        if dst_i < word_shift {
            continue;
        }
        let src_i = dst_i - word_shift;
        let lo = words.get(src_i).copied().unwrap_or(0);
        if bit_shift == 0 {
            *slot = lo;
        } else {
            let prev = if src_i > 0 {
                words.get(src_i - 1).copied().unwrap_or(0)
            } else {
                0
            };
            *slot = (lo << bit_shift) | (prev >> (64 - bit_shift));
        }
    }
    out
}

fn shr_words_to_192(words: &[u64], drop: usize) -> [u64; 3] {
    let mut out = [0u64; 3];
    let word_drop = drop >> 6;
    let bit_drop = drop & 63;
    for (dst_i, slot) in out.iter_mut().enumerate() {
        let src_i = dst_i + word_drop;
        let lo = words.get(src_i).copied().unwrap_or(0);
        if bit_drop == 0 {
            *slot = lo;
        } else {
            let hi = words.get(src_i + 1).copied().unwrap_or(0);
            *slot = (lo >> bit_drop) | (hi << (64 - bit_drop));
        }
    }
    out
}

fn inc_limbs_192(m: &mut [u64; 3]) -> bool {
    let (r0, c0) = m[0].overflowing_add(1);
    m[0] = r0;
    if !c0 {
        return false;
    }
    let (r1, c1) = m[1].overflowing_add(1);
    m[1] = r1;
    if !c1 {
        return false;
    }
    let (r2, c2) = m[2].overflowing_add(1);
    m[2] = r2;
    c2
}

/// Pack exact signed integer `sign * M * 2^exp2` (with extra `extra_sticky` indicating
/// discarded strictly positive magnitude below bit 0 of `words`, i.e., true magnitude is
/// `M + eps` with `0 < eps < 1`) into a normalized 192-bit `Bf` under `dir`.
fn pack_rounded(sign: i8, words: &[u64], exp2: i32, extra_sticky: bool, dir: RoundDir) -> Bf {
    let bits = bit_len_words(words);
    if sign == 0 || (bits == 0 && !extra_sticky) {
        return Bf::ZERO;
    }
    if bits == 0 {
        // Pure positive sub-unit remainder `0 < eps < 2^exp2`:
        let round_away = match dir {
            RoundDir::Down => sign < 0,
            RoundDir::Up => sign > 0,
            RoundDir::Nearest => false,
        };
        return if round_away {
            Bf {
                sign,
                limbs: [0, 0, 1u64 << 63],
                exp2: exp2 - 191,
            }
        } else {
            Bf::ZERO
        };
    }

    let (mut limbs, mut out_exp2, round_away) = if bits <= 192 {
        let shift = 192 - bits;
        let m = shl_words_to_192(words, shift);
        let inc = if !extra_sticky {
            false
        } else {
            match dir {
                RoundDir::Down => sign < 0,
                RoundDir::Up => sign > 0,
                RoundDir::Nearest => shift == 0,
            }
        };
        (m, exp2 - (shift as i32), inc)
    } else {
        let drop = bits - 192;
        let m = shr_words_to_192(words, drop);
        let low_nonzero = any_low_bits_words(words, drop) || extra_sticky;
        let inc = match dir {
            RoundDir::Down => low_nonzero && sign < 0,
            RoundDir::Up => low_nonzero && sign > 0,
            RoundDir::Nearest => {
                let half = get_bit_words(words, drop - 1);
                let sticky = any_low_bits_words(words, drop - 1) || extra_sticky;
                half && (sticky || (m[0] & 1) != 0)
            }
        };
        (m, exp2 + (drop as i32), inc)
    };

    if round_away && inc_limbs_192(&mut limbs) {
        limbs = [0, 0, 1u64 << 63];
        out_exp2 += 1;
    }
    debug_assert!((limbs[2] >> 63) == 1);
    Bf {
        sign,
        limbs,
        exp2: out_exp2,
    }
}

fn cmp_limbs_192(a: &[u64; 3], b: &[u64; 3]) -> Ordering {
    a[2].cmp(&b[2])
        .then_with(|| a[1].cmp(&b[1]))
        .then_with(|| a[0].cmp(&b[0]))
}

impl Bf {
    pub const ZERO: Self = Self {
        sign: 0,
        limbs: [0, 0, 0],
        exp2: 0,
    };

    pub const ONE: Self = Self {
        sign: 1,
        limbs: [0, 0, 1u64 << 63],
        exp2: -191,
    };

    pub fn is_zero(&self) -> bool {
        self.sign == 0
    }

    pub fn neg(self) -> Self {
        if self.sign == 0 {
            Self::ZERO
        } else {
            Self {
                sign: -self.sign,
                limbs: self.limbs,
                exp2: self.exp2,
            }
        }
    }

    pub fn abs(self) -> Self {
        if self.sign < 0 {
            self.neg()
        } else {
            self
        }
    }

    pub fn from_i64(v: i64) -> Self {
        if v == 0 {
            return Self::ZERO;
        }
        let sign = if v < 0 { -1 } else { 1 };
        let mag = v.unsigned_abs();
        let lz = mag.leading_zeros() as i32;
        Self {
            sign,
            limbs: [0, 0, mag << lz],
            exp2: -(128 + lz),
        }
    }

    /// Exact lossless conversion of any finite IEEE-754 `f64` into `Bf`.
    pub fn from_f64(x: f64) -> Result<Self, Error> {
        if !x.is_finite() {
            return Err(Error::Singular);
        }
        if x == 0.0 {
            return Ok(Self::ZERO);
        }
        let bits = x.to_bits();
        let sign = if (bits >> 63) != 0 { -1 } else { 1 };
        let exp_raw = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        let (mant, e2) = if exp_raw == 0 {
            (frac, -1074)
        } else {
            (frac | (1u64 << 52), exp_raw - 1075)
        };
        let lz = mant.leading_zeros() as i32;
        Ok(Self {
            sign,
            limbs: [0, 0, mant << lz],
            exp2: e2 - 128 - lz,
        })
    }

    pub fn scale_pow2(self, delta_exp: i32) -> Self {
        if self.sign == 0 {
            Self::ZERO
        } else {
            Self {
                sign: self.sign,
                limbs: self.limbs,
                exp2: self.exp2 + delta_exp,
            }
        }
    }

    fn cmp_abs(&self, rhs: &Self) -> Ordering {
        match (self.sign == 0, rhs.sign == 0) {
            (true, true) => Ordering::Equal,
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            (false, false) => self
                .exp2
                .cmp(&rhs.exp2)
                .then_with(|| cmp_limbs_192(&self.limbs, &rhs.limbs)),
        }
    }

    pub fn cmp_val(&self, rhs: &Self) -> Ordering {
        match self.sign.cmp(&rhs.sign) {
            Ordering::Less => Ordering::Less,
            Ordering::Greater => Ordering::Greater,
            Ordering::Equal => {
                if self.sign == 0 {
                    Ordering::Equal
                } else if self.sign > 0 {
                    self.cmp_abs(rhs)
                } else {
                    rhs.cmp_abs(self)
                }
            }
        }
    }

    pub fn min_val(self, rhs: Self) -> Self {
        if self.cmp_val(&rhs) != Ordering::Greater {
            self
        } else {
            rhs
        }
    }

    pub fn max_val(self, rhs: Self) -> Self {
        if self.cmp_val(&rhs) != Ordering::Less {
            self
        } else {
            rhs
        }
    }

    /// Convert to IEEE-754 `f64` with guaranteed directed rounding (`Down`, `Up`, or `Nearest`).
    pub fn to_f64_dir(self, dir: RoundDir) -> f64 {
        if self.sign == 0 {
            return 0.0;
        }
        // Top bit of `limbs[2]` has weight `2^(exp2 + 191)`.
        let top_exp = self.exp2 + 191;
        if top_exp > 1023 {
            return match (self.sign > 0, dir) {
                (true, RoundDir::Down) => f64::MAX,
                (true, _) => f64::INFINITY,
                (false, RoundDir::Up) => -f64::MAX,
                (false, _) => f64::NEG_INFINITY,
            };
        }
        if top_exp < -1075 {
            // Strictly smaller in magnitude than `0.5 * f64::MIN_POSITIVE` (`2^-1075`):
            return match dir {
                RoundDir::Down => {
                    if self.sign < 0 {
                        -f64::from_bits(1)
                    } else {
                        0.0
                    }
                }
                RoundDir::Up => {
                    if self.sign > 0 {
                        f64::from_bits(1)
                    } else {
                        0.0
                    }
                }
                RoundDir::Nearest => 0.0,
            };
        }

        // Number of mantissa bits in `f64` representation at `top_exp`:
        // Normal (`top_exp >= -1022`): 53 bits (`drop = 192 - 53 = 139`).
        // Subnormal (`-1074 <= top_exp <= -1023`): `p = top_exp + 1075` bits in `1..=52`
        // (`drop = 192 - p`), or `top_exp == -1075` (`p = 0`, `drop = 192`).
        let prec = (top_exp + 1075).clamp(0, 53) as usize;
        let drop = 192 - prec;
        let words = self.limbs;
        let mut sig: u64 = if prec == 0 {
            0
        } else {
            // `prec in 1..=53`, so top `prec` bits of `limbs[2]`!
            self.limbs[2] >> (64 - prec)
        };
        let inexact = any_low_bits_words(&words, drop);
        let inc = match dir {
            RoundDir::Down => inexact && self.sign < 0,
            RoundDir::Up => inexact && self.sign > 0,
            RoundDir::Nearest => {
                let half = get_bit_words(&words, drop - 1);
                let sticky = any_low_bits_words(&words, drop - 1);
                half && (sticky || (sig & 1) != 0)
            }
        };
        if inc {
            sig += 1;
        }
        if sig == 0 {
            return 0.0;
        }

        let bits_u64 = if top_exp >= -1022 {
            // Normal range: `sig` is 53 bits (or overflowed to `1 << 53`).
            let (adj_sig, adj_exp) = if sig == (1u64 << 53) {
                (sig >> 1, top_exp + 1)
            } else {
                (sig, top_exp)
            };
            if adj_exp > 1023 {
                return if self.sign > 0 {
                    f64::INFINITY
                } else {
                    f64::NEG_INFINITY
                };
            }
            let biased = (adj_exp + 1023) as u64;
            (biased << 52) | (adj_sig & ((1u64 << 52) - 1))
        } else {
            // Subnormal range (`sig` has up to 52 bits, or overflowed to `1 << 52` which is
            // the smallest normal `biased = 1, frac = 0`, matching `sig = 1 << 52` directly!).
            sig
        };
        let val = f64::from_bits(bits_u64);
        if self.sign < 0 {
            -val
        } else {
            val
        }
    }

    pub fn to_f64_down(self) -> f64 {
        self.to_f64_dir(RoundDir::Down)
    }

    pub fn to_f64_up(self) -> f64 {
        self.to_f64_dir(RoundDir::Up)
    }

    pub fn to_f64_nearest(self) -> f64 {
        self.to_f64_dir(RoundDir::Nearest)
    }

    fn add_same_sign(sign: i8, big: Self, small: Self, dir: RoundDir) -> Self {
        let diff = (big.exp2 - small.exp2) as usize;
        // Shift `big` left by 64 bits into `[0, big[0], big[1], big[2]]` at exponent `big.exp2 - 64`,
        // and shift `small` by `64 - diff` (or right by `diff - 64`) with exact sticky tracking!
        let base_exp = big.exp2 - 64;
        let a = [0u64, big.limbs[0], big.limbs[1], big.limbs[2]];
        let mut b = [0u64; 4];
        let mut sticky = false;
        if diff <= 64 {
            let shl = 64 - diff;
            if shl == 64 {
                b = [0, small.limbs[0], small.limbs[1], small.limbs[2]];
            } else if shl == 0 {
                b = [small.limbs[0], small.limbs[1], small.limbs[2], 0];
            } else {
                b[0] = small.limbs[0] << shl;
                b[1] = (small.limbs[1] << shl) | (small.limbs[0] >> (64 - shl));
                b[2] = (small.limbs[2] << shl) | (small.limbs[1] >> (64 - shl));
                b[3] = small.limbs[2] >> (64 - shl);
            }
        } else {
            let shr = diff - 64;
            if shr >= 192 {
                sticky = true;
            } else {
                sticky = any_low_bits_words(&small.limbs, shr);
                let w_drop = shr >> 6;
                let b_drop = shr & 63;
                for (i, slot) in b.iter_mut().take(3).enumerate() {
                    let s_i = i + w_drop;
                    let lo = small.limbs.get(s_i).copied().unwrap_or(0);
                    *slot = if b_drop == 0 {
                        lo
                    } else {
                        let hi = small.limbs.get(s_i + 1).copied().unwrap_or(0);
                        (lo >> b_drop) | (hi << (64 - b_drop))
                    };
                }
            }
        }
        let mut sum = [0u64; 5];
        let mut carry = 0u64;
        for i in 0..4 {
            let (s1, c1) = a[i].overflowing_add(b[i]);
            let (s2, c2) = s1.overflowing_add(carry);
            sum[i] = s2;
            carry = u64::from(c1) + u64::from(c2);
        }
        sum[4] = carry;
        pack_rounded(sign, &sum, base_exp, sticky, dir)
    }

    fn sub_abs_ordered(sign: i8, big: Self, small: Self, dir: RoundDir) -> Self {
        let diff = (big.exp2 - small.exp2) as usize;
        if diff == 0 && big.limbs == small.limbs {
            return Self::ZERO;
        }
        // Shift `big` left by 64 bits (`base_exp = big.exp2 - 64`) so guard/round bits exist even when `diff > 64`.
        let base_exp = big.exp2 - 64;
        let a = [0u64, big.limbs[0], big.limbs[1], big.limbs[2]];
        let mut b = [0u64; 4];
        let mut sub_sticky = false;
        if diff <= 64 {
            let shl = 64 - diff;
            if shl == 64 {
                b = [0, small.limbs[0], small.limbs[1], small.limbs[2]];
            } else if shl == 0 {
                b = [small.limbs[0], small.limbs[1], small.limbs[2], 0];
            } else {
                b[0] = small.limbs[0] << shl;
                b[1] = (small.limbs[1] << shl) | (small.limbs[0] >> (64 - shl));
                b[2] = (small.limbs[2] << shl) | (small.limbs[1] >> (64 - shl));
                b[3] = small.limbs[2] >> (64 - shl);
            }
        } else {
            let shr = diff - 64;
            if shr >= 192 {
                sub_sticky = true;
            } else {
                sub_sticky = any_low_bits_words(&small.limbs, shr);
                let w_drop = shr >> 6;
                let b_drop = shr & 63;
                for (i, slot) in b.iter_mut().take(3).enumerate() {
                    let s_i = i + w_drop;
                    let lo = small.limbs.get(s_i).copied().unwrap_or(0);
                    *slot = if b_drop == 0 {
                        lo
                    } else {
                        let hi = small.limbs.get(s_i + 1).copied().unwrap_or(0);
                        (lo >> b_drop) | (hi << (64 - b_drop))
                    };
                }
            }
        }

        // Exact value has magnitude `(A - B - eps) * 2^base_exp` with `0 < eps < 1` when `sub_sticky`.
        // Note `(A - B - eps) = (A - B - 1) + (1 - eps)` where `0 < 1 - eps < 1`!
        // Thus borrowing 1 when `sub_sticky` is true turns `-eps` into `+(1 - eps)`, i.e., `extra_sticky = true`!
        let mut out = [0u64; 4];
        let mut borrow = u64::from(sub_sticky);
        for i in 0..4 {
            let (d1, b1) = a[i].overflowing_sub(b[i]);
            let (d2, b2) = d1.overflowing_sub(borrow);
            out[i] = d2;
            borrow = u64::from(b1) + u64::from(b2);
        }
        debug_assert_eq!(borrow, 0);
        pack_rounded(sign, &out, base_exp, sub_sticky, dir)
    }

    pub fn add_dir(self, rhs: Self, dir: RoundDir) -> Self {
        if self.sign == 0 {
            return rhs;
        }
        if rhs.sign == 0 {
            return self;
        }
        if self.sign == rhs.sign {
            if self.cmp_abs(&rhs) != Ordering::Less {
                Self::add_same_sign(self.sign, self, rhs, dir)
            } else {
                Self::add_same_sign(self.sign, rhs, self, dir)
            }
        } else {
            match self.cmp_abs(&rhs) {
                Ordering::Equal => Self::ZERO,
                Ordering::Greater => Self::sub_abs_ordered(self.sign, self, rhs, dir),
                Ordering::Less => Self::sub_abs_ordered(rhs.sign, rhs, self, dir),
            }
        }
    }

    pub fn sub_dir(self, rhs: Self, dir: RoundDir) -> Self {
        self.add_dir(rhs.neg(), dir)
    }

    pub fn add_nearest(self, rhs: Self) -> Self {
        self.add_dir(rhs, RoundDir::Nearest)
    }

    pub fn sub_nearest(self, rhs: Self) -> Self {
        self.sub_dir(rhs, RoundDir::Nearest)
    }

    pub fn mul_dir(self, rhs: Self, dir: RoundDir) -> Self {
        if self.sign == 0 || rhs.sign == 0 {
            return Self::ZERO;
        }
        let mut prod = [0u64; 6];
        for i in 0..3 {
            let mut carry = 0u128;
            let ai = self.limbs[i] as u128;
            for j in 0..3 {
                let acc = (prod[i + j] as u128) + ai * (rhs.limbs[j] as u128) + carry;
                prod[i + j] = acc as u64;
                carry = acc >> 64;
            }
            prod[i + 3] = carry as u64;
        }
        pack_rounded(
            self.sign * rhs.sign,
            &prod,
            self.exp2 + rhs.exp2,
            false,
            dir,
        )
    }

    pub fn mul_nearest(self, rhs: Self) -> Self {
        self.mul_dir(rhs, RoundDir::Nearest)
    }

    pub fn div_dir(self, rhs: Self, dir: RoundDir) -> Result<Self, Error> {
        if rhs.sign == 0 {
            return Err(Error::Singular);
        }
        if self.sign == 0 {
            return Ok(Self::ZERO);
        }
        // Compute exact floor quotient & remainder of `(self.limbs << 193)` divided by `rhs.limbs`:
        // Since `2^191 <= self.limbs, rhs.limbs < 2^192` (`den[2] >= 1 << 63`),
        // `(self.limbs << 193) / rhs.limbs` lies in `(2^192, 2^194)`, giving 193..194 quotient bits
        // plus exact sticky remainder flag `rem != 0`.
        let num = [
            0u64,
            0u64,
            0u64,
            self.limbs[0] << 1,
            (self.limbs[1] << 1) | (self.limbs[0] >> 63),
            (self.limbs[2] << 1) | (self.limbs[1] >> 63),
            self.limbs[2] >> 63,
        ];
        let den = rhs.limbs;
        let mut q = [0u64; 4];
        let mut rem = [num[4], num[5], num[6]];

        let gt4 = |a: &[u64; 4], b: &[u64; 4]| -> bool {
            a[3] > b[3]
                || (a[3] == b[3]
                    && (a[2] > b[2]
                        || (a[2] == b[2] && (a[1] > b[1] || (a[1] == b[1] && a[0] > b[0])))))
        };
        let sub4_3 = |a: &mut [u64; 4], d: &[u64; 3]| {
            let (x0, b0) = a[0].overflowing_sub(d[0]);
            let (x1, b1a) = a[1].overflowing_sub(d[1]);
            let (x1, b1b) = x1.overflowing_sub(u64::from(b0));
            let (x2, b2a) = a[2].overflowing_sub(d[2]);
            let (x2, b2b) = x2.overflowing_sub(u64::from(b1a) + u64::from(b1b));
            let x3 = a[3].wrapping_sub(u64::from(b2a) + u64::from(b2b));
            *a = [x0, x1, x2, x3];
        };
        let sub4 = |a: &mut [u64; 4], b: &[u64; 4]| {
            let mut borrow = 0u64;
            for i in 0..4 {
                let (d1, c1) = a[i].overflowing_sub(b[i]);
                let (d2, c2) = d1.overflowing_sub(borrow);
                a[i] = d2;
                borrow = u64::from(c1) + u64::from(c2);
            }
        };

        // Base-2^64 Knuth division (TAOCP Vol. 2 §4.3.1 Theorem B: since `den[2] >= 2^63`,
        // `q_true <= q_hat <= q_true + 2`):
        for word_idx in (0..4).rev() {
            let mut r = [num[word_idx], rem[0], rem[1], rem[2]];
            let mut q_hat = if r[3] >= den[2] {
                u64::MAX
            } else {
                let top = (u128::from(r[3]) << 64) | u128::from(r[2]);
                (top / u128::from(den[2])) as u64
            };
            let q128 = u128::from(q_hat);
            let m0 = q128 * u128::from(den[0]);
            let m1 = q128 * u128::from(den[1]) + (m0 >> 64);
            let m2 = q128 * u128::from(den[2]) + (m1 >> 64);
            let mut prod = [m0 as u64, m1 as u64, m2 as u64, (m2 >> 64) as u64];
            while gt4(&prod, &r) {
                q_hat -= 1;
                sub4_3(&mut prod, &den);
            }
            sub4(&mut r, &prod);
            debug_assert_eq!(r[3], 0);
            rem = [r[0], r[1], r[2]];
            q[word_idx] = q_hat;
        }
        let rem_nonzero = rem[0] != 0 || rem[1] != 0 || rem[2] != 0;
        Ok(pack_rounded(
            self.sign * rhs.sign,
            &q,
            self.exp2 - rhs.exp2 - 193,
            rem_nonzero,
            dir,
        ))
    }

    pub fn div_nearest(self, rhs: Self) -> Result<Self, Error> {
        self.div_dir(rhs, RoundDir::Nearest)
    }

    /// High-precision (~192-bit) Newton square root for non-negative `self` (used for
    /// analytic predictor seeding; certificates verify algebraic polynomial equations directly).
    pub fn sqrt_nearest(self) -> Result<Self, Error> {
        if self.sign < 0 {
            return Err(Error::Singular);
        }
        if self.sign == 0 {
            return Ok(Self::ZERO);
        }
        // Seed in `f64` after factoring out even exponent `2 * k` so `f64` never underflows!
        let top_exp = self.exp2 + 191;
        let half_k = top_exp.div_euclid(2);
        let scaled = self.scale_pow2(-2 * half_k); // in `[1, 4)`
        let seed_f64 = scaled.to_f64_nearest().max(0.5).sqrt();
        let mut x = Self::from_f64(seed_f64)?.scale_pow2(half_k);
        for _ in 0..4 {
            let q = self.div_nearest(x)?;
            x = x.add_nearest(q).scale_pow2(-1);
        }
        Ok(x)
    }
}

/// Outward-rounded 192-bit interval `[lo, hi]` with `lo <= hi`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct BfIv {
    pub lo: Bf,
    pub hi: Bf,
}

pub(super) type BfR<T> = Result<T, Error>;

impl BfIv {
    pub const ZERO: Self = Self {
        lo: Bf::ZERO,
        hi: Bf::ZERO,
    };

    pub const ONE: Self = Self {
        lo: Bf::ONE,
        hi: Bf::ONE,
    };

    pub fn point(x: Bf) -> Self {
        Self { lo: x, hi: x }
    }

    pub fn checked(lo: Bf, hi: Bf) -> BfR<Self> {
        if lo.cmp_val(&hi) == Ordering::Greater {
            return Err(Error::Singular);
        }
        Ok(Self { lo, hi })
    }

    pub fn from_f64_point(x: f64) -> BfR<Self> {
        Ok(Self::point(Bf::from_f64(x)?))
    }

    pub fn is_zero(&self) -> bool {
        self.lo.is_zero() && self.hi.is_zero()
    }

    pub fn contains_zero(&self) -> bool {
        self.lo.sign <= 0 && self.hi.sign >= 0
    }

    pub fn mid(&self) -> Bf {
        self.lo.add_nearest(self.hi).scale_pow2(-1)
    }

    pub fn neg(self) -> Self {
        Self {
            lo: self.hi.neg(),
            hi: self.lo.neg(),
        }
    }

    pub fn abs_max(&self) -> Bf {
        self.lo.abs().max_val(self.hi.abs())
    }

    pub fn abs_min(&self) -> Bf {
        if self.contains_zero() {
            Bf::ZERO
        } else {
            self.lo.abs().min_val(self.hi.abs())
        }
    }

    pub fn add(self, rhs: Self) -> Self {
        Self {
            lo: self.lo.add_dir(rhs.lo, RoundDir::Down),
            hi: self.hi.add_dir(rhs.hi, RoundDir::Up),
        }
    }

    pub fn sub(self, rhs: Self) -> Self {
        Self {
            lo: self.lo.sub_dir(rhs.hi, RoundDir::Down),
            hi: self.hi.sub_dir(rhs.lo, RoundDir::Up),
        }
    }

    pub fn mul(self, rhs: Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::ZERO;
        }
        let lo_p = [
            self.lo.mul_dir(rhs.lo, RoundDir::Down),
            self.lo.mul_dir(rhs.hi, RoundDir::Down),
            self.hi.mul_dir(rhs.lo, RoundDir::Down),
            self.hi.mul_dir(rhs.hi, RoundDir::Down),
        ];
        let hi_p = [
            self.lo.mul_dir(rhs.lo, RoundDir::Up),
            self.lo.mul_dir(rhs.hi, RoundDir::Up),
            self.hi.mul_dir(rhs.lo, RoundDir::Up),
            self.hi.mul_dir(rhs.hi, RoundDir::Up),
        ];
        let lo = lo_p.into_iter().reduce(Bf::min_val).unwrap_or(Bf::ZERO);
        let hi = hi_p.into_iter().reduce(Bf::max_val).unwrap_or(Bf::ZERO);
        Self { lo, hi }
    }

    pub fn scale_pow2(self, k: i32) -> Self {
        Self {
            lo: self.lo.scale_pow2(k),
            hi: self.hi.scale_pow2(k),
        }
    }

    pub fn div_pos(self, den: Self) -> BfR<Self> {
        if den.lo.sign <= 0 {
            return Err(Error::Singular);
        }
        if self.is_zero() {
            return Ok(Self::ZERO);
        }
        let lo = if self.lo.sign >= 0 {
            self.lo.div_dir(den.hi, RoundDir::Down)?
        } else {
            self.lo.div_dir(den.lo, RoundDir::Down)?
        };
        let hi = if self.hi.sign >= 0 {
            self.hi.div_dir(den.lo, RoundDir::Up)?
        } else {
            self.hi.div_dir(den.hi, RoundDir::Up)?
        };
        Ok(Self { lo, hi })
    }

    #[cfg(test)]
    pub fn square(self) -> Self {
        let mn = self.abs_min();
        let mx = self.abs_max();
        Self {
            lo: mn.mul_dir(mn, RoundDir::Down),
            hi: mx.mul_dir(mx, RoundDir::Up),
        }
    }

    pub fn hull(self, rhs: Self) -> Self {
        Self {
            lo: self.lo.min_val(rhs.lo),
            hi: self.hi.max_val(rhs.hi),
        }
    }

    pub fn intersect(self, rhs: Self) -> BfR<Self> {
        Self::checked(self.lo.max_val(rhs.lo), self.hi.min_val(rhs.hi))
    }
}

pub(super) fn add3_bf(a: [Bf; 3], b: [Bf; 3]) -> [Bf; 3] {
    [
        a[0].add_nearest(b[0]),
        a[1].add_nearest(b[1]),
        a[2].add_nearest(b[2]),
    ]
}

pub(super) fn sub3_bf(a: [Bf; 3], b: [Bf; 3]) -> [Bf; 3] {
    [
        a[0].sub_nearest(b[0]),
        a[1].sub_nearest(b[1]),
        a[2].sub_nearest(b[2]),
    ]
}

pub(super) fn scale3_bf(a: [Bf; 3], s: Bf) -> [Bf; 3] {
    [
        a[0].mul_nearest(s),
        a[1].mul_nearest(s),
        a[2].mul_nearest(s),
    ]
}

pub(super) fn dot3_bf(a: [Bf; 3], b: [Bf; 3]) -> Bf {
    a[0].mul_nearest(b[0])
        .add_nearest(a[1].mul_nearest(b[1]))
        .add_nearest(a[2].mul_nearest(b[2]))
}

pub(super) fn cross3_bf(a: [Bf; 3], b: [Bf; 3]) -> [Bf; 3] {
    [
        a[1].mul_nearest(b[2]).sub_nearest(a[2].mul_nearest(b[1])),
        a[2].mul_nearest(b[0]).sub_nearest(a[0].mul_nearest(b[2])),
        a[0].mul_nearest(b[1]).sub_nearest(a[1].mul_nearest(b[0])),
    ]
}

pub(super) fn norm3_sq_bf(a: [Bf; 3]) -> Bf {
    dot3_bf(a, a)
}

pub(super) fn point_to_bf3(p: Point) -> BfR<[Bf; 3]> {
    Ok([
        Bf::from_f64(p[0])?,
        Bf::from_f64(p[1])?,
        Bf::from_f64(p[2])?,
    ])
}

pub(super) fn add3_bf_iv(a: [BfIv; 3], b: [BfIv; 3]) -> [BfIv; 3] {
    [a[0].add(b[0]), a[1].add(b[1]), a[2].add(b[2])]
}

pub(super) fn sub3_bf_iv(a: [BfIv; 3], b: [BfIv; 3]) -> [BfIv; 3] {
    [a[0].sub(b[0]), a[1].sub(b[1]), a[2].sub(b[2])]
}

pub(super) fn scale3_bf_iv(a: [BfIv; 3], s: BfIv) -> [BfIv; 3] {
    [a[0].mul(s), a[1].mul(s), a[2].mul(s)]
}

pub(super) fn div3_pos_bf_iv(a: [BfIv; 3], den: BfIv) -> BfR<[BfIv; 3]> {
    Ok([a[0].div_pos(den)?, a[1].div_pos(den)?, a[2].div_pos(den)?])
}

pub(super) fn dot3_bf_iv(a: [BfIv; 3], b: [BfIv; 3]) -> BfIv {
    a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
}

pub(super) fn cross3_bf_iv(a: [BfIv; 3], b: [BfIv; 3]) -> [BfIv; 3] {
    [
        a[1].mul(b[2]).sub(a[2].mul(b[1])),
        a[2].mul(b[0]).sub(a[0].mul(b[2])),
        a[0].mul(b[1]).sub(a[1].mul(b[0])),
    ]
}

fn xyz4_bf_iv(a: [BfIv; 4]) -> [BfIv; 3] {
    [a[0], a[1], a[2]]
}

/// Exact cross product of two `f64` vectors in 192-bit `Bf` (`53 + 53 + 1 = 107 <= 192` bits,
/// so `N_chart = e1 x e2` is 100% bit-exact with `N_chart . e1 == 0` and `N_chart . e2 == 0`!).
pub(super) fn exact_chart_normal_bf(e1: Point, e2: Point) -> BfR<([Bf; 3], [Bf; 3], [Bf; 3])> {
    let e1_b = point_to_bf3(e1)?;
    let e2_b = point_to_bf3(e2)?;
    let n_b = cross3_bf(e1_b, e2_b);
    if norm3_sq_bf(n_b).is_zero() {
        return Err(Error::Singular);
    }
    Ok((e1_b, e2_b, n_b))
}

/// Gaussian elimination with partial pivoting on a `4x4` linear system in 192-bit `Bf`.
pub(super) fn solve_4x4_bf(mut m: [[Bf; 5]; 4]) -> Option<[Bf; 4]> {
    let tiny = Bf::from_f64(1e-45).ok()?;
    for row in &mut m {
        let s = row[..4]
            .iter()
            .copied()
            .map(Bf::abs)
            .reduce(Bf::max_val)
            .unwrap_or(Bf::ZERO);
        if s.cmp_val(&tiny) != Ordering::Greater {
            return None;
        }
        for x in row {
            *x = x.div_nearest(s).ok()?;
        }
    }
    for k in 0..4 {
        let piv = (k..4).max_by(|&i, &j| m[i][k].abs().cmp_val(&m[j][k].abs()))?;
        m.swap(k, piv);
        let p = m[k][k];
        if p.abs().cmp_val(&tiny) != Ordering::Greater {
            return None;
        }
        for x in &mut m[k][k..] {
            *x = x.div_nearest(p).ok()?;
        }
        let prow = m[k];
        for (i, row) in m.iter_mut().enumerate() {
            if i == k || row[k].is_zero() {
                continue;
            }
            let f = row[k];
            for (x, &y) in row[k..].iter_mut().zip(&prow[k..]) {
                *x = x.sub_nearest(f.mul_nearest(y));
            }
        }
    }
    Some(m.map(|r| r[4]))
}

pub(super) fn invert_4x4_bf(a: [[Bf; 4]; 4]) -> Option<[[Bf; 4]; 4]> {
    let mut cols = [[Bf::ZERO; 4]; 4];
    for (c, col) in cols.iter_mut().enumerate() {
        let mut aug = [[Bf::ZERO; 5]; 4];
        for r in 0..4 {
            aug[r][..4].copy_from_slice(&a[r]);
            aug[r][4] = if r == c { Bf::ONE } else { Bf::ZERO };
        }
        *col = solve_4x4_bf(aug)?;
    }
    Some(std::array::from_fn(|r| std::array::from_fn(|c| cols[c][r])))
}

pub(super) fn solve_3x3_bf(mut m: [[Bf; 4]; 3]) -> Option<[Bf; 3]> {
    let tiny = Bf::from_f64(1e-45).ok()?;
    for row in &mut m {
        let s = row[..3]
            .iter()
            .copied()
            .map(Bf::abs)
            .reduce(Bf::max_val)
            .unwrap_or(Bf::ZERO);
        if s.cmp_val(&tiny) != Ordering::Greater {
            return None;
        }
        for x in row {
            *x = x.div_nearest(s).ok()?;
        }
    }
    for k in 0..3 {
        let piv = (k..3).max_by(|&i, &j| m[i][k].abs().cmp_val(&m[j][k].abs()))?;
        m.swap(k, piv);
        let p = m[k][k];
        if p.abs().cmp_val(&tiny) != Ordering::Greater {
            return None;
        }
        for x in &mut m[k][k..] {
            *x = x.div_nearest(p).ok()?;
        }
        let prow = m[k];
        for (i, row) in m.iter_mut().enumerate() {
            if i == k || row[k].is_zero() {
                continue;
            }
            let f = row[k];
            for (x, &y) in row[k..].iter_mut().zip(&prow[k..]) {
                *x = x.sub_nearest(f.mul_nearest(y));
            }
        }
    }
    Some(m.map(|r| r[3]))
}

pub(super) fn invert_3x3_bf(a: [[Bf; 3]; 3]) -> Option<[[Bf; 3]; 3]> {
    let mut cols = [[Bf::ZERO; 3]; 3];
    for (c, col) in cols.iter_mut().enumerate() {
        let mut aug = [[Bf::ZERO; 4]; 3];
        for r in 0..3 {
            aug[r][..3].copy_from_slice(&a[r]);
            aug[r][3] = if r == c { Bf::ONE } else { Bf::ZERO };
        }
        *col = solve_3x3_bf(aug)?;
    }
    Some(std::array::from_fn(|r| std::array::from_fn(|c| cols[c][r])))
}

/// Stage-centered 1D outward-rounded 192-bit interval de Boor evaluation on active span `span`.
fn de_boor_1d_bf_iv(
    pts: &[[BfIv; 4]],
    knots: &[f64],
    span: usize,
    deg: usize,
    t: BfIv,
) -> BfR<[BfIv; 4]> {
    debug_assert_eq!(pts.len(), deg + 1);
    if deg == 0 {
        return Ok(pts[0]);
    }
    let first = span - deg;
    let mut stack_buf = [[BfIv::ZERO; 4]; 8];
    let mut heap_buf;
    let d: &mut [[BfIv; 4]] = if deg < 8 {
        stack_buf[..=deg].copy_from_slice(pts);
        &mut stack_buf[..=deg]
    } else {
        heap_buf = pts.to_vec();
        &mut heap_buf[..]
    };
    let unit_iv = BfIv {
        lo: Bf::ZERO,
        hi: Bf::ONE,
    };
    for r in 1..=deg {
        for k in (r..=deg).rev() {
            let left_k = BfIv::from_f64_point(knots[first + k])?;
            let right_k = BfIv::from_f64_point(knots[first + k + deg + 1 - r])?;
            let den = right_k.sub(left_k);
            let alpha = t.sub(left_k).div_pos(den)?.intersect(unit_iv)?;
            let a0_val = alpha.mid().max_val(Bf::ZERO).min_val(Bf::ONE);
            let a0 = BfIv::point(a0_val);
            let one_minus_a0 = BfIv::ONE.sub(a0);
            let d_alpha = alpha.sub(a0);
            let prev_a = d[k - 1];
            let prev_b = d[k];
            for m in 0..4 {
                let diff = prev_b[m].sub(prev_a[m]);
                let interp = prev_a[m].add(alpha.mul(diff));
                let centered = one_minus_a0
                    .mul(prev_a[m])
                    .add(a0.mul(prev_b[m]))
                    .add(d_alpha.mul(diff));
                let tight = centered.intersect(interp).unwrap_or(centered);
                d[k][m] = tight.intersect(prev_a[m].hull(prev_b[m]))?;
            }
        }
    }
    Ok(d[deg])
}

#[derive(Clone)]
struct HomGridBfIv {
    nu: usize,
    nv: usize,
    values: Vec<[BfIv; 4]>,
}

impl HomGridBfIv {
    fn derivative(&self, axis: usize, order: usize, original: &Axis, first: usize) -> BfR<Self> {
        let degree = original.degree();
        let step = if axis == 0 { 1 } else { self.nu };
        let nu = self.nu - usize::from(axis == 0);
        let nv = self.nv - usize::from(axis == 1);
        let knots = original.knots();
        let scales = (0..if axis == 0 { nu } else { nv })
            .map(|i| {
                let idx = first + i;
                let den = BfIv::from_f64_point(knots[idx + degree + 1])?
                    .sub(BfIv::from_f64_point(knots[idx + order + 1])?);
                BfIv::point(Bf::from_i64((degree - order) as i64)).div_pos(den)
            })
            .collect::<BfR<Vec<_>>>()?;
        let mut values = Vec::with_capacity(nu * nv);
        for j in 0..nv {
            for i in 0..nu {
                let k = j * self.nu + i;
                let a = self.values[k];
                let b = self.values[k + step];
                let s = scales[if axis == 0 { i } else { j }];
                values.push([
                    b[0].sub(a[0]).mul(s),
                    b[1].sub(a[1]).mul(s),
                    b[2].sub(a[2]).mul(s),
                    b[3].sub(a[3]).mul(s),
                ]);
            }
        }
        Ok(Self { nu, nv, values })
    }

    #[allow(clippy::too_many_arguments)]
    fn evaluate_de_boor(
        &self,
        u: &Axis,
        iu: usize,
        ord_u: usize,
        tu: BfIv,
        v: &Axis,
        iv: usize,
        ord_v: usize,
        tv: BfIv,
    ) -> BfR<[BfIv; 4]> {
        let ku = &u.knots()[ord_u..u.knots().len() - ord_u];
        let kv = &v.knots()[ord_v..v.knots().len() - ord_v];
        let deg_u = u.degree() - ord_u;
        let deg_v = v.degree() - ord_v;
        let sp_u = iu - ord_u;
        let sp_v = iv - ord_v;
        let mut row_vals = [[BfIv::ZERO; 4]; 8];
        let mut row_vec;
        let rows: &mut [[BfIv; 4]] = if self.nv <= 8 {
            &mut row_vals[..self.nv]
        } else {
            row_vec = vec![[BfIv::ZERO; 4]; self.nv];
            &mut row_vec[..]
        };
        for (j, dst) in rows.iter_mut().enumerate() {
            let row_slice = &self.values[j * self.nu..(j + 1) * self.nu];
            *dst = de_boor_1d_bf_iv(row_slice, ku, sp_u, deg_u, tu)?;
        }
        de_boor_1d_bf_iv(rows, kv, sp_v, deg_v, tv)
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct BoxJetsBf {
    pub point: [BfIv; 3],
    pub du: [BfIv; 3],
    pub dv: [BfIv; 3],
    pub duu: [BfIv; 3],
    pub duv: [BfIv; 3],
    pub dvv: [BfIv; 3],
}

/// Evaluate 192-bit outward-rounded position and parametric derivatives (`max_order <= 2`)
/// of `surface` over `uv` inside active span `span = [iu, iv]`, reading stored `f64` poles,
/// weights, and knots bit-for-bit without refitting.
pub(super) fn eval_surface_box_jets_bf(
    surface: &Surface,
    span: [usize; 2],
    uv: [BfIv; 2],
    max_order: usize,
) -> BfR<BoxJetsBf> {
    let (u, v) = surface.axes();
    let [iu, iv] = span;
    let u0 = iu - u.degree();
    let v0 = iv - v.degree();
    let nu = u.pole_count();
    let first = v0 * nu + u0;
    let u_mid = uv[0]
        .mid()
        .to_f64_nearest()
        .clamp(u.knots()[iu], u.knots()[iu + 1]);
    let v_mid = uv[1]
        .mid()
        .to_f64_nearest()
        .clamp(v.knots()[iv], v.knots()[iv + 1]);
    let origin = surface
        .jet_ordered(u_mid, v_mid, 0)
        .ok()
        .map(|j| j[0][0])
        .filter(|pt| pt.iter().all(|x| x.is_finite()))
        .unwrap_or_else(|| surface.poles()[first]);
    let origin_iv = [
        BfIv::from_f64_point(origin[0])?,
        BfIv::from_f64_point(origin[1])?,
        BfIv::from_f64_point(origin[2])?,
    ];
    let first_w = surface.weights()[first];
    let mut const_w = true;
    let mut pos_hull: Option<[BfIv; 3]> = None;
    let mut values = Vec::with_capacity((u.degree() + 1) * (v.degree() + 1));
    for row in v0..=iv {
        for col in u0..=iu {
            let idx = row * nu + col;
            let w_f = surface.weights()[idx];
            const_w &= w_f == first_w;
            let w_iv = BfIv::from_f64_point(w_f)?;
            let p = surface.poles()[idx];
            let q = [
                BfIv::from_f64_point(p[0])?.sub(origin_iv[0]),
                BfIv::from_f64_point(p[1])?.sub(origin_iv[1]),
                BfIv::from_f64_point(p[2])?.sub(origin_iv[2]),
            ];
            values.push([q[0].mul(w_iv), q[1].mul(w_iv), q[2].mul(w_iv), w_iv]);
            pos_hull = Some(match pos_hull {
                Some(old) => std::array::from_fn(|n| old[n].hull(q[n])),
                None => q,
            });
        }
    }
    let grid = HomGridBfIv {
        nu: u.degree() + 1,
        nv: v.degree() + 1,
        values,
    };
    let mut h = [[[BfIv::ZERO; 4]; 3]; 3];
    for (a, h_a) in h.iter_mut().enumerate().take(max_order + 1) {
        for (b, slot) in h_a.iter_mut().enumerate().take((max_order - a) + 1) {
            if a > u.degree() || b > v.degree() {
                continue;
            }
            let mut red = grid.clone();
            for ord in 0..a {
                red = red.derivative(0, ord, u, u0)?;
            }
            for ord in 0..b {
                red = red.derivative(1, ord, v, v0)?;
            }
            *slot = red.evaluate_de_boor(u, iu, a, uv[0], v, iv, b, uv[1])?;
        }
    }
    if const_w {
        h[0][0][3] = BfIv::from_f64_point(first_w)?;
        for (a, h_a) in h.iter_mut().enumerate() {
            for (b, slot) in h_a.iter_mut().enumerate().take((2 - a) + 1) {
                if a + b > 0 {
                    slot[3] = BfIv::ZERO;
                }
            }
        }
    }
    let w = h[0][0][3];
    let hull = pos_hull.ok_or(Error::InvalidInput)?;
    let mut p = div3_pos_bf_iv(xyz4_bf_iv(h[0][0]), w)?;
    for (entry, bound) in p.iter_mut().zip(hull) {
        *entry = entry.intersect(bound)?;
    }
    let point = add3_bf_iv(p, origin_iv);
    if max_order == 0 {
        return Ok(BoxJetsBf {
            point,
            du: [BfIv::ZERO; 3],
            dv: [BfIv::ZERO; 3],
            duu: [BfIv::ZERO; 3],
            duv: [BfIv::ZERO; 3],
            dvv: [BfIv::ZERO; 3],
        });
    }
    let wu = h[1][0][3];
    let wv = h[0][1][3];
    let du = div3_pos_bf_iv(sub3_bf_iv(xyz4_bf_iv(h[1][0]), scale3_bf_iv(p, wu)), w)?;
    let dv = div3_pos_bf_iv(sub3_bf_iv(xyz4_bf_iv(h[0][1]), scale3_bf_iv(p, wv)), w)?;
    if max_order == 1 {
        return Ok(BoxJetsBf {
            point,
            du,
            dv,
            duu: [BfIv::ZERO; 3],
            duv: [BfIv::ZERO; 3],
            dvv: [BfIv::ZERO; 3],
        });
    }
    let duu = div3_pos_bf_iv(
        sub3_bf_iv(
            sub3_bf_iv(xyz4_bf_iv(h[2][0]), scale3_bf_iv(p, h[2][0][3])),
            scale3_bf_iv(du, wu.scale_pow2(1)),
        ),
        w,
    )?;
    let dvv = div3_pos_bf_iv(
        sub3_bf_iv(
            sub3_bf_iv(xyz4_bf_iv(h[0][2]), scale3_bf_iv(p, h[0][2][3])),
            scale3_bf_iv(dv, wv.scale_pow2(1)),
        ),
        w,
    )?;
    let duv = div3_pos_bf_iv(
        sub3_bf_iv(
            sub3_bf_iv(xyz4_bf_iv(h[1][1]), scale3_bf_iv(p, h[1][1][3])),
            add3_bf_iv(scale3_bf_iv(du, wv), scale3_bf_iv(dv, wu)),
        ),
        w,
    )?;
    Ok(BoxJetsBf {
        point,
        du,
        dv,
        duu,
        duv,
        dvv,
    })
}

#[derive(Clone, Copy, Debug)]
pub(super) struct PointJetsBf {
    pub point: [Bf; 3],
    pub du: [Bf; 3],
    pub dv: [Bf; 3],
    pub duu: [Bf; 3],
    pub duv: [Bf; 3],
    pub dvv: [Bf; 3],
}

/// Convenience 192-bit point 0/1/2-jet evaluator (midpoint of point-interval `BoxJetsBf`).
pub(super) fn eval_surface_point_jets_bf(
    surface: &Surface,
    span: [usize; 2],
    uv: [Bf; 2],
    max_order: usize,
) -> BfR<PointJetsBf> {
    let j = eval_surface_box_jets_bf(
        surface,
        span,
        [BfIv::point(uv[0]), BfIv::point(uv[1])],
        max_order,
    )?;
    Ok(PointJetsBf {
        point: j.point.map(|c| c.mid()),
        du: j.du.map(|c| c.mid()),
        dv: j.dv.map(|c| c.mid()),
        duu: j.duu.map(|c| c.mid()),
        duv: j.duv.map(|c| c.mid()),
        dvv: j.dvv.map(|c| c.mid()),
    })
}

/// Rigorous 1D degree-7 192-bit Taylor Model over `s in [-h, +h]` (`h >= 0`):
/// encloses every value `f(s)` inside `\sum_{m=0}^7 coeffs[m] * s^m + rem`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Taylor8Bf {
    pub coeffs: [BfIv; 8],
    pub rem: BfIv,
}

/// Precomputed exact outward powers `S^m` of `S = [-h, +h]` for `m = 0..=14`:
/// - Even `m = 2k`: `[0, (h^m)_up]`;
/// - Odd `m = 2k + 1`: `[-(h^m)_up, +(h^m)_up]`.
#[derive(Clone, Copy, Debug)]
pub(super) struct SymRadiusPowers {
    pub h: Bf,
    pub p: [BfIv; 15],
}

impl SymRadiusPowers {
    pub fn new(h: Bf) -> BfR<Self> {
        if h.sign < 0 {
            return Err(Error::Singular);
        }
        let mut p = [BfIv::ZERO; 15];
        p[0] = BfIv::ONE;
        let mut cur_hi = Bf::ONE;
        for (m, slot) in p.iter_mut().enumerate().skip(1) {
            cur_hi = cur_hi.mul_dir(h, RoundDir::Up);
            *slot = if (m & 1) == 0 {
                BfIv {
                    lo: Bf::ZERO,
                    hi: cur_hi,
                }
            } else {
                BfIv {
                    lo: cur_hi.neg(),
                    hi: cur_hi,
                }
            };
        }
        Ok(Self { h, p })
    }
}

fn split_bernstein_deg7_bf_iv(ctrl: &[BfIv; 8]) -> ([BfIv; 8], [BfIv; 8]) {
    let mut tri = [[BfIv::ZERO; 8]; 8];
    tri[0] = *ctrl;
    for r in 1..8 {
        for i in 0..(8 - r) {
            tri[r][i] = tri[r - 1][i].add(tri[r - 1][i + 1]).scale_pow2(-1);
        }
    }
    let left = std::array::from_fn(|r| tri[r][0]);
    let right = std::array::from_fn(|r| tri[7 - r][r]);
    (left, right)
}

impl Taylor8Bf {
    pub const ZERO: Self = Self {
        coeffs: [BfIv::ZERO; 8],
        rem: BfIv::ZERO,
    };

    pub fn constant(c: BfIv) -> Self {
        let mut coeffs = [BfIv::ZERO; 8];
        coeffs[0] = c;
        Self {
            coeffs,
            rem: BfIv::ZERO,
        }
    }

    pub fn from_poly_bf(poly: &[Bf]) -> Self {
        let mut coeffs = [BfIv::ZERO; 8];
        for (dst, &c) in coeffs.iter_mut().zip(poly.iter()) {
            *dst = BfIv::point(c);
        }
        Self {
            coeffs,
            rem: BfIv::ZERO,
        }
    }

    pub fn poly_range(&self, rp: &SymRadiusPowers) -> BfIv {
        let mut acc = self.coeffs[0];
        for m in 1..8 {
            if !self.coeffs[m].is_zero() {
                acc = acc.add(self.coeffs[m].mul(rp.p[m]));
            }
        }
        acc
    }

    pub fn range(&self, rp: &SymRadiusPowers) -> BfIv {
        self.poly_range(rp).add(self.rem)
    }

    /// Outward-rounded 192-bit degree-7 Bernstein + 2-level de Casteljau range enclosure
    /// over `s in [-rp.h, +rp.h]`, eliminating `s`-vs-`s^2` power-series dependency bloat
    /// on sub-ULP quadratic/quartic height profiles!
    pub fn tight_range(&self, rp: &SymRadiusPowers) -> BfIv {
        const BINOM: [[i64; 8]; 8] = [
            [1, 0, 0, 0, 0, 0, 0, 0],
            [1, 1, 0, 0, 0, 0, 0, 0],
            [1, 2, 1, 0, 0, 0, 0, 0],
            [1, 3, 3, 1, 0, 0, 0, 0],
            [1, 4, 6, 4, 1, 0, 0, 0],
            [1, 5, 10, 10, 5, 1, 0, 0],
            [1, 6, 15, 20, 15, 6, 1, 0],
            [1, 7, 21, 35, 35, 21, 7, 1],
        ];
        if rp.h.is_zero() {
            return self.coeffs[0].add(self.rem);
        }
        let h_iv = BfIv::point(rp.h);
        let mut h_pow = [BfIv::ONE; 8];
        for m in 1..8 {
            h_pow[m] = h_pow[m - 1].mul(h_iv);
        }
        // `\tilde{P}(z) = \sum_{m=0}^7 d[m] z^m` for `z = s / h in [-1, +1]`:
        let mut d: [BfIv; 8] = std::array::from_fn(|m| self.coeffs[m].mul(h_pow[m]));
        // Horner shift `z = -1 + w` (`w in [0, 2]`):
        for step in 0..7 {
            for m in (step..7).rev() {
                d[m] = d[m].sub(d[m + 1]);
            }
        }
        // Scale `w = 2 * tau` (`tau in [0, 1]`):
        let a: [BfIv; 8] = std::array::from_fn(|k| d[k].scale_pow2(k as i32));
        let mut b = [BfIv::ZERO; 8];
        for j in 0..8 {
            let mut acc = a[0];
            for k in 1..=j {
                if !a[k].is_zero() {
                    let num = BfIv::point(Bf::from_i64(BINOM[j][k]));
                    let den = BfIv::point(Bf::from_i64(BINOM[7][k]));
                    let Ok(ratio) = num.div_pos(den) else {
                        return self.range(rp);
                    };
                    acc = acc.add(a[k].mul(ratio));
                }
            }
            b[j] = acc;
        }
        let (bl, br) = split_bernstein_deg7_bf_iv(&b);
        let (q0, q1) = split_bernstein_deg7_bf_iv(&bl);
        let (q2, q3) = split_bernstein_deg7_bf_iv(&br);
        let mut hull = q0[0];
        for q in [&q0, &q1, &q2, &q3] {
            for &c in q {
                hull = hull.hull(c);
            }
        }
        let naive = self.poly_range(rp);
        let poly_iv = hull.intersect(naive).unwrap_or(hull);
        poly_iv.add(self.rem)
    }

    pub fn add(self, rhs: Self) -> Self {
        Self {
            coeffs: std::array::from_fn(|m| self.coeffs[m].add(rhs.coeffs[m])),
            rem: self.rem.add(rhs.rem),
        }
    }

    pub fn sub(self, rhs: Self) -> Self {
        Self {
            coeffs: std::array::from_fn(|m| self.coeffs[m].sub(rhs.coeffs[m])),
            rem: self.rem.sub(rhs.rem),
        }
    }

    pub fn scale_iv(self, c: BfIv) -> Self {
        Self {
            coeffs: self.coeffs.map(|x| x.mul(c)),
            rem: self.rem.mul(c),
        }
    }

    pub fn mul(self, rhs: Self, rp: &SymRadiusPowers) -> Self {
        let mut coeffs = [BfIv::ZERO; 8];
        let mut tail = [BfIv::ZERO; 7]; // degrees 8..=14
        for (i, &ci) in self.coeffs.iter().enumerate() {
            if ci.is_zero() {
                continue;
            }
            for (j, &rj) in rhs.coeffs.iter().enumerate() {
                if rj.is_zero() {
                    continue;
                }
                let term = ci.mul(rj);
                let deg = i + j;
                if deg < 8 {
                    coeffs[deg] = coeffs[deg].add(term);
                } else {
                    tail[deg - 8] = tail[deg - 8].add(term);
                }
            }
        }
        let mut rem = self.rem.mul(rhs.rem);
        for (k, &t_k) in tail.iter().enumerate() {
            if !t_k.is_zero() {
                rem = rem.add(t_k.mul(rp.p[8 + k]));
            }
        }
        if !rhs.rem.is_zero() {
            rem = rem.add(self.poly_range(rp).mul(rhs.rem));
        }
        if !self.rem.is_zero() {
            rem = rem.add(rhs.poly_range(rp).mul(self.rem));
        }
        Self { coeffs, rem }
    }

    /// Rigorous Taylor-Model quotient `self / den` over `s in [-h, +h]` when `den.range(rp).lo > 0`,
    /// using exact algebraic residual verification `(self - Q_poly * den) / den.range(rp)`.
    pub fn div_pos(self, den: Self, rp: &SymRadiusPowers) -> BfR<Self> {
        let den_range = den.range(rp);
        if den_range.lo.sign <= 0 {
            return Err(Error::Singular);
        }
        let w0 = den.coeffs[0].mid();
        if w0.sign <= 0 {
            return Err(Error::Singular);
        }
        let p_mid: [Bf; 8] = self.coeffs.map(|c| c.mid());
        let w_mid: [Bf; 8] = den.coeffs.map(|c| c.mid());
        let mut q_mid = [Bf::ZERO; 8];
        for m in 0..8 {
            let mut num = p_mid[m];
            for i in 1..=m {
                num = num.sub_nearest(w_mid[i].mul_nearest(q_mid[m - i]));
            }
            q_mid[m] = num.div_nearest(w0)?;
        }
        let q_poly = Self::from_poly_bf(&q_mid);
        let residual = self.sub(q_poly.mul(den, rp)).range(rp);
        Ok(Self {
            coeffs: q_poly.coeffs,
            rem: residual.div_pos(den_range)?,
        })
    }
}

fn de_boor_1d_taylor8(
    pts: &[[Taylor8Bf; 4]],
    knots: &[f64],
    span: usize,
    deg: usize,
    t: Taylor8Bf,
    rp: &SymRadiusPowers,
) -> BfR<[Taylor8Bf; 4]> {
    debug_assert_eq!(pts.len(), deg + 1);
    if deg == 0 {
        return Ok(pts[0]);
    }
    let first = span - deg;
    let mut stack_buf = [[Taylor8Bf::ZERO; 4]; 8];
    let mut heap_buf;
    let d: &mut [[Taylor8Bf; 4]] = if deg < 8 {
        stack_buf[..=deg].copy_from_slice(pts);
        &mut stack_buf[..=deg]
    } else {
        heap_buf = pts.to_vec();
        &mut heap_buf[..]
    };
    let one = Taylor8Bf::constant(BfIv::ONE);
    for r in 1..=deg {
        for k in (r..=deg).rev() {
            let left_k = BfIv::from_f64_point(knots[first + k])?;
            let right_k = BfIv::from_f64_point(knots[first + k + deg + 1 - r])?;
            let inv_den = BfIv::ONE.div_pos(right_k.sub(left_k))?;
            let alpha = t.sub(Taylor8Bf::constant(left_k)).scale_iv(inv_den);
            let one_minus_alpha = one.sub(alpha);
            let prev_a = d[k - 1];
            let prev_b = d[k];
            for m in 0..4 {
                d[k][m] = one_minus_alpha
                    .mul(prev_a[m], rp)
                    .add(alpha.mul(prev_b[m], rp));
            }
        }
    }
    Ok(d[deg])
}

pub(super) type SurfaceCurveTaylor8Eval = (
    [Taylor8Bf; 3],
    Option<([Taylor8Bf; 3], [Taylor8Bf; 3])>,
    [BfIv; 2],
);

/// Evaluate `S(u(s), v(s))` (and optionally `(S_u(u(s), v(s)), S_v(u(s), v(s)))`) as a rigorous
/// degree-7 192-bit `Taylor8Bf` over `s in [-h, +h]` inside active span `span = [iu, iv]`,
/// verifying first that `(u(s), v(s))` stays inside `[knots[iu], knots[iu+1]] x [knots[iv], knots[iv+1]]`.
pub(super) fn eval_surface_curve_taylor8_bf(
    surface: &Surface,
    span: [usize; 2],
    u_curve: Taylor8Bf,
    v_curve: Taylor8Bf,
    rp: &SymRadiusPowers,
    want_first_derivs: bool,
) -> BfR<SurfaceCurveTaylor8Eval> {
    let (u, v) = surface.axes();
    let [iu, iv] = span;
    let u_range = u_curve.range(rp);
    let v_range = v_curve.range(rp);
    let ku_lo = Bf::from_f64(u.knots()[iu])?;
    let ku_hi = Bf::from_f64(u.knots()[iu + 1])?;
    let kv_lo = Bf::from_f64(v.knots()[iv])?;
    let kv_hi = Bf::from_f64(v.knots()[iv + 1])?;
    if u_range.lo.cmp_val(&ku_lo) == Ordering::Less
        || u_range.hi.cmp_val(&ku_hi) == Ordering::Greater
        || v_range.lo.cmp_val(&kv_lo) == Ordering::Less
        || v_range.hi.cmp_val(&kv_hi) == Ordering::Greater
    {
        return Err(Error::InvalidInput);
    }

    let u0 = iu - u.degree();
    let v0 = iv - v.degree();
    let nu = u.pole_count();
    let first = v0 * nu + u0;
    let u_mid = u_range
        .mid()
        .to_f64_nearest()
        .clamp(u.knots()[iu], u.knots()[iu + 1]);
    let v_mid = v_range
        .mid()
        .to_f64_nearest()
        .clamp(v.knots()[iv], v.knots()[iv + 1]);
    let origin = surface
        .jet_ordered(u_mid, v_mid, 0)
        .ok()
        .map(|j| j[0][0])
        .filter(|pt| pt.iter().all(|x| x.is_finite()))
        .unwrap_or_else(|| surface.poles()[first]);
    let origin_iv = [
        BfIv::from_f64_point(origin[0])?,
        BfIv::from_f64_point(origin[1])?,
        BfIv::from_f64_point(origin[2])?,
    ];

    let mut values = Vec::with_capacity((u.degree() + 1) * (v.degree() + 1));
    for row in v0..=iv {
        for col in u0..=iu {
            let idx = row * nu + col;
            let w_iv = BfIv::from_f64_point(surface.weights()[idx])?;
            let p = surface.poles()[idx];
            let q = [
                BfIv::from_f64_point(p[0])?.sub(origin_iv[0]),
                BfIv::from_f64_point(p[1])?.sub(origin_iv[1]),
                BfIv::from_f64_point(p[2])?.sub(origin_iv[2]),
            ];
            values.push([q[0].mul(w_iv), q[1].mul(w_iv), q[2].mul(w_iv), w_iv]);
        }
    }
    let grid = HomGridBfIv {
        nu: u.degree() + 1,
        nv: v.degree() + 1,
        values,
    };

    let eval_hom = |g: &HomGridBfIv, ord_u: usize, ord_v: usize| -> BfR<[Taylor8Bf; 4]> {
        let ku = &u.knots()[ord_u..u.knots().len() - ord_u];
        let kv = &v.knots()[ord_v..v.knots().len() - ord_v];
        let deg_u = u.degree() - ord_u;
        let deg_v = v.degree() - ord_v;
        let sp_u = iu - ord_u;
        let sp_v = iv - ord_v;
        let mut rows = vec![[Taylor8Bf::ZERO; 4]; g.nv];
        let mut row_pts = vec![[Taylor8Bf::ZERO; 4]; g.nu];
        for (j, dst) in rows.iter_mut().enumerate() {
            for (i, rp_slot) in row_pts.iter_mut().enumerate() {
                let c = g.values[j * g.nu + i];
                *rp_slot = c.map(Taylor8Bf::constant);
            }
            *dst = de_boor_1d_taylor8(&row_pts, ku, sp_u, deg_u, u_curve, rp)?;
        }
        de_boor_1d_taylor8(&rows, kv, sp_v, deg_v, v_curve, rp)
    };

    let h0 = eval_hom(&grid, 0, 0)?;
    let w = h0[3];
    let p_rel = [
        h0[0].div_pos(w, rp)?,
        h0[1].div_pos(w, rp)?,
        h0[2].div_pos(w, rp)?,
    ];
    let point = [
        p_rel[0].add(Taylor8Bf::constant(origin_iv[0])),
        p_rel[1].add(Taylor8Bf::constant(origin_iv[1])),
        p_rel[2].add(Taylor8Bf::constant(origin_iv[2])),
    ];
    let derivs = if want_first_derivs {
        let du_grid = grid.derivative(0, 0, u, u0)?;
        let h_du = eval_hom(&du_grid, 1, 0)?;
        let w_du = h_du[3];
        let du = [
            h_du[0].sub(p_rel[0].mul(w_du, rp)).div_pos(w, rp)?,
            h_du[1].sub(p_rel[1].mul(w_du, rp)).div_pos(w, rp)?,
            h_du[2].sub(p_rel[2].mul(w_du, rp)).div_pos(w, rp)?,
        ];
        let dv_grid = grid.derivative(1, 0, v, v0)?;
        let h_dv = eval_hom(&dv_grid, 0, 1)?;
        let w_dv = h_dv[3];
        let dv = [
            h_dv[0].sub(p_rel[0].mul(w_dv, rp)).div_pos(w, rp)?,
            h_dv[1].sub(p_rel[1].mul(w_dv, rp)).div_pos(w, rp)?,
            h_dv[2].sub(p_rel[2].mul(w_dv, rp)).div_pos(w, rp)?,
        ];
        Some((du, dv))
    } else {
        None
    };
    Ok((point, derivs, [u_range, v_range]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bf_directed_rounding_and_f64_brackets_are_rigorous() {
        for &val in &[
            0.0,
            1.0,
            -1.0,
            0.1,
            -0.42,
            1e-17,
            -9.928677131848182e-17,
            f64::MIN_POSITIVE,
            -f64::MIN_POSITIVE,
            1e-310,
            -1e-310,
        ] {
            let b = Bf::from_f64(val).unwrap();
            assert_eq!(b.to_f64_nearest(), val);
            assert!(b.to_f64_down() <= val && val <= b.to_f64_up());
        }

        // Exact `1/3` bracket: `3 * [lo, hi]` must contain `1` strictly (`lo < 1 < hi`)!
        let one = BfIv::ONE;
        let three = BfIv::point(Bf::from_i64(3));
        let third = one.div_pos(three).unwrap();
        assert_eq!(third.lo.cmp_val(&third.hi), Ordering::Less);
        let prod = third.mul(three);
        assert!(prod.lo.cmp_val(&Bf::ONE) != Ordering::Greater);
        assert!(prod.hi.cmp_val(&Bf::ONE) != Ordering::Less);
        assert_ne!(prod.lo, prod.hi);

        // `to_f64_down` and `to_f64_up` on `1.0 + 2^-120` must bracket `(1.0, 1.0.next_up())`!
        let tiny = Bf::ONE.scale_pow2(-120);
        let above_one = Bf::ONE.add_dir(tiny, RoundDir::Down);
        assert_eq!(above_one.to_f64_down(), 1.0);
        assert_eq!(above_one.to_f64_up(), 1.0_f64.next_up());

        let below_neg_one = Bf::ONE.neg().sub_dir(tiny, RoundDir::Up);
        assert_eq!(below_neg_one.to_f64_down(), (-1.0_f64).next_down());
        assert_eq!(below_neg_one.to_f64_up(), -1.0);
    }

    #[test]
    fn taylor8_bf_rational_quotient_encloses_true_values_to_eighth_order() {
        // Test `f(s) = (1 + 0.3 s + 0.7 s^2) / (1 + 0.5 s)` on `s in [-0.01, 0.01]`:
        let h = Bf::from_f64(0.01).unwrap();
        let rp = SymRadiusPowers::new(h).unwrap();
        let num = Taylor8Bf::from_poly_bf(&[
            Bf::ONE,
            Bf::from_f64(0.3).unwrap(),
            Bf::from_f64(0.7).unwrap(),
        ]);
        let den = Taylor8Bf::from_poly_bf(&[Bf::ONE, Bf::from_f64(0.5).unwrap()]);
        let q = num.div_pos(den, &rp).unwrap();
        // Remainder width at h = 0.01 must be O(0.5^8 * 0.01^8) < 1e-17!
        let rem_max = q.rem.abs_max().to_f64_up();
        assert!(rem_max < 1e-17, "unexpected remainder {rem_max:e}");

        for k in -5..=5 {
            let s = Bf::from_f64((k as f64) * 0.002).unwrap();
            let s_iv = BfIv::point(s);
            let exact = BfIv::ONE
                .add(BfIv::from_f64_point(0.3).unwrap().mul(s_iv))
                .add(BfIv::from_f64_point(0.7).unwrap().mul(s_iv.square()))
                .div_pos(BfIv::ONE.add(BfIv::from_f64_point(0.5).unwrap().mul(s_iv)))
                .unwrap();
            let mut tm_at_s = q.coeffs[7];
            for m in (0..7).rev() {
                tm_at_s = tm_at_s.mul(s_iv).add(q.coeffs[m]);
            }
            tm_at_s = tm_at_s.add(q.rem);
            assert!(
                tm_at_s.lo.cmp_val(&exact.hi) != Ordering::Greater
                    && exact.lo.cmp_val(&tm_at_s.hi) != Ordering::Greater
            );
        }
    }

    #[test]
    fn taylor8_bf_tight_range_eliminates_power_dependency_loss() {
        // `P(s) = -1e-17 - 1.44*(s + 0.003)^2 = (-1e-17 - 1.44*9e-6) - 2.88*0.003*s - 1.44*s^2`
        // on `s in [-0.003, +0.003]`: exact maximum at `s = -0.003` is `-1e-17 < 0`,
        // whereas naive power-interval evaluation gives `+1.296e-5 > 0`.
        let h = Bf::from_f64(0.003).unwrap();
        let rp = SymRadiusPowers::new(h).unwrap();
        let neg_eps = Bf::from_f64(-1.0e-17).unwrap();
        let k = Bf::from_f64(-1.44).unwrap();
        let c0 = neg_eps.add_nearest(k.mul_nearest(h).mul_nearest(h));
        let c1 = k.scale_pow2(1).mul_nearest(h);
        let c2 = k;
        let tm = Taylor8Bf::from_poly_bf(&[c0, c1, c2]);
        assert!(tm.poly_range(&rp).hi.sign > 0);
        let tight = tm.tight_range(&rp);
        assert!(tight.hi.sign < 0, "expected strict < 0, got {tight:?}");
        assert!(tight.hi.to_f64_up() <= -9.0e-18);
    }

    fn div_dir_bit_reference(lhs: Bf, rhs: Bf, dir: RoundDir) -> Result<Bf, Error> {
        if rhs.sign == 0 {
            return Err(Error::Singular);
        }
        if lhs.sign == 0 {
            return Ok(Bf::ZERO);
        }
        let num = [
            0u64,
            0u64,
            0u64,
            lhs.limbs[0] << 1,
            (lhs.limbs[1] << 1) | (lhs.limbs[0] >> 63),
            (lhs.limbs[2] << 1) | (lhs.limbs[1] >> 63),
            lhs.limbs[2] >> 63,
        ];
        let den = rhs.limbs;
        let mut q = [0u64; 4];
        let mut rem = [num[4], num[5], num[6], 0u64];
        let ge_rem_den = |r: &[u64; 4], d: &[u64; 3]| -> bool {
            if r[3] != 0 {
                return true;
            }
            r[2] > d[2] || (r[2] == d[2] && (r[1] > d[1] || (r[1] == d[1] && r[0] >= d[0])))
        };
        let sub_rem_den = |r: &mut [u64; 4], d: &[u64; 3]| {
            let (x0, b0) = r[0].overflowing_sub(d[0]);
            let (x1, b1a) = r[1].overflowing_sub(d[1]);
            let (x1, b1b) = x1.overflowing_sub(u64::from(b0));
            let (x2, b2a) = r[2].overflowing_sub(d[2]);
            let (x2, b2b) = x2.overflowing_sub(u64::from(b1a) + u64::from(b1b));
            let x3 = r[3].wrapping_sub(u64::from(b2a) + u64::from(b2b));
            *r = [x0, x1, x2, x3];
        };
        for word_idx in (0..4).rev() {
            let w = num[word_idx];
            let mut q_word = 0u64;
            for bit in (0..64).rev() {
                let incoming = (w >> bit) & 1;
                rem[3] = (rem[3] << 1) | (rem[2] >> 63);
                rem[2] = (rem[2] << 1) | (rem[1] >> 63);
                rem[1] = (rem[1] << 1) | (rem[0] >> 63);
                rem[0] = (rem[0] << 1) | incoming;
                if ge_rem_den(&rem, &den) {
                    sub_rem_den(&mut rem, &den);
                    q_word |= 1u64 << bit;
                }
            }
            q[word_idx] = q_word;
        }
        let rem_nonzero = rem[0] != 0 || rem[1] != 0 || rem[2] != 0 || rem[3] != 0;
        Ok(pack_rounded(
            lhs.sign * rhs.sign,
            &q,
            lhs.exp2 - rhs.exp2 - 193,
            rem_nonzero,
            dir,
        ))
    }

    #[test]
    fn knuth_div_dir_matches_256_bit_reference_identically() {
        let edge_limbs: [[u64; 3]; 8] = [
            [0, 0, 1u64 << 63],
            [1, 0, 1u64 << 63],
            [u64::MAX, 0, 1u64 << 63],
            [0, u64::MAX, 1u64 << 63],
            [u64::MAX, u64::MAX, 1u64 << 63],
            [0, 0, u64::MAX],
            [1, u64::MAX - 1, u64::MAX],
            [u64::MAX, u64::MAX, u64::MAX],
        ];
        for &la in &edge_limbs {
            for &lb in &edge_limbs {
                for &sa in &[-1i8, 1i8] {
                    for &sb in &[-1i8, 1i8] {
                        let a = Bf {
                            sign: sa,
                            limbs: la,
                            exp2: -77,
                        };
                        let b = Bf {
                            sign: sb,
                            limbs: lb,
                            exp2: 19,
                        };
                        for dir in [RoundDir::Down, RoundDir::Up, RoundDir::Nearest] {
                            assert_eq!(
                                a.div_dir(b, dir).unwrap(),
                                div_dir_bit_reference(a, b, dir).unwrap()
                            );
                        }
                    }
                }
            }
        }
        let mut s = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next_u64 = || -> u64 {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for _ in 0..4096 {
            let a = Bf {
                sign: if (next_u64() & 1) == 0 { 1 } else { -1 },
                limbs: [next_u64(), next_u64(), next_u64() | (1u64 << 63)],
                exp2: ((next_u64() % 401) as i32) - 200,
            };
            let b = Bf {
                sign: if (next_u64() & 1) == 0 { 1 } else { -1 },
                limbs: [next_u64(), next_u64(), next_u64() | (1u64 << 63)],
                exp2: ((next_u64() % 401) as i32) - 200,
            };
            for dir in [RoundDir::Down, RoundDir::Up, RoundDir::Nearest] {
                assert_eq!(
                    a.div_dir(b, dir).unwrap(),
                    div_dir_bit_reference(a, b, dir).unwrap()
                );
            }
        }
    }
}
