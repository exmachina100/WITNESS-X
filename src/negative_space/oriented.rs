//! Clearance from a rectangular volume in any exact rotation.
//!
//! The volume keeps the axes as they were given. They are a frame only if
//! their products are exactly zero, which error-free sums of the binary64
//! products decide. Then the map to coordinates along the axes, divided by
//! their lengths, is rigid, and distances in the frame are distances in the
//! world. The homogeneous controls of the surface are mapped with outward
//! rounding, lengths included, so the cells of the axis-aligned certificate
//! hold the exact surface in the frame of the box.
use super::{certify, ClearanceError, ClearanceReport, Volume};
use crate::{
    boundary::enclosed::{homogeneous, I, ZERO},
    nurbs::Surface,
    Point,
};

/// Size of a nonzero axis component. Products and their errors then neither
/// overflow nor underflow.
const COMPONENT: [f64; 2] = [1e-100, 1e100];
/// Largest quaternion component. All axis components are exact integers.
const MAX_ROTATION: u32 = 1 << 25;

/// Why a volume is not admitted.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum OrientedBoxError {
    /// A number that is not finite or outside its range, or an extent that
    /// is not positive.
    Value,
    ZeroAxis {
        axis: usize,
    },
    /// Two axes whose product is not exactly zero.
    Skew {
        axes: [usize; 2],
    },
}

/// A closed rectangular volume in a rotated position, in mm.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrientedBox {
    center: Point,
    axes: [Point; 3],
    half: Point,
}
impl OrientedBox {
    /// Three exactly perpendicular directions of any length, and the half
    /// extent along each. Order and sign are free. Axes that are only nearly
    /// perpendicular are refused and never adjusted.
    pub fn new(
        center_mm: Point,
        axes: [Point; 3],
        half_extents_mm: Point,
    ) -> Result<Self, OrientedBoxError> {
        let size = |x: f64| x == 0. || (COMPONENT[0]..=COMPONENT[1]).contains(&x.abs());
        if !center_mm.iter().all(|x| x.is_finite())
            || !half_extents_mm.iter().all(|x| x.is_finite() && *x > 0.)
            || !axes.iter().flatten().all(|x| size(*x))
        {
            return Err(OrientedBoxError::Value);
        }
        if let Some(axis) = axes.iter().position(|a| *a == [0.; 3]) {
            return Err(OrientedBoxError::ZeroAxis { axis });
        }
        for [a, b] in [[0, 1], [0, 2], [1, 2]] {
            if !perpendicular(axes[a], axes[b]) {
                return Err(OrientedBoxError::Skew { axes: [a, b] });
            }
        }
        Ok(Self {
            center: center_mm,
            axes,
            half: half_extents_mm,
        })
    }
    /// The exact rotation of the integer quaternion w, x, y, z, which need
    /// not have unit length. Components go up to 2^25. An angle that these
    /// integers do not meet is for the caller to round.
    pub fn from_rotation(
        center_mm: Point,
        quaternion: [i32; 4],
        half_extents_mm: Point,
    ) -> Result<Self, OrientedBoxError> {
        if quaternion.iter().any(|q| q.unsigned_abs() > MAX_ROTATION) {
            return Err(OrientedBoxError::Value);
        }
        let [w, x, y, z] = quaternion.map(i64::from);
        let axes = [
            [
                w * w + x * x - y * y - z * z,
                2 * (x * y + w * z),
                2 * (x * z - w * y),
            ],
            [
                2 * (x * y - w * z),
                w * w - x * x + y * y - z * z,
                2 * (y * z + w * x),
            ],
            [
                2 * (x * z + w * y),
                2 * (y * z - w * x),
                w * w - x * x - y * y + z * z,
            ],
        ];
        // At most 2^52 each.
        Self::new(
            center_mm,
            axes.map(|a| a.map(|x| x as f64)),
            half_extents_mm,
        )
    }
    pub fn center_mm(&self) -> Point {
        self.center
    }
    /// The axes as given, not normalized.
    pub fn axes(&self) -> [Point; 3] {
        self.axes
    }
    pub fn half_extents_mm(&self) -> Point {
        self.half
    }
    /// Homogeneous controls in the frame of the box.
    fn local(&self, surface: &Surface) -> Vec<[I; 4]> {
        let length = self.axes.map(|a| {
            let s = a.iter().fold(ZERO, |s, x| s + I::point(*x).sqr());
            s.sqrt()
        });
        let map = |h: [I; 4]| {
            std::array::from_fn(|k| {
                if k == 3 {
                    return h[3];
                }
                let a = self.axes[k];
                let s = (0..3).fold(ZERO, |s, i| s + I::point(a[i]) * h[i]);
                s.div(length[k])
            })
        };
        let net = homogeneous(surface, self.center);
        net.into_iter().map(map).collect()
    }
}

/// Is the product of two vectors exactly zero?
fn perpendicular(a: Point, b: Point) -> bool {
    // A sum of parts that do not overlap is zero only if each part is.
    let mut parts: Vec<f64> = vec![];
    for k in 0..3 {
        let p = a[k] * b[k];
        for mut x in [a[k].mul_add(b[k], -p), p] {
            for y in &mut parts {
                // Knuth's TwoSum: the error stays, the sum goes on.
                let s = x + *y;
                let z = s - x;
                *y = (x - (s - z)) + (*y - z);
                x = s;
            }
            parts.push(x);
            parts.retain(|x| *x != 0.);
        }
    }
    parts.is_empty()
}

/// Prove that every point of the untrimmed surface is more than
/// `required_mm` away from the closed oriented volume.
///
/// Same proof, gate, budget and refusals as [`super::certify_clearance`]. The
/// source cell and the nearest point are places on the original surface.
pub fn certify_oriented_clearance(
    surface: &Surface,
    volume: &OrientedBox,
    required_mm: f64,
) -> Result<ClearanceReport, ClearanceError> {
    let local = Volume {
        lo: volume.half.map(|x| -x),
        hi: volume.half,
    };
    certify(surface, || volume.local(surface), local, required_mm)
}
