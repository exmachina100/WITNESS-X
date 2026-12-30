//! Validated arbitrary right-handed rigid placement, represented by STEP X/Z
//! directions. Native replay preserves the original binary64 directions.
use super::*;

const FRAME_TOL: f64 = 1e-12;
fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn finite(a: Point) -> bool {
    a.iter().all(|v| v.is_finite())
}
fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= FRAME_TOL
}
fn unit_axis(a: Point) -> Result<Point, StepError> {
    if !finite(a) {
        return Err(fail());
    }
    let scale = a.into_iter().map(f64::abs).fold(0., f64::max);
    if scale == 0. {
        return Err(fail());
    }
    let q = a.map(|v| v / scale);
    let norm = dot(q, q).sqrt();
    Ok(q.map(|v| v / norm))
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RigidAssemblyPlacement {
    translation_mm: Point,
    x_axis: Point,
    z_axis: Point,
}
impl RigidAssemblyPlacement {
    /// Construct from a complete right-handed orthonormal frame of column
    /// vectors. A reflected, sheared or scaled frame is rejected. The given
    /// Y axis must agree with Z cross X; no frame normalization is hidden.
    pub fn from_frame(translation_mm: Point, [x, y, z]: [Point; 3]) -> Result<Self, StepError> {
        let p = Self::from_xz(translation_mm, x, z)?;
        if !finite(y)
            || !close(dot(y, y), 1.)
            || !close(dot(x, y), 0.)
            || !close(dot(y, z), 0.)
            || !close(dot(cross(x, y), z), 1.)
            || y.iter().zip(p.axes()[1]).any(|(a, b)| !close(*a, b))
        {
            return Err(fail());
        }
        Ok(p)
    }
    fn from_xz(translation_mm: Point, x_axis: Point, z_axis: Point) -> Result<Self, StepError> {
        let p = Self {
            translation_mm,
            x_axis,
            z_axis,
        };
        p.validate()?;
        Ok(p)
    }
    /// Rodrigues rotation around any nonzero finite axis; angle in radians.
    /// Axis normalization uses scaling to avoid overflow or underflow.
    pub fn from_axis_angle(
        translation_mm: Point,
        axis: Point,
        angle_radians: f64,
    ) -> Result<Self, StepError> {
        if !angle_radians.is_finite() {
            return Err(fail());
        }
        let a = unit_axis(axis)?;
        let (s, c) = angle_radians.sin_cos();
        let rotate = |v: Point| {
            let av = dot(a, v);
            let axv = cross(a, v);
            std::array::from_fn(|i| v[i] * c + axv[i] * s + a[i] * av * (1. - c))
        };
        Self::from_frame(
            translation_mm,
            [
                rotate([1., 0., 0.]),
                rotate([0., 1., 0.]),
                rotate([0., 0., 1.]),
            ],
        )
    }
    pub fn axes(self) -> [Point; 3] {
        [self.x_axis, cross(self.z_axis, self.x_axis), self.z_axis]
    }
    pub fn translation_mm(self) -> Point {
        self.translation_mm
    }
    fn validate(self) -> Result<(), StepError> {
        let [x, y, z] = self.axes();
        if !finite(self.translation_mm)
            || ![x, y, z].into_iter().all(finite)
            || ![x, y, z].into_iter().all(|v| close(dot(v, v), 1.))
            || !close(dot(x, y), 0.)
            || !close(dot(x, z), 0.)
            || !close(dot(y, z), 0.)
            || !close(dot(cross(x, y), z), 1.)
        {
            return Err(fail());
        }
        Ok(())
    }
    fn rotate(self, p: Point) -> Result<Point, StepError> {
        self.validate()?;
        let a = self.axes();
        let q = std::array::from_fn(|i| (0..3).map(|j| a[j][i] * p[j]).sum());
        if !finite(q) {
            return Err(fail());
        }
        Ok(q)
    }
    pub fn world_point(self, p: Point) -> Result<Point, StepError> {
        let r = self.rotate(p)?;
        let q = std::array::from_fn(|i| r[i] + self.translation_mm[i]);
        if !finite(q) {
            return Err(fail());
        }
        Ok(q)
    }
    /// Compose proper rotations and translations, validating the result.
    /// Accumulated residuals outside the same frame tolerance refuse.
    pub fn compose(self, child: Self) -> Result<Self, StepError> {
        child.validate()?;
        Self::from_frame(
            self.world_point(child.translation_mm)?,
            [
                self.rotate(child.axes()[0])?,
                self.rotate(child.axes()[1])?,
                self.rotate(child.axes()[2])?,
            ],
        )
    }
}
impl PlacementProfile for RigidAssemblyPlacement {
    fn identity() -> Self {
        Self {
            translation_mm: [0.; 3],
            x_axis: [1., 0., 0.],
            z_axis: [0., 0., 1.],
        }
    }
    fn validate(self) -> Result<(), StepError> {
        self.validate()
    }
    fn compose(self, child: Self) -> Result<Self, StepError> {
        self.compose(child)
    }
    fn write(self, w: &mut Writer) -> Result<u64, StepError> {
        self.validate()?;
        let p = w.point(self.translation_mm);
        let z = self.z_axis;
        let z = w.add(format!(
            "DIRECTION('',({},{},{}))",
            real(z[0]),
            real(z[1]),
            real(z[2])
        ));
        let x = self.x_axis;
        let x = w.add(format!(
            "DIRECTION('',({},{},{}))",
            real(x[0]),
            real(x[1]),
            real(x[2])
        ));
        Ok(w.add(format!("AXIS2_PLACEMENT_3D('',#{p},#{z},#{x})")))
    }
    fn read(file: &StepFile, id: u64) -> Result<Self, StepError> {
        let a = file.entity(id)?.simple("AXIS2_PLACEMENT_3D", 4)?;
        let p = file.point(reference(&a[1], id)?)?;
        let direction = |v: &Value| -> Result<Point, StepError> {
            let r = reference(v, id)?;
            xyz(&file.entity(r)?.simple("DIRECTION", 2)?[1], r)
        };
        Self::from_xz(p, direction(&a[3])?, direction(&a[2])?)
    }
}
