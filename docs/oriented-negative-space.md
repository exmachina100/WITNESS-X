# Protected negative space: rotated rectangular volumes

Third bounded slice of PLAN item 12. Package volumes are often rotated. The axis-aligned box around one is larger and refuses surfaces that are clear. `certify_oriented_clearance` uses the rotated volume itself.

```rust
use witness_x::negative_space::{certify_oriented_clearance, OrientedBox};
// Any three exactly perpendicular directions, of any length, and half extents in mm.
let a = OrientedBox::new([200., -50., 30.], [[3., 4., 0.], [-4., 3., 0.], [0., 0., 1.]], [60., 5., 20.])?;
// Or an integer quaternion w, x, y, z: every rational rotation.
let b = OrientedBox::from_rotation([50., 40., 10.], [1, 2, 3, 4], [12., 7., 9.])?;
let report = certify_oriented_clearance(&surface, &a, 5.5)?;
```

## What was missing
`Box3` is axis-aligned. `RigidAssemblyPlacement`, `PlaneFrame` and the STEP placements are frames with rounded unit vectors that are accepted within a tolerance. They carry no volume and no proof that they are orthogonal. No oriented volume existed.

## Exact orientation
- The volume keeps center, axes and half extents as they were given. `axes()` returns the same numbers.
- The product of each two axes must be exactly zero. Error-free products and sums of the binary64 numbers decide, without a tolerance. One unit in the last place is refused as `Skew`. Nothing is snapped or repaired.
- Axes need not have unit length, and the length may be irrational, as for (1, 1, 0). Lengths are divided out with outward rounding.
- Order and sign of the axes are free, because the volume is symmetric. Left-handed axes are therefore accepted.
- Binary64 cosine and sine about one axis, `(c, s, 0), (-s, c, 0), (0, 0, 1)`, are always exact. A general rotation computed in binary64 is not, and is refused. Its caller can give an integer quaternion instead. With components up to 2^25 all axis components are exact integers. How far that rotation is from a measured one is for the caller to decide; the kernel certifies the rotation that it is given.

## Proof
With exactly perpendicular axes the map to coordinates along them is rigid. The homogeneous controls of the surface are mapped with outward rounding, so the exact mapped surface is enclosed. From there it is the axis-aligned certificate, with the same code, gate of 1e-8 mm, budget of 4096 cells and refusals: `Breach` only by a surface point, `Unresolved` for contact and near contact, `Singular`, `CellLimit`, `Geometry`. Cells and the nearest point are places on the original surface.

## Independent reference
`tools/oriented_space_reference.py` uses Fractions and no kernel code. It checks the frame, maps the surface exactly, subdivides it itself and proves the native lower bound for 37 of 37 retained cases. Irrational lengths are enclosed to 2^-200 with a reserve. The nearest point is measured again in world coordinates. In 5 clear cases an exact surface point lies too near to the axis-aligned box around the volume. Altered axes, centers, extents, bounds and verdicts are refused by `tests/test_oriented_space_reference.py`.

## Limits
- One untrimmed surface and one rectangular volume per call. Trimmed faces are the subject of another slice and are not combined here.
- Nonzero axis components must lie between 1e-100 and 1e100 in size.
- No other shapes, no inside or outside of a body, no document, STEP or adapter connection.
