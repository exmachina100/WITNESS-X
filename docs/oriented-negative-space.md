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
`tools/oriented_space_reference.py` uses Fractions and no kernel code. It checks exact frame admission, subdivides an exact rational contracted map and proves the native lower bound for 37 of 37 retained cases. Each irrational inverse length is bounded by exact squared inequalities; contraction in each orthogonal coordinate cannot increase signed distance. The nearest point is measured again from its exact closed native source cell. For an interior witness, signed upper bounds use the exact squared projection inequalities; for an outside witness, the reference proves a rational world point is feasible in the box and compares exact squared Euclidean distance. The original reserve of 1e-40 mm remains a conservative margin, not an absolute error estimate. In 5 clear cases an exact surface point lies too near to the axis-aligned box around the volume. Altered axes, centers, extents, bounds and verdicts are refused by `tests/test_oriented_space_reference.py`.

### Independent signed-distance correction

Review of exact source 3ace87a7363f425227dc1302d40fc3ac885cb3f3 found that the former reference used an approximate contracted frame to decide whether a witness was inside, with a fixed reserve justified only for small coordinates. Its input did not enforce that coordinate scale. For H=2^300 mm, an admissible exact orthogonal frame with axes (1,2^-150,0),(-2^-150,1,0),(0,0,1) and all half extents H, a witness at (H,0,0) has true signed distance greater than -1 mm by exact squares. The former oracle accepted a fabricated upper of -2^79 mm. Worse, the regular plane x=H, y in [2^150,2^150+2^100], z in [0,1] is entirely outside the true box: its minimum first projection numerator is H+1, and (H+1)^2 > H^2(1+2^-300). The former oracle accepted a fabricated breach at required 0 and upper -2^79. The corrected exact inside/outside branch refuses both, including the smaller tilt regression.

The independent reference also enforces the native binary64 axis component range, original clamped source shape, normalized stored weights, cell budget, and source witness fraction in [0,1] with valid nonnegative span indexes. Exact power-of-two scaling of axes beyond either native range, an extra unused pole, and an extrapolated/negative-span witness are refused. Four test-only failures were reproduced against the old oracle; the exactly-outside false-breach adversary was separately reproduced and added to the corrected regression suite. All 37 archived actual certificates retain their verdicts, bounds, witness and normal checks; only independent subdivision counts may differ. Neither native implementation, acceptance tolerances, nor archived native dumps change. The axis-aligned-enclosure diagnostic is conservative for irrational lengths: a near station in the contracted world AABB is also near the true world AABB.

## Limits
- One untrimmed surface and one rectangular volume per call. Trimmed faces are the subject of another slice and are not combined here.
- Nonzero axis components must lie between 1e-100 and 1e100 in size.
- No other shapes, no inside or outside of a body, no document, STEP or adapter connection.
