# Protected negative space: certified clearance of a native surface

PLAN item 12, "Designing the Invisible". First bounded slice: one whole native rational surface against one closed axis-aligned box.

```rust
use witness_x::negative_space::{certify_clearance, ClearanceError};
let volume = Box3::new([10., 20., 0.], [60., 70., 40.])?; // mm
match certify_clearance(&surface, &volume, 4.5) {
    Ok(r) => r.lower_bound_mm,                       // proved for every point
    Err(ClearanceError::Breach(r)) => r.nearest.distance_upper_mm, // a real point
    Err(ClearanceError::Unresolved(r)) => r.lower_margin_mm,       // no verdict
    Err(ClearanceError::Singular { uv, .. }) => ..., // distance holds, normal does not
    ..
}
```

## What was missing
- `living::PackagePoint` protects single points of a patch. It knows no volume.
- `orthogonal::SolidGuards` protects volumes, but only against an orthogonal solid and only as positive overlap.
- `enclosure` screens surface against surface. It returns candidates, no distance, and states that a candidate is never proof of contact. Its parts are formed by rounded knot insertion.

Nothing compared a curved surface with a protected volume. `Box3`, the outward rounded intervals and the Bezier cells of the segmented trim proof are reused. They are now visible inside the crate and otherwise unchanged.

## Proof
Distance is signed: outside the Euclidean distance to the box, inside minus the depth below the nearest face. For a convex body it is the maximum over unit directions n of n·p − h(n), so every direction gives a lower bound.

1. Each nonempty knot cell becomes a homogeneous Bezier net with outward rounded coefficients. All weights are positive, so the cell is inside the hull of its controls.
2. The lower bound of a cell is the best of: the distance of the box around its controls, both directions of its approximate normal, and up to twelve steps of a walk in the hull toward the volume. Rounding can only choose a worse direction, never a false bound.
3. Cells that are not above requirement + 1e-8 mm are halved, lowest bound first, in the direction that raises the bound more.
4. Cell corners are points of the surface. Only their rounded up distance can prove a breach.

| Result | Condition |
|---|---|
| `Ok` | every cell is above requirement + 1e-8 mm and all corner normals of knot cells are nonzero |
| `Breach` | a surface point is nearer than required |
| `Unresolved` | contact, a distance within 1e-8 mm of the requirement, or 4096 cells used |
| `Singular` | the distance is proved, but a corner normal of a knot cell is not |
| `CellLimit`, `Geometry` | too many knot cells, unusable numbers |

Every result after the search carries the proved lower bound and margin, its source cell (span, exact fraction, native UV) and the nearest point seen. The 1e-8 mm value is the existing position gate.

## Independent reference
`tools/negative_space_reference.py` uses standard library Fractions and no kernel code. It extracts and subdivides the surface itself, compares exact squared distances, and proves for each of 20 retained cases that no point of the whole surface is below the native bound. It evaluates the named point exactly and derives the verdict and the corner normals again. Altered bounds, verdicts, points and volumes are refused by `tests/test_negative_space_reference.py`.

A uniform 9 by 9 grid sees no point closer than required in three of the seven breaches: the dip between stations, the needle and the arc.

## Limits
- One untrimmed surface and one axis-aligned box per call. A proof covers every trim of the surface. A breach may lie outside a trim.
- It says nothing about whether the box is inside or outside a body bounded by the surface.
- `Singular` looks at corners of knot cells only. Zero normals elsewhere, folds and self-intersections are not searched.
- The margin is a bound for the nearest cell that is still open, not the exact distance. A clear result stops as soon as the requirement is proved.
- A surface that touches the requirement along a line or area is never decided.
- No document, preview, commit or STEP connection, and no adapter export. Nothing is moved to restore a clearance.
