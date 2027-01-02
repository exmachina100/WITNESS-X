# Protected negative space of a trimmed face

Second bounded slice of PLAN item 12. `negative_space::certify_clearance` bounds a whole support, so it reports a breach that lies behind a trim. `certify_retained_clearance` decides only the part that the trims keep.

```rust
use witness_x::negative_space::{certify_retained_clearance, RetainedClearanceError};
match certify_retained_clearance(&face, &volume, 4.9) {
    Ok(r) => r.lower_bound_mm,                           // every retained point
    Err(RetainedClearanceError::Breach(r)) => r.nearest, // a retained point
    Err(RetainedClearanceError::Unresolved(r)) => ...,   // bound, cell and trim
    ..
}
```

`face` is a `&TrimmedSurface` (straight loops) or a `&FreeTrimRegion` (rational Bezier arcs), with holes, in native UV. Both types have already admitted their loops as simple, disjoint and properly nested. That admission is used as it is and not proved again. The stored arcs are used, never a polygon or a fit.

## What was missing
`TrimDomain::classify`, `FreeTrimRegion::classify` and `clip_segment` decide points and segments in rounded arithmetic with a 1e-10 band. Nothing decided a whole UV cell, and no clearance call took a trimmed face.

## Proof
1. A trim arc with positive weights lies in the box of its controls. Boxes are rounded outward and tightened by halving the arc.
2. If no box reaches a cell, no trim does, and the whole cell is on one side. For a point outside its box an arc can be replaced by its chord without changing the winding. The parity of chords on a ray decides the side, once for the outer loop and once for each hole. Comparisons must be certain; otherwise the cell stays open.
3. Cells that are certainly trimmed away are dropped. Strips of a cell beside all its trims are dropped in the same way, so an edge need not lie on a halving line.
4. All other cells, also those that a trim may cross, must be above requirement + 1e-8 mm as a whole. The bounds are those of the untrimmed certificate.
5. A breach needs a surface point (cell corner or center) whose own place is certainly retained.

Places within 2e-10 of the domain width of a trim are never called retained or trimmed away. This covers the 1e-10 band in which `classify` says `Boundary`, and such points count as retained.

| Result | Condition |
|---|---|
| `Ok` | every kept cell is clear, and corner normals of knot cells that may be retained are nonzero |
| `Breach` | a certainly retained surface point is nearer than required |
| `Unresolved` | contact, a distance within 1e-8 mm of the requirement, a place too close to a trim, or 4096 cells |
| `Singular` | the distance is proved, but a corner normal of a knot cell that may be retained is not |

The report names the cell with the least bound, one trim (`TrimSegment`) that may reach it, the nearest retained point seen and the number of parts trimmed away.

## Independent reference
`tools/retained_space_reference.py` uses Fractions and no kernel code. For 40 retained cases it subdivides the support and the arcs itself and proves that no retained point is below the native bound. The named point is strictly inside the loops by an exact crossing parity. Of 15 clear faces, 13 belong to a support that does come too near. Restored regions, a filled hole, raised bounds, an off-trim witness and false verdicts are refused by `tests/test_retained_space_reference.py`.

### Independent boundary-band and strict witness correction

An independent review of source de8186268bab268d16c76a35e08dcb90ff7e447d found that the original Fraction proof discarded open rectangles without checking the documented boundary band. The revised reference treats the closed arc hull expanded by the exact rational 2e-10 of each native domain width as potentially retained. A rectangle or strip can be excluded only by strict separation from every relevant expanded hull and exact outside parity. A strict witness additionally needs bounded exact subdivision to prove separation from all expanded hulls; horizontal and endpoint contacts cannot pass via the half-open ray rule. Budget exhaustion refuses evidence, not geometry. The native clearance implementation and its tolerances are unchanged.

The exact off-trim fixture supplies a direct adversary: changing its claimed lower bound from 4.999999983999706 to 4.999999999 mm (with consistent conservative margin) passed the former oracle even though the point at U=2+4e-10, V=10.25 is within the existing normalized classifier band and has an actual signed distance of 4.999999998 mm. The horizontal bottom trim at U=0 was also misclassified as strictly interior by the old reference. Both test-only mutations fail the former oracle and pass the corrected refusal tests. A point mathematically inside but in the boundary band also cannot be used as a strict witness.

All 40 archived actual native certificates replay unchanged, including verdicts, bounds, named witness checks and corner normals. Reference subdivision counts can differ; the original archived native dumps and historical report remain unchanged. The exact band proof certifies the documented geometric band, not every conceivable floating-point artifact of a separate point classifier on ill-conditioned data.

## Limits
- One face and one axis-aligned box. No islands inside holes, no radial or monotone trim types, no shell or document.
- The bound beside an oblique or curved trim can be lower than the true distance, because a cell that the trim crosses counts as a whole until it is cut or halved. A long trim that follows the requirement closely can use up the budget and is then `Unresolved`.
- A breach that is retained only within the band of a trim is `Unresolved`.
- `Singular` looks at knot cell corners only, not at the corners of the trims. Folds and other zero normals are not searched.
- No inside or outside of a body, no STEP or adapter connection.
