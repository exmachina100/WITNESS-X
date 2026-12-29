# J01 / C30: knot-cell coverage and automatic cross-knot intersection

Two reusable stages extend the single-Bezier tracer to original supports
with several native knot spans. No threshold, benchmark, fixture or earlier
routine changes.

## J01: native cells and pair coverage

`native_knot_cells` returns every nonzero original knot rectangle as an exact
rational Bezier restriction with its original index, bit-exact native
interval, degree, weights and a millimetre box. Repeated knots add no cell.

The box is the positive-weight control hull plus an outward pad computed from
the *original* support: `16 eps n^2 * max|pole| * (wmax/wmin)` per axis, with
`n = 2(pu+pv)+2`. Rounding made during insertion is proportional to the source
poles, so a pad sized by the child alone is not evidence for a small child of
a large support. This is a forward-error allowance, not directed interval
arithmetic. The older `refine_surface_pair` still uses the child-sized margin
and is unchanged; no wrong separation from it was observed or searched for.

`screen_knot_cell_pairs` keeps one record for every A-cell/B-cell pair:
separated by hull, separated after subdivision, unresolved with its remaining
UV boxes, or budget exhausted with its unvisited boxes. Subdivision always
restricts the original support. Box overlap is never reported as a root.

## C30: tracing across knots

`trace_multicell_surface_pair` starts at a nearby interior seed.

1. The existing single-cell solver traces the owning cell pair to its sides,
   with its own corrected stations and full-span certificate.
2. A side at an original outer edge ends the branch. A side at an interior
   knot is an event: its pinned coordinate equals that knot bit for bit.
3. The adjacent cell pair starts from that same root, solved again on the
   neighbouring charts with the crossed coordinate pinned, and must leave
   every crossed side strictly inward. An exact corner crosses all its knots.
4. This repeats to an outer edge, or back to the first event. A return must
   agree within the existing 1e-7 normalized / 1e-8 mm closure limits. Closer
   than 1e-5 but not equal is `AmbiguousClosure`, never merged.
5. Legs share canonical endpoints. Each span is certified again on the full
   unmodified original supports before it is returned.

One affine parameter factor per leg removes the speed jump between cells of
different width. Joins must then be C1 within the existing 1e-7 limit. Only
at a full-multiplicity knot may a larger gap be returned, labelled
`KnotJoint::Crease` with its measured derivative gap and world turning angle.

`discover_multicell_surface_pair` runs the screen, searches seeds in every
pair not proven separate, skips seeds on a certified branch, and returns all
branches found, typed failures, and `Separated`, `Traced` or `Unresolved` for
every original cell pair.

## Evidence

Fixtures are piecewise quadratic graphs with a second-derivative jump at an
interior knot on each axis. They are not refinements of one Bezier patch, so
the implicit base equation is an independent reference. The rational versions
apply a common projective map giving positive nonunit weights. Planes carry
their own knots on unrelated domains, in both U orientations.

| Case | Spans crossed | Stations | Max paired gap | Max implicit reference residual | Max whole-span bound |
|---|---|---:|---:|---:|---:|
| Open, 4 variants | A and B knots | 1,612 each | 6.041e-8 mm | 6.041e-8 | 6.870e-8 mm |
| Closed, polynomial | 6 cell pairs | 1,664 | 7.806e-8 mm | 7.806e-8 | 8.859e-8 mm |
| Closed, rational | 6 cell pairs | 1,599 | 7.336e-8 mm | 8.607e-8 | 8.326e-8 mm |

All bounds are under the unchanged 1e-7 mm limit. The reference residual is
sampled, in base-field units, not an interval theorem. Further tests cover two
disconnected branches found without seeds, swapped operands, a real crease, an
exact diagonal knot corner, full certified separation, tangency, seeds on
knots, and node and leg budgets.

## Limits

- `Traced` does not prove a cell pair has no further component. No global
  completeness is claimed (J03).
- Tangent, singular and overlapping regions are refused or unresolved (J04).
- Contacts with two or more sides are joined only when they truly coincide;
  see [branch imprint](x04-paired-branch-imprint.md). Close but distinct
  sides remain `AmbiguousBoundary`.
- A loop inside one cell pair is a typed failure here; the existing closed
  tracer covers that case but is not yet called automatically.
- Degree 1 to 6 per cell and at most 128 cells per support.
- Trim handoff is covered by the branch imprint stage; Boolean is not.
