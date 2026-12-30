# C31: imprint automatic branches on both faces

`trim::imprint_paired_branches(a, b, branches, tolerance_mm)` takes the paired
spans returned by the multi-knot intersection stage and splits two existing
`FreeTrimRegion` faces. No pick, seed, or endpoint is supplied by the caller.

## Contract

- Every span is certified again on the actual supports. Supplied evidence is
  ignored.
- Each branch splits exactly one current face per side. Later branches split
  the resulting faces, so disconnected branches give three or more.
- An open branch must end on straight outer edges lying on original domain
  sides of both faces. A loop must be interior on both.
- Every arc of every face records its origin: an original outline arc with its
  retained interval, or branch and span index, with direction. Each span is
  used once in each direction per side, ready for sewing.
- Nothing is returned on failure. `revalidate` replays on current regions and
  refuses any changed source.

`partition_free_region_between_domain_edges` supplies the open split. A
degree-one, equal-weight arc along a domain side can be divided at any of its
points without changing its image, so the branch end itself becomes the shared
vertex bit for bit. Only the native parameter recorded there is rounded. The
earlier parameter-pick API keeps its exact-equality rule.

## Coincident sides

Two faces with a shared outline meet a branch end on two sides at once. The
single-side solve leaves the second coordinate one rounding step away, which
the tracer had to refuse. With `resolve_coincident_sides`, all near sides are
pinned exactly and the remaining coordinates are solved against all three
spatial equations. The joint contact is accepted only if the residual between
the original supports is at most `256 eps * max|pole|`, far below any geometric
tolerance. The option is off by default, so the single-cell tracer is
unchanged; multi-cell options enable it.

## Evidence

Sources are the piecewise quadratic and planar fixtures of the
[multi-knot stage](x04-multicell-open-closed-intersection.md), polynomial and
rational, with knots on both supports.

| Case | Faces per side |
|---|---:|
| Two corner branches, shared outline, 4 variants | 3 |
| Closed loop, 2 variants | 2 (disc, and face with hole) |
| Two disconnected lines, both orders | 3 |

For every result: 529 stations per side belong to exactly one face, the exact
base field keeps one sign inside each face, face areas by exact cubic Green
integration sum to the original domain within 1e-9 relative, supports are
unchanged, and every span is used once per direction. Whole-span bounds stay
under the unchanged 1e-7 mm.

Refused by type: a branch ending inside one face, an end one representable
step off its edge, a missing span, a repeated branch, changed sources, and
sides 5e-11 mm apart.

## Limits

- Ends on curved or interior trim boundaries are `DanglingEndpoint` here; use
  the [curved outline arrangement](x04-curved-outline-arrangement.md).
- Crossing branches, and cuts through an existing hole, are refused.
- At most 16 branches, and 256 arcs per face.
- No classification against a solid, sewing, or Boolean (J08 to J10).
