# J14 native curved rolling-ball surface (C33)

`rolling_surface::build_rolling_surface` constructs a real native rational surface,
not a sampled display mesh, from original constant-signed-radius rolling contacts.
The caller supplies an increasing native gauge grid (3–85 anchors), original
supports, existing signed offsets, and position/normal tolerances at or below the
existing 0.01 mm and 0.1 degree thresholds. The local continuation solves every
quarter subdivision as an original-support equal-center problem. Every fourth
station supplies an anchor; the remaining stations are held out from fitting.

Each anchor has a minor circular arc of radius (r), with endpoint radii taken
in the direction of its signed original normals. If those unit radial vectors
are (d_0,d_1), the middle weight is
(w=\sqrt{(1+d_0\cdot d_1)/2}) and its homogeneous point is
(wC+r(d_0+d_1)/(2w)). The original contacts are the two endpoint control poles.
Their equal-center error is retained from the existing contact solver (not
silently snapped). Homogeneous cubic Hermite interpolation along the native
gauge, using a three-point nonuniform derivative, joins the section rows
with matching one-sided homogeneous first derivatives. Positive weights are
required. The result is a cubic-by-quadratic NURBS, no faceted approximation.
Every span stores two original cubic native UV contact maps, with existing
Bernstein pullback validation of each source lift against the actual resulting
native sweep boundary over the entire parameter interval. Reported lift bounds
are conservative coefficient-hull bounds with the existing floating allowance,
not sampled maxima. A projected rational normal coefficient guard certifies
local rank across the whole result.

Samples on the corrected original stations compare the reconstructed sweep to
the circular section, radius, and oriented tangent normals on the original
UV maps. The source snapshots are immutable and matchable. The returned UV
maps are actual native trim correspondence for future topology assembly, not
an assertion that the source trim regions were already cut.

## Evidence (pinned Rust 1.101.0)

Red test observed missing `rolling_surface` module, then 2/2 new tests and 11
retained native contact/blend/G2/offset regressions passed. Independent
orthogonal and oblique (0.35 rad) unequal-radii rational cylinders with native
multi-cell axial charts, 48 cubic spans and 193 corrected original stations
per case:

| Measurement | Orthogonal | Oblique |
|---|---:|---:|
| Whole-span paired original boundary lift (mm) | 7.999313e-6 | 7.999539e-6 |
| Sampled circular section difference (mm) | 1.314219e-5 | 1.433179e-5 |
| Sampled radius error (mm) | 6.297296e-6 | 6.329788e-6 |
| Independent 1152 native mapped contacts max gap (mm) | 7.439280e-6 | 7.439280e-6 |
| Independent analytic-cylinder normal angle (degrees) | 0.0211367054 | 0.0176423820 |
| Coefficient normal lower bound | 0.6539309743 | 0.5340156724 |

The independent cylindrical analytic radius residual on the reconstructed
native boundary is at most 6.437242e-6 mm. Invalid tolerance,
unreasonable fit requirement, and focal contact are refused.

## Deliberate limits

This is a seeded minor-arc constant-radius swept surface; it does not discover
global spines or guarantee embedding, no self-overlap, existence of every
contact branch, exact circularity between fitted anchors, whole-profile radius
or tangent error bounds, arbitrary convex/concave corner transitions, or a
finished trimmed/sewn solid. The rank certificate is not injectivity.
The existing paired-pcurve guard refuses spans crossing unresolved original
knot cells; callers need an admitted grid/cell split rather than hidden
approximations. Position lift is certified against the resulting surface
boundary, whereas circular and normal errors are sampled. No solid commit or
production integration is attempted. General variable-radius contact and swept
fillets on arbitrary curved solids remain distinct stages.
