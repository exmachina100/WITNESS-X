# X0.4ae–ai — curved trim foundations and editable straight joins

## Exact UV subdivision (ae)
UvCurve::split_bezier subdivides one clamped rational span by homogeneous de Casteljau interpolation. The positive weights are renormalized by the existing constructor; the children retain the original native parameter domains. Interior split only. Tests compare position and derivatives through third order to the original curve.

## Conservative curved domain (af)
RadialTrimDomain accepts 3–64 connected positive-weight single-span curves around an interior center. Every control net lies inside the native UV rectangle; successive control rays have strictly increasing angle in a sector of width less than pi, and the sectors wind once. In exact arithmetic the ordered rays and positive Bernstein weights imply monotonically increasing polar angle: the sign of cross(H,H') follows from pairwise cross products of ordered weighted control rays. Each ray thus intersects the boundary once, excluding self intersections under these sufficient conditions. Classify by angular bisection on the original rational curve, with normalized radial tolerance 1e-10. This is a restricted star-shaped outer loop, not an arbitrary curved loop, hole, general intersection algorithm, or interval-certified predicate. Ill-conditioned geometry and floating-point classification near a boundary remain limitations.

## Exact curved surface evaluation (ag)
CurvedTrimmedSurface retains the exact NURBS and the admitted radial domain; checks native-domain identity, rejects outside handles and lifts exact curve jets on demand. No tessellation or fitting. Tests use a four-arc rational circle and a bilinear support.

## Editable straight trim joins (ah)
TrimNetwork accepts at most 16 polygon-trimmed faces, 32 joins, and 256 total poles; support axes are single-span degrees 1–3. Explicit matched straight segments, fixed positive weights, and immutable native UV domains. Enforce G0 by equating rational positions at distinct interior Chebyshev nodes: cross multiplying the two positive denominators yields a polynomial of degree at most the sum of all four axis degrees. The node count is one greater than that degree. Rank-pivoted ordering retains all original hard equations. This is unisolvent in exact arithmetic, not a numerical interval certificate. Dense projection retains hard pole locks and inside/boundary handles, then independently checks seam positions at 65 points, regularity on the whole support at 11 by 11 samples, and edits at 1e-8 mm. G1–G3 on trimmed joins, curved editable joins, general topology and multi-span support are not implemented by this API.

## Trimmed document (ai)
TrimDocument provides immutable preview, document identity and revision checks, recomputation at commit, atomic swap, monotone revision and bounded undo (32 snapshots). Tests transfer a seam handle between rational faces, retain exact trim domains/axes/weights, reject outside and contradictory targets, reject foreign/stale proposals, and restore the original domain and geometry. No production integration.

Next: general curved-loop admission and robust topology, multi-span trimmed joins and higher-order continuity constraints, independent regularity and performance evidence. All earlier acceptance gates remain unchanged.
