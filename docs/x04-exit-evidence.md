# X0.4 exit evidence and limitations

Scope authority remains PLAN.md; this is an evidence index, not a changed acceptance gate.

| Requirement | Existing evidence | Limitation |
|---|---|---|
| Arbitrary graph connectivity | Native graph constraints, redundant rows, disconnected components, 20-patch/31-C2-seam protected grid | Bounded solver sizes and supported compatible bases, not unrestricted geometry |
| Hard constraints / nonlinear quality | Exact row projection with residual checks, constrained quality optimization, typed failures | Fixed knots and weights; not arbitrary nonlinear constraint families |
| Orientation and unequal domains | Signed maps, reflected/swapped axes, prescribed transverse reparameterization and shear | Exact admitted correspondences only |
| Trimmed boundaries | Straight and radial rational trims, partitioned knot cells, bounded hole containment | No general intersections or arbitrary trimming topology |
| G1/G2/G3 | Independent world-space normal, shape operator and curvature-gradient tests | Sampled diagnostics and sufficient matched-map constraints, not universal certification |
| Regularity | Native rational projected-normal lower bounds integrated into opt-in spline and trim transactions | Conservative bounds, not interval proof or injectivity |
| Transactions | Nonmutating preview, stale rejection, independent commit, exact undo; protected poles | Within supported native document models |
| Performance | Release run 51985690607: 320 poles, 1.1911 ms median warm preview, 0.0469 ms repeated preparation, 108.6971 ms cold commit | Kernel-only unguarded fixture; UI frame rate and guarded-path timing unverified |
| Interoperability | WXNS exact surface exchange tests | STEP round-trip not implemented; Witness 3D adapter not yet verified |

The new regularity option requires an explicit direction for every surface
or face. It validates the original support and candidate support on every
positive knot cell, using the existing rational derivative control-hull
bound. The option persists across commit and undo and applies to prepared
spline drag and optimization via the common candidate validator. A
conservative failure rejects the candidate, not changes the tolerances.
The default constructor behavior is unchanged. No production or application
changes. The X0.5 adapter must not silently interpret missing weights,
ambiguous identities, unverified units or unsupported trims.
