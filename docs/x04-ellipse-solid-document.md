# C31 — disposable annular curved solid editing with native STEP gate

EllipseSolidDocument owns two immutable original certified
common-lower graph slabs with caller-supplied distinct historical body
IDs. It owns one actual current EmbeddedEllipseSlabBoolean result
and an exact native AP242 exchange/re-import of that result. It is
separate from the production app and existing graph-lens document.

A typed selection binds document and monotone revision. An edit
switches actual Union/Intersection and optionally changes the signed
conic height difference by an absolute positive power-of-two factor
between 1/16 and 16 relative to the immutable source A and B. For
non-unit factor, source top parameter axes, weights and projected
control coefficients must coincide exactly. Each edited B height
coefficient is A plus factor times (original B minus A), requiring
exact binary arithmetic. Original A, common lower, original source
objects, conic ellipse location and parameterization remain intact.
B is reconstructed as a genuinely certified graph slab, so infeasible
thickness or an unproved conic refuses. A unit factor does not require
matching original UV parameterizations.

The transaction reconstructs the actual seven-face annulus-and-disk
curved Boolean, certifies its closed manifold topology and volume,
writes exact rational native STEP including all original/derived
trims, and independently reimports actual bytes with original face,
edge, vertex and pcurve maps. Face provenance links each output face
to a historical original body/face ID, STEP entity ID, and a flag
distinguishing derived B faces from unchanged originals.

Preview never publishes. Commit checks the document/revision,
replays the entire construction and compares its immutable proposal;
the actual supplied exchange bytes are parsed and re-certified, then
compared to the exact canonical bytes, solid and entity maps. Refusal
cannot mutate live geometry or revision/history. Undo/redo restore
the complete already certified native geometry and exchange snapshot,
increment revision, invalidate pending selections, and clear redo on
new edits. A true no-op is not a revision. History capped at 32.
This deliberately strict profile does not permit arbitrary external
STEP formatting edits, arbitrary surfaces, non-aligned height edits,
generic solid modelling, or production UI integration.

## Measured native acceptance

The actual native fixture has nonplanar biquadratic upper supports,
a common lower support, and a strictly interior exact ellipse with
semiaxes 1 and 0.5 mm. The edit uses two different non-unit factors
and genuine Boolean operations, not a regenerated dummy body.

| Published operation | Analytic independently calculated volume mm³ | Certified volume interval mm³ |
|---|---:|---|
| Union, B height difference ×2 | 133.5296828741827 | [133.52968287418233, 133.52968287418315] |
| Intersection, B height difference ×0.5 | 127.6175792814544 | [127.61757928145401, 127.61757928145472] |

The analytic volume expressions independently integrate the original
quadratic supports over their rectangle and elliptic region. Both
actual closed solids retain 7 faces, 16 edges, 12 vertices and 32
explicit pcurve uses. 196 off-grid source/world top-support evaluations
and 176 original rational pcurve-to-XYZ seam evaluations (372 total)
gave maximum gap 1.7763568394002505e-15 mm. The original operands
remain equal after publication, and unchanged and derived source
faces are identified distinctly.

Both focused tests pass. They also verify an actual factor-16
infeasible slab crossing, a true 2e-10 mm rational XYZ control
perturbation that generic shell admission accepts but native exchange
re-certification refuses, malformed and noncanonical artifact refusal,
foreign/stale proposal rejection, no-op preservation, redo invalidation,
and exact snapshot restoration through six monotone revisions.
The two original successful source operations survive unchanged
through undo and redo, including native geometry, source provenance
and exact AP242 bytes/maps.
