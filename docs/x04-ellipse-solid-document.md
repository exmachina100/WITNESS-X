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
