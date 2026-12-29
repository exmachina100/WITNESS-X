# C06 — exact AP242 variable directional clipped offset solid

`export_variable_clipped_offset` writes the actual seven-face variable
thickness clipped graph shell using standard AP242 native polynomial
B-spline supports, exact polynomial XYZ edge curves, and explicit paired
UV pcurves. Partial cap/wall isocurves and diagonal cuts use exact binary64
Bernstein blossom restrictions and the unchanged original affine cut-side
chart; no sampled curve approximation, refit, or faceted proxy is used.

The exact partial rectangular trim admission is limited to one-cell,
unit-weight quadratic-by-linear or linear-by-quadratic ruled-wall supports
that independently pass the existing global nonfolding/positive-ruling
proof. Higher-degree full-side restrictions remain unchanged. The actual
variable upper cut seam can turn in native height V; the exact diagonal
original-side chart instead uses the same monotonicity and hull-separation
proof along native U, with correctly swapped ray winding parity. Its
original quadratic pcurve is preserved as one arc, not split or repaired.
The public default V-monotone loop constructor retains its old guard. New graph
shell writer/matcher profile callbacks isolate the new exact clipped edge
coefficient and winding rules from existing slab/fused/wedge behavior.

`VariableClippedStepProvenance` explicitly records original graph, displaced
graph, and original cut-side STEP face IDs as a sidecar (not proprietary
STEP entities). On import, those IDs must identify three actual distinct
faces. Source and offset control nets yield exact signed displacement
coefficients; their separable field is canonically decomposed independent
of the exporter's u/v coefficient split. The actual original side derives
the cut position. Native reconstruction recertifies the positive variable
thickness, embedding, trimmed pcurves, closed shell and independent volume.
Every parsed original surface, oriented pcurve, exact XYZ edge control
coefficient, vertex and topology mapping must match the reconstruction.
Damaged original geometry is never silently repaired or replaced. The
sidecar identifies which of the two actual caps the caller designates as
original; it is not a cryptographic authorship claim. No general AP242
conformance, arbitrary variable-offset NURBS, or true normal-offset claim.
