# X0.4 STEP branch integration

The two STEP branches diverged from `aa63f8be`. This integration branch
preserves their source commits and acceptance cases through a merge commit.

`step` retains the mixed shell, orthogonal solid and selected source geometry
exchange implementation from `experiment/x04-living-constraints`.
`step_native` retains the independent curved face, multi-span UV and restricted
convex solid implementation from `experiment/x04-native-step`.
The latter module is an experimental compatibility namespace during review.
Its source and tests are located under `src/step_native` and in the native STEP
integration tests. Both modules use the same native Rust NURBS foundation.

The two implementations currently have distinct parser types, error enums,
tolerance admission policies and STEP export profiles. Shared file conflicts
were resolved by retaining each implementation's tests and the original
`step` public path. This makes the work available for combined regression
testing while preserving both sets of behavior for a deliberate API and
geometry admission review.

Before selecting one canonical parser, test the same fixtures through both
modules and reconcile error reporting, tolerance policies, pcurve parameter
mapping, solid enclosure and export coverage. Reject unsupported records
explicitly. Preserve the existing X0.4 acceptance gates. Neither branch's
test count alone establishes industrial STEP interoperability or kernel parity.

## Cross-implementation check

`tests/step_cross_implementation.rs` exchanges the same rational tensor-product
surface in both directions. The living exporter emits STEP logical `.U.`
values for spline flags. The native parser now admits `.U.` alongside
`.F.`, matching the living parser's nonperiodic admission rule. The
cross-check compares the exact native `Surface` reconstructed by each parser.
This is a geometry-level surface exchange check, not a topology or industrial
round-trip claim. The two module APIs remain provisional until the broader
acceptance profile is reconciled.
