# App-reported oblique round-tool Boolean recovery

Scope: X0.4 general curved-B-rep, exact C41 source
`ef0901ab5e8e54c81e68a10bbc7f88c7667526f4`. Request provenance:
WITNESS-3DX `0475ce3`, `docs/KERNEL-REQUIREMENTS.md`, section
"Curved solids at 57db4d3". Two exact part dimensions reproduced by the
native `OrthogonalSolid` boundary charts and the app's normalized-axis,
four rational quadrant/cap construction. User-approved public kernel only;
app and its pinned SHA unchanged.

## Reproduced red baseline

With original C41 geometry, the test uses the app's common dyadic scale
1/256 for the cone and 1/512 for the cylinder, and unchanged
`ShellBooleanOptions::default()`. Actual baseline failed both Union calls:

* Thin slanted cone: `ContainmentUnresolved`.
* Oblique cylinder across box edge: `EdgeMismatch { operand: 1, edge_id: 8 }`.

The test scales both operands together; no dimensions or reference targets
are substituted. The actual app still owns the outer scaling/transaction.

## Mathematics and safety

The reported thin tool is a fully enclosed frustum, not a missed
surface-crossing: at either axial endpoint its coordinate extent is
(rsqrt{1-z_k^2}) for the normalized axis (z), and it interpolates
linearly along the frustum. At the closest end the centre is
(y=1.8003816855961) mm and the radial extent is (0.7850177073562) mm,
leaving over 1 mm of clearance to the box wall. No cut surface exists.
The old fixed-order solid-angle quadrature may not converge for these
near-boundary probes even though the operands are geometrically separated.

The containment predicate first excludes points beyond the union of all
outward-rounded positive-weight native support control hulls, widened by
the existing sewing tolerance. The bounded interior shortcut applies
**only** after proving an outward six-face rectangular box: exact
single-cell affine ordered control nets, full original linear UV
rectangles, six unique axis-aligned sides at the overall extrema, and
closed six-face/twelve-edge/eight-vertex incidence. Strict interior of
the six halfspaces is then exact in real arithmetic. A conservative
coordinate rounding and existing tolerance margin keep boundary queries
unresolved; arbitrary curved or trimmed faces still use the previous
solid-angle method. In particular, a support bounding box is not an
inside certificate.

For the other case, the strict transverse clipper rejects disagreement
between independently derived edge-fragment identities. The public
opt-in `boolean_shells_flush` can now retry the existing shared-contact
arrangement for this typed strict error, just as it already did for
`Clip` and `EdgeContact`. It still has to perform the unchanged
independent contact coverage, arrangement, classification agreement,
non-manifold refusal, original-support and whole paired-lift sewing
checks, and the existing result-volume consistency gate. No tolerance
growth, guessed crossing, or partial result is accepted. A failed retry
retains the original strict refusal (or the existing stronger contact
refusal); the separate strict operator is unchanged for edge mismatch.

## Independent evidence

`tools/occt_claude_oblique_round_tools_reference.py` constructs the
same original unscaled analytic box and normalized-axis cone/cylinder
using OCCT 7.8.1.1, runs its own operations, validates every result with
BRepCheck, and uses adaptive exact-geometry (not tessellation) volume
and area integration at relative 1e-11. The standalone
[raw report](evidence/claude-oblique-round-tool-occt-v1.json) contains all
12 directed operations and declared original dimensions.

The Rust regression checks both tool volume/area, six directed operations
per reported shape, original immutable input equality, every output
face's source-support identity and whole-edge sewing bounds, and closed
genus-zero topology with the expected component count. Nested Difference
has one positive outer shell and one negative cavity, not a false cut.
A curved block test also protects against accepting the interior of an
ordinary support bounding box as a solid. The cylinder's strict
operator still returns EdgeMismatch; only the explicit flush API may
retry.

These are new app-regression fixtures, not replacement benchmark
criteria. They measure the documented app-normalized inputs in world mm
after exact dyadic rescaling. The fixed 1e-6 normalized sewing tolerance
and prior independent volume/area comparison thresholds remain intact.
No unrestricted raw true-scale Boolean, arbitrary shell containment,
closed-hollow Boolean operand, global intersection completeness, or
Parasolid/benchmark parity is claimed.

### Pinned native result

Rust 1.101.0 release, 5/5 dedicated tests passed: 15 directed operations
(six cone, six cylinder both operands, three cylinder with the app's
exact 9.765625e-7 mm scaled tolerance), plus the curved non-box negative
and unchanged strict EdgeMismatch. Actual cone maximum world volume
gap 2.794e-9 mm³, area gap 1.077e-9 mm² (closed-form reference).
Actual cylinder maximum world volume gap 0.007406 mm³, area gap
0.0003498 mm² against OCCT; the default forward-operation volume
identity residual is 7.35332e-11 in the actual scaled mm³ coordinates.
The app's tighter tolerance returns the same forward measurements.
The independently regenerated 12-row OCCT report was byte-identical.
All-target pinned Clippy passed. Dedicated candidate and future
integration workflow reruns the five native tests and fresh comparator;
the original independent general-shell and frozen checks are also
registered for the isolated source. Exact hosted candidate verification
remains required before integration.
