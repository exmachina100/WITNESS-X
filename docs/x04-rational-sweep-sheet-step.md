# G39 — native rational fixed-frame sweep STEP open sheet products

Actual native C26 open curved sweep faces (original nonplanar cubic rails
and rational section) are exported as rational B-spline surfaces and
four actual B-rep edge curves. Explicit native-domain PCURVEs pair each
3D original boundary with its original source chart; the shell is an
OPEN_SHELL linked through SHELL_BASED_SURFACE_MODEL and
MANIFOLD_SURFACE_SHAPE_REPRESENTATION to separate product identities.
This is not a bare surface or a falsely certified closed solid.

Import goes through the canonical StepFile parser and shared native
topological_shell/nurbs_face/explicit pcurve validation. A strict new
single-span rational support admission reconstructs a candidate native
C26 section and rail from original control rows/columns, proves the
whole fixed-frame projection and Jacobian via the existing native
sweep operator, and requires exact control surface equality. Full
rectangle trim only; no arbitrary rational trimmed-face claim. Original
rational sheet, edge orientation, actual directed topology and distinct
product links must survive the same native re-admission; unsupported
inexact, ambiguous, unlinked, non-mm or closed/false topology refuse.

Initial writer profile AP242 and AP214, exact mm and original domains,
1–8 distinct products; AP203 creation explicitly refuses. Existing
AP203 solid import evidence and other STEP profiles remain untouched.
No general assembly/mapped occurrence, arbitrary rational sheet or
solid body conformance claim. Proprietary SAT/X_T/DWG are not available.

Actual release example emits two separately product-linked C26 sheets
per schema. Pinned OCCT 7.8.1.1 reads both product roots and validates
the transferred two-face/eight-edge/eight-vertex open topology with
zero solids. Independent original surface stations and actual
topological edge curves are compared in exact native units. This is
independent format readback, not a matched modeling operator or new
WX-K100 weighting. ## Actual measured independent result

Exact source `c2178c4e3bcccea95b135dbb75bb5bd661196a0f`:
[CI 52538800656](https://github.com/exmachina100/WITNESS-X/actions/runs/52538800656).
Focused native release, strict all-target Clippy, formatting and
independent pinned OCCT 7.8.1.1 succeeded. Native rejects false closed
shell, incorrect physical units, unlinked hidden geometry, duplicate
product identity and unsupported AP203 creation; original coefficients,
source rectangle and original native edge curves round-trip exactly.

Both AP214 and AP242 independently transferred two actual distinct
product roots and valid open topology, 2F/8E/8V/0 solids per file.
Each product measured 323 original surface stations and 72 actual
topological edge stations, total 1292 surface and 288 edge comparisons.

| Product (both schemas) | Position gap mm | First jet gap | Actual topological edge gap mm |
|---|---:|---:|---:|
| Original nonplanar polynomial rail | 6.217248937900877e-15 | 3.1170388806437315e-15 | 2.175583928816829e-15 |
| Original reversed rational rail | 4.1317602818954125e-15 | 1.7279935722617635e-15 | 4.305604634972164e-15 |

All source/output files and the measured report are preserved in the
workflow artifact. No general solid or assembly claim.
