# WK99-05 — common native multi-span U rational section loft

**Source-only fixture; native red/green not executed.** Actual verified source
parent 2a20a4f0fe7a92fcc133ed3965ddabe4b1854f0a, tree
0493ee5b7c9eab8cfd05a5bd6df2ae78e626c1ab. This is a kernel capability
extension, independent of the existing C27 same-law external comparison
workstream, which must not be conflated with new native support.

## Actual source limitation and minimal extension

src/graph_lens/rational_loft.rs, loft_native_rational_sections,
currently refuses any U pole count other than degree+1 as
UnsupportedSection { index: 0 }. The downstream native loft already
constructs tensor U from axis.clone(), repeats original section weights
on every V control row, preserves exact original station rows and
retains original initial/terminal curves plus both lateral rails.
Existing exact single-cell projected derivative proof applies only
to one Bezier cell. Existing G22 mixed denominator route also rejects
multi-span, and its independent heterogeneous basis problem is OUT
OF SCOPE.

Keep the exact existing single-span implementation and its original
evidence records byte-unmodified logically. Admit only an additional
profile with identical clamped nonperiodic native U axis, identical
normalized positive rational weights, degree 3–6, 2–8 nonzero native
U spans, original interior multiplicity at most degree−2 (C2 or better),
original strictly increasing projected control points, original
nontranslated section shapes and all original exact gauge/station
restrictions. Bound temporary exact homogeneous extraction to
p * Uspan_count + 1 <=49 controls, original U poles <=48, existing
3–16 sections (V pole count <=76), unchanged bounded tensor construction.
No general heterogeneous multi-span weight alignment, arbitrary guide
transport, relaxed knots, fitting, G3, periodic, or closed solid loft.

The original output U knot vector and stored weights remain literally
unchanged; temporary Bezier decomposition is *only* a certificate, not
a geometry replacement. Retain exact source objects and station rows,
no knot insertion on actual output geometry.

## Exact mathematical proof, first admitted narrow profile

Project each original section pole onto fixed signed transverse
direction using existing exact projection (relative to section origin).
For its common positive weight W_i and projected coordinate P_i,
form scalar homogeneous controls (Q_i,W_i)=(W_i P_i,W_i) with
slab_partial::exact_mul. Use standard Boehm single-knot insertion on
these scalar homogeneous controls, repeatedly raising each original
interior knot to degree. For interior interpolation coefficient
a=(t-U_i)/(U_{i+p}-U_i), require exact-subtraction numerator and
denominator and exact product roundtrip a*denominator=numerator.
Use exact_add/exact_mul for beta=1−a and each homogeneous blend.
Any inexact or nonfinite operation, budget overflow, nonpositive weight,
nonmonotone original control projection, or unsupported knot
multiplicity returns a typed refusal; no approximate refinement or
larger tolerance.

The existing exact homogeneous arithmetic is in
src/graph_lens/slab_partial.rs. Related existing insertion algorithms in
src/healing.rs and src/photon/camera_rational_chart.rs illustrate the
Boehm construction but are private, and should not be modified or
duplicated into other active lanes. The ordinary
src/refine.rs::insert_knot uses floating weighted Euclidean
reconstruction; it is not sufficient as an exact certificate without
separate proof. Here scalar homogeneous extraction avoids Euclidean
division entirely and can remain a minimal helper in rational_loft.

On each exact extracted positive Bezier cell, form **all** pair
determinants H_ij=Q_i W_j−Q_j W_i for 0<=j<i<=p with exact arithmetic.
Require every determinant >0, not sampled monotonicity. In each V cell
the common extracted W_i is independent of V; Q_i(V) is convex
interpolation between the original sections (quintic h∈[0,1]).
Consequently every H_ij(V) is a convex interpolation of its source
determinants, bounded below by their minimum. The projected rational
derivative numerator in native U has nonnegative Bernstein terms
(i−j) H_ij C(p,i)C(p,j)/C(2p−2,i+j−1). Every degree2p−2 coefficient
contains at least one positive pair. Since W(u)≤1, a conservative
whole-cell derivative lower bound is min_{source,pair} H_ij /
(2^(2p−2)*native_cell_span). Use the existing Positive outward
division/multiplication and take minimum across every actual U cell;
refuse zero/nonfinite. Original exact axial gauge uniquely recovers V,
strict positive transverse projection uniquely recovers U across
continuous knot joins. Jacobian norm≥projection_lower/2 as existing
profile (signed projection has norm≤sqrt(2)). Source original U
continuity through order2 follows from clamped cubic-or-higher common
native knot multiplicities and positive rational denominator. Native V
C2 remains exact because first and second derivatives of h vanish at
each original section station, including mixed U/V derivatives.
No new generic intersection solver or numerical proof threshold needed.

For new multi-cell profile, extend observed diagnostics over every
actual U cell (explicit knot events and one-sided through-order-2
checks) in addition to existing V station/boundary checks. Preserve
old single-cell fixture sample counts and measured values. Test
first derivative, shape continuity and area certificate in original
native units, not normalized/refitted parameters.

## Exact fixture, actual analytic-only evidence

Three original nontranslated cubic sections, common U knots
[-2,-2,-2,-2,-1,2,2,2,2], weights [1,1/2,1,3/4,1].
Native U cells have lengths1 and3, one simple internal C2 knot.
Original axial gauge station/world z (-2,1), (3,6), (13,16);
reverse gauge source order uses stations[-2,8,13].
Test actual source rows, actual 55 tensor poles each, unchanged
original native U knots/weights and both initial/terminal source curves,
native V 2 cells with one C2 join, exact evidence over U knot and V
station boundaries, original source jet comparisons, off-grid physical
quintic section law, signed gauge, actual area and source certificate.
Runtime red is expected from source guard; not yet executed.

The independent Fraction oracle evaluates original Cox–de Boor basis
and analytic rational quotient derivatives directly, separately
computes homogeneous exact extraction and all-pair determinant bound,
and independently evaluates actual original V law. Running it without
native CSV verifies 308 exact analytic station vectors, 28 exact U C2
left/right limit checks, 22 exact V C2 limit checks. Extracted
per-source cell projection lower bounds are 1/64,135/8192,45/2048,
45/2048,225/8192,225/8192. Global projection lower exactly1/64;
conservative Jacobian lower1/128. All extraction coefficients, factors
and determinants exactly binary64 representable. Inexact-alpha
negative control with native U domain[-2,3], interior -1, gives1/5
and must refuse rather than rounding the certificate.

Negative native fixtures: mismatched U basis, mismatched weights,
folded projected controls, cubic interior double knot (C1 not full C2),
inexact extraction coefficient and translation-only. Preserve original
C27 source tests and mixed-weight G22 tests. The new test writes actual
source-law CSV only if WX_WK99_05_MULTISPAN_LOFT is set; independent
Python oracle can then verify every one of the308 actual native rows
and 18 coordinate/jet components per row, within unchanged 1e-8
tolerances, and conservative reported bounds. Current oracle run
reports native_rows_verified=0 because no Rust compile or native
execution occurred. No score or benchmark criteria change.

## Ownership and subsequent gates

Actual current active J14 offset source, C07 shared trim source, P23
Photon source and WK99-02 corner source do not touch rational_loft.
C27 same-law comparator current local source changes only docs,
examples, tools and workflow metadata. Historical
recovery/native-rational-loft-next 13e9149da0cfc0956b93e55da256da25d79724ec
is original C27 evidence docs/workflow, not competing multi-span source.
Future implementation may be an isolated branch touching only
rational_loft and the new test/tool/docs. No publication or merge now.
Actual red-first compile/runtime test, native green and exact Fraction
native CSV comparison, original C27 and G22 regressions, strict
lint/fmt and full native/locked adapters/Node/Chromium/frozen/independent
Windows+Linux required before publication or integration. Comparator
score work remains independently owned.

## Actual local focused native red/green checkpoint

On exact unchanged parent 2a20a4f Rust1.101 guarded release ran both
source-only native tests and actually returned exit101: original
single-span guard UnsupportedSection { index: 0 }, so 0/2 passed.
Then the narrow certificate-only scalar homogeneous extraction was
implemented in rational_loft/multispan.rs and admitted through the
existing public loft method; no signature change, no actual output
refinement or changed single-cell/mixed profile.

Exact targeted release tests passed 7/7: the new bounded common-U 2/2
(including six typed refusals), retained C27 3/3, retained G22 2/2.
Both new genuine signed nonuniform U profiles retain exact original
source rows and every stored weight/knot. 308 actual native CSV
stations verified independently through second-order jets against
the exact Fraction original basis and V law. Maximum native component
gap 5.329070518200751e-15, largest native observed vector jet gap
5.4025784115714076e-15; whole projected derivative lower
0.015624999999999997 and Jacobian lower 0.007812499999999997.
The independent exact certificate has 28 U C2 and22 V C2 limit
checks, original two native U spans, exact dyadic homogeneous
extraction, global projection lower1/64 and area lower1/128.
No broader capability or score claim. Full cumulative local and
remote exact gates pending before publication.
