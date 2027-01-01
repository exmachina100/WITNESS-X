# Expanded exact cap-aware cut-vertex Boolean partition

This is a successor to the isolated original-perimeter divider in
`cap-aware-affine-boolean-partition.md`. Its source remains bounded to
an exact axis-aligned affine rectangular native support with original
linear full-domain perimeter. No runtime library, public API, tolerance,
final region arc cap, shell face cap or frozen benchmark criterion changes.

The new internal arrangement diagnostic is recorded only after the
unchanged contact/slit, traversal and area-conservation checks. It
records the actual cap-refused traversal and an integer arc-excess
potential. A profile before hole assignment counts only outer loops;
a profile after ownership counts all arcs. Previously owned hole counts
are never compared against an outer-only lower bound. Every small
sibling region must independently pass the unchanged constructor.
Provisional over-cap loops never leave the retry; final region
constructor, original classification, manifold sewing and volume checks
remain mandatory.

Existing matched original perimeter quarter chords have precedence.
Additional deterministic candidates join two exact existing traversal
vertices, including certified cut or boundary-division vertices, within
the same affine rectangle. The straight chart chord is accepted only
after the unchanged whole paired-lift, full arrangement contact and
area checks. A final divider separates two validated regions with two
opposite uses; a provisional divider must separate two distinct
traversals with opposite uses, no pinch, a positively identified cap
refusal and a strict decrease in compatible integer arc excess. A
bounded search of at most 48 candidates and eight dividers per source
face, over at most four original cap units plus 16 artificial seam
arcs, leaves the existing final 256-arc cap intact. Failure returns
the existing retry/refusal.

For the strict transverse path, the private internal diagnostic flag
is set only when the terminal original region constructor returns
InvalidFace/InvalidInput and its actual outer or total ring count exceeds
the unchanged cap. Earlier refinement failures and all other invalid
inputs are not marked. The existing public strict result remains a
refusal. The flush wrapper preserves the old analytic result selection
first; only an actual terminal strict cap refusal whose previous
selection still fails may use the existing generic shared-contact
route. That route must install an actual certified cap divider and
pass the unchanged coverage, classification, sewing and integral
validation. If it declines, retain the prior refusal. No alternative
SSI solver or generic contact acceptance policy was introduced.

## Independently invented physical controls

A true-size box (640×640×64 mm) has 131 arcs on its top, with 128
dyadic intervals only along one perimeter edge. Its opposite original
edge has no matching interior vertex. The orthogonal tool is the
physical box x[-63,705], y[320,800], z[32,96], represented by 192
four-millimetre exact planar panels on the crossing side with separate
original top/bottom supports. Its independently verified source is a
closed 197-face shell, below the unchanged 256-face limit. The original
narrow cap source refused raw Union with retained first Unresolved;
the expanded route admits Union, Difference and Intersection. A
deliberately invalid 392-face source control was detected before Boolean
and never counted as a geometric solver red.

Let stock volume/area be V_A,A_A and tool V_B,A_B. The exact overlap
volume is 640×320×32. Covered stock area is 245760 and covered tool
area is 225280. Union volume/area are V_A+V_B−overlap,
A_A+A_B−245760−225280; Difference V_A−overlap,A_A−245760+225280;
Intersection overlap,245760+225280. Native results retain every actual
source support, closed genus-zero topology, original cap, and whole
seam bound. Actual original supports and input shells are unchanged.

The separate strict-path control uses a physical 320×320×32 mm stock
with 256 dyadic original top arcs. A skew prism's bottom origin is
(156,148,16) and its affine generators (16,8,0),(-8,16,0),(4,2,32)
are exact stored dyadics. Thus base area is 320 mm² and stock overlap
is 320×16 mm³. The exposed lateral half-area is
||u×w||+||v×w|| = hypot(256,512)+hypot(512,256,80).
Union/Difference volume are stock±overlap and area stock+half-area;
Intersection volume overlap and area 640+half-area. Original strict
and flush wrappers both refused Arrangement/InvalidFace/InvalidInput
before the guarded retry. The strict public contract remains the
same typed refusal after the new flush route succeeds.

The independent OCCT reference builds its own unsegmented physical
solids; original native panel and divider topology is deliberately
different. It checks the same geometry, physical volume/area and
single valid solid, not unique matching face counts or broad kernel
parity.

## Focused actual evidence

The final precedence-preserving focused release source passes 9/9
integration tests, including all prior six tests from the original
bounded divider and three additional many-panel/strict skew tests.

- Many-panel U 203F/603E/402V, D 168F/498E/332V, I 167F/620E/455V.
  Maximum analytic volume/area gap 5.960464478e-8 mm³,
  1.396983862e-9 mm².
- Strict skew U/D 12F/301E/292V, I 6F/36E/32V. Maximum analytic
  volume/area gap 1.769512892e-8 mm³, 1.251464710e-9 mm².
- Independent OCCT 7.8.1.1 all six corresponding physical operations
  yield one valid solid; maximum volume/area gap
  3.725290298e-9 mm³, 1.164153219e-10 mm².

No assertion of broad curved-Boolean coverage, application parity, or
frozen score; additional actual unit and retained/cumulative gates
are required before admission.

The actual independent 864-arc dyadic rail traversal unit proof passes.
Its strictly decreasing integer excess sequence is
1222, 968, 789, 611, 357, 179, then zero, with six dividers and eight
admitted original-support regions. Every original perimeter arc has
exactly one traversal, every original cut and every divider has two
opposite traversals; exact integer-grid double area is 2097152, the
unchanged full 1024×1024 grid. This is an actual traversal proof, not
a claim of a full 864-panel shell (existing shell face cap is unchanged).
The separate actual 192-panel test above is the closed-solid proof.

An additional actual unit gate checks the strict constructor-count
diagnostic: a closed cut on the physical cap-saturated original
rectangle reports cap provenance, while an empty unrelated cut clears
the diagnostic and retains InvalidInput. The original generic
contact route independently admits an ordinary overlapping-box case;
the cap-required variant refuses to admit that result because no cap
divider was installed. Both tests passed.
