# Bounded cap-aware affine Boolean face partition

An independently invented public true-size control uses a 640×640×64 mm
native box with a bitwise dyadic 256-arc top perimeter (64 on each side).
Its bottom is four arcs and four sides contain 67 arcs each. The original
closed native shell is 6F/264E/260V, Euler characteristic 2, genus zero.
The round tool is radius 32 mm, center (320,320), z32..96; the orthogonal
tool is 64×64 mm at that center, z32..96. Neither is a downstream private
input. The exact original arrangement of a simple internal closed square
on the full-cap top refuses InvalidFace/InvalidInput (unchanged region
arc limit). Both raw original true-scale Union calls also refuse, with
the wrapper retaining its first Unresolved error rather than exposing
the analytic fallback's possible downstream refusal.

The bounded addition records an internal over-cap traversal only when
the existing FreeTrimRegion arc-count constraint would reject the
actual arrangement. No public API or cap changes. On an exact
axis-aligned affine rectangular source with a validated full domain
perimeter of linear Bezier arcs, one optional divider may connect two
existing non-corner perimeter vertices on opposite domain sides that
have the other coordinate identical. The divider is itself a linear
native pcurve on the **same unchanged support**. Each candidate must
pass the existing whole paired-lift certificate, complete existing
arrangement contact, orientation, area and region guards with the
unchanged 256-arc cap, and the actual new seam must have two distinct
region uses in opposite directions. At most 16 deterministically
ordered candidates are attempted; at most one divider per source face
and a bounded input of at most twice the original cap. Failure preserves
the existing retry/refusal path. No curve simplification, welding,
refitting, topology loss, change of units, tolerance relaxation, new
intersection solver, or general solid/trim support is claimed.

The new seam participates in the pre-existing Divider machinery;
classification across an untouched artificial seam must agree on the
same material side. Final existing whole-edge sewing and manifold
validation remain mandatory. The original cap still applies to all
result faces and to the standalone public region/arrangement APIs.

Independent reference laws: stock volume 640²×64 and area
2(640²+2×640×64). For a tool with section S and perimeter P, overlap
volume is 32S, exposed lateral area 32P; Union/Difference volume is
stock ±32S and area is stock+32P; Intersection volume is 32S and area
2S+32P. Round S=π32²,P=2π32; orthogonal S=64²,P=4×64.
The separate comparison script constructs the same physical inputs in
OCCT with its own unsegmented stock geometry; it compares volume, area
and closed single-solid validity, not identical stock edge topology or
general kernel parity. No runtime dependency or frozen benchmark
criterion is changed.

## Actual focused red and green

Original unmodified kernel: segmented 252/256 arc input control passes;
the cap-saturated round Union fails with retained first Unresolved error.
A separate explicit interior square arrangement control passes by
asserting the unchanged InvalidFace/InvalidInput cap refusal. The
orthogonal cap-saturated Union also failed with retained first Unresolved.

The final focused bounded source passes 6/6 tests, including all six
round/orthogonal Union/Difference/Intersection operations, a translated
orthogonal Union repeated exactly, and the retained standalone cap
refusal. Union/Difference result each has 12F/277E/268V; intersections
6F/12E/8V, valid closed genus-zero topology. All 256 original top
perimeter arcs appear exactly once over the two unchanged-support top
regions in each Union/Difference; the sole new common edge has two
opposite uses. Native paired bound is 1.455191523e-8 mm at the origin
and 3.783497959e-8 mm translated, below the unchanged 1e-6 mm gate.
A separate exact translated round-tool source constructor still refuses
Sewing **before** the Boolean call; this source limitation is preserved,
and no translated round closure is claimed.

Seven independently built OCCT 7.8.1.1 physical references are valid
one-solids, maximum analytic volume/area gaps 1.11758709e-8 mm³ and
1.16415322e-10 mm². Seven corresponding native positive results maximum
analytic volume/area gaps 1.452863216e-7 mm³ and 6.519258022e-9 mm².
Retained focused suite passes 69/69 across thirteen test binaries,
including native general and flush Boolean, original contact,
free trims and partitions, shared support, many holes, oblique conic
and true-scale regressions, and the new six tests. Focused release
strict lint and formatting pass. Full integrated source/post CI
and cumulative regression gate still required before admission.
