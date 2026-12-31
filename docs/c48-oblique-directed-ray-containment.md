# Bounded directed ray point classification on original oblique charts

This query-only fallback is reached after all earlier successful classification
lanes remain unchanged and the bounded two-cap proof declines. It changes no
Boolean API, caller tolerance, sewing or SSI path, source surface or trim.
The source admits positive rational single-cell degree 1/2 × degree 1 charts,
with exactly equal weights between the two linear-direction rows, including
transposed charts. Unsupported higher degree, multi-cell, weights or uncertain
geometry declines. It proves point classification on an already sewn material
shell using its existing paired whole-edge tolerance, not global embedding,
general Boolean intersection or broad oblique-cut parity.

## Exhaustive directed original-support proof

Let the normalized, possibly transposed, rational chart be
P(u,v)=(A(u)+v B(u))/W(u), with W strictly positive. All original binary64
control and weight arithmetic is enclosed using outward interval operations.
For each fixed dyadic ray direction d=(sx,sy,1) in cyclic coordinates, project
onto x-sx z and y-sy z. These two homogeneous equations are
F_i(u)+v G_i(u)=0. Their resultant R=F_1 G_2-F_2 G_1 is a degree ≤4
Bernstein polynomial. Binomial products use outward intervals and the
complete interval is partitioned by certified Bernstein subdivision.
A same-sign hull excludes a root; a strictly signed derivative and
strict opposite endpoints give exactly one simple root, which is refined
while retaining its strict bracket. Uncertain/tangent/endpoint/coincident
root directions decline unless the *whole* original projected support is
strictly excluded by an independently directed proof. Every accepted root
has one nonzero G_i over its bracket, so v=-F_i/G_i encloses its actual
parameter, the other equation follows from the resultant, and the sign
of R' is that of the transverse projected Jacobian at the root. A root
outside the chart is excluded only by strict bounds. Roots at a chart
boundary, within the origin tolerance or uncertain sign decline that ray.

The entire untrimmed source support of every face is first interval
partitioned and proved outside the query's closed physical tolerance cube;
this is deliberately conservative (the query may lie on unused support).
For a regular positive ray root, every original one-cell positive rational
trim arc (degree ≤3) is subdivided until its relative homogeneous control
hull and chord share a strict halfspace excluding the complete root UV
box. Each accepted subarc's UV hull is also lifted with the original
surface interval evaluation, and its full world bound is separated from
the root's complete world box by more than the unchanged physical
tolerance along a coordinate. Thus the chord replacement is a proof
homotopy only, never stored geometry, and the root is certified away from
all original trim seams.

The directed signed winding of the outer trim chord chain at the entire
root box is +1 or −1 when inside; holes must have the opposite sign.
No numerical ring-area sign or sampled normal determines the orientation.
An admitted root's projected derivative sign is combined with that same
normalized chart's directed outer winding and original face reversal.
When transposed, both projected derivative and trim winding reverse,
so the coordinate reversal cancels. All original shell faces must be
accounted for; sum of outward crossings 0 means outside and +1 means
inside. Other sums, uncertainty or bounded work exhaustion refuse.
No root inference from samples, parameter snaps, implicit rescaling,
or tolerance expansion.

## Actual independent synthetic regression

Construct an original true-scale 100×80×25 mm stock minus radius 10 mm
through cylinder at (50,40), z=-5..35. Rotate its original source controls
by the fixed 3-4-5 rotation around Y, preserving all source pcurves and
topological edge identities. The sewn body is 10 faces, genus 1.
The original test-only commit 5451612 records actual native release
exit 101 (material near the bore returned None). Intermediate attempt
with coordinate rays resolved the two near-wall points but refused the
central bore query. The fixed dyadic non-axis direction family resolves
all four. Independent actual OCCT reference constructs and validates one
solid from the same analytic originals, rotates the result and classifies
the identical four world points at unchanged 1e-6 mm; exact Fraction
inverse transform also independently verifies radial separation. Full
source and output comparison is tools/occt_oblique_bore_containment_reference.py.
This is entirely synthetic public geometry, not actual app body87.
Body87 remains unresolved until exact app-side reproduction; no claim
of generic oblique Boolean result or external kernel parity.
