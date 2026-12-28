# Embedded curved enclosure: conservative broad phase

Scope: first bounded screening slice toward the approved X0.4 curved
B-rep gate. A NURBS with strictly positive weights lies in the convex
hull of its control points. The box of the original native control net
encloses the full untrimmed support; all trimmed subregions lie inside.
The box is rounded outward with a small floating-point margin, rejecting
unrepresentable bounds rather than returning a fabricated finite box.

SurfaceBounds::relation proves separation only when at least one axis
gap is strictly larger than a finite nonnegative tolerance in millimetres.
The rounded gap is directed downward before comparison. Touching,
overlap, and near pairs are candidates, never claims of intersection.
candidate_pairs returns all candidate index pairs deterministically,
bounded by 128 faces (the existing shell scope). No topology, surface,
or tolerance is modified.

Original test-first commit 66f85a2, CI 52229244734 observed unresolved
enclosure module E0432. Additional tests cover pair ordering, empty
invalid input, resource bounds, signed coordinates, symmetric tolerance,
nonfinite queries, weighted nonuniform knots, and outward overflow.
Further narrow-phase intersection, self-interference proof, orientation
and enclosed volume remain open. No solid admission or Boolean claim.
