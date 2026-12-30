# J15 native variable-radius curved rolling envelope (C33 combined)

The variable contact path is an actual replay of
`rolling_ball::VariableContactTrace` on its immutable original rational source
surfaces. The new `rolling_surface::build_variable_rolling_surface` requires
source identity, an increasing native gauge grid and admitted position and
normal tolerances. It replays every quarter subdivision of the native grid;
every fourth station is an anchor, with other stations withheld from fitting.

For sphere center C(t), radius r(t), and a point P(t,v) on its family envelope,
the sphere and envelope equations are

    |P-C|² = r²,    (P-C)·C' = -r r'.

When |r'| < |C'|, the envelope section is a **small circle**, centered at
Q = C - r r' C'/|C'|² with radius rho = r sqrt(1-(r'/|C'|)²).
The native variable-contact derivatives are in the actual gauge parameter, so
the quotient is invariant to a regular reparameterization. Both original
contact points are checked against that plane and section radius before
construction. Near-zero center speed, nonfinite derivatives, unsafe speed
ratio and degenerate/opposite minor arcs refuse explicitly. A great circle
through C would be incorrect for varying radius.

Using the two actual contact points and normalized small-circle radials, the
positive rational quadratic section is reconstructed. The existing native
homogeneous cubic Hermite interpolation connects sections with shared first
derivatives. Both original contact maps are native cubic UV curves, with
existing whole-interval Bernstein paired lift checks against the resulting
NURBS boundaries. A projected rational normal coefficient certificate guards
local rank. Sampled checks measure sphere radius, actual envelope equation
(normalized to mm), and mapped original contact normal; fixed and variable
sweeps share the exact fitting and certification stages. A new variable result
retains immutable original snapshots, normal signs, mapping and diagnostics.

Neither the whole paired lift nor the rank certificate establishes global
injectivity, interference-free assembly, whole-domain envelope/radius or
normal error bounds, or a full trimmed/sewn solid. Curved native fit and source
UV mapping are usable intermediate geometry; no production commit is made.

## Evidence on actual curved supports

Pinned native variable contact trace on oblique (0.35 rad) rational multi-span
unequal cylinders, with original nonconstant quadratic two-knot law r=.25→.65 mm.
A 64-span native cubic-by-quadratic rational sweep, 257 independent correction
stations, and real small-circle plane offset .1491574332 mm measured by central
finite differences (not a great-circle approximation). Maximum whole paired
original boundary lift 4.614400768e-6 mm; sampled reconstructed section
9.754634946e-5 mm; sampled sphere radius 5.817799982e-6 mm; mapped original
normal angle .01286588495 degrees; sampled sphere-envelope equation normalized
to distance 9.752177612e-5 mm; projected normal coefficient lower bound .956219719.
Independent central finite-difference center/radius derivative evaluation on
64 inter-anchor stations and 11 cross-section samples per station: envelope
8.642194743e-5 mm, sphere radius 4.941512827e-6 mm, original UV lift
4.197657850e-6 mm, contact normal .00311004359 degrees. Source snapshots and
signs are retained. Swapped originals and unattainably tight tolerance refuse.
The variable-contact and fixed swept-surface tests also reproduce their prior
results. Variable sweep adds one native positive/negative focused test; no
red run independently observed for this new combined integration slice.
