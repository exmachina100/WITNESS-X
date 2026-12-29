# X0.4 original-support offset cylindrical blind cavities

The bounded native `offset_cylinder_blind_difference` subtracts one or two
independently embedded original native rational cylinder tools from an
original native rational cylinder. The tool must start strictly inside
the target's height and extend strictly above its top. Strict exact L1
lateral containment and exact axis separation of every tool pair are
sufficient, deliberately conservative geometric proofs. A cut requires
an exactly representable normalized original side-height parameter.
The tolerance margin is eight times the requested native tolerance.

The target bottom, target outer four side faces, and original target top
support are unchanged. The top acquires an actual reverse-wound circular
hole for each tool. Each original tool contributes four reversed side
supports, trimmed to its exact retained original height interval, and
its original planar rational lower disk, reversed as the actual cavity
floor. The omitted tool top is not a face or source edge of the result.
Every new circle section arc is identified by its original side face and
native V coordinate; each new top vertex is identified by the original
vertical seam and same coordinate. Original retained edges and vertices
have explicit operand identities, and retained tool vertical edges have
their original interval. Face references preserve original support and
orientation identity. This is not a refitted surface.

A separate sewing profile admits exactly one identity-XY cap with one or
two exact separated offset circular holes; the prior two-hole-cap
through-cut profile is unchanged. It checks true oriented paired native
trim uses, full seam lift bounds, vertex links and generalized face Euler
contributions. The one-cavity actual shell has 11F/24E/16V, the two-cavity
shell 16F/36E/24V; both are genus zero and Euler 2. The analytic enclosure
is the target circular cylinder minus disjoint interior open-top
cavities; positive thickness below floors and around cavity walls
follows from strict height and lateral proofs. The outward-rounded volume
interval is π times the target r²H minus each tool r² multiplied by the
actual cut depth. The generic sewn shell alone is not an embedding
certificate; the enclosed result carries the restricted geometric proof.

Unsupported: tools ending inside or at the target cap, through cuts,
exact nonbinary native cut coordinates, incomplete lateral containment
or unproved pair separation, arbitrary curved/rotated axes, merged or
intersecting cavities, fillets, noncylindrical tools, or generalized
Boolean topology. Refusal is typed, not healing or approximation. No
benchmark criteria or scores are changed.

## Independent native measured acceptance

Actual focused Rust tests: 2 passed, zero failures. One cavity retained
11F/24E/16V, genus zero, volume interval
[307.8760800517994, 307.87608005180005] mm³. Two independently separated
cavities retained 16F/36E/24V, genus zero, volume interval
[302.96734153056536, 302.96734153056605] mm³. Across both cases, 1300
off-grid evaluations on retained original cylindrical supports measured
maximum radial deviation 1.7763568394002505e-15 mm and height deviation
1.3322676295501878e-15 mm. All 1020 independently lifted paired seam
stations were within their certified seam bounds, maximum measured
gap 2.488113585276671e-15 mm. Each cavity contributed four new section
arcs and four new section vertices with original side/seam and exact
native coordinate correspondence. Original operand geometry remained
unchanged. Assertions checked retained source support equality, trims,
floor orientation, hole classification, and analytic volume containment.
Adversarial tests refused incorrect floor orientation, old through-hole
sewing profile misuse, wrong depth/overlap, nonbinary cut, unproved
lateral containment and overlapping tool placement.
