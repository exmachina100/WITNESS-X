# X0.4 directional support screening

Follow-up to the set broad phase. For a positive-weight rational support,
every point is a convex combination of its active control poles. Projection
onto any validated unit direction is therefore bounded by the extreme pole
projections. Outward floating-point margins are conservative for admitted
finite arithmetic; unrepresentable projections are rejected. A strictly
positive projected gap beyond the caller's finite nonnegative mm tolerance
is sufficient to prove separation. Overlap is only unresolved.

The pair and set screening APIs check the existing bounded knot-span candidates against
up to sixteen caller-supplied directions. The set API shares one 65,536 local-pair
budget across at most 128 surfaces. Native UV cell identities and the
aggregate knot-pair budget are preserved. Exhaustion never becomes a
separation claim, even if every tested candidate is rejected.

Acceptance work covers direction normalization, sign and scale symmetry,
nonfinite and zero vectors, finite overflow, weighted and multispan poles,
outward interval construction, projection comparison, axis-aligned overlap
with diagonal separation, contact, tolerance, reversed operands, original
UV coordinates, partial budget, deterministic results and no geometry
mutation. These are related checks of one bounded geometric capability.

This is not a general intersection algorithm, interval arithmetic proof,
embedded shell validation, or curved Boolean.
