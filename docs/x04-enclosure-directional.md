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

## Forty verified acceptance tasks

Each item is an observable check in `enclosure_directional.rs` or
`enclosure_directional_set.rs`. Several checks share the same fixture
and implementation. They are not forty independent kernel features.

1. Admit a positive-weight rational strip.
2. Retain its original control poles after screening.
3. Show overlapping XYZ boxes for diagonally separated strips.
4. Show ordinary knot-span screening remains unresolved there.
5. Prove separation on a supplied diagonal direction.
6. Retain the one-cell checked-pair count.
7. Return no candidate for the proven separated pair.
8. Normalize a unit-length direction.
9. Preserve separation after direction scaling.
10. Preserve separation after direction sign reversal.
11. Preserve pair classification when operands reverse.
12. Preserve contact as unresolved.
13. Preserve a near pair within positive mm tolerance.
14. Prove a positive offset separate at zero tolerance.
15. Preserve exhaustion on a partial multi-span search.
16. Report the partial checked-pair count.
17. Report the full possible local-pair count.
18. Avoid fabricating a candidate after directional filtering.
19. Prove separation when the full multi-span budget is available.
20. Retain the full checked-pair count.
21. Preserve the first native UV cell interval.
22. Preserve the second native UV cell interval.
23. Preserve deterministic repeated pair results.
24. Reject a zero direction.
25. Reject a NaN direction.
26. Reject an infinite direction.
27. Reject an empty direction list.
28. Reject a direction list exceeding sixteen.
29. Reject a negative mm tolerance.
30. Reject a NaN tolerance.
31. Reject an infinite tolerance.
32. Reject unrepresentable projected arithmetic.
33. Retain lexicographic original surface-pair indices in set screening.
34. Share and account for the set's local-pair budget.
35. Prove all three diagonally separated set pairs with sufficient work.
36. Preserve all source surfaces after set screening.
37. Preserve deterministic repeated set results.
38. Mark later untested set pairs as exhausted.
39. Keep all_separated false when set work is incomplete.
40. Preserve unresolved set candidates and their original UV intervals.

The observed test-first red runs and final cross-platform green run are
recorded in STATUS.md. Contact, unresolved and budget-exhausted cases
cannot be promoted to embedded enclosure or solid admission.
