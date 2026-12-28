# X0.4 exact subdivision enclosure screen

The existing global, knot-span and directional broad phases may leave a
positive-weight curved support pair unresolved. This bounded follow-up
restricts each remaining original native knot rectangle by exact rational
knot insertion, then recursively halves one native parameter interval.
Each child is an exact restriction of the same support. Positive-weight
control hulls provide conservative mm bounds for every child.

The result may prove separation only after all initial candidates and all
generated children have been checked. Depth and node limits leave
Unresolved or BudgetExhausted with original UV intervals. The input
pair-check budget is separate from the refinement-node budget. A first
stage exhaustion is returned as exhaustion, not treated as a complete set
of candidates. No source surface, trim or topology is changed.

This is a restricted disjointness proof for admitted finite floating-point
arithmetic with outward margins. It does not locate an intersection,
validate an embedded closed shell, certify interval arithmetic, construct
a solid or perform a Boolean.
