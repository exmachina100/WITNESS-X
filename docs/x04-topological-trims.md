# X0.4bf — broader radial trim-region containment

The earlier admission paths conservatively restrict holes to a disk within
the outer loop. That rejects legitimate holes on elongated or asymmetric
radial supports. The new opt-in `RadialTrimRegion::new_topological` retains
the original radial-loop admission requirements but permits holes across
the outer interior.

For admitted simple radial loops, a boundary witness strictly inside the
outer loop plus separation of every outer/hole arc pair establishes the
desired containment relation in exact arithmetic. Positive-weight rational
Bezier control hulls are subdivided to establish separation; touching,
crossing or unresolved pairs fail closed. For each pair of holes, both
boundary witnesses must lie outside the other loop and the boundaries
must separate. This excludes overlapping and nested holes. No polygonal
approximation or tolerance relaxation is used.

The existing depth (32) and shared work budget (65,536) are retained.
This is a conservative floating-point separation procedure, not an interval
arithmetic certificate; narrow valid configurations can be rejected.
Non-radial loops, general intersection construction and arbitrary trimming
topology are still unsupported. The previous constructors retain their
original behavior. No geometry or transaction semantics change.

Regressions cover an elongated outer loop with a valid off-center hole,
an exact rational circular hole, and crossing/touching/external/nested
invalid configurations.
