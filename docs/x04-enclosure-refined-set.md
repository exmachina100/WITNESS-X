# X0.4 shared-budget exact refinement

`refine_surface_set` screens at most 128 positive-weight native surfaces in lexicographic unordered-pair order. It shares up to 65,536 initial span checks and 4,096 exact rational subdivision nodes across the set. Globally separated boxes use no work. Later overlapping pairs are explicitly BudgetExhausted after either budget runs out. Only an all-Separated result proves cross-support separation at the supplied finite nonnegative mm tolerance. Source geometry is unchanged.

Forty acceptance fixtures cross five positive-weight control lattices with eight translated curved supports. Each must be proven separate by completed exact subdivision. Additional tests cover a three-surface set, pair order, shared work counts, exhaustion at either stage, globally disjoint later pairs, empty/singleton input and invalid limits. This is one set-level capability with forty numeric cases, not forty distinct kernel features.

No embedded shell, general intersection, Boolean, edited STEP export or industrial conformance is inferred.
