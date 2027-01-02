# Multiverse — linked native rational alternatives

The original generator enumerates all Cartesian combinations of 1–4
native handle sweeps, at most 32 alternatives and eight levels per
handle. A designer may instead request only coordinated states, e.g.
a crown change counterbalanced by an adjacent panel change; the
unwanted independent combinations are neither meaningful nor admissible
under that budget. This additive API makes those linked alternatives a
first-class design set, without changing the geometry solver.

`CoupledVariantRequest` carries immutable source locks, 1–4
`CoupledHandle` sites (native UV and normalized world direction), 1–32
explicit ordered rows of signed physical millimetre offsets (one per
handle), and the existing options. `generate_coupled_variants` accepts
those rows and the optional physical preference list. Only supplied
rows are solved; row order is stable candidate ID. The original
Cartesian API constructs its original mixed-radix ordered rows and
uses the same implementation; its bounds are unchanged, as are public
types and entry points. Linked rows allow up to 32 states directly, not
an expanded state space or a relaxation of the original solve budget.

The source point is evaluated once at each native UV; target for row r
and handle h is P_h + amplitude[r,h] * normalized_direction_h. All
source locks and linked handle targets remain exact hard rows in the
ordinary guarded native preview. Original basis, ordered poles and
weights, shared seam/point residual, projected regularity, pole motion,
source duplicate and inter-candidate diversity gates, energy,
preferences, Pareto order and revision-safe replay/undo are unchanged.
Malformed matrix, nonfinite values, invalid sites, invalid preferences,
or unguarded networks reject the request before edits. Infeasible
individual hard-row combinations, excessive motion and duplicates
retain existing typed rejection states; no candidate may be selected
from those rows. The source remains unmodified during generation.

Evidence includes opposing linked crown/interior motions in a
two-panel compatible cubic multispan network, using ten selected rows
including source duplicate, repeated recipe, locked-point contradiction
and a movement-limit refusal (six admissible). The implied independent
grid of eight by eight by two levels has 128 combinations and is
rejected by the unchanged Cartesian API. An enumerated 30-state
legacy product reproduces every candidate, exact report, rank and
diversity result through the linked API.

The weighted rational fixture retains all 25 poles and positive V-only
weights per panel, compatible across the physical-width order-2 seam.
Nine linked rows yield six admissible states, one source duplicate,
one recipe duplicate and one incompatible protected-point row. The
actual native coefficients and requested target/preferences are emitted
for an independent Python standard-library exact Fraction Cox–de Boor
evaluation. The independent proof computes exact squared whole-seam
bounds from weighted numerator coefficient differences over all
B-spline spans divided by the minimum shared positive weight; the
U-independent denominator is explicitly verified. Additional 201
stations per admitted variant corroborate the seam, and native
handle/lock/RMS metrics and preference errors are independently
evaluated. These are bounded compatible fixed-weight source networks;
not arbitrary topology, global injectivity, collision or package
clearance, constrained continuous optimization, semantic design synthesis,
or a new benchmark score.

Initial local pinned native evidence (January 2, 2027): actual test-only
red unresolved missing three APIs; 8/8 focused old/new initial tests
green; weighted extension adds a fourth linked test. Independent actual
rational dump: 300 candidate poles and 50 source poles, 1206 seam
stations, maximum handle error 2.955e-14 mm, lock error 0 mm, sampled
physical seam error 8.529e-16, exact coefficient whole-seam bound
1.706e-15, preference RMS disagreement below 1.777e-15 mm, pole RMS
disagreement below 4.441e-16 mm. Actual full exact-source native/adapter,
CI and integration gates remain separate; no score requested or inferred.
