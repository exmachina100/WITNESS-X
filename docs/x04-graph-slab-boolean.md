# X0.4 native six-face curved-solid Boolean operations

`graph_slab_boolean(&EmbeddedGraphSlab, &EmbeddedGraphSlab,
GraphLensBooleanOp, tolerance_mm)` extends the previously certified
six-face curved slab constructor to real regularized union, intersection
and A-minus-B results. Each output is an independent, certified native
six-face B-rep, not a scalar volume result, a mesh or a concatenation
of unvalidated faces.

- Both operands retain their original polynomial single-span graph
  supports, degree 2–6; require the exact same normalized separable
  monotone projected control coordinates and world axes.
- The four original height-field coefficient arrays must have pairwise
  consistent signs on all corresponding control differences. This
  proves weak global order and strict interior order for unequal
  height fields; any mixed-sign crossing is an explicit refusal.
  Reuse the identical coefficient order/interval selection helper for
  both existing lens and new slab Booleans. Lens-specific and slab-
  specific actual enclosure construction remain separate.
- Regularized interval arithmetic selects exact lower/upper source
  graph supports. Coincident interfaces are removed for union; a
  zero-volume intersection is empty. Each selected positive thickness
  component is reconstructed with four exact original-boundary ruled
  side walls and native closed-shell/topology/paired-lift validation;
  independent graph-slab enclosure and outward volume proof rerun.
  If even one selected output lacks strictly positive thickness on
  all its coefficients, refuse atomically rather than silently output
  a degenerate wall, guessed lens or partial geometry.
- Return original lower/upper source support identity for each result
  and conservative perimeter-contact flag; side walls are newly exact
  ruled constructions from the selected supports, not persistent
  source face names. Disjoint or perimeter-contacting components remain
  separate and independently certified; no arbitrary manifold fusion.
- Return outward-rounded summed volume intervals (empty exactly zero).
  Original operands unchanged. The slab point classifier operates on
  real result components. No general partial-projection/crossing or
  arbitrary B-rep Boolean claim.

SOLID-SLABBOOL001 uses 40 source pairs across mixed degree 2–6 nonlinear
separable projection, axes/reversal/native domain variation, intersecting,
contained, coincident, face-touching and separated intervals. Compare
all 120 ops against independent scalar interval regularization,
projected-area analytic volume, independent 8-point tensor Gaussian
quadrature, exact source support identity, complete 6-face topology,
interior classification and actual ruled side surface vs independent
edge interpolation. Additional cases check weak perimeter contact,
unprovable zero-thickness output, mixed-sign crossing and mismatched
projection refusal. Existing lens Boolean regressions must continue
passing because only the order/interval helper is shared.

Next partial projected overlap restricted-cell construction, and
canonical six-face STEP exchange with independent world-space reference
holdouts. No production app change or matched kernel ranking.
