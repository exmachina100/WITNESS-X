# Automatic exact crossing discovery for certified graph slabs

The additive `graph_slab_crossing_auto` accepts only already-certified
`EmbeddedGraphSlab` operands and an operation and caller tolerance. It
returns the discovered projection axis and world cut with the unchanged
typed fused or wedge result. It does not change the older ordered
`graph_slab_boolean` or hinted crossing/wedge entry points, and it does
not add a generic raw-shell flush fallback.

Require identical common lower support, common original top bases with
unit weights, and exact common separable affine projected coefficients.
For each candidate axis compare *all* original stored top-height
coefficients using the existing exact arithmetic. The difference must
be constant transversely and form an exact arithmetic sequence along
the axis, with strictly opposite nonzero endpoint signs. Its Bernstein
polynomial is exactly affine, with exactly one root
`t=-d0/(dn-d0)`. Require exact multiplication-back and the original
dyadic restriction budget (denominator at most 65536). Map the root to
world cut using exact affine arithmetic including reversed projection.
No rounding or snapping, no numeric sample/trace determines the cut.
Only one axis can satisfy the strict proof. All original native
restriction, section equality, trace, paired partitions, cell proof,
fusion and wedge validation still run unchanged. Failure of any original
gate returns its typed refusal; result provenance and operand order
remain intact.

The original six frozen C36 synthetic operations have coefficient
differences [-1,0,1] in the crossing direction, constant transversely,
and t=1/2, world cut1. Test-first actual release red (reconstructed
tree 17817b82) returned UnprovedCrossing for all six in the staged new
API. The final new typed entry point returns the same full result as
the original explicitly hinted operator, with volumes 9/7/1 mm3
for both axis permutations. Exact off-midpoint dyadic cuts and reversed
projection, swapped operand order, nonaffine/transverse/tangent/endpoint/
coincident/non-dyadic and beyond-budget refusals are separate tests.

The new emitter is a copy of the exact original frozen C36 public
producer with only the operator dispatch changed to no-hint; original
producer (blob 0f7331db91b3b27fcd02d3478ec831759e524431) and comparator
(blob 8ae5cd1a29aef344bcef42352767c3a231bbdf13) are untouched. Actual
independent OCCT Fuse/Common/Cut compares all six native result STEP
files, 2322 forward and 2150 reverse trimmed-surface stations and
1656 analytic membership checks. All 12 native operand/result/CSV files
are byte-identical to the original hinted native emitter. No generic
shell Boolean parity, nonaffine or arbitrary intersection claim, and
no frozen benchmark score or criteria change.
