# X0 mathematics and interface

A rational bicubic patch is a single clamped NURBS span: degree 3 in u and v, repeated knots [0,0,0,0,1,1,1,1]. Poles and positive weights are stored [v][u]. Evaluate homogeneous tensor-product Bernstein sums H=(A,w) and recursively recover S=A/w and partial derivatives from A=wS. For mixed derivative order (a,b), subtract all terms with positive derivative order on w using binomial coefficients, then divide by w. Jets above total order three are not provided. Normal follows from Su cross Sv. Parameter domain [0,1]^2. Nonfinite input and poorly conditioned weight ratios are rejected.

For X0.2 the height field in mm is:
    x=1000s, y=600v,
    z=110+300v(1-v)+100s(1-s)+32sv+16d*s(1-s)*v(1-v)

s=(i+u)/5 for patch i=0..4, d in [-60,60] mm. Convert to bicubic Bernstein coefficients. The added mode is zero at the perimeter and one at the global center before scaling by d. Both adjacent patches are restrictions of the same polynomial with equal parameter scales, proving parametric derivative matching in exact arithmetic. The x/y map is injective and cross-product z component is 120000 mm² per local parameter square, proving regularity for this special model. This does not imply general geometric continuity for trimmed or reparameterized patches.

Document::preview_crown computes a candidate and report without mutation. Proposal holds document ID, base revision, patch state and residuals; commit rejects stale or foreign proposals and revalidates before replacing the panel. Persisted identities, undo and MCP integration remain separate tasks. No mutation to Witness 3D.

Next: nonuniform NURBS basis and derivatives, arbitrary oriented seam graph and constrained variational solve, then adapter and optical residual. The first mode is not the completed Living Geometry feature.
