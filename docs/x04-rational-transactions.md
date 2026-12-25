# X0.4c — fixed-weight rational seams and network transactions

## Rational constraints
A rational bicubic surface is S=A/W, where A=sum B_i B_j w_ij P_ij and W=sum B_i B_j w_ij. For fixed positive weights, point position is a linear combination of Euclidean poles with coefficients R_ij=B_i B_j w_ij/W. The design point is therefore an exact linear equality, not a linearization.

For a pair of edges with declared affine parameter mapping, compare the denominator Bernstein coefficients and inward transverse derivatives through requested order k=0..3. If W_A equals a constant positive multiple of W_B through those orders, enforcing identical proportional numerator jets is sufficient for matching rational surface jets via the quotient rule. Compare all four along-edge coefficients, including reversed orientation, with relative numerical tolerance 1e-12 and constant scale restricted to [1e-6,1e6]. Widths and derivative signs are as in x04-constraints.md. Validate resulting surface position/derivatives independently using actual rational surface evaluation at 21 seam samples. Preserve each patch's normalized weights unchanged. The existing Network::new remains polynomial-only; Network::new_rational explicitly enables the compatible subset.

These conditions are sufficient but not necessary: some valid rational seams have denominator jets that cannot be made proportional. Such cases fail as Unsupported rather than silently refitting or dropping constraints. General rational seams, varying weights, knot mismatch, trimmed boundaries and nonlinear geometric continuity still require further work.

## Transaction contract
NetworkDocument owns a graph, process-local unique document identity, monotonically increasing revision, and bounded 32-entry undo history. Preview runs the same deterministic solver and returns a private proposal with the requested edits, revision and immutable validated candidate. Commit rejects foreign or stale proposals, reruns the solver, compares the candidate and constructs the next graph before swapping state. Failure does not mutate the graph or revision. Undo restores the prior graph and increments revision, invalidating outstanding proposals. No persisted identity, cross-process concurrency, redo or external MCP integration yet.

## Evidence gates
- Reversed, fixed-weight rational seam with order-three transverse continuity; actual point handle moves both sides, weights unchanged.
- Incompatible denominator rejected.
- Preview is nonmutating; stale/foreign commit rejected; undo restores geometry and increments revision.
- Five curved bicubic strips with locked full perimeter, order-three seams and +37 mm center edit solved by the general constraint system rather than the original analytic crown mode.
- Retain all prior tests, tolerances, Clippy and rustfmt checks. Do not claim general G3 certification or global regularity from sampled validation.

Next: rotated/cyclic graph fixtures, independent quantitative curvature metrics, weighted stiffness and constrained fairness, arbitrary compatible NURBS bases and sparse/nonlinear optimization. No change to PLAN.md.
