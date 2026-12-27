# X0.4bq–bu — mixed-order trimming and automatic partitions

- bq/br: straight and curved trim networks may prescribe an independent
  continuity order (0–3) per join. Each hard row and independent sampled
  residual is generated at that join's requested order. Existing uniform
  constructors preserve their behavior; matched_order returns the minimum
  declared order for mixed networks. join_orders preserves exact metadata.
  Revision-safe commit rebuilds with the same orders; undo restores them.
- bs: degree-one rational UV arcs have an algebraic knot-crossing parameter
  from the endpoint distances and positive weights. The union of paired
  breaks is transformed for reverse traversal and then independently
  admitted by the original homogeneous knot-cell validation.
- bt: higher-degree Bezier arcs can be subdivided at normalized dyadic
  parameters, to depth 16 and work 256. At most 32 breaks are admitted.
  Each child must have its control hull in a positive knot cell with
  sufficient continuity at touched knots. The combined partition must
  pass sequential exact homogeneous subdivision for both original arcs.
  No snapping or tolerance change; unsupported crossings fail closed.
- bu: ordered sampled diagnostics use Option-valued normal, shape operator
  and curvature-gradient gaps, absent when their order was not requested.
  The existing full-order report delegates to order 3. These are sampled
  diagnostics, not certification of arbitrary geometric correspondence.

Scope: still admitted radial rational curves and bounded fixed-weight
supports. This is not a general rational root isolator, arbitrary curve
intersection construction, or global topology proof. Explicit partitions
remain available for supported cases where automatic admission fails.
No production or roadmap changes.

The first combined CI exposed a premature division in the existing rational
Bezier split: a knot at 0.375 was rounded to 0.37499999999999994 when
separately normalizing the two homogeneous weights. Compute the weighted
numerator before division instead, with no knot snapping or relaxed
tolerance. The degree-two midpoint fixture similarly exercises the
weighted homogeneous arithmetic. All automatic results still require the
original strict cell checks.
