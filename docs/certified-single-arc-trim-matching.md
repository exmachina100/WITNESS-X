# Certified single-arc trim matching

`boundary::match_certified_trimmed_neighbors` runs the existing single-arc
trim solve and returns it only if every supplied edge is also proved over
its whole length against the original arc on the original support.
`boundary::certify_trimmed_continuity` runs the same proof on an existing
surface without solving. Gates are the unchanged 1e-8 mm, 0.1 degree and 1e-7
per mm. If the proof does not close the result is the typed
`CertifiedTrimError::ContinuityNotProved`; there is no sampled fallback.

The proof is the certifier described in
[segmented side matching](segmented-trim-side-matching.md), used with one
segment and the match's own affine correspondence. It covers position,
normal and world shape operator, including nonzero seam shear, and checks
every support cell the arc can touch. The retained side is proved from the
trim ring over the entire arc. On a knot-coincident selected edge, the bound describes the
one-sided limit from its retained side, including at the arc ends. It does
not assert a unique normal or curvature for every approach through a
neighboring face corner. Seam charts outside the solver's admitted
ranges are refused, because a negative scale would describe a fold.

The published entry points are unchanged and still validate at stations.
On that path no accepted gate violation was found: the solver's coefficient
residual refused every hidden-peak position case that was tried.

## Shear evidence

Fixtures use one closed-form graph for both faces. The candidate is that
graph in a second chart obtained by polynomial algebra, with oblique sides,
so the true shear and scale are known before any kernel call. Interior
control rows are then bent. Solved seams are audited with closed-form
height, normal, mean and Gauss curvature.

## Limits

- Trim matches only. Native isoparametric edges, fans, free-rail bridges and
  N-sided fills are not proved and not accepted by the certified call.
- Bounds are sufficient, not sharp. Next to a support knot they include a
  short extension of the neighboring cell.
- At G1 a wrong seam chart may still prove a surface that really is G1,
  because tangential displacement does not turn the normal. At G2 the chart
  must match.
- Sheared G2 across a support knot needs enough support continuity for the
  sheared second-order jet: a quintic C4 knot is solved, a cubic C2 knot is
  refused.
- The existing projected-normal guard can refuse regular sheared patches that
  the certifier proves. It was not changed.
