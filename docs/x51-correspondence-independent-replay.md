# Independent X51 correspondence hardening replay

Candidate `claude/x51-correspondence-proof-hardening`
`b492a5752ef5da711a45740bb65e277f78c38656` is verified +1/-0 direct child of
X50 `1702646a3e9c7883e98314f1e8e9f68c313a0215` (15 changed files). This is
the follow-up to the independent X50 review on this research branch at
`b84c3a799814799cd3fd020e73cf73d8cc81b2ad`. Frozen panel stability run
53014806858 passed; Geometry evidence run 53014806856 was in progress at
review time. Candidate-reported full native and strict gates are not an
independent full build; no heavy build, source branch mutation, merge, or
score change was done for this review.

## Independent replay

Read the exact pinned Python script and all four retained evidence dumps
(cylinder, partial, plane, transition) from GitHub. Execute the script's
exact Fraction-based arithmetic in-memory with 64 intervals, matching its
published 65-station report. Compare all generated result entries against
stored schema 2 report, sorting only by entry serialization. Result:
exit 0; **22/22 edge reports dominate, 1,430 stations, identical unordered
report**.

| Metric | Maximum of replayed sampled values |
|---|---:|
| Position (all orders) | 1.823365186943222e-11 mm |
| Acute unoriented normal angle (all orders) | 3.683876043401277e-11 degrees |
| Position (G2 subset) | 1.5239464041500414e-12 mm |
| Acute unoriented normal angle (G2 subset) | 1.448275328268646e-11 degrees |
| G2 shape operator gap (G2 subset) | 7.915135524375297e-14 /mm |
| G1 curvature difference (not a G2 claim) | 19.60001878379735 /mm |

These are displayed replay values; see decimal formatting note below. The
internal comparison is exact rational enclosure against exact binary64
native certificate values and unchanged position/angle/shape thresholds.
The independent script is a supporting finite-point audit, not a whole-edge
proof. It addresses single-span pcurves, VMin/VMax candidate boundaries and
right-continuous B-spline jets. For general nonsmooth knots it would need
explicit retained-side evaluation; the retained dump cases do not imply
general seam/trim/corner or any market parity.

## Source review against X50 findings

* Weighted nonprojective degree-2 maps [0,.3,1] and [0,3/8,1] with weights
  [1,2,1] now actually prove and solve on planes, with interior perturbed
  seeds and wrong weight/identity/ordinate refusal. Curved cylinders have
  weighted nonlinear rational cases, with lower G2 and upper G1 only.
* Partial original arc native [4,12], selected [6,10], normal and reversed
  traversal, candidate [16,24], original-source comparisons and wrong-span
  refusal are present. Knot tests cover the nearest binary64 values below,
  at, above 5/12 and 1/2, two multiplicities, retained-side choice and
  aligned candidate knot. A source ridge between the solver stations is
  refused above position gate; extremely narrow acceptable ridges are
  allowed conservative refusal. Large native offset 1e16 and degree
  3..6/weights 1e-3..1e3 adversaries are covered. A future more focused
  crease test could keep G0 matched while varying G1, because the existing
  roof negative case also differs in position; it is not evidence of a
  specific G1-only refusal defect.
* Proof preflight now computes checked ar(p+q)+m <=52 from original arc,
  map, support and candidate along-axis degrees before forming coefficient
  nets or cell coverage. In the reviewed single-span scope, each arc
  composition multiplies a degree-r form over a steps, and both support
  tensor factors use a total p+q lifts. Chart derivative/shear terms
  preserve degree because differentiation compensates each linear shear;
  final e*w_T-t*w_E products have degree m+ar(p+q). Later completion
  differentiates/restricts. The checked exact integer binomial recurrence
  with outward conversion (and WHOLE on integer overflow) closes the
  previous arithmetic concern. The support chart denominator is required
  positive in its interval coefficient bounds. Solver precheck computes
  the same native pair count 2p(2q+1)(2p+1)2q for at-least-quintic result
  and refuses beyond the existing unchanged 65,536 budget.
* The angle upper bound uses exact cross-square and absolute dot, integer
  square-root enclosure and verified pi lower constant, capped at 90
  degrees. This corrects the X50 sine approximation. Tests cover acute,
  orthogonal, antiparallel (unoriented), near gate and tiny angle. Shape
  operator normalization uses outward rational division with exact root
  enclosure. No source-backed accepted geometry counterexample found.

## Concrete evidence-display bug (not an acceptance or geometry failure)

The script's `up(x)` checks `F(f) >= x` for a binary64 float, then returns
`repr(f)` as a decimal string. The decimal can round below the exact
binary64 value that passed this check. Reproduction with pinned script:

```python
x = F(0.1)              # 3602879701896397/36028797018963968
assert up(x) == "0.1"
assert F(up(x)) < x     # printed value is not an upper bound
```

Instrumentation of the same 1,430-station replay, retaining exact Fraction
values before presentation, finds **7/66** displayed metrics below their
exact rational upper bounds (max deficit 4.658950928674666e-29):

| Case / end | Printed metric | Deficit |
|---|---:|---:|
| weighted oblique cylinder G1/G1 end 1 | 1.2781666885546517e-12 | 4.658950928674666e-29 |
| weighted oblique cylinder G2/G1 end 1 | 1.2781666885546517e-12 | 4.658950928674666e-29 |
| partial curved cylinder G2/G1 end 0 | 7.955130953782721e-14 | 1.5272535467149493e-30 |
| weighted plane y=0.3 end 0 | 6.547363383546317e-15 | 1.9481522151840292e-31 |
| knotted plane y=0.375 end 0 | 9.87022983226293e-15 | 2.681008194093483e-31 |
| curved affine G2/G1 end 1 | 3.2931629239550363e-14 | 7.557971926384094e-33 |
| curved projective G2/G1 end 0 | 6.659801320632341e-14 | 3.420952393610964e-30 |

Minimal proposed correction, not applied to Claude's branch:

```python
from math import isfinite, nextafter, inf
def up(x):
    if x == 0:
        return "0"
    f = float(x)
    if not isfinite(f):
        raise OverflowError("unrepresentable report bound")
    while F(repr(f)) < x:
        f = nextafter(f, inf)
        if not isfinite(f):
            raise OverflowError("unrepresentable report bound")
    return repr(f)
```

Add test for `F(0.1)`, check each printed decimal against exact original
Fraction, regenerate report on same dumps. For actual native acceptance the
script compares the exact rational upper values before any presentation;
none of the printed rounding deficits changes an accept/reject decision.
The issue is the report's strict wording that every printed metric is an
upper bound, not an accepted false geometric certificate.

## Readiness

Evidence and reviewed source support moving to combined candidate
composition and CI after the minor presentation correction. Keep clinical
scope limits, unchanged gates, independent retained-source replay and exact
native checks. Do not treat this report as a certified whole-edge proof
outside the native certifier or claim a score/rank. Remote native candidate
CI and independent composition still required.
