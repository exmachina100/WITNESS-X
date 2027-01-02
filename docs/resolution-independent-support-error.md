# Resolution-independent CAD: whole-support deviation certificate

First bounded slice of PLAN item 13. Simplification and refits need a proof of how far the result is from the original. `refine::surface_deviation_bound` needs equal axes and uses ordinary rounding, as its documentation says. It and the removal gates built on it are unchanged. `support_error::certify_surface_deviation` is an additional, opt-in proof.

```rust
use witness_x::support_error::{certify_surface_deviation, SupportErrorOptions};
let report = certify_surface_deviation(&original, &simplified, &SupportErrorOptions::default())?;
assert!(report.upper_bound_mm <= 1e-8);
```

## What is measured
The distance of the two points with the same U and V, at its largest over the whole chart. It is never less than the distance between the surfaces as sets. The same shape in another parameterization has a large deviation here. Degrees and knots may differ. The parameter limits must be the same numbers; otherwise the result is `DomainMismatch`. No map between charts is sought.

## Proof
Write the supports as A/W and B/V. Then S - T = (A V - B W) / (W V).

1. The chart is divided at the knots of both supports. Each cell lies in one span of each.
2. The Bernstein net of each support on a cell comes from polar values, whose factors are quotients of knot differences. Nothing from the rounded refinement is used.
3. The numerator is formed as (A - B) V + B (V - W), the same polynomial. Equal parts cancel before they are rounded. With equal axes, A - B and V - W come directly from differences of the stored poles and weights.
4. Products use exact binomial integers. All coefficients of W V are positive, so S - T is a convex combination of the quotients n_i / d_i. The longest one bounds the cell.
5. Cells with a larger bound than the limit are halved, the worst first.
6. A quotient at a cell corner is the deviation at that parameter. Only its proved lower bound can make the verdict `Exceeded`.

All positions are relative to the first pole of the first support. Every operation is an interval whose ends move outward only if the operation was inexact, which error-free residuals decide. Therefore identical supports and exact refinements have the bound zero, not a small number. The proof concerns the stored binary64 poles, weights and knots themselves.

## Result
`SupportErrorReport`: limit, proved upper bound, lower bound of the product of the denominators for the weights as stored, witness, covering cells and the number of cells formed. Each cell has the knot span of both supports, the stored knots around it, exact dyadic limits between these knots, its bound and its denominator bound.

| Result | Meaning |
|---|---|
| `Ok` | The deviation is at most the limit everywhere. |
| `Exceeded` | It is proved to be over the limit at the witness. |
| `Unresolved` | Neither is proved within the budget. |
| `CellLimit` | The knots alone make more cells than allowed. |
| `DomainMismatch`, `InvalidOptions` | Not comparable, or limit not in 0 to 1e-8 mm, or budget not in 1 to 4096. |
| `Range` | Numbers overflow or a denominator underflows, so that no bound can be given. |

## Independent reference
`tools/support_error_reference.py` is exact throughout and shares no kernel code. It uses knot insertion instead of polar values and forms A V - B W directly. It confirms 24 of 24 retained cases: the cells cover the chart once, each native cell bound is at least the exact one, each denominator bound is at most the exact one, and the deviation at the witness, from basis functions, is at least the native one. `tests/test_support_error_reference.py` shows that lowered bounds (by 2e-14 of their size), raised denominators and witnesses, missing and repeated cells, altered supports and false verdicts are refused.

## Limits
- Untrimmed supports in one chart. Trims, edges and topology are not compared, and nothing is simplified or refitted here.
- A limit that equals the deviation is usually `Unresolved`. Rounding leaves about 1e-14 of the deviation open.
- Position only. Normals and curvature have no bound here.
- Cost grows with the fourth power of the degree. 3,600 cells take about half a second for bicubic supports and about 80 seconds for degree 12 in both directions. `max_cells` limits it.
