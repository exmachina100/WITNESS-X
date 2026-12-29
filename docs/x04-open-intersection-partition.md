# X0.4 paired open crossing face partition

`partition_surface_pair_by_open_pcurves` consumes a paired open trace
from the native open pcurve operation. It splits each of the two original
rectangular native support faces into two real, complementary
`FreeTrimRegion` objects.

## Admitted topological profile

Both paths must start/end **exactly** on opposing sides of their
respective native parameter rectangle, not at corners. The two supports
may use different native axes and traversal directions. Each segment's
positive-weight Bernstein control polygon must be strictly monotone in
its crossing coordinate, and strictly interior in the other coordinate
(with a conservative normalized margin). The complete connected path is
therefore a graph across the whole rectangle: no self intersection or
second boundary crossing can occur in UV. The graph separates the
closed parameter rectangle into two pieces sharing the exact same
crossing seam and otherwise disjoint interiors.

Every segment's shared original parameter domain and adjacent UV
endpoints must agree exactly. The whole-span paired lift bound is freshly
checked on the original current supports; a prior trace report's
evidence is not trusted. Build each counterclockwise output loop using
the exact original crossing arcs (or their exact Bezier reversal) and
three native straight subarcs of the original rectangle sides. The
canonical native FreeTrimRegion validator must independently admit both
loops for both supports. No source support or trim curve is refitted,
healed or snapped.

The result retains the original support objects and arc-index mappings
for each paired segment in both complementary regions on each support.
The indication of per-region reversed traversal maps the same original
native segment parameter interval to both arc uses. Both actual source
lift correspondence and complementary UV topology are preserved.

## Explicit limitations

Exact opposite-side boundary contact on both original rectangular
parameter domains is required. Near-boundary endpoints are not moved.
Interior endpoints, corner/adjacent-side hits, nonmonotone paths,
additional boundary contact, disconnected or mismatched UV chains,
unproved source agreement, and loops rejected by the canonical trim
validator are refused. At most 253 crossing spans are admitted. The
source pcurve lift bound covers admitted original knot cells with a
floating-point guard, not strict interval arithmetic. The partition is
of native parameter domains: it does not prove global source surface
injectivity, recover all true intersection branches, modify an already
trimmed arbitrary face, sew a new shell, or perform a solid Boolean.

## Local acceptance

Test-first E0432 confirmed the new API was absent. The implementation
passes all two tests in `cargo test --offline --test
intersection_open_partition -- --nocapture`. Forward and reverse
actual #34 intersections of nonparallel biquadratic curved supports
with swapped, reversed, non-unit native B parameter axes each create
four native free-trim regions (eight total), with sixteen original
paired seam segments. The maximum deviation across 448 independent
output arc lifts versus the original source support is
6.036438896221e-16 mm. Across 176 independent paired lift stations,
the largest gap is 2.105282459594e-6 mm, within the freshly re-evaluated
1e-5 mm target. Classification checks complementary inside/outside
regions across the actual curved path. Independent normalized contour
quadrature confirms both loops are counterclockwise and complementary:
the summed area differs from the original unit rectangle by at most
4.440892098501e-16 and the total six perimeter subarc lengths sum
exactly to four. Native pcurve coefficients and parameters are checked
against every mapped use. Interior endpoints, mismatched shared
parameter intervals and a stale shifted source support are refused.
Strict Clippy (`--offline --lib --test intersection_open_partition -- -D warnings`) and `cargo fmt --all -- --check` also pass.
