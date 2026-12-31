# J03 / J04: interface-safe certified trimmed rational NURBS surface–surface intersection (`v4` baseline-preserving default vs. opt-in 192-bit stored-control-net route)

`intersection::certified` provides global 4D branch discovery, completeness
accounting, second-order singularity classification, single-cell and multi-cell
closed-loop recovery, multi-span smooth/crease knot transitions, and
conservative curved `FreeTrimRegion` clipping directly on unmodified rational
NURBS supports, split cleanly into **two explicit algebraic resolution modes**
so existing Witness-X kernel interfaces and conservative baseline behavior
remain 100% intact:

1. **Default public route (`CertifiedSsiMode::BaselineConservative`)**:
   - `intersect_surfaces_certified(a, b, options)`
   - `intersect_trimmed_surfaces_certified(trim_a, trim_b, options)`
   - `intersect_surfaces_certified_with_mode(a, b, options, CertifiedSsiMode::BaselineConservative)`
   - `intersect_trimmed_surfaces_certified_with_mode(trim_a, trim_b, options, CertifiedSsiMode::BaselineConservative)`
   - Preserves the exact `v2` (`d572e32e`) conservative contract: certifies
     transverse intersections, `f64`-separable near-misses/micro-loops, and
     exact-$\mathbb{Q}$-zero singularities (`IsolatedTangency`, `BranchPoint`,
     `TangentialCurve`), and returns `CompletenessStatus::IncompleteUnresolved`
     with typed `UncertifiedStationaryGap` / `UncertifiedTangentialRidge`
     whenever a sub-ULP contact's `f64` Monge height interval contains `0`
     without an exact rational zero root (`0` false singularities, `0` retired
     singularity cores).
2. **Explicit opt-in 192-bit stored-control-net route (`CertifiedSsiMode::StoredControlNet192`)**:
   - `intersect_surfaces_stored_net_certified(a, b, options)`
   - `intersect_trimmed_surfaces_stored_net_certified(trim_a, trim_b, options)`
   - `intersect_surfaces_certified_with_mode(a, b, options, CertifiedSsiMode::StoredControlNet192)`
   - `intersect_trimmed_surfaces_certified_with_mode(trim_a, trim_b, options, CertifiedSsiMode::StoredControlNet192)`
   - Evaluates the exact IEEE-754 `f64` stored rational control nets in
     stack-allocated 192-bit directed-rounded arithmetic (`Bf` / `BfIv` /
     `Taylor8Bf`) to resolve sub-ULP non-zero contacts into certified
     penetration micro-ellipses, disjoint hyperbolic saddle branches, flanking
     twin-ridge branches, or certified sub-ULP near-miss separation while
     retaining typed `IncompleteUnresolved` refusals on genuinely pinched,
     higher-order, or sub-`f64`-pole-resolution (`< 64 ULP`) offsets.

No C41 or current `experiment/x04-integration` intersection/trim module,
`CertifiedSsiOptions` field/default, threshold, benchmark criterion, or archived
test file (`tests/certified_trimmed_ssi.rs`, `tests/certified_trimmed_ssi_hardened.rs`)
is modified.

## Baseline behavior comparison (C41, current integration, `v2`, `v3`, and `v4`)

| Branch / revision | Retained C41 & integration intersection/trim suites | Unmodified `tests/certified_trimmed_ssi.rs` (`v1`, archived immutable) | Unmodified `tests/certified_trimmed_ssi_hardened.rs` (`v2`, archived immutable) | Opt-in 192-bit stored-net & dual-route suites (`certified_trimmed_ssi_v3` + `certified_stored_net_ssi_dual_route`) |
|---|---|---|---|---|
| `C41` (`ef0901ab`) & `origin/experiment/x04-integration` (`fa4733c3`) | All retained suites **100% pass** (`0` files modified by Carbon) | N/A (not present on C41 / integration) | N/A (not present on C41 / integration) | N/A |
| `v2` (`d572e32e`, frozen) | All retained suites **100% pass** | **`3 passed; 3 failed`** (**inherited red**: Tests 3, 4, 5 assert exact-zero singularities on rounded non-dyadic `f64` nets whose true heights in $\mathbb{Q}$ are $\ne 0$) | **`6 passed; 0 failed`** (`100%` pass) | N/A |
| `v3` (`c8f73425`, frozen) | All retained suites **100% pass** | `3 passed; 3 failed` (inherited nominal mismatch) | `4 passed; 2 failed` (*2 regressions caused by routing default entry point to 192-bit sub-ULP solver*) | `4 passed; 0 failed` (ran on default route) |
| **`v4` (this branch)** | **All retained suites 100% pass** | **`3 passed; 3 failed`** (**exact `v2` baseline parity**; inherited nominal mismatch only, `0` false singularities, `0` retired cores) | **`6 passed; 0 failed`** (**exact `v2` baseline restored**, `0` regressions) | **`4/4` + `3/3` pass (`100%` green)** under explicit opt-in `intersect_*_stored_net_certified` / `StoredControlNet192` |

## Enclosures on unmodified original supports

Every 4D parameter box $B = B_A \times B_B \subset \Omega_A \times \Omega_B$
inside a native knot-cell pair is evaluated directly on the stored IEEE-754
`f64` poles, weights, and knots of $(S_A, S_B)$ without refitting or nominal
snapping:

1. **Outward-rounded IEEE-754 `f64` interval de Boor (`Iv`)**:
   shifting homogeneous poles by $\mathbf{c} = S(u_{\text{mid}}, v_{\text{mid}})$
   and evaluating each convex de Boor stage via
   $(1 - \alpha_0) a + \alpha_0 b + (\alpha - \alpha_0)(b - a)$ intersected with
   $a + \alpha(b - a)$ and $\operatorname{hull}(a, b)$ eliminates rational
   quotient bloat and multi-stage interval dependency across degrees $1\dots 6$.
2. **Exact infinite-precision rational ($\mathbb{Q}$) zero verification (`exact_rat`)**:
   converts finite `f64` poles, weights, and knots bit-for-bit to exact dyadic
   rationals $m \cdot 2^e \in \mathbb{Q}$ to certify when a stationary contact
   or polynomial tangential ridge vanishes identically in $\mathbb{R}^3$ (shared
   by both `BaselineConservative` and `StoredControlNet192`).
3. **Opt-in 192-bit directed-rounded binary float (`Bf`, base-$2^{64}$ Knuth
   division), outward 192-bit intervals (`BfIv`), and degree-7 192-bit Taylor
   Models (`Taylor8Bf`) with 192-bit Bernstein `tight_range` (`big_float`, `sub_ulp`)**:
   active **only** under `CertifiedSsiMode::StoredControlNet192`, providing
   $\approx 57.8$ decimal digits ($2^{-191} \approx 3.18\times 10^{-58}$) of
   directed-rounded dyadic precision directly on the stored `f64` control nets
   (`Bf::from_f64`).
4. **Conservative curved `FreeTrimRegion` exclusion (`certified_trim_excludes`)**:
   a sub-box $B_A$ or $B_B$ is excluded by `FreeTrimRegion` **only** when
   adaptive outward-rounded interval rational Bézier de Casteljau enclosures
   prove every trim curve is strictly disjoint from the closed UV rectangle
   **and** exact outward-interval half-plane quadrant-chain winding proves
   topological winding number $0$ in the trimmed face.

## Exact stored-control-net mathematical mismatch in archived `tests/certified_trimmed_ssi.rs`

Independent infinite-precision rational (`tools/verify_stored_net_certified_ssi_reference.py`,
using `fractions.Fraction.from_float`) evaluation of the unmodified archived
`tests/certified_trimmed_ssi.rs` fixtures proves why Tests 3, 4, and 5 are
mathematically incompatible with exact binary-float control-net semantics:

| Unmodified archived test (`tests/certified_trimmed_ssi.rs`) | Archived nominal assertion | Exact stored `f64` control-net height in $\mathbb{Q}$ | Default `BaselineConservative` (`v2`/`v4`) | Opt-in `StoredControlNet192` (`v4`) |
|---|---|---|---|---|
| Test 3: `isolated_elliptic_tangency...` (`delta = 0.0`) | `CertifiedModuloClassifiedSingularities`, `0` branches, `1` `IsolatedTangency` | $h(q^*) = -9.928677131848182\times 10^{-17}\text{ mm} < 0$ ($H_{\text{rel}} \succ 0$) | `IncompleteUnresolved` (`UncertifiedStationaryGap`, `0` singularities, `0` cores) | `CertifiedTransverseComplete`: **1 closed penetration micro-ellipse** (semi-axes $\approx 9.81\times 10^{-9}\times 8.51\times 10^{-9}\text{ mm}$, `unres=0`) |
| Test 4: `saddle_branch_point...` | `CertifiedModuloClassifiedSingularities`, `4` rays, `1` `BranchPoint` | $h(q^*) = +1.839699848633180\times 10^{-17}\text{ mm} > 0$ ($\det H_{\text{rel}} < 0$) | `IncompleteUnresolved` (`UncertifiedStationaryGap`, `2` branches, `0` singularities, `unres=1`) | `CertifiedTransverseComplete`: **2 disjoint open hyperbola branches** clipped to `trim_a`'s circle (neck $\Delta y \approx \pm 6.59\times 10^{-9}\text{ mm}$, `unres=0`) |
| Test 5: `tangential_intersection_curve...` (degree $4\times 2$) | `CertifiedModuloClassifiedSingularities`, `1` `Tangential` branch | $(S_B - S_A)\cdot\mathbf{n}_A \in [-7.92\times 10^{-17}, -8.57\times 10^{-18}]\text{ mm} < 0$ ($\kappa_\perp \approx +3.0$) | `IncompleteUnresolved` (`UncertifiedTangentialRidge`, `0` singularities, `0` cores) | `CertifiedTransverseComplete`: **2 disjoint parallel open parabola branches** flanking $y = 0.22 + 0.45 x^2$ by $\approx \pm 4.45\times 10^{-9}\text{ mm}$ (`unres=0`) |

When the control net is constructed with exact dyadic rationals so the true
contact height in $\mathbb{Q}$ is `0` (`genuine_exact_zero_singularities_certify_identically_on_both_routes`
in `tests/certified_stored_net_ssi_dual_route.rs`), **both** routes produce
byte-identical `CertifiedModuloClassifiedSingularities` certificates for
`IsolatedTangency`, `BranchPoint` (`4` crossing rays), and `TangentialCurve`.

## Explicit mathematical & representation limits

- **Surface & trim bounds**: surface degrees $1\dots 6$ per axis, strictly
  positive weights, at most 128 non-degenerate native knot cells per support,
  and `trim::partition`'s 256-segment per-branch cap after `clip_paired_branch`.
- **IEEE-754 `f64` `UvCurve` pole separation floor (`>= 64 ULP`)**: because
  public `PairedPcurveSegment` stores `UvCurve` poles in IEEE-754 `f64`, an
  opposite-signed offset of magnitude $\lesssim 10^{-31}\text{ mm}$ whose true
  UV branch separation is below $64\,\text{ULP}$ cannot be represented by
  distinct `f64` Bézier control points without changing the public API; both
  routes refuse false tangency/no-intersection and return
  `CompletenessStatus::IncompleteUnresolved` (`singularity_core_boxes == 0`).
- **Sign-changing sub-ULP ridge bifurcations (pinch points)**, **higher-order
  contacts ($\det H_{\text{rel}} = 0, \kappa_{\max} \to 0$)**, and
  **non-polynomial rational exact-zero ridges**: reported honestly as
  `IncompleteUnresolved` with typed `UnresolvedSsiReason` variants.
- **Downstream Boolean stages**: solid face arrangement across crossing saddle
  legs and shell sewing remain downstream stages (`J08`–`J10`).
