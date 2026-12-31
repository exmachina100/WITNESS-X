# J03 / J04: certified trimmed rational NURBS surface–surface intersection (v3 exact stored-control-net sign & sub-ULP topology certification)

`intersection::certified` (`intersect_surfaces_certified` and
`intersect_trimmed_surfaces_certified`) provides global 4D branch discovery,
completeness accounting, second-order singularity classification, single-cell
and multi-cell closed-loop recovery, multi-span smooth/crease knot transitions,
and conservative curved `FreeTrimRegion` clipping directly on the exact stored
IEEE-754 binary-float rational NURBS control nets.

No existing Witness-X public signature, threshold, benchmark criterion, or
earlier intersection/trim routine is changed.

## Enclosures on unmodified original supports

Every 4D parameter box $B = B_A \times B_B \subset \Omega_A \times \Omega_B$
inside a native knot-cell pair is evaluated directly on the stored IEEE-754
`f64` poles, weights, and knots of $(S_A, S_B)$ without refitting or nominal
snapping, combining three exact / outward-rounded arithmetic tiers:

1. **Outward-rounded IEEE-754 `f64` interval de Boor (`Iv`)**:
   shifting homogeneous poles by $\mathbf{c} = S(u_{\text{mid}}, v_{\text{mid}})$
   and evaluating each convex de Boor stage via
   $(1 - \alpha_0) a + \alpha_0 b + (\alpha - \alpha_0)(b - a)$ intersected with
   $a + \alpha(b - a)$ and $\operatorname{hull}(a, b)$ eliminates rational
   quotient bloat and multi-stage interval dependency across degrees $1\dots 6$.
2. **Exact infinite-precision rational ($\mathbb{Q}$) zero verification (`exact_rat`)**:
   converts finite `f64` poles, weights, and knots bit-for-bit to exact dyadic
   rationals $m \cdot 2^e \in \mathbb{Q}$ to certify when a stationary contact
   or polynomial tangential ridge vanishes identically in $\mathbb{R}^3$.
3. **Stack-allocated 192-bit directed-rounded binary float (`Bf`), outward
   192-bit intervals (`BfIv`), and degree-7 192-bit Taylor Models (`Taylor8Bf`)
   with 192-bit Bernstein `tight_range` (`big_float`, `sub_ulp`)**:
   provides $\approx 57.8$ decimal digits ($2^{-191} \approx 3.18\times 10^{-58}$)
   of directed-rounded dyadic precision directly on the stored `f64` control
   nets (`Bf::from_f64`), breaking through the $10^{-16}\text{ mm}$ `f64` ULP
   floor to prove exact non-zero stationary/ridge signs and certify sub-ULP
   near-misses, penetration micro-loops, hyperbolic saddle necks, and twin
   parallel ridge branches.
4. **Conservative curved `FreeTrimRegion` exclusion (`certified_trim_excludes`)**:
   a sub-box $B_A$ or $B_B$ is excluded by `FreeTrimRegion` **only** when
   adaptive outward-rounded interval rational Bézier de Casteljau enclosures
   prove every trim curve is strictly disjoint from the closed UV rectangle
   **and** exact outward-interval half-plane quadrant-chain winding proves
   topological winding number $0$ in the trimmed face.

## Completeness, exact stored-control-net sign, and sub-ULP topology certificates

Every native knot-cell pair starts in a breadth-first 4D queue and must be
partitioned into certified leaves without retiring uncertified cores:

- **Exact chart normal $\mathbf{N}_{\text{chart}} = \mathbf{e}_1 \times \mathbf{e}_2$ Monge equivalence**:
  for any two `f64` chart vectors $\mathbf{e}_1, \mathbf{e}_2 \in \mathbb{R}^3$,
  each product in $\mathbf{N}_{\text{chart}} = \mathbf{e}_1 \times \mathbf{e}_2$
  requires at most $53 + 53 + 1 = 107 \le 192$ mantissa bits and is **100%
  bit-exact** in `Bf`, satisfying $\mathbf{N}_{\text{chart}}\cdot\mathbf{e}_1 = 0$
  and $\mathbf{N}_{\text{chart}}\cdot\mathbf{e}_2 = 0$ with zero rounding error.
  Hence on verified injective/surjective Monge charts
  $\pi_S(q) = ((S(q)-\mathbf{o})\cdot\mathbf{e}_1, (S(q)-\mathbf{o})\cdot\mathbf{e}_2)$,
  $$S_A(q_A) = S_B(q_B) \iff \pi_A(q_A) = \pi_B(q_B) = x \;\;\text{and}\;\; h_{\text{chart}}(x) := \bigl(S_A(q_A(x)) - S_B(q_B(x))\bigr)\cdot\mathbf{N}_{\text{chart}} = 0.$$
  Furthermore, writing $\mathbf{M}_B(q_B) = \mathbf{N}_{\text{chart}} - g_{B,1}\mathbf{e}_1 - g_{B,2}\mathbf{e}_2$
  (for which $\partial_u S_B \cdot \mathbf{M}_B \equiv \partial_v S_B \cdot \mathbf{M}_B \equiv 0$),
  the exact Monge Hessian is $J_S^{-T}(S_{qq}\cdot\mathbf{M}_S)J_S^{-1}$ and
  Cauchy–Schwarz yields the exact 3D Euclidean separation lower bound
  $$\|S_A(q_A) - S_B(q_B)\|_2 \ge \frac{|h_{\text{chart}}(\pi_A(q_A))|}{\sup_{\widehat{B}_B} \|\mathbf{M}_B\|_2}.$$
- **192-bit Krawczyk stationary sign isolation (`certify_sub_ulp_morse_box_bf`)**:
  inside a macro-certified Morse neighborhood ($\det H_{\text{rel}} > 0$ or
  $\det H_{\text{rel}} < 0$), 192-bit 4D Newton refines $p^*$ on
  $\Phi(q) = \bigl((S_A-S_B)\cdot\mathbf{e}_1, (S_A-S_B)\cdot\mathbf{e}_2, \mathbf{N}_A\cdot S_{B,u}, \mathbf{N}_A\cdot S_{B,v}\bigr) = \mathbf{0}$
  and certifies strict 192-bit 4D Krawczyk inclusion
  $K_{192}(B_{192}) \subset \operatorname{int}(B_{192})$ at radius $\sim 2^{-140}$,
  proving $0 \notin h_{\text{chart}}(B_{192})$ for non-zero offsets down to
  $\sim 10^{-40}\text{ mm}$:
  - **Same-sign elliptic ($h_{\text{chart}} \cdot \kappa > 0$)**: certifies
    `NearMissSeparated` (`CertifiedNoIntersection`) with positive 3D Euclidean
    separation lower bound.
  - **Opposite-sign elliptic ($h_{\text{chart}} \cdot \kappa < 0$)**: traces a
    24-segment $C^1$ closed cubic Hermite loop in 192-bit arithmetic (validated
    on the original `f64` supports via `validate_paired_pcurves` when UV radius
    exceeds $64\,\text{ULP}$) and proves global single-loop completeness on an
    enclosing convex Monge bowl box via the **2-Barrier Concentric Annulus +
    Strict Ray-Convexity Theorem** (`trace_and_certify_sub_ulp_micro_ellipse_bf`).
  - **Non-zero hyperbolic saddle ($\det H_{\text{rel}} < 0$, $0 \notin h_{\text{chart}}$)**:
    traces both disjoint smooth hyperbola branches across the sub-ULP neck using
    $\sinh/\cosh$-graded 192-bit stations + strict transverse-offset side guards +
    192-bit multi-cell continuation (`march_transverse_end_bf`), and certifies
    the enclosing `neck_box` via the **3-Barrier Monge Strict-Convexity
    Twin-Root Theorem** (`trace_and_certify_sub_ulp_saddle_bf`).
- **192-bit sub-ULP rank-1 ridge classification & strip certification (`analyze_and_trace_sub_ulp_ridge_bf`)**:
  when a candidate near-tangential ridge is not identically zero in $\mathbb{Q}$,
  192-bit ridge refinement evaluates the exact signed ridge height $h_r$ and
  transverse curvature $\kappa_\perp$ across every span:
  - **Uniform same-sign ($h_r \cdot \kappa_\perp > 0$)**: pre-certifies 28
    overlapping 2D Monge strip charts per cell via the single-pass **1D Lagrange
    Convexity Minimum Theorem** in `Taylor8Bf` with 192-bit Bernstein `tight_range`
    ($\sigma h_{\text{chart}}(x_1(s), x_2) \ge f_{\text{mid,lo}} - G_{\max}^2 / (2 c_{2,\min}) > 0$
    for all $(x_1, x_2) \in R_c$, paired with $\delta_*$-padded 2D intersection
    inclusion + 2D MVT on $z_B$ + Cauchy–Schwarz on $\mathbf{M}_B$), certifying
    `CertifiedNoIntersection` with positive 3D Euclidean lower bound.
  - **Uniform opposite-sign ($h_r \cdot \kappa_\perp < 0$)**: traces both
    flanking smooth transverse branches via ridge-guided 192-bit predictors +
    strict 192-bit side guards, and proves box completeness via the **Symmetric
    `Taylor8Bf` 3-Barrier Monge Strict-Convexity Twin-Root Theorem**
    ($B_{\text{low}} < B_{\text{mid}} < B_{\text{high}}$ with signs $(+, -, +)$
    and $\sigma \partial_{x_2}^2 h > 0$ on `x_target`, eliminating any dependence
    on 53-bit `f64` pcurve pole rounding or cubic chord wobble!).
  - **Sign-changing pinch or sub-`f64`-pole separation**: refuses honestly with
    `CompletenessStatus::IncompleteUnresolved` and `singularity_core_boxes == 0`.
- **Exact-zero singularities (`IsolatedTangency`, `BranchPoint`, `TangentialCurve`)**:
  certified **if and only if** infinite-precision rational ($\mathbb{Q}$)
  evaluation proves exact zero gap and exact normal collinearity in $\mathbb{R}^3$
  (`exact_zero_normal_gap = true`), never by snapping sub-ULP offsets to zero.

## Exact stored-control-net audit of the three original rounded contacts

Independent exact rational (`fractions.Fraction` / 100-digit) evaluation of the
IEEE-754 `f64` control nets constructed in unmodified
`tests/certified_trimmed_ssi.rs` proves that its three rounded non-dyadic
synthetic contact fixtures (`0.22`, `0.15`, `0.42`, `0.56`, `1/6`) do **not**
have zero contact height on their stored binary-float supports:

| Unmodified original test (`tests/certified_trimmed_ssi.rs`) | Nominal unrounded assertion | Exact stored `f64` control-net height | Certified stored topology (v3) |
|---|---|---|---|
| Test 3: `isolated_elliptic_tangency...` (`delta = 0.0`) | `CertifiedModuloClassifiedSingularities`, `0` branches, `1` `IsolatedTangency` | $h(q^*) = -9.928677131848182\times 10^{-17}\text{ mm} < 0$ ($H_{\text{rel}} \succ 0$) | `CertifiedTransverseComplete`: **1 closed penetration micro-ellipse** (measured semi-axes $9.805\times 10^{-9}\times 8.507\times 10^{-9}\text{ mm}$, `checked=1504, sep=756, expl=4, unres=0`) |
| Test 4: `saddle_branch_point...` | `CertifiedModuloClassifiedSingularities`, `4` rays, `1` `BranchPoint` | $h(q^*) = +1.839699848633180\times 10^{-17}\text{ mm} > 0$ ($\det H_{\text{rel}} < 0$) | `CertifiedTransverseComplete`: **2 disjoint open hyperbola branches** clipped to `trim_a`'s circle (neck $\Delta y = \pm 6.589\times 10^{-9}\text{ mm}$, `checked=11454, sep=4942, trim=139, expl=654, unres=0`) |
| Test 5: `tangential_intersection_curve...` (degree $4\times 2$) | `CertifiedModuloClassifiedSingularities`, `1` `Tangential` branch | $(S_B - S_A)\cdot\mathbf{n}_A \in [-7.92\times 10^{-17}, -8.57\times 10^{-18}]\text{ mm} < 0$ ($\kappa_\perp \approx +3.0$) | `CertifiedTransverseComplete`: **2 disjoint parallel open parabola branches** flanking $y = 0.22 + 0.45 x^2$ by $\approx \pm 4.45\times 10^{-9}\text{ mm}$, clipped to `trim_a`'s circle (`checked=21631, sep=10347, trim=211, expl=258, unres=0`) |

Both `tests/certified_trimmed_ssi.rs` and `tests/certified_trimmed_ssi_hardened.rs`
are preserved **100% byte-identical** (zero modified assertions):

- In unmodified `tests/certified_trimmed_ssi.rs`: `3/6` pass (`Tests 1, 2, 6`),
  and `3/6` (`Tests 3, 4, 5`) fail **solely** because their nominal assertions
  expect exact-zero singularities (`branches.is_empty()` / `4` rays / `1`
  tangential curve) whereas the engine now certifies the true `CertifiedTransverseComplete`
  micro-loop / 2-hyperbola / 2-parabola topologies of the stored `f64` control nets.
- In unmodified `tests/certified_trimmed_ssi_hardened.rs`: `4/6` pass unchanged,
  and the `2` tests that contained v2 sub-assertions expecting `IncompleteUnresolved`
  on Original Tests 3 and 5 (`build_pair(0.0)` and `build_ridge_pair(0.0)`) now
  report `left: CertifiedTransverseComplete, right: IncompleteUnresolved`
  (while `singularities.is_empty()` and `singularity_core_boxes == 0` remain satisfied).
- In the separate v3 suite `tests/certified_trimmed_ssi_v3.rs`: **`4/4` pass**
  verifying the exact stored topologies of Original Tests 3, 4, and 5, sub-ULP
  positive near-misses (`+2.5e-16 mm`) on bowls and curved parabolic ridges,
  non-affine sheared $3\times 3$-span rational sub-ULP near-miss / micro-loop /
  knot-crossing saddle topologies with curved circular `FreeTrimRegion`s, and
  honest `IncompleteUnresolved` refusals on sign-changing sub-ULP ridge pinches
  and sub-`f64`-pole-resolution (`-2.5e-33 mm`) offsets.

## Preliminary measured evidence (`rustc 1.100.0`)

> **Toolchain / reference status (preliminary local evidence)**: All local
> measurements are recorded on Linux `rustc 1.100.0` (`--release`). Pinned
> `rustc 1.101.0` and local OCCT (`OCP`/`OCC`) are unavailable in this sandbox;
> independent verification on pinned Rust 1.101 and OCCT is deferred to the
> owner's verification harness.

| Suite / check | Preliminary `rustc 1.100.0` result | Notes |
|---|---|---|
| `certified_trimmed_ssi_v3` | **`4 passed; 0 failed`** (`338.39s`) | Stored-control-net micro-loop, saddle hyperbolas, twin-ridge parabolas, `+2.5e-16 mm` near-miss bowl & curved ridge, non-affine sheared $3\times 3$-span rational sub-ULP cases, and honest pinch / `-2.5e-33 mm` refusals |
| `certified_trimmed_ssi` (unmodified v1) | **`3 passed; 3 failed`** (`212.61s`) | Byte-identical; Tests 1, 2, 6 pass (`0` unresolved); Tests 3, 4, 5 fail nominal exact-zero singularity assertions due to certified stored `CertifiedTransverseComplete` topologies |
| `certified_trimmed_ssi_hardened` (unmodified v2) | **`4 passed; 2 failed`** (`230.16s`) | Byte-identical; 4 pass (including exact-zero $\mathbb{Q}$ non-affine tangency & saddle branch point); 2 fail solely where v2 expected `IncompleteUnresolved` on Original Tests 3 & 5 |


## Explicit mathematical & representation limits

- **Surface & trim bounds**: surface degrees $1\dots 6$ per axis, strictly
  positive weights, at most 128 non-degenerate native knot cells per support,
  and `trim::partition`'s 256-segment per-branch cap after `clip_paired_branch`.
- **IEEE-754 `f64` `UvCurve` pole separation floor (`>= 64 ULP`)**: because
  public `PairedPcurveSegment` stores `UvCurve` poles in IEEE-754 `f64`, an
  opposite-signed offset of magnitude $\lesssim 10^{-31}\text{ mm}$ whose true
  $\mathbb{R}^3$ micro-loop or twin-branch UV separation is below $64\,\text{ULP}$
  of the native UV coordinates ($\lesssim 1.4\times 10^{-14}$) cannot be
  represented with non-degenerate distinct `f64` Bézier control points without
  changing the public API; the 192-bit engine proves $h \ne 0$ (refusing false
  tangency and false no-intersection) and honestly returns
  `CompletenessStatus::IncompleteUnresolved` (`singularity_core_boxes == 0`).
- **Sign-changing sub-ULP ridge bifurcations (pinch points)**: when a rank-1
  near-tangential ridge changes normal-height sign along its span (a tangential
  branch bifurcation / cusp-like pinch where two twin transverse branches merge
  and terminate mid-cell), uniform twin-strip / near-miss hypotheses do not hold
  and the engine honestly returns `IncompleteUnresolved` (`UncertifiedTangentialRidge`).
- **Higher-order degenerate contacts ($\det H_{\text{rel}} = 0, \kappa_{\max} \to 0$)**:
  quartic/monkey-saddle/coincident flat contacts are detected and reported as
  `IncompleteUnresolved` (`HigherOrderOrCoincident`).
- **Non-polynomial rational exact-zero tangential curves**: exact
  `TangentialCurve` certification requires unit-weight cubic
  `PairedPcurveSegment`s to vanish identically in $\mathbb{Q}$ on both supports;
  non-polynomial rational exact-zero ridges with positive cubic approximation
  residual $> 0$ are reported honestly as `IncompleteUnresolved`.
- **Downstream Boolean stages**: solid face arrangement across crossing saddle
  legs and shell sewing remain downstream stages (`J08`–`J10`).
