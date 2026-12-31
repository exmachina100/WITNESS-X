# J03 / J04: certified trimmed rational NURBS surface–surface intersection (v2 proof-hardened)

`intersection::certified` (`intersect_surfaces_certified` and
`intersect_trimmed_surfaces_certified`) provides global 4D branch discovery,
completeness accounting, second-order singularity classification, single-cell
and multi-cell closed-loop recovery, multi-span smooth/crease knot transitions,
and conservative curved `FreeTrimRegion` clipping on unmodified original
rational NURBS supports.

No existing Witness-X public signature, threshold, benchmark criterion, or
earlier intersection/trim routine is changed.

## Enclosures on unmodified original supports

Every 4D parameter box $B = B_A \times B_B \subset \Omega_A \times \Omega_B$
inside a native knot-cell pair is evaluated directly on the original rational
supports $(S_A, S_B)$ using IEEE-754 outward-rounded interval arithmetic (`Iv`,
via `.next_down()` / `.next_up()`) paired with zero-dependency infinite-precision
rational ($\mathbb{Q}$) evaluation (`exact_rat`) for exact-zero root and ridge
verification:

1. **Midpoint-centered homogeneous origin & stage-centered interval de Boor**:
   shifting homogeneous poles by $\mathbf{c} = S(u_{\text{mid}}, v_{\text{mid}})$
   and evaluating each convex de Boor step via the exact identity
   $(1 - \alpha_0) a + \alpha_0 b + (\alpha - \alpha_0)(b - a)$ intersected with
   $a + \alpha(b - a)$ and $\operatorname{hull}(a, b)$ eliminates both rational
   quotient bloat and exponential $(1 + 2\alpha)^{d-1}$ multi-stage interval
   dependency across degrees $1\dots 6$.
2. **Conservative curved `FreeTrimRegion` exclusion (`certified_trim_excludes`)**:
   a sub-box $B_A$ or $B_B$ is excluded by `FreeTrimRegion` **only** when:
   - adaptive outward-rounded interval rational Bézier de Casteljau enclosures
     directly on the unmodified `UvCurve` poles and weights prove every trim
     loop curve is strictly disjoint from the closed UV rectangle, **and**
   - exact outward-interval half-plane quadrant-chain winding around an interior
     point of the rectangle proves topological winding number $0$ in the trimmed
     face (`w_outer == 0` or `|w_hole| == 1`).
   Heuristic forward-error margins are never used.

## Completeness and branch uniqueness certificates

Every native knot-cell pair starts in a breadth-first 4D queue and must be
partitioned into certified leaves without retiring uncertified cores:

- **Real-arithmetic spatial separation**:
  1. Direct 0-jet and 1st-order Mean-Value enclosures along center-difference,
     orthogonal surface tangent, and surface normal directions
     (`certified_box_separation`).
  2. Near-tangential 2nd-order Monge Taylor + constrained `[L, U]`
     completing-the-square separation (`certified_second_order_monge_separation`)
     over Jacobian-sized surjective 2D Monge charts (`verify_monge_preimage_and_slope`),
     converting vertical normal gaps $|z_A(x) - z_B(x)|$ to rigorous 3D
     Euclidean lower bounds via $1 / \sqrt{1 + L_B^2}$.
- **Parameterized 3D Interval Krawczyk Tube (`CertifiedTransverseComplete`)**:
  once a transverse branch is traced as paired unit-weight cubic Bézier UV
  curves on the original supports (certified by `validate_paired_pcurves`
  whole-span Bernstein bounds, with bit-shared segment joins and outward-rounded
  sub-segment de Casteljau hulls), a 4D box $B$ overlapping a spanning sub-arc
  is proven to contain no secondary branch or hidden micro-loop when for gauge
  axis $g \in \{0,1,2,3\}$ with $I_g = B_g$:
  1. a 3D free-coordinate box $\widehat{Y} \subseteq \text{cell\_bounds}_{\text{free}}$
     contains both $B_{\text{free}}$ and the outward sub-arc hull $Y_\gamma$,
     with center $y_0 \in \operatorname{int}(\widehat{Y})$;
  2. enclosing $A F(I_g, y_0)$ via 1D Mean-Value centering in $t \in I_g$ around
     $t_{\text{mid}} = \operatorname{mid}(I_g)$ (eliminating Cartesian interval
     tilt bloat on near-tangential micro-loops), the parameterized 3D Krawczyk
     operator
     $$K(I_g, \widehat{Y}) = y_0 - A F(I_g, y_0) + \bigl(I_3 - A \, \partial_y F(I_g, \widehat{Y})\bigr)(\widehat{Y} - y_0)$$
     satisfies **both** $\|I_3 - A \, \partial_y F(I_g, \widehat{Y})\|_\infty \le \rho < 0.90$
     **and strict parameter-wise inclusion**
     $$\widehat{Y}_r.\text{lo} < K_r.\text{lo} \le K_r.\text{hi} < \widehat{Y}_r.\text{hi} \quad \forall r \in \{0,1,2\}.$$
  By Krawczyk's Theorem applied at every fixed $t \in I_g$, there exists a
  unique exact root $y^*(t) \in \operatorname{int}(\widehat{Y})$ of
  $F(t, y) = 0$, ruling out any second branch or missed micro-loop in $B$.

## Singularity classification, sign verification, and honest refusal

Stationary points of $\Phi(p) = \bigl((S_A - S_B)\cdot\mathbf{e}_1,\; (S_A - S_B)\cdot\mathbf{e}_2,\; \mathbf{n}_A\cdot \partial_u S_B,\; \mathbf{n}_A\cdot \partial_v S_B\bigr) = \mathbf{0}$
are never certified from floating-point tolerance (`gap <= station_tol`):

- **Morse stationary boxes (`certify_morse_stationary_box`)**: require strict
  4D Krawczyk inclusion $K(B^*) \subset \operatorname{int}(B^*)$ ($\rho < 0.90$),
  nested 4D Krawczyk root contraction + Mean-Value enclosure of the critical
  normal height $h(p_{\text{true}}^*)$, verified surjective 2D Monge preimage
  coverage on $\widehat{B} \supset B^*$, and outward-rounded 2-jet Monge Hessian
  definiteness/indefiniteness in the principal curvature frame:
  - **Elliptic ($\det H_{\text{rel}} > 0$ uniformly on $\widehat{B}$)**:
    - strict same-sign critical height (`pos_def && h_star.lo > 0` or
      `neg_def && h_star.hi < 0`) proves `NearMissSeparated` with positive 3D
      Euclidean separation lower bound $h_{\min} / \sqrt{1 + L_B^2}$;
    - strict opposite-sign critical height (`pos_def && h_star.hi < 0` or
      `neg_def && h_star.lo > 0`) proves `PenetrationMicroLoop` (never
      `IsolatedTangency`!) and constructs a $C^1$ closed paired cubic loop via
      24-ray polar hyperplane Newton (`trace_certified_micro_ellipse`),
      subsequently certified by the strict 3D Krawczyk tube;
    - `IsolatedTangency` is certified **if and only if** infinite-precision
      rational ($\mathbb{Q}$) evaluation (`exact_surface_tangential_contact_f64`)
      proves $S_A(p_A^*) = S_B(p_B^*)$ and $\mathbf{n}_A(p_A^*) \perp T_{p_B^*} S_B$
      identically (`exact_zero_normal_gap = true`).
  - **Hyperbolic ($\det H_{\text{rel}} < 0$ uniformly on $\widehat{B}$)**:
    - `BranchPoint` is certified **if and only if** exact $\mathbb{Q}$
      evaluation proves $S_A(p_A^*) = S_B(p_B^*)$ and
      $\mathbf{n}_A(p_A^*) \perp T_{p_B^*} S_B$ identically;
    - when $h(p^*) \ne 0$, the two disjoint smooth hyperbola vertices are seeded
      as transverse branches without falsely fusing them into a 4-way branch
      point or retiring any singularity core.
- **Rank-1 tangential intersection curves (`TangentialCurve`)**:
  - certified as `CertifiedBranchKind::Tangential` / `SingularityKind::TangentialCurve`
    **only** when exact $\mathbb{Q}$ evaluation at $12(d_{u,A}+d_{v,A}+d_{u,B}+d_{v,B})+2$
    distinct dyadic nodes $u_k = k/512$ (`segment_certified_exact_zero_tangential_q`)
    proves via the Fundamental Theorem of Algebra that $S_A(\gamma_A(s)) \equiv S_B(\gamma_B(s))$
    and $\mathbf{n}_A(\gamma_A(s)) \parallel \mathbf{n}_B(\gamma_B(s))$
    identically for all real $s$, **and** strict parameter-wise 3D Krawczyk
    inclusion on the exact Monge-aligned ridge system
    $\bigl((S_A - S_B)\cdot\mathbf{e}_1,\; (S_A - S_B)\cdot\mathbf{e}_2,\; \mathbf{n}_A\cdot\mathbf{w}_B\bigr) = \mathbf{0}$
    plus surjective 2D Monge transverse convexity (`0 notin H_22`) holds;
  - otherwise, the traced locus is emitted as
    `CertifiedBranchKind::DiagnosticUncertified` with `singularity_core_boxes == 0`
    and `CompletenessStatus::IncompleteUnresolved` (`UncertifiedTangentialRidge`).
- **No uncertified core retirement**: any stationary or ridge box where $0 \in h$
  cannot be proven identically zero in $\mathbb{R}$, higher-order flat contact,
  trim-boundary singularity, or depth/budget limit returns `IncompleteUnresolved`
  with typed `UnresolvedSsiReason` (`UncertifiedStationaryGap`,
  `UncertifiedTangentialRidge`, `HigherOrderOrCoincident`,
  `TrimBoundarySingularity`, `MaxDepthReached`, `BudgetExhausted`).

## Preliminary measured evidence (`rustc 1.100.0`)

> **Toolchain / reference status (preliminary local evidence)**: Measurements
> below were recorded locally on Linux `rustc 1.100.0` (`cargo test --release
> --test certified_trimmed_ssi_hardened` and `cargo test --release --test
> certified_trimmed_ssi`). Pinned `rustc 1.101.0` and local OCCT (`OCP`/`OCC`)
> are unavailable in this sandbox; independent verification on pinned Rust 1.101
> and OCCT is deferred to the owner's verification harness.

### 1. Adversarial proof-hardening suite (`tests/certified_trimmed_ssi_hardened.rs` — 6/6 green)

| Test case | Expected & verified outcome |
|---|---|
| `adversarial_tiny_signed_elliptic_offsets_never_falsely_certify_tangency` | `delta = -1e-10 mm` (audit regression): `CertifiedTransverseComplete`, 1 closed micro-ellipse (semi-axes $\approx 9.13\times 10^{-6}, 7.91\times 10^{-6}$ verified against implicit reference), `sings = 0`, `cores = 0`, `unres = 0`. `delta = +1e-10 mm`: `CertifiedNoIntersection` with positive 3D Euclidean lower bound, `cores = 0`, `unres = 0`. `delta = 0.0` on non-dyadic `f64`-rounded poles ($h_{\text{exact}} \approx -9.93\times 10^{-17}\text{ mm} \ne 0$): refuses false tangency (`IncompleteUnresolved`, `sings = 0`, `cores = 0`). |
| `adversarial_hidden_micro_loop_on_non_affine_sheared_rational_trimmed_surfaces` | Genuinely non-affine (nonlinearly sheared XY + cross-terms + varying rational weights + $4\times 3$ multi-span knots + curved outer & hole `FreeTrimRegion`) with `-4e-7 mm` single-cell micro-loop, multi-cell loop, and hole-excised pocket: `CertifiedTransverseComplete`, 2 closed loops, `cores = 0`, `unres = 0`. |
| `adversarial_saddle_and_ridge_offsets_never_retire_uncertified_cores` | Saddle `delta = -1e-10 mm`: `BranchPoint` refused, `cores = 0`. Saddle `delta = +1e-5 mm`: `CertifiedTransverseComplete`, 2 disjoint open hyperbola branches, `cores = 0`, `unres = 0`. Parabolic ridge `+1e-6 mm`: `CertifiedNoIntersection`, `cores = 0`, `unres = 0`. Rounded `1/6` ridge `0.0`: `IncompleteUnresolved`, `DiagnosticUncertified`, `cores = 0`. |
| `non_affine_sheared_multispan_rational_exact_zero_tangency_certified_when_truly_zero` | Genuinely non-affine sheared $C^1$ multi-span ($3\times 3$) rational surfaces with power-of-two weights and tilted common tangent plane $z = 0.25(x-1) + 0.5(y-1)$ meeting at exact $\mathbb{Q}$ root: `CertifiedModuloClassifiedSingularities`, 1 `IsolatedTangency` (`gap_mm = 0.0`, `exact_zero_normal_gap = true`), `unres = 0`. |
| `adversarial_grazing_curved_trim_loop_not_falsely_excluded` | Micro-loop (`delta = -2e-7 mm`) grazing within `1.6e-3` base UV of a curved rational circular outer trim arc: `CertifiedTransverseComplete`, 1 closed loop, `unres = 0`. |
| `non_affine_sheared_multispan_rational_exact_zero_saddle_branch_point_certified_when_truly_zero` | Genuinely non-affine sheared $C^1$ multi-span rational saddle meeting at exact $\mathbb{Q}$ root inside curved circular `FreeTrimRegion`s: `CertifiedModuloClassifiedSingularities`, 1 `BranchPoint` + 4 trimmed crossing legs, `gap_mm = 0.0`, `unres = 0`. |

### 2. Unmodified original 6-test suite (`tests/certified_trimmed_ssi.rs` — 3 passed, 3 honestly red)

`tests/certified_trimmed_ssi.rs` is retained **byte-for-byte unmodified** from
`14a4b394401fc23238519cbd0006d4b0cc84bab3`:

- **Green (`3/6`)**:
  - `disconnected_single_cell_and_multicell_loops_on_trimmed_rational_surfaces`: `ok` (`CertifiedTransverseComplete`, `checked = 6042` & `4274`, `core = 0, unres = 0`).
  - `multi_span_crease_and_smooth_knot_transitions_on_trimmed_rational_surfaces`: `ok` (`CertifiedTransverseComplete`, `checked = 940`, `core = 0, unres = 0`).
  - `scale_invariance_and_honest_typed_unresolved_higher_order_or_budget_cases`: `ok` (`CertifiedTransverseComplete` across `0.05` / `1.0` / `2000.0` mm with `checked = 4934` each, plus `IncompleteUnresolved / HigherOrderOrCoincident` on quartic flat contact).
- **Honestly red (`3/6`) under strict real-arithmetic zero verification**:
  - `isolated_elliptic_tangency_classified_and_distinguished_from_near_miss_and_micro_loop`: its unmodified `delta = 0.0` fixture applies non-dyadic `projective_point` (`w = 1 + 0.22x + 0.15y`, `0.42`, `0.56`) on mismatched `[0.65, 0.35]` vs `[0.25, 0.75]` knot vectors, producing stored IEEE-754 `f64` surfaces whose exact real stationary height in $\mathbb{R}^3$ is $-9.928677\times 10^{-17}\text{ mm} \ne 0$. The hardened engine refuses false `IsolatedTangency` and returns `IncompleteUnresolved` (`core = 0`).
  - `saddle_branch_point_classified_and_four_crossing_legs_certified`: its unmodified non-dyadic `f64`-rounded poles have exact real saddle gap $+1.8397\times 10^{-17}\text{ mm} \ne 0$ in $\mathbb{R}^3$. The hardened engine traces the 2 outer hyperbola branches, refuses false 4-way `BranchPoint`, and returns `IncompleteUnresolved` (`core = 0, unres = 1`, `UncertifiedStationaryGap`).
  - `tangential_intersection_curve_traced_clipped_and_certified`: its unmodified `1/6` + `projective_point` rounded degree-`(4, 2)` poles have exact real ridge gap $-8.89\times 10^{-18} \dots -5.50\times 10^{-17}\text{ mm} \ne 0$ and polynomial cubic pcurve residual $\le 1.279\times 10^{-9}\text{ mm}$. The hardened engine emits `DiagnosticUncertified` without retiring cores (`core = 0`) and returns `IncompleteUnresolved` (`UncertifiedTangentialRidge`).

## Explicit limits

- Surface degrees 1 to 6 per axis, strictly positive weights, and at most 128
  non-degenerate native knot cells per support.
- Clipped branches passed through `trim::clip_paired_branch` inherit
  `trim::partition`'s 256-segment per-branch cap.
- Exact `TangentialCurve` certification requires the unit-weight cubic
  `PairedPcurveSegment` representation to vanish identically in $\mathbb{Q}$ on
  both supports; non-polynomial rational tangential loci whose cubic pcurve
  approximation has positive residual $> 0$ are reported honestly as
  `DiagnosticUncertified` + `IncompleteUnresolved` (`UncertifiedTangentialRidge`).
- Solid face arrangement across crossing saddle legs and Boolean shell sewing
  remain downstream stages (`J08`–`J10`).
