# J03 / J04: certified trimmed rational NURBS surface–surface intersection

`intersection::certified` (`intersect_surfaces_certified` and
`intersect_trimmed_surfaces_certified`) adds global 4D branch discovery,
completeness accounting, second-order singularity classification, single-cell
and multi-cell closed-loop recovery, multi-span smooth/crease knot transitions,
and exact curved `FreeTrimRegion` clipping on unmodified original rational
NURBS supports.

No existing public signature, threshold, benchmark criterion, or earlier
intersection/trim routine is changed.

## Enclosures on unmodified original supports

Every 4D parameter box $B = B_A \times B_B \subset \Omega_A \times \Omega_B$
inside a native knot-cell pair is evaluated directly on the original rational
supports $(S_A, S_B)$ using IEEE-754 outward-rounded interval arithmetic (`Iv`,
via `.next_down()` / `.next_up()`):

1. **Midpoint-centered homogeneous origin**: shifting homogeneous poles by the
   sub-box midpoint estimate $\mathbf{c} = S(u_{\text{mid}}, v_{\text{mid}})$
   before rational interval de Boor evaluation reduces quotient dependency bloat
   from $O(\Delta)$ to $O(\Delta^2)$ while keeping all bounds rigorous on the
   original NURBS poles and weights.
2. **Partition-of-unity interval de Boor**: each convex step
   $D_{k-1} + \alpha (D_k - D_{k-1})$ is intersected with
   $\operatorname{hull}(D_{k-1}, D_k)$, preserving exact constants and rigorous
   0-, 1-, and 2-jet enclosures across arbitrary positive weights.
3. **Trimmed domain exclusion**: a sub-box $B_A$ or $B_B$ is excluded by
   `FreeTrimRegion` only when its outward-padded UV box is strictly outside the
   outer loop or strictly inside a hole loop (`box_certified_outside_trim`),
   never discarding boundary contacts.

## Completeness and branch uniqueness certificates

Every native knot-cell pair starts in a breadth-first 4D queue and must be
partitioned into certified leaves:

- **Spatial separation**: disjoint outward-rounded spatial boxes (with positive
  lower distance bound) or directional mean-value separation
  $0 \notin F(p_0)\cdot \mathbf{d} + (J_A\cdot\mathbf{d})\Delta q_A - (J_B\cdot\mathbf{d})\Delta q_B$.
- **Interval Implicit-Function Tube (`CertifiedTransverseComplete`)**: once a
  transverse branch is traced as paired unit-weight cubic Bézier UV curves on
  the original supports (certified by `certify_paired_uv_segment` whole-span
  Bernstein pullback bounds), a 4D box $B$ overlapping a spanning sub-arc
  $\Gamma \subset \gamma$ is proven to contain no secondary branch when:
  1. $B$ is strictly interior to the cell except along gauge endpoints where
     $\gamma$ reaches the boundary;
  2. choosing gauge axis $g \in \{0,1,2,3\}$ maximizing $|d\gamma_g/dt|$, the
     remaining $3\times 3$ interval Jacobian minor $M(E)$ on the extended box
     $E = \operatorname{hull}(B, \operatorname{hull}(\Gamma))$ satisfies
     $0 \notin \det M(E)$; and
  3. the centered interval Newton image
     $Y_\gamma - M(E)^{-1} F(t, Y_\gamma)$ is a non-zero-measure subset inside
     the cell's free domain, so the Implicit Function Theorem guarantees a
     unique root $Y^*(t)$ for each $t \in B_g$, coinciding with $\gamma$.
  On single-cell closed loops, selecting the spanning sub-arc minimizing
  $\operatorname{diam}(E_{\text{free}})$ prevents opposite sides of the loop
  from shadowing each other.

## Singularity classification and continuation

Before regular transverse seed probes, a stationary pre-pass constructs a unit
tangent basis $(\mathbf{e}_1, \mathbf{e}_2)$ orthogonal to the unit reference
normal $\mathbf{n}_0$ and solves the 4D tangential contact system

$$\Phi(p) = \bigl((S_A - S_B)\cdot\mathbf{e}_1,\; (S_A - S_B)\cdot\mathbf{e}_2,\; \mathbf{n}_A\cdot\mathbf{e}_1,\; \mathbf{n}_A\cdot\mathbf{e}_2\bigr) = \mathbf{0}$$

to locate stationary points of the normal height $h = (S_A - S_B)\cdot\mathbf{n}_0$
along $S_A = S_B$, and projects the relative second fundamental form onto the
world tangent plane to form the $2\times 2$ world-frame Relative Curvature
Hessian $H_{\text{rel}}$:

- **Morse isolated points (`IsolatedTangency` and `BranchPoint`)**: certified by
  a 4D interval Krawczyk contraction $K(B^*) \subset \operatorname{int}(B^*)$
  for the tangential stationary map $\Phi_{\text{tan}}$, combined with an
  outward-rounded 2-jet interval enclosure of the Monge reduced Hessian over the
  entire core box $B^*$:
  - **Elliptic ($\det H_{\text{rel}} > 0$ uniformly on $B^*$)**:
    - $0 \notin h(p^*)$ with strict same-sign quadratic lower bound certifies a
      near-miss (`CertifiedNoIntersection` with positive separation lower bound);
    - $h(p^*) = 0$ within Krawczyk contraction certifies an isolated contact
      point (`SingularityKind::IsolatedTangency`);
    - opposite-sign penetration seeds the surrounding micro-loop directly into
      the single-cell / multi-cell closed-loop tracer.
  - **Hyperbolic ($\det H_{\text{rel}} < 0$ uniformly on $B^*$)**:
    - classifies `SingularityKind::BranchPoint` with measured crossing angle and
      asymptotic tangent directions, traces all four crossing legs across
      multi-span knots and right into the exact singularity $p^*$, clips each
      leg against both `FreeTrimRegion`s, and attributes endpoints to
      `BranchEndpointRef::BranchPoint { singularity_index }` or
      `BranchEndpointRef::TrimOutline`.
- **Rank-1 tangential intersection curves (`TangentialCurve`)**: when one
  principal relative curvature vanishes along a non-coincident 1D contact locus
  while transverse relative curvature $\kappa_\perp^{\text{rel}}$ stays bounded
  away from zero, pseudo-arclength continuation of the 4D tangential system
  traces the curve, fits $C^1$ paired cubic UV curves on the original supports,
  clips to `FreeTrimRegion`, and certifies uniqueness in a tubular neighborhood
  via $3\times 3$ interval ridge-IFT + strict transverse Monge convexity.
- **Typed unresolved reporting (`IncompleteUnresolved`)**: boxes where both
  first and second relative jets degenerate (such as 4th-order osculating flat
  contact), singularities lying on trim boundaries, or boxes remaining when
  `max_box_depth` / `box_budget` is reached are never silently dropped or merged
  into a completeness claim; they return `IncompleteUnresolved` with typed
  `UnresolvedSsiBox` diagnostics (`HigherOrderOrCoincident`,
  `TrimBoundarySingularity`, `MaxDepthReached`, `BudgetExhausted`).

## Preliminary measured evidence (`tests/certified_trimmed_ssi.rs`)

Fixtures use genuinely doubly-curved rational multi-span surfaces under a
projective map with non-unit weights on independent native `[u, v]` domains, so
the unprojected implicit equation is an independent analytic reference.

> **Toolchain / reference status (preliminary local evidence)**: Measurements
> below were recorded locally on Linux `rustc 1.100.0` (`cargo test --release
> --test certified_trimmed_ssi`). Pinned `rustc 1.101.0` and local OCCT
> (`OCP`/`OCC`) are unavailable in this sandbox; independent verification on
> pinned Rust 1.101 and OCCT is deferred to the verification harness.

| Fixture | Completeness status | Branches / singularities | Stations | Max world lift gap | Max implicit reference residual | Max whole-span bound | 4D boxes (`checked / sep / trim / expl / core / unres`) |
|---|---|---|---:|---:|---:|---:|---:|
| Disconnected single-cell + multi-cell loops + hole trim | `CertifiedTransverseComplete` | 2 closed loops / 0 | 5,016 | 7.603e-9 mm | 8.898e-9 | 8.924e-9 mm | `6336 / 2787 / 54 / 357 / 0 / 0` |
| Disconnected loops + curved circular outer trim slice | `CertifiedTransverseComplete` | 1 closed + 1 clipped open / 0 | 3,498 | 7.332e-9 mm | 8.401e-9 | 8.601e-9 mm | `4444 / 1867 / 132 / 253 / 0 / 0` |
| Multi-span $C^0$ double-knot crease + $C^1$ smooth knot | `CertifiedTransverseComplete` | 1 clipped open (`Crease` + `Smooth`) / 0 | 462 | 4.111e-10 mm | 4.790e-10 | 1.020e-9 mm | `736 / 294 / 17 / 65 / 0 / 0` |
| Isolated elliptic tangency ($\delta = 0$) | `CertifiedModuloClassifiedSingularities` | 0 / 1 `IsolatedTangency` ($\det H_{\text{rel}} = 12.92\text{ mm}^{-2}$) | — | 1.048e-16 mm | — | 0.0 mm | `2746 / 1366 / 0 / 0 / 15 / 0` |
| Adversarial near-miss ($\delta = +10^{-4}\text{ mm}$) | `CertifiedNoIntersection` ($\ge 4.542\times 10^{-7}\text{ mm}$) | 0 / 0 | — | — | — | 0.0 mm | `2436 / 1226 / 0 / 0 / 0 / 0` |
| Adversarial micro-penetration ($\delta = -10^{-4}\text{ mm}$) | `CertifiedTransverseComplete` | 1 micro-loop / 0 | 748 | 1.782e-8 mm | 2.097e-8 | 2.011e-8 mm | `3414 / 1625 / 0 / 90 / 0 / 0` |
| Hyperbolic saddle branch point + 4 trimmed crossing legs | `CertifiedModuloClassifiedSingularities` | 4 open legs / 1 `BranchPoint` | 638 | 8.387e-16 mm | 5.412e-16 | 5.775e-10 mm | `6004 / 2537 / 99 / 338 / 36 / 0` |
| Curved parabolic rank-1 tangential curve (deg $4\times 2$) | `CertifiedModuloClassifiedSingularities` | 1 `Tangential` / 1 `TangentialCurve` | 209 | 1.019e-14 mm | 1.263e-8 | 1.279e-9 mm | `20193 / 8343 / 303 / 0 / 1451 / 0` |
| Scale invariance (`0.05` / `1.0` / `2000.0` mm) | `CertifiedTransverseComplete` | 1 closed loop each / 0 | 880–1,430 | $\le 4.5\times 10^{-8}\times s$ | $\le 1.03\times 10^{-7}\times s$ | $\le 1.01\times 10^{-7}\times s$ | `2494–2880` (`unres = 0`) |
| Quartic flat contact $(x-\tfrac12)^4 + (y-\tfrac12)^4 = 0$ | `IncompleteUnresolved` | `HigherOrderOrCoincident` | — | — | — | — | `unres > 0` (honest refusal) |

## Explicit limits

- Surface degrees 1 to 6 per axis, strictly positive weights, and at most 128
  non-degenerate native knot cells per support (matching `pcurves` and
  `multicell` bounds).
- Clipped branches passed through `trim::clip_paired_branch` inherit
  `trim::partition`'s 256-segment per-branch cap.
- `CertifiedModuloClassifiedSingularities` certifies global branch completeness
  outside Krawczyk/Monge-verified `IsolatedTangency`, `BranchPoint`, and
  transverse-convex `TangentialCurve` cores; higher-order osculating contacts
  ($\det H_{\text{rel}} = 0$ with vanishing transverse relative curvature),
  surface self-singularities, overlapping/coincident patches, and singularities
  on trim boundaries remain honestly typed `IncompleteUnresolved`.
- Solid face arrangement across crossing saddle legs and Boolean shell sewing
  remain downstream stages (`J08`–`J10`).
