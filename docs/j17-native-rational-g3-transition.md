# Native rational G3 transition (bounded J17 slice)

For two original clamped rational tensor-product surfaces with the same
native along-edge U axis, left VMax and right VMin, build a septic
homogeneous Hermite bridge. The shared U basis must be C3 across interior
knots, degree at most six. Positive explicit native transverse scales
map each original V chart to bridge [0,1]. No source refitting, independent
denominator jets retained.

If H is a homogeneous source edge jet in bridge units, the first four
septic control rows are
H0 + i H1/7 + i(i-1) H2/84 + i(i-1)(i-2) H3/1260, i=0..3.
At the opposite endpoint the terms of odd derivative order have the
opposite sign. The quotient recurrence then preserves Euclidean
third-order mixed jets by the affine chain rule. This proves compatibility
of the construction in exact arithmetic on the admitted basis, rather
than asserting arbitrary geometric continuity from a set of samples.

The ordinary degree-six normal guard stays unchanged; a dedicated
degree-seven internal path applies the same coefficient-cone proof and
per-cell/aggregate budgets to the septic patch. For degree p=4, q=7,
each knot cell uses 8*15*9*14=15120 derivative coefficient pairs;
two cells use 30240 pairs, below the original 262144 limit.
Every admitted cell retains a sufficient positive projected-normal bound.
Actual original source and bridge jets are independently evaluated in
native coordinates and compared in world space: position <=1e-8 mm,
normal <=0.1 degrees, shape operator <=1e-7/mm and covariant curvature
variation <=1e-8/mm². Incompatible bases, infeasible weights,
degenerate normal or unsupported scales refuse without editing either
source. Exact source snapshots bind the result.

Scope: aligned original untrimmed opposite edges with compatible spline
bases, positive affine scales. No complete arbitrary trim, guide,
corner or global injectivity certificate and no claim of aesthetic
Class-A fairness, commercial parity or score change.

## Verified fixtures (Rust 1.101.0)

- Two nonstationary, nonproportional positive rational inputs; quartic
  two-span native U [-2,4], cubic transverse charts [-3,-1] and [7,10];
  affine scales 2 and 3. The original curvature gradient is nonzero
  (0.0682375968/mm² sampled).
- 402 independent original evaluation stations, maximum position
  1.790181e-15 mm, normal 5.853458e-14 degrees, shape residual
  4.121894e-15/mm, covariant curvature-gradient residual
  9.574593e-15/mm², mixed third-order chain-jet residual
  1.217101e-12 in native derivative units. Local coefficient
  projection bound 0.0461695093, all 30240 coefficient pairs accounted.
- Both original U charts reversed with reversed normal direction:
  242 stations, maximum covariant curvature-gradient gap 1.043743e-14/mm².
  This is not independently reversed U correspondence between the sources.
- Source snapshots retained; invalid scales/direction, swapped sources,
  incompatible axis, insufficient C3 knot basis, infeasible denominator
  extrapolation and collapsed rank refused.
- Red E0432 unresolved module observed before implementation. Final 3/3
  focused native tests and 31 retained tests passed. Pinned strict focused
  Clippy, rustfmt check and diff check passed. Remote exact CI required.
