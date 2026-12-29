# G44: Extraordinary source-limit evaluator and complete native sector network

The earlier `approximate_extraordinary_central_fan` emits only the tiny central cap. It remains unchanged. This increment provides distinct source-derived functions that produce the surrounding actual native regular surfaces, join them to a source-derived cubic central approximation, and retain original chart and edge correspondence. No benchmark criteria or scores are changed.

## Native source-limit APIs

- `evaluate_extraordinary_source`: exact mathematical regular cardinal limit and first/second derivatives in the **original sector chart** `[0,2]^2`. For a point in the central extraordinary original face, refine the actual source until a noncentral regular child contains the station, carrying its exact dyadic original chart. Independently evaluate the interval source cardinal basis/derivative basis against the actual refined source controls, compare with the native clamped cubic NURBS representation, and report quantitative position and first/second jet enclosures. The actual extraordinary vertex has an outward source limit **position only**; a regular parameter derivative is not claimed. Unsupported outer source chart or exhausted caller refinement budget refuses.
- `evaluate_extraordinary_source_fixed_boundary`: explicitly chooses midpoint boundary edges, 1–6–1/8 boundary vertices, and fixed outer sector corners. It additionally admits all original outer source charts up to `[0,3]^2`. Reflected affine ghost controls represent the exact regular open limit (see predecessor G44 boundary proof). Across shared rays the original identity transform is applied before physical boundary reflection. This policy is not silently assumed by the inner-only API.

## Complete native open patch networks

- `convert_extraordinary_central_network`: exact mathematical coverage of every original central face `[0,1]^2`, partitioned into three regular children at each actual source subdivision depth and one cubic approximate central cap. Surrounding eight source cage faces explicitly unconverted.
- `convert_extraordinary_admissible_fan`: complete `[0,2]^2` per sector, i.e. central face network plus the three original adjacent regular root faces. Five outer cage faces explicitly unconverted where no physical boundary policy is supplied.
- `convert_extraordinary_complete_fixed_boundary_fan`: with the **explicit fixed-corner physical boundary policy**, convert all nine original faces per sector, including all outer root faces and fixed corners. No original source face is omitted. The result is a complete original *open native patch network*, not a sewn closed B-rep, not arbitrary extraordinary topology, and not exact extraordinary G1/G2.

All regular subfaces contain four ordinary source valence-four interior corners or admitted regular boundary corners. Their actual native bicubic poles follow the exact tensor cardinal basis transform applied to original interval-subdivided controls. A max difference between the true interval control point and stored native binary64 control point bounds the entire regular patch source position discrepancy by convexity. No fit or tessellation feeds the exact regular region.

The cubic central cap uses the actual adjacent exact ring curves for its outer edges; canonical original limit vertex intervals give shared radial edges and corners. A Coons tensor construction fills its interior. The earlier convex source support-cage proof bounds all original source central points. Enclose both interval source support cage and all stored cubic cap poles in a common outward bounding box; its diameter bounds positional error across the entire central approximate patch. Every admitted native patch independently proves positive normal projection from all derivative Bernstein cross control pairs.

## Topology, continuity and source correspondence

Each patch records exact original sector, original source face ID, exact dyadic original UV rectangle, native surface, exact-regular or approximate-center kind and whole-domain positional bound. Integer dyadic rectangle area and pairwise nonoverlap prove complete tiling of the selected original chart. Every edge is grouped by exact original sector/fixed chart coordinate or the original ID-stitched shared ray. Split each edge at all incident interval endpoints; explicitly pair every internal/T-junction segment with opposite face-side use. Only the requested outer domain may contain one-use boundary segments, and those retain actual original source edge vertex IDs. Original root edge IDs also persist on interior segments exactly aligned with original source edges. No position welding or pretending a T-junction is a full equal-span seam.

Each incident native cubic edge polynomial is restricted with outward interval de Casteljau to its common original dyadic interval. Difference of all four corresponding cubic coefficients bounds the entire seam positional gap. Reject above the existing 1e−8 mm native position gate. To bound normal-angle disagreement on the *entire* restricted seam, use both sides' derivative Bernstein cross-pair control vectors and interval convex cones; subdivide original seam interval dyadically as needed to avoid a misleading wide cone on highly curved but nearby normals. This is a conservative normal angle upper bound, not exact G1/G2 or source-normal-angle error. The caller's unchanged specified tolerance must pass. The numerically represented network is position/angle bounded, not forcibly welded or topologically closed as a solid.

For physical boundary policy, independent complete source refinement directly applies the actual midpoint, 1–6–1/8 and fixed corner masks (without reflected extension), then independent boundary/corner/regular/extraordinary vertex limit masks. Three actual full source subdivision levels compare every original chart's 625 dyadic source vertices per sector against the appropriate emitted native patch. Near-center cap error is independently tested offgrid against the original-source exact evaluator, not just the dyadic checks. Folded/uncertified patches, invalid topology/identities, out-of-policy charts, exhausted position/angle/custom refinement limits refuse rather than produce unsupported geometry.

Reproduce with pinned Rust 1.101.0:

```
cargo test --release --test native_extraordinary_subd --test native_subd_conversion -- --nocapture
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
```

Full hosted geometry gate is required before promotion. This is a bounded original structured fan with one extraordinary interior vertex, not a general unrestricted SubD conversion or complete arbitrary industrial surface network. No unseen original topology is assumed; the complete physical outer boundary requires the explicitly requested policy.

## Verified actual native evidence

Pinned Rust 1.101.0 final optimized exact module harness linked to the compiled accepted candidate-20 native library: **10/10 GREEN** in 10.88s, including predecessor tests, true source center mask and invariance, independent original chart source evaluation, all four admissible original inner faces and all nine explicit fixed-boundary original faces. Strict direct Clippy `-D warnings` and Rustfmt GREEN. Full repository hosted geometry is separate.

Original source-limit evaluator: 45 off-grid original stations across all five sectors and regular/extraordinary source regions, upper interval source-to-native positional residual 1.919862936138e−13 mm, first/second jet residual upper 2.100226372544e−8 in original native chart. Actual extraordinary vertex position only, near-center budget and unspecified outer support face refusal also exercised.

### Complete admissible inner fan `[0,2]^2`

| Valence | Native patches | Paired entire seam segments | Source deviation upper mm | Seam position coefficient upper mm | Seam angle upper ° | Independent exact-source offgrid stations | Observed source upper mm |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 84 | 186 | 0.04966564260139 | 2.730336161416e−14 | 4.920019620747 | 756 | 0.0003179893433282 |
| 5 | 185 | 415 | 0.07695265048311 | 3.860256791928e−14 | 4.975676653814 | 1665 | 0.0004006098183708 |
| 6 | 240 | 540 | 0.07692239922595 | 3.769268483808e−14 | 4.884898093174 | 2160 | 0.0006904623768587 |

### Complete original fixed-boundary fan `[0,3]^2`, no original face omitted

| Valence | All original faces | Native patches | Paired seam segments | Physical outer source edges | Complete independently subdivided source limit stations | Station deviation upper mm | Physical boundary independent offgrid upper mm |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 27 | 99 | 213 | 18 | 1875 | 9.755417961618e−14 | 4.330851235831e−13 |
| 5 | 45 | 210 | 460 | 30 | 3125 | 1.495624947253e−13 | 6.939442065976e−13 |
| 6 | 54 | 270 | 594 | 36 | 3750 | 1.592095430763e−13 | 7.434430069844e−13 |

Complete network whole-domain position and all-seam position/angle maxima equal the corresponding inner table bounds. Central cap source parameter sizes remain [0,2^-8], [0,2^-11], [0,2^-12] respectively; regular ring/root/physical boundary patches cover **the entire rest** of each original chart. All original face IDs present, no original faces omitted, exact integer dyadic tiling checked in kernel, topology-paired transition segments and original physical root-edge IDs retained. Actual complete source dyadic station evidence is not substituted for the conservative central-cap entire-domain cage bound; most dyadic stations fall in exact regions. Source tolerances 0.1 mm and 5° above are caller test targets, not a new benchmark criterion. Exact G1/G2 at approximate cap joins and arbitrary extraordinary topology remain unclaimed.
