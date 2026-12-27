# X0.4 STEP batch 16 — curved shells

Call StepFile::curved_shell(shell_id) on an OPEN_SHELL or CLOSED_SHELL. The returned CurvedShellReport lists face IDs, vertex and edge counts, paired and free edge IDs, ordered boundary loops and the maximum sampled seam gap in mm. Lists of IDs are sorted. Each loop follows effective face traversal from its smallest source edge ID. Member order does not change the report.

## Admission

- Accept 1–256 unique ADVANCED_FACE members and at most 4096 total edge uses. Each member must pass the existing trimmed NURBS face validator. Preserve STEP identities and native parameters.
- Pair edges by shared source ID. Require distinct supports and opposite traversal. Reuse the two pcurve-to-world checks at 1e-9 mm each and the 21-point positional diagnostic at 2e-9 mm. A face without a paired edge has no measured seam gap.
- Require a single connected face graph via paired edges. At every vertex, connect incoming and outgoing edge IDs for each incident corner. A single cycle forms an interior link. A single path forms a boundary link. Branches, disjoint fans and pinches fail.
- Trace every free edge once. An open shell needs at least one cycle of free edges. A closed shell allows none.

## Reproduction

Run cargo test --test step_curved_shell, cargo test --test step_nonlinear_crossing shell_ and cargo test --lib step::shell. The 32 shell cases, four nonlinear cases and four vertex-link cases use synthetic data. The six-face fixture has a bilinear roof z = 1 + xy in fixture coordinates, eight vertices, twelve paired edges, and no rim. Removing both caps leaves two four-edge rims. A separate rational fixture exercises unequal parameter domains, measured seam gaps, interior damage and trimmed holes.

The report validates incidence and positional correspondence. It does not establish self-intersection freedom, outward orientation, volume, G1–G3 continuity or solid validity. No automatic sewing, healing or solid conversion occurs. Independent STEP round-trip verification remains open.
