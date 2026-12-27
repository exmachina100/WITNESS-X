# X0.4 — Selected STEP face and shell exchange

## Decision

Use the validated source entity graph for an immutable, geometry-only export.
Rebuilding faces from sampled edges could change the original pcurves, domains,
weights and knot vectors. Retaining source IDs also preserves shared edge and
support identity across a selection. The native geometry validators admit
each selected root before serialization.

```rust
use witness_x::step::{StepError, StepFile};

fn selected_shell(source: &str, shell: u64) -> Result<String, StepError> {
    let file = StepFile::parse(source)?;
    let selection = file.export_selection(&[shell])?;
    Ok(selection.text)
}
```

Select one to 128 distinct ADVANCED_FACE, OPEN_SHELL or CLOSED_SHELL IDs.
The existing native planar, NURBS and mixed shell admission limits apply.
The exporter follows forward references, including associations to other
supports, and retains global unit and uncertainty contexts. It reports sorted
roots, included IDs and omitted IDs. Check the omission inventory when
reverse references such as styles and product structure matter. Header
provenance is replaced with fixed values. The parsed schema name is retained.

The output fits the same 16 MiB input ceiling. The writer reparses the entire
result and checks the schema, unit scale, uncertainty and complete ordered
record sequence before returning. The selection cannot commit partial output.
Byte stability applies to repeated export of canonical output. Input whitespace,
comments and numeric spelling may change.

## Acceptance cases

The forty entries below map to Rust tests in
`tests/step_rational_pcurves.rs`. EXCHANGE-008 in
`docs/wx-k100-protocol.md` defines the timed release workload.

### Face and shell geometry

1. `selection_open_shell`
2. `selection_planar_face`
3. `selection_curved_face`
4. `selection_shared_pcurves`
5. `selection_rational_weights`
6. `selection_reversed_coedge`
7. `selection_seam_jets`
8. `selection_closed_box`
9. `selection_no_solid_promotion`
10. `selection_boundary_cycles`
11. `selection_trim_hole`
12. `selection_trim_arc_identity`
13. `selection_trim_derivatives`
14. `selection_reversed_normal`
15. `selection_original_support`

### Selection and record integrity

16. `selection_ordered_roots`
17. `selection_order_independence`
18. `selection_shared_record_deduplication`
19. `selection_overlapping_roots`
20. `selection_unrelated_cycle_excluded`
21. `selection_omission_inventory`
22. `selection_included_inventory`
23. `selection_fixed_point`
24. `selection_quote_escaping`
25. `selection_source_header_removed`

### Units and schema

26. `selection_units`
27. `selection_uncertainty`
28. `selection_schema_242`
29. `selection_schema_203`
30. `selection_schema_214`
31. `selection_schema_qualifier`

### Invalid selections and atomic failure

32. `selection_reject_empty`
33. `selection_reject_duplicate_root`
34. `selection_reject_unknown_id`
35. `selection_reject_non_geometry`
36. `selection_root_budget`
37. `selection_reject_cyclic_root`
38. `selection_reject_false_closure`
39. `selection_reject_ambiguous_units`
40. `selection_atomic_rejection`

## Limits

This API re-emits imported geometry. Edited supports require fresh trim
correspondence and topology checks before export. A closed shell can still
self-intersect or enclose zero volume. Embedded solid reconstruction remains
a separate gate. AP203 and AP214 tests cover schema preservation on synthetic
input. Product conformance, downstream CAD acceptance and performance against
other kernels remain untested.
