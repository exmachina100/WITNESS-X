# Native signed-shell compound Boolean

## App contract

WITNESS 3DX's C39 pin `57db4d3`, report at app ref `0475ce3`,
identified the inability to reuse a closed hollow as an operand: subtracting
a fully enclosed cylinder already yields an outer and a negative inner shell,
but the original Boolean takes a single outward shell per operand.
This candidate is based on C41 `ef0901ab5e8e54c81e68a10bbc7f88c7667526f4`.

Existing `boolean_shells_flush`, `boolean_shells`, `boolean_shells_regularized`,
`ShellBooleanError`, and the old single-shell document preview methods retain
their original signatures, error variants and operation semantics.

New additive native entry points (lengths in mm):

```rust
use witness_x::{
    brep_boolean::NativeBooleanOperation::Difference,
    shell_boolean::{boolean_shells_flush, boolean_solids_flush, NativeSolid,
                    ShellBooleanOptions, SolidShellDocument},
};
// Given original embedded outward native shells outer, inner, tool:
let opts = ShellBooleanOptions::default();
let hollow = boolean_shells_flush(&outer, &inner, Difference, opts)?;
let tool = NativeSolid::from_shell(tool)?;
let edited = boolean_solids_flush(&hollow, &tool, Difference, opts)?;

// Or keep one revision-safe document for subsequent compound edits:
let mut document = SolidShellDocument::from_solid(hollow)?;
let preview = document.preview_solid_flush(&tool, Difference, opts)?;
document.commit(preview)?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

`NativeSolid::from_signed_shells` accepts already sewn, oriented native
boundaries, checks signed nesting, and keeps the original supports, trims and
IDs. A geometrically embedded boundary at even depth is positive (outward);
at odd depth it is negative (inward). Disconnected material components,
cavities, deeper material islands, and empty compound results are supported.
Mass properties sum signed volume and first moments; every shell contributes
positive exposed boundary area. `face_source` gives the immediate operand and
face ID; the new `face_source_shell` disambiguates the immediate input shell
index even where original per-shell face IDs overlap.

New compound-specific errors are in `CompoundBooleanError`; it wraps the
unchanged existing `ShellBooleanError` for geometry failures. No exception or
fake shell is substituted for unresolved geometry.

## Geometry and bounded proof

Each original shell must meet the existing embedded connected shell
precondition; abstract manifold sewing is not by itself an embedding proof.
For each pair, the full outward rational support hulls reject provably separated
AABBs. Otherwise the existing strict face/face discovery, coverage, clipped
branch validation and numerical winding classifier establish the pair
relation, or return a refusal. For pairs of shells in the same operand, this
relation must be disjoint or strictly nested; containment ancestors must form
a linearly ordered transitive forest and their signs alternate. Contact with
uncertain or nontransverse boundaries is not interpreted as separation.

For an uncut boundary, the other compound material membership is the signed
sum of shells containing the boundary (zero or one). Let Boolean output
truth function be `F(A,B)`. Evaluate `F` on both sides of that source
boundary with the other material bit fixed. If the result does not change,
discard it. Otherwise preserve the source geometry, flipping orientation
only when the outside is the result's material side.

For a crossed pair, let `x,y` be geometric interior bits of the two
**positively reoriented** shells. A positive source boundary has local material
bit `x` or `y`, a negative source boundary `!x` or `!y`. Substituting these
bits into Union, Difference or Intersection yields one ordinary pair
operation (including swapped Difference), possibly complemented. The strict
native two-shell arrangement/classification/sewing operator computes the
actual resulting closed surfaces on original geometry. Complement reverses
the orientations of all result shell components. Remap original face/shell
provenance, retain nonintersecting original shells independently and validate
the output signed containment forest and existing volume sanity guard.

The crossing graph is bounded: a source shell may cross at most **one**
opposing shell. Multiple isolated crossing pairs may be processed, but a
single shell crossing both an outer boundary and a cavity must be refused
rather than combined by unsound pairwise subtraction. No compound flush/
coplanar/tangent healing is introduced; both single-shell operands delegate
directly to the unchanged original explicit flush operator. At most 32
shells per input or output and 262,144 relation face pairs are allowed per
operation. The native pair solver's existing budgets and tolerances remain
intact. The winding classification is numerical and inherits the existing
embedding precondition; this does not certify arbitrary self-intersection,
unrestricted hollow solids, scale robustness or industrial parity.

## Native verification

The first test-first C41 run was red on the absent compound interfaces. The
synthetic closed hollow test fixtures are independent of app code and use
exact box/cylinder volume and area expressions, not mesh approximations.
Tests cover:

- An original box-minus-fully-contained circular cylinder reused as a solid.
- Union, Intersection and Difference against solids in material, in a void,
  disconnected, or crossing exactly one existing outer or inward boundary.
- Compound-on-compound operations, including both inward cavities crossing
  transversely, a deeper nested material island and subsequent reuse.
- Empty/disconnected outcomes, signed shell counts, Euler 2/genus 0 on these
  fixtures, all native whole-edge sewing bounds, original source shell and
  face lineage (including orientation flips on retained source faces).
- Wrong sign/depth rejected, a tool crossing exterior plus cavity refused,
  immutable preview, stale proposal refusal, exact undo and redo.
- Exhaustive truth-table test over all three operations, both signs of each
  shell and all four geometric interior combinations.

See `tests/hollow_solid_boolean.rs`. No change to the frozen benchmark suite,
criteria, formal score, app pin, integration or stable main.

Independent same-input OCCT 7.8.1.1 (analytic primitives, no native output
shape imported) matched **24/24** actual positive, inward and disconnected
shell inventories, actual solid counts, closure, validity and mass/area.
Maximum native/OCCT discrepancy was 8.983905841475348e-10 mm³ volume and
2.6949837916845354e-9 mm² area. Maximum native-vs-analytic printed differences
were 8.980000076874717e-10 mm³ and 2.695000000940695e-9 mm². Actual replay is
[independent report](evidence/native-compound-signed-shell-occt.json). Five
native focused tests and the exhaustive signed truth-table unit test passed
on pinned Rust 1.101.0; strict all-target Clippy and rustfmt checks passed.

Reproduce without touching the frozen benchmark:

```sh
cargo test --release --test hollow_solid_boolean -- --nocapture --test-threads=1 > /tmp/native-compound.log
python tools/occt_compound_shell_reference.py /tmp/native-compound.log /tmp/native-compound-occt.json
cargo test --lib shell_boolean::compound::tests::every_signed_pair_truth_table_matches_material_logic
```

A separate `Independent OCCT compound signed-shell Boolean` workflow runs
this evidence once the exact candidate is published. Its local definition
does not stand in for actual remote workflow results.
