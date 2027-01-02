# Exact regularized eccentric through-cylinder Difference

The existing APIs remain unchanged. A new private, bounded Difference
dispatch in `boolean_shells_regularized` accepts only the existing exact
native six-face +Z cylinders. Infer a candidate from cap corner coordinates;
require exact full region/weight/knot/pcurve/orientation equality against
the canonical native builder and a complete one-to-one face, edge and
directed vertex mapping. This is not a sampled fit. Actual source face IDs
are retained with unchanged lateral supports and original stock supports;
tool sides reverse and only stock caps are retrimmed.

Require the original positive measure/paired-lift checks, exact equal
axial range and the existing specialized native eccentric-through
certificate's strict conservative L1 containment with its unchanged
8*tolerance margin. Certified output is one closed positive shell,
F10/E24/V16, ring-adjusted Euler 0, genus 1. If exact recognition/certificate
fails, the pre-existing regularized strict path still governs. No generic
fallback to the more permissive flush API, no tolerant snapping, no
general curved Boolean or arbitrary parameterization claim. No tilted,
partial-height, overlapping or multi-hole acceptance is inferred here.

Fixtures: exact frozen G18 coordinates stock R2 center(0,0), tool R1
center(.5,0), z[0,3]; translated stock R3 center(3,-2), tool R1.25
center(3.5,-2.25), z[-1,4], source labels/order reindexed. Caller tolerance
1e-7 mm. Native tests retain source identities, support/orientation,
original cap outer and reverse tool loops, paired lift bounds, true
volume/area/centroid, original unchanged inputs and native classifications
on the proved axial product. Original strict, tangent, inward and truly
sewn folded chart refusals are explicit; original regularized and flush
regressions run separately. The fixture emits actual native rim stations,
classifications and two actual STEP exports per case.

The independent OCP 7.8.1.1 post1/NumPy2.2.6 reference uses actual direct
cylinder cut, actual native STEP readback, closed solid validation,
ring-adjusted topology, true area/volume/centroid, native sample locations
and independent classification. Native STEP F10/E24/V16 versus direct
OCCT F4/E6/V4 retains the same genus-one topology (different partition).
The actual sampled bidirectional rim witnesses are distances between
two evaluated edge points (upper witnesses at the evaluated station, not
a global Hausdorff certificate). Native whole paired lifts are separately
certified. Direct native and strict opt-in STEP use 1e-8 mm rim acceptance.
The legacy `export_edited_solid` contract still uses 1e-6 mm; its reverse
3D edge diagnostic need not meet 1e-8 and is explicitly reported separately.
Existing additive `export_edited_shell_with_tolerance(shell,1e-8)` provides
the stricter result without altering legacy tolerances or APIs. No
benchmark criteria, score or frozen fixture are edited.

Reproduce using pinned Rust1.101.0 checked release and exact OCP version:

```sh
export WX_REGULARIZED_ECCENTRIC_EVIDENCE=/tmp/wx-eccentric
export RUSTFLAGS='-C debug-assertions=yes -C overflow-checks=yes'
cargo +1.101.0 test --release --test regularized_eccentric_through --test regularized_shell_contacts --test flush_contact_evidence --test native_eccentric_cylinder_boolean -- --nocapture
python tools/occt_regularized_eccentric_through.py /tmp/wx-eccentric
cargo +1.101.0 clippy --release --test regularized_eccentric_through --test regularized_shell_contacts --test flush_contact_evidence --test native_eccentric_cylinder_boolean -- -D warnings
cargo +1.101.0 fmt --all -- --check
```

Focused proof is not full cumulative CI, adapters, real WASM or score
acceptance. These are independently required.
