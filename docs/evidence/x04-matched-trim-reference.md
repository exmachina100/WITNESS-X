# B36 matched original trimmed multi-arc reference (source checkpoint)

Status: **UNEXECUTED**. The cloud executor was lost before this comparator could be run. No new native or OCCT result, parity or validity claim is made here.

Use the checked-in original closed trim fixtures from accepted 8bbb156. They describe the same bilinear nonplanar retained support, four original quadratic pcurves on the hole, exact degree-four original closed spatial curve and forward/reversed correspondence. Two negative requests displace the world curve by 0.001 mm or reverse one correspondence incorrectly. A geometrically inconsistent source is refused at preflight, not described as an OCCT algorithm refusal.

Run in a writable executor with Rust and separately installed OCP 7.8.1.1 and NumPy:
    
    cargo build --locked --manifest-path crates/witness-x-surfacing-adapter/Cargo.toml --example matched_trim_native
    python tools/occt_matched_trim_reference.py --native-executable crates/witness-x-surfacing-adapter/target/debug/examples/matched_trim_native --output /tmp/matched-trim-metrics.json

The comparator attempts actual OCCT BRepOffsetAPI_MakeFilling with explicitly selected retained original face and exact original pcurves/3D curves under separate G1 and G2 constraint orders and identical 3D tolerances. Native closed-trim G2 geometry is reconstructed independently in OCP. Actual output edge-to-original arc correspondence, support D2 world shape tensors, gap, angle and shape error are sampled with endpoints (65 per arc); BRep validity and native sewn skin are recorded. Closest points are on actual output edges and their output pcurves, not merely projected onto untrimmed support. Occt self-report is separate from independent residuals. Ambiguous correspondence is classified unmeasured. This compares one bounded fixture family, not general kernel or Parasolid parity.
