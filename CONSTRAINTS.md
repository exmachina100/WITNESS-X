# Mandatory gates
- Pure Rust native geometry; no OCCT/Parasolid dependency in the experimental crate. No unsafe Rust. No third-party dependencies for X0.1–2.
- Reject nonfinite/out-of-range inputs, singular surface normals, unacceptable residuals and stale revisions. Commit only validated proposals; no partial mutation.
- Fixture: 5 equal-width, same-direction bicubic patches in mm. Max seam position residual 1e-8 mm, max parametric derivative mismatch through total order 3 1e-7 in normalized local parameters (not general G3). Max sampled perimeter movement 1e-8 mm. Target crown delta residual <=1e-8 mm. Sample 21 points per seam and boundary; analytic polynomial identity under fixture assumptions; sampling is not general certification.
- Rust checks: cargo fmt --check; cargo clippy --all-targets -- -D warnings; cargo test --all-targets. CI required before integration. Python standard-library reference tests are supplemental and never substitute for Rust tests.
- Preserve stable identifiers and explicit coordinate/domain mapping in future adapters. Never claim general topology, trimming, G3 certification, STEP export, speed or arbitrary NURBS support from the limited fixture.
