# Witness 3D interface inventory (read-only, 2026-12-25)
Reviewed selected files from exmachina100/Witness-3D main, not a complete audit or executable test. AGENTS.md lookup returned 404. No source files copied.

| Source | Observed | Adaptation |
|---|---|---|
| [Cargo.toml](https://github.com/exmachina100/Witness-3D/blob/main/Cargo.toml) (87b74c2ac56e3b0e0cb0698e759bd622d54eb66b) | workspace, OCCT patches | independent crate; no OCCT link |
| [Kernel Cargo.toml](https://github.com/exmachina100/Witness-3D/blob/main/crates/w3d-kernel/Cargo.toml) (2307c3125ac565be67a94d37e0a2b58da94f1916) | default occt feature | do not replace backend now |
| [Kernel lib.rs](https://github.com/exmachina100/Witness-3D/blob/main/crates/w3d-kernel/src/lib.rs) | Kernel trait, associated Solid; BsplinePatch degrees, repeated knots, poles [v][u], optional UVs | map row/column, knots, weights and orientation; do not assume weights exposed |
| [document.rs](https://github.com/exmachina100/Witness-3D/blob/main/crates/w3d-kernel/src/document.rs) (ec272c06a92bba10498d381cf1985a2ba26fa498) | mm, stable refs u64 (split may share ref), immutable snapshots and undo, tolerance 1e-7 | body + face ref + revision + subentity identity; reject ambiguity |
| [docs/mcp.md](https://github.com/exmachina100/Witness-3D/blob/main/docs/mcp.md) (e6171f2607e0164263f832c6dee42c8aa9957879) | x right, y back, z up; attached/headless; preview keep/discard; batch dry run | propose/inspect/commit, no bypass approval or invented method |
| [README.md](https://github.com/exmachina100/Witness-3D/blob/main/README.md) (6c10d4b0445132ae58533030e46e1c022bbacd72) | Class-A Fit, Seam Solver, G3 Blend, zebra, curvature, web/desktop | reuse view/analysis only after verifying implementation |

Future adapter v0 (proposed): input schema version, revision, body ID, unambiguous persistent face identity, surface degrees/knots/poles/weights/trim loops/orientation/units, protected features, desired edit. Output proposal ID, base revision, candidates, residuals, warnings, unsupported features. Commit validates revision, identity, permissions and hard constraints; single undo step; no change on failure. Reject ambiguous split refs, unknown weights, unsupported trims or mismatched units. Preview and commit use same geometry. Do not expose a shadow document to AI. X0.5 integration not done.
