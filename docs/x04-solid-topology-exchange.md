# X0.4cs–db — solid topology and native exchange batch
Ten related improvements, preserving the orthogonal Boolean contract and
existing APIs. No production changes or claims of general B-rep/STEP.

1. Remove redundant grid cuts by exact occupancy equivalence, preserving shape.
2. Canonicalize empty results and remove unoccupied exterior grid margins.
3. Exact occupied bounding box, not the historical cutter extent.
4. Volume centroid in mm using local-coordinate weighted cell integrals.
5. Deterministic indexed boundary vertices and quad loops (no snapping).
6. Explicit paired oriented edge uses and adjacent face IDs.
7. Per-shell Euler characteristic and genus from closed conforming topology.
8. Signed shell volume (outer versus cavity), cross-check total cell volume.
9. Versioned bounded little-endian WXOS native solid exchange, exact round-trip.
10. Strict rejection of malformed, oversized, invalid or nonmanifold exchange.

Test-first one regression batch; separate native benchmark for canonical
compaction, boundary topology, mass and exchange. IDs are deterministic
within a snapshot, not persistent across edits. WXOS is a research format
and does not replace the STEP acceptance gate. 20:00 IST owner deadline.
