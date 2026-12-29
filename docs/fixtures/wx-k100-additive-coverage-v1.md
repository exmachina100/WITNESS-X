# B40a — separate selected interchange coverage

Run:

    python3 tools/wx_k100_additive_coverage.py --output /tmp/wx-k100-additive
    python3 -m unittest discover -s tests -p test_wx_k100_additive_coverage.py -v

The original B40 source, default behavior and published coverage JSON/CSV
remain unchanged. The additive report recomputes the original aggregate
and requires its published JSON bytes to match exactly (32 records,
four matched B36 observations, official score and rank null). It
generates a different JSON/CSV with additional selected source evidence.

B35 is the actual independent OCCT 7.8.1.1 STEP readback of native fused,
blended and directional-thickness solids. It reads the recorded summary
and original reference document by their pinned SHA256 hashes, validates
historical source commit, workflow run/job, and both reader/exporter
Git source blobs, then rechecks recorded aggregate gap and diagnostics.
Ten out of ten actual closed solids were accepted (2,808 original-face
stations); the published aggregate contains no per-case inventory or
individual analytic volume denominators. Consequently B40a records one
aggregate observation, with reported file count and accepted count.
Do not invent ten per-case IDs, infer new relative-volume measurements,
or imply the source raw artifact was independently ingested. The pinned
reader enforced the closed valid topology/inventory and relative-volume
criterion; the aggregate's absolute volume error and interval
exceedance remain reported observations with no invented threshold.

Selected interoperability, topology and mathematical-accuracy coverage
appear separately from the original B40 per-requirement/provider counts.
This is independent readback of native exported geometry, not an OCCT
modeling-operation match, not comparable timing, not arbitrary STEP
assembly or PMI coverage, and not a complete normative suite. Neither
official numeric score nor rank is computed.
