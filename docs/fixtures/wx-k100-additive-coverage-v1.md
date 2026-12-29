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

## Optional native-only B39 stability subset

The default additive B35-only report stays unchanged. Pass
--include-stability to ingest the exact recorded B39 release evidence
(WXPANEL-STABILITY-V1) from final exact checkpoint
0f67c4f9306c5a0d1094fd4ef6ed159c79dbedc0. The readback validates
the report SHA256 and three source/report Git blob identities,
transformation-body/generator source hashes, recreates exact generated
harness bytes from frozen B37 geometry, verifies the same original
fixture hash and exact transformation parameters, and checks all 20
unique fixture/variant dispositions, metrics and per-variant coefficient
fingerprints. Five original repeats remain bitwise equal. Sixteen
accepted variants and four typed InvalidInput negative cases remain
separate native stability evidence; perturbed inputs do not enter B38
matched timing/interchange. Drift and jet criteria retain their actual
variant-specific limits and absolute values. No independent competing
provider result, no generalized stability proof, no comparative score.
