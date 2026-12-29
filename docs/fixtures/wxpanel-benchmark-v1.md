# B38 — matched WXPANEL-V1 correctness and measurement runner

The runner is a measurement harness, not a replacement score or a new
commercial-kernel comparison. It executes the exact frozen B37 fixture
IDs independently, without changing geometry, acceptance thresholds,
source curves, native domains or expected refusals.

## Native benchmark

On Linux with the selected pinned Rust toolchain:

    cargo build --release --example wx_k100_panel_fixture_matrix
    python3 tools/wxpanel_benchmark.py --native-binary target/release/examples/wx_k100_panel_fixture_matrix --native-version "$(git rev-parse HEAD)" --profile release --warmups 3 --trials 10 --output /tmp/wxpanel-v1-run

The Rust executable also accepts --fixture WXPANEL-V1-P001 (or another
exact ID). Unknown IDs return exit 2. The unfiltered mode still executes
the entire frozen matrix. Failed geometry, invalid fixtures, missing
metrics, process errors and unsupported runtime are not quietly counted
as measurements.

Each measured trial launches an isolated fresh process. Monotonic
perf_counter_ns measures wall-clock including launch, native fixture
construction/operation, validation and output. Linux posix_spawn launches the process and wait4 returns the exact
isolated child's kernel-reported peak resident set size (ru_maxrss in
KiB), not cumulative child usage. The executable hash is streamed to
avoid retaining a large binary in the launcher. Peak is process scope
(including launch), not an allocator-only kernel metric.
A process-scoped alarm enforces timeout. Optionally use
--rss-method gnu-time for GNU time -f %M; methods are separately recorded
and are not interchangeable. Compilation is outside timed trials.
If the executable or chosen RSS backend is unavailable, record
unavailability rather than infer memory. Warmups are not counted.
Summary reports median and nearest-rank p95 wall milliseconds, maximum
peak RSS across measured trials; a failed/inconsistent series is not
summarized as a successful timing. Record OS, architecture, CPU, logical
and affinity CPU count, Rust version, Python and RSS backend/version,
declared build profile, binary SHA256 and environment fingerprint.
Debug measurements are labeled debug and are not interchangeable with
release measurements.

## Exact interchange

trials.csv is the strict ordered schema (see FIELDS in the runner).
For each independent external provider and trial, supply an external
CSV with exactly this header and evidence=external_csv. The provider
must execute the same normative geometry in docs/fixtures/wxpanel-v1.md
and exact fixture roster in wxpanel-v1.csv. The geometry/roster hash also
covers the frozen Rust geometry-producing source before fn main(), excluding
the command-line wrapper. The geometry hash and per-ID acceptance schema hash are emitted in summary.json. This hash
does not depend on the external provider or benchmark timing. Every
measured row must preserve the expected/observed accept/refuse, native
fixture ID, validity, positive independent station count, identical
metric names/units/limits, all actual measured values under limits,
positive wall_ns and peak_rss_kib, provider version and environment,
toolchain, profile, measurement method, and artifact/environment SHA256.
Metrics JSON is an object keyed by frozen metric name, each with exactly
unit, value, limit. No NaN, Infinity, duplicate metrics or duplicate
provider/fixture/trial. An unmatched hash or tolerance is an error, not
a new comparative result. External CSV measurements are attestations
from those providers; the runner does not claim to independently verify
their geometry or runtime.

Unsupported/unavailable rows use trial=0 and an explicit reason with
no timings or metric values. Failed executions retain reason and no
invented successful measurements. The existing repository OCCT
graph-lens/slab/reference scripts are not equivalent WXPANEL-V1 panel
solvers, so their absence is marked unsupported, not given a score.
Parasolid and xNURBS are marked unavailable unless authorized matched
external data is supplied. Missing fixture rows from imported providers
are also explicit unavailable.

No ranking is emitted. Different hardware, profile, measurement method,
unmatched inputs or thresholds, or incomplete/unsupported providers
must not be compared. Even a matched external CSV remains independently
attested evidence, not an assertion of commercial parity. Only the
local subprocess rows are measured by this harness.

## Validation

    python3 -m unittest discover -s tests -p test_wxpanel_benchmark.py -v

The unit tests validate malformed/mismatched/duplicate CSV and metric
records, percentile aggregation and mixed-provenance refusal. Their
synthetic data are never benchmark output.
