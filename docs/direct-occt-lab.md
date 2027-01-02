# Isolated direct OCCT comparison laboratory

The original two measured frozen WX-K100 public fixtures can be reproduced
without a Python binding in either measured child. This directory is
comparison infrastructure only, not a kernel dependency, production
plugin, new criterion, or score. All native files, original examples
and the [original protocol](wx-k100-protocol.md) remain byte-identical
to accepted a70c0dbb5ff923701f8cdd7387c90e7b4722b778.

## Requirements and reproducibility

Linux with sched_setaffinity and wait4, Python 3.12 standard library,
Rust 1.101.0, native C/C++ compiler, and legally available stock OCCT
7.8.1 runtime libraries with the exact versioned library filenames.
The independent C++ source uses public OCCT API headers from official
V7_8_1 bd2a789f15235755ce4d1a3b07379a2e062fdc2e. Download the
official [tag archive](https://codeload.github.com/Open-Cascade-SAS/OCCT/tar.gz/refs/tags/V7_8_1)
separately; its recorded SHA-256 is
7321af48c34dc253bf8aae3f0430e8cb10976961d534d8509e72516978aa82f5.
The runner accepts only this byte-exact archive and extracts header
extensions and official LGPL 2.1/OCCT exception files into the
requested output directory, not OCCT implementation sources into
WITNESS-X. No external library or header is bundled in this repository;
no automatic network/download/install, paid service or Parasolid
access. Runtime dynamic-link provenance is verified against the
explicit stock library directory, requires the exact previously observed provider-specific OCCT
library roster, and records actual file hashes.

From this isolated checkout, with the toolchain already configured:

    python tools/direct_occt_lab/run.py --occt-archive /path/to/OCCT-V7_8_1.tar.gz --occt-lib-dir /usr/lib/x86_64-linux-gnu --out /path/outside/checkout/direct-occt-evidence

This fresh path builds only the two unchanged native release examples
and the independent stock C++ adapters into an isolated output
directory, using two Cargo jobs. It may generate the native
untracked Cargo.lock, but refuses any non-lab tracked diff against
a70. The output must not exist beforehand and must be outside the
source checkout. Run in the isolated a70-based lab checkout: --repo,
if supplied, must resolve to the same source checkout as this script,
with exactly the six original approved lab paths or the nine approved
paths including the BOOL extension added to a70, and no tracked dirty
files. Do not run this exact verifier from a different cumulative
checkout. Cargo config files in the checkout/ancestors or CARGO_HOME
are rejected (including untracked configuration). Build-affecting
environment overrides, compiler wrappers and loader injection variables
are removed; explicit compiler flags and pinned Rust are used. Neither
the repository nor the benchmark thresholds are modified by the runner.

For the previously verified exact private evidence archives, a
replay path avoids rebuilding any binary. Supply both original
archives from the prior actual ACC (SHA
7402a4ef069de783740971545f663f141ef2b1dd26ee72d3e4673fae174b8220)
and TOP (SHA
efa6f3271aaad0fca45470c5d99ceef94dbbbe203ef60f15a75fdcda6dfe81fb)
measurements:

    python tools/direct_occt_lab/run.py --reuse-acc /path/ACC001-direct-evidence.zip --reuse-top /path/TOP001-direct-evidence.zip --occt-lib-dir /usr/lib/x86_64-linux-gnu --out /path/outside/checkout/direct-occt-replay

The immutable archive hashes, complete member manifest/CRC and original
C/C++/Rust fixture bytes must match. Historical raw per-child results
are independently parsed and checked against each report and exact AB/BA
order; actual stock runtime library hashes must match prior binaries.
Reuse does not substitute historical timing for new measurement:
both new actual correctness preflights and fresh measured pairs run
again from the verified binaries. Use only these known archives; the
runner will not execute arbitrary supplied binaries. The default
8 ACC/6 TOP pairs can be changed to an even count from 2 through 16 for
alternating-order repeated process measurements. Each child always
runs the original 3 warmups and 10 measured batches. Select the same
available CPU with --cpu or use the default last available affinity.

## Measured scope and correctness

Before any timing pair, both native original correctness runs and
both direct comparator original runs must pass, and separate actual
direct full-proof runs establish:

- **ACC-001:** stock Geom_BSplineSurface::D3 on the exact rational
  quarter-cylinder, followed by the independently derived full
  mathematical differential (normal, principal/mean/Gaussian
  curvature, embedded shape operator, covariant third-order curvature
  tensor and norm). This is a stock OCCT D3 plus independent full
  differential consumer, not a claim that OCCT supplies an equivalent
  all-in-one stock differential API. Original residuals and full
  analytic proof pass at the fixed 1e-8 threshold. Identical original
  parameter stations and physical output semantics. No OCP/Python
  call overhead inside the measured programs.
- **TOP-001:** actual original UV pcurve signatures survive unchanged
  in a stock B-rep affine support with exact original face/wire/edge/
  vertex inventory and normal/exact BRepCheck. Stock prepared
  BRepClass_FaceExplorer's recommended box broad phase and direct
  classifier use actual rational pcurves, not a polygonizing classifier.
  Untimed stock default constructor parity on all 4096 midpoint grid
  states and four exact cardinal points. Every timed grid repeats the
  original analytic validation and cardinal checks. **Only
  classification timing is matched**: native UV region admission and
  OCCT full B-rep construction/validation are not equivalent, and
  process RSS includes the fuller B-rep representation. TOP admission
  and memory are explicitly separated nonmatched diagnostics.

The native C launcher pins both measured children to the same CPU and
uses actual Linux wait4 for that child's whole-process peak RSS.
No Python interpreter inside either measured child; resident loader,
shared library, runtime and representation costs remain in RSS, not a
geometry allocator-only measurement. Core need not be exclusive;
adjacent AB/BA pairs alternate order. Report medians of each process'
median/p95 and ranges, not pooled percentiles. Complete raw stdout/
stderr, actual tool/runtime and source identity, correctness preflight
and every repeated measured result are retained. Every emitted stdout
line and token must match the exact provider-specific schema; stderr
must contain precisely the original launcher RSS/CPU/wall-time record.
Unexpected messages or keys, duplicates, malformed or nonfinite
numbers, and missing fields abort instead of being ignored. Failures abort;
no speed credit for bad geometry. No change to the frozen score,
criteria, tolerance, category weighting, formal rank, or commercial
kernel parity. There is no Parasolid measurement in this lab.

Run the lightweight parser and tamper-control suite without OCCT or
native builds:

    python -m unittest discover -s tools/direct_occt_lab -p test_run.py -v

## BOOL-001: separately measured fixed orthogonal workload

The three-file additive extension preserves the exact C++ source that
compiled and ran for the original 64 translations and four operations
per translation. Its initial source comment marks the *draft* before
compilation; the archived actual build and execution evidence supersede
that status without changing the measured source bytes. Source-only
offline replay checks both immutable evidence archives and their full
raw data. It never executes a binary, builds a kernel, or produces a
new measurement:

    python tools/direct_occt_lab/bool001_replay.py --preflight /path/WX-K100-BOOL001-direct-stock-single-preflight-proof.zip --pairs /path/WX-K100-BOOL001-direct-stock-six-pair-proof.zip

Preflight archive SHA-256:
`8b7092b0bba609c9fcb745535766ea148756199110200de2cce1b679f6e892eb`.
Measured pair archive SHA-256:
`85c9beab02de80bdb797633bd95d6f356bac8f3a279417b47b77ffd583038d76`.
The offline verifier pins the three original native source files, the
actual direct comparator and launcher bytes, archive/member digests,
preflight/binary/link identity, all 6 AB/BA pair orders, strict original
provider-specific stdout/stderr, child raw metrics/host records and
recomputes the complete aggregates. It neither trusts a summary
without raw results nor executes archived binaries. The immutable
prior preflight measured a single full 3+10 batch process per provider;
it is a correctness gate, not included in the six-pair summary.

The actual original workload consists of union, intersection,
difference, and subtraction of a closed cavity. For each operation
the original native routine checks exact analytic volume/area, one
material body, correct closed shell count, and original point
classification. The stock direct comparator validates input boxes,
calls stock BRepAlgoAPI once per operation with serial non-destructive
settings, validates actual BRep, exact lattice oriented signed area
and volume, shared opposite edge uses, connected shell and cyclic
vertex manifold links, signed cavity shells and identical analytic
reference classification. No changed tolerance, geometric sample
reduction or runtime dependency. The stock operation is a general
BRep path; the native path is a specialized exact orthogonal grid.
The results apply only to these original bounded full task paths.

The actual six adjacent alternating pairs used the same nonexclusive
AMD EPYC 7763 CPU8, 3 warmups and 10 batches of 256 operations per
provider per process, 19,968 operations per provider with zero
mismatches. Descriptive medians of process medians: 16.402681 ms native
and 2316.7853825 ms stock direct; medians of process p95: 21.8612545 ms
and 2713.601385 ms. This is approximately 141x for this *specific
orthogonal task*, not general Boolean or arbitrary curved-kernel
speed, nor commercial kernel ranking. Whole-process RSS medians 1220
and 12192 KiB include representation, loader and library costs; not
geometry allocator-specific. Nonexclusive host load and ranges are
retained in the exact report. Do not pool the measurements or use
the single preflight as timing evidence. No formal score credit.

A fresh timed run is distinct from the offline verification above:
use the original unmodified native release command
`cargo +1.101.0 build --release --example wx_k100_orthogonal_boolean`
from the exact a70 checkout (source hashes in verifier). Compile the
recorded standalone comparator with the same official 7.8.1 headers,
`g++ -O3 -std=c++17 -DNDEBUG -ffp-contract=off`, and explicit
versioned stock libraries TKBO, TKBool, TKPrim, TKTopAlgo, TKBRep,
TKGeomAlgo, TKGeomBase, TKG3d, TKG2d, TKMath, TKernel (the actual
linked transitive set is checked, not assumed to be the link flag
list). The preflight archive contains the actual full compile command
and launcher. The measured-pair archive contains the separately
executed controller script, whose paths identify that run's exact
immutable binaries and records; it is historical source evidence,
not an automatically executed command of this offline verifier.
A new measurement requires independent full correctness preflight
and the original complete alternating pairs with current runtime
hashes and disclosed hardware. This extension does not rerun those
processes.
