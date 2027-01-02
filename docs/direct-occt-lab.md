# Isolated direct OCCT comparison laboratory

Two already measured frozen WX-K100 public fixtures can be reproduced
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
with exactly these six approved lab paths added to a70 and no tracked
dirty files. Do not run this exact verifier from a different cumulative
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
