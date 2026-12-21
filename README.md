# SPIN codes

Fast binary linear encoders for cryptographic applications. The standalone
C++20 library lives in [`spin/`](spin/README.md); the paper and supporting
research live alongside it and are not build dependencies.

SPIN 0.4 implements Turbo SPIN with forward and transposed encoding.
See the [paper](research/paper/README.md) and the
[Turbo certificate replay guide](research/lean/ladder_plans/README.md).
The paper uses Turbo SPIN for regular-noise Silent OT, polynomial
commitments and Flock. [Benchmark records](research/paper/TURBO_PERFORMANCE.md)
cover the standalone encoders and both Silent OT modes.

## Build the library

```sh
cmake -S . -B out/spin -DCMAKE_BUILD_TYPE=Release
cmake --build out/spin --config Release -j2
ctest --test-dir out/spin -C Release --output-on-failure
cmake --install out/spin --config Release --prefix /path/to/install
```

The library includes portable C++ and optimized x86-64 and AArch64 kernels.
On Windows x64 with MSVC and Linux x86-64 with GCC or Clang, CMake uses
Python 3.9+ and the platform assembler when available to build the optimized
AVX-512 kernels. Runtime
dispatch selects a backend for the CPU. See [build options](spin/README.md#choosing-a-kernel)
for fallbacks and existing build directories. The [example](spin/examples/basic/main.cpp)
shows how to reuse an aligned buffer for forward and transposed encoding.

```cmake
find_package(spin 0.4 CONFIG REQUIRED)
target_link_libraries(my_target PRIVATE spin::spin)
```

See the [library guide](spin/README.md) for API examples, supported sizes,
forward and transposed encoding, and tests.
The library exposes explicit code parameters; protocol integrations choose
their own parameter and security policies.

## Repository layout

| Path | Purpose |
|---|---|
| [`spin/`](spin/README.md) | Self-contained encoder library, public API, kernels, and correctness tests. |
| [`research/`](research/README.md) | Manuscript, proof records, historical experiments, and related papers. |

Research material is grouped separately, preserving its internal relative paths.
Library consumers need only `spin/`. SPIN is [MIT licensed](spin/LICENSE).
The [generation record](spin/PROVENANCE.md) records the kernel snapshots and hashes.
The library license does not change the terms of the paper or research archives.

## Paper

The manuscript can be built independently of the library:

```sh
cd research/paper
latexmk -pdf -interaction=nonstopmode -halt-on-error '-outdir=../../output/pdf' '-jobname=spin_codes_draft' main.tex
```

See the [paper guide](research/paper/README.md) for dependencies and supporting material.
Compiling the manuscript does not require replaying numerical proofs.
The [selected finite results](research/workstreams/inner_design/finite_migration/PAPER_RESULTS.md)
and [reproduction guide](research/artifact/REPRODUCING.md) describe the author-side evidence.

## Contributions and data

Commit code, documentation, compact selected results, and manifests—not build
products or experiment archives. The repository hygiene check rejects tracked
files over 5 MiB and bulk-output formats. See [publication policy](research/GITHUB_PUBLISH_POLICY.md).
Run performance benchmarks serially.

GitHub is the authoritative workspace. Overleaf is an optional paper-only mirror.
