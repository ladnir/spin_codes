# SPIN artifact

The artifact is the SPIN library, the manuscript, and the checks that bind
the paper's results to tracked inputs. It does not package proof searches,
parameter sweeps or raw benchmark samples.

## Library

The library and its portable build are in [`spin/`](../../spin/README.md). From
the repository root:

```sh
cmake -S . -B out/spin -DCMAKE_BUILD_TYPE=Release
cmake --build out/spin --config Release -j2
ctest --test-dir out/spin -C Release --output-on-failure
```

It implements Turbo SPIN (`spin::Parameters::PacketRs8T64`): transposed,
forward and bit-vector encoding with AVX-512, AVX2, NEON and portable kernels
that compute the same map.

## Checks and guides

- [REPRODUCING.md](REPRODUCING.md): quick checks, the paper build, the Scalable
  SPIN numerical replay, the Turbo Lean certificates, and the timing harnesses.
- [PAPER_MAP.md](PAPER_MAP.md): each paper result and its sources.
- [APPLICATION_RESULTS.md](APPLICATION_RESULTS.md) and
  [BOLT_PCS_ESTIMATE.md](BOLT_PCS_ESTIMATE.md): PCS and Flock measurements and
  the Bolt projection.

The repository is an author workspace; research notes outside these guides are
provenance, not artifact deliverables.
