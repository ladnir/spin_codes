# Kernel generation record

SPIN is an independently licensed MIT library; see [LICENSE](LICENSE). The
package has no runtime or build dependency on its consumer projects or on the
research workspace.

`PacketRs8T64` (identifier 8, Turbo SPIN) promotes the common RS8 outer from
the research experiment `k20_two_ms/rs8`, with the exact s22 inner at every
size. The package-owned `src/rs8` module preserves the field basis, sampling
domain, and unrolled flat-nine-product outer schedule. `src/certified22`
holds the routing and exact s22 inner: its setup and scalar reference preserve
the original research streams, and its packed-state route was ported from the
`k20_small_outer` experiment. The AVX2, AVX2+GFNI, NEON and portable kernels
were written in the package against the scalar oracle. The two packet inner
headers in `src/packet` and the setup sampler in `src/kernels/SetupRandom.h`
are retained from the earlier packet and IMT imports; Turbo's setup streams
depend on them.

`tools/generate_lane_major22.py` regenerates `src/certified22/LaneMajor22.h`
from `productionMap.h`. This header is checked in.

For the generated AVX-512 kernels, `tools/generate_inner.py` reads
`productionMap.h` and uses `generate_reverse.py` for transposed encoding.
`generate_outer.py` and `generate_transpose.py` emit the two outer passes.
`win64.py` emits the Windows x64 calling convention, stack probes, unwind
directives and MASM syntax around the shared instruction schedules.
`intrinsics.py` supports the C++ emitter. CMake writes the generated
sources into the build directory. All inputs live in this package. See
[build options](README.md#choosing-a-kernel) for the Python-free C++ path.

`tools/avx2_schedule.py` builds the paired 128-bit epoch from the monomial
masks in `productionMap.h` and the feedback constants from `generate_inner.py`.
It schedules the operations and assigns the 16 YMM registers and spill slots.
`tools/generate_avx2.py` emits C++ intrinsics from this schedule.
`tools/generate_avx2_asm.py` emits ELF assembly or uses `win64.py` for MASM.
`src/rs8/PairGfni.h` supplies the outer passes
and selects the inner loop for each traversal and store policy. Only
the AVX2 + GFNI backend calls these kernels.

SPIN 0.4 removed the retired families: paper SPIN (BCH outer, IMT inner;
identifiers 1-3), the BCH packet family (4), and the packet profiles s20 (5),
K16 paired-s15 (6), and RS16 s22 (7), together with their importers, overlays,
generic XOR transpose, and research experiments. Commit `584a7fb6` is the last
source tree containing them; their generation records (input hashes, import
commits `3ced6dc0` and `2582a9fb`) are in that tree's `spin/PROVENANCE.md`.
