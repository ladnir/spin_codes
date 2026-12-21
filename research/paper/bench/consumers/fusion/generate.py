"""Generate the Linux x86-64, 2^20 sender experiment in an empty build directory."""
from argparse import ArgumentParser
from pathlib import Path
import re

parser = ArgumentParser(description=__doc__)
parser.add_argument("kernel", type=Path, help="generated SpinReverseBanked.S")
parser.add_argument("header", type=Path, help="patched libOTe/Tools/Pprf/StationaryPprf.h")
args = parser.parse_args()

# Reuse the two epoch loops verbatim. The caller splits at every region
# boundary. SysV arg 6 holds six aligned carry vectors, arg 7 the store flag.
asm = args.kernel.read_text()
head = asm[:asm.index('    vpxord zmm0, zmm0')]
body = asm[asm.index('.p2align 6\n.Lprefix'):asm.index('.Lnext:')]
tail = asm[asm.index('    vzeroupper'):]
load = ''.join(f'    vmovdqa64 zmm{i}, [r9+{64*i}]\n' for i in range(6))
save = ''.join(f'    vmovdqa64 [r12+{64*i}], zmm{i}\n' for i in range(6))
entry = '''    push rbx
    push r12
    mov r12, r9
    xor ebx, ebx
    cmp QWORD PTR [rsp+24], 0
    je .Lepoch
'''
chunk = head + load + entry + body + '.Lnext:\n' + save + '    pop r12\n    pop rbx\n' + tail
chunk = chunk.replace('spin_reverse_banked', 'bench_reverse_chunk')
# Tile input is already resident. Drop the large-vector read prefetches.
resident, count = re.subn(r'    prefetch(?:nta|t1) \[r[89]\+\d+\]\n', '', chunk)
if count == 0 or 'spin_reverse_banked' in resident or '.Lregion' in resident:
    raise ValueError("unexpected banked loop layout")

# Keep ordinary stores into the tile but use the streamed kernel's seed prefetch.
src = args.header.read_text()
a = src.index('template<bool NT = false, bool ClearLow = false>')
b = src.index('return sum;', a)
fn = src[a:src.index('}', b)+1]
if 'if constexpr (NT)' not in fn or 'stationaryTreeLeaves' not in fn:
    raise ValueError("unexpected leaf kernel")
fn = fn.replace('if constexpr (NT)', 'if constexpr (true)', 1)
fn = fn.replace('stationaryTreeLeaves', 'prefetchedLeaves')
mac = src[src.index('#define STATIONARY_PPRF_SIMD8'):src.index('namespace pprf')]
cpp = Path(__file__).with_name('fusion.cpp').read_text()
marker = 'static Job* active;'
cpp = cpp.replace(marker, marker + '\n' + mac + '\nnamespace osuCrypto::pprf {\n' +
                  fn + '\n}\n#undef STATIONARY_PPRF_SIMD8\n')
cpp = cpp.replace('pprf::stationaryTreeLeaves<false>', 'pprf::prefetchedLeaves<false>')
cpp = cpp.replace('std::array<__m512i,6> state{}', '__m512i state[6]{}').replace('state.data(),', 'state,')
for name, text in [('chunk.S', chunk), ('resident.S', resident), ('ahead.cpp', cpp)]:
    Path(name).write_text(text, newline='\n')
