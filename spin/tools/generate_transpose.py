#!/usr/bin/env python3
"""Generate the x86-64 RS8 transpose outer loop. System V ABI."""
from pathlib import Path
import argparse


FAR = 12
NEAR_COLUMNS = 15
STRIDE = 4160
SYMBOL = "spin_transpose_outer"


def z(i):
    assert 0 <= i < 32
    return f'zmm{i}'


def slot(j,p):
    return f'[rsp+{64*(j*8+p)}]'


def tables():
    # Four pairs of adjacent lines per column. See packEight and storePair.
    return [
        bytes(16*(7-k)+h+j for j in range(8) for k in range(8)) for h in (0,8)
    ] + [
        bytes(128>>i for i in range(8))*8,
        bytes(1<<i for i in range(8))*8,
    ] + [
        bytes(8*k+h+j for j in range(4) for k in range(16)) for h in (0,4)
    ] + [n.to_bytes(8,'little')*8 for n in (0x060c0b0560c0b050,0x0803060c803060c0)]


def column(col, op, cached):
    # flat9 (Fast.cpp) on two independent halves. Use the final register
    # as the destination of each single-use product. No register copies
    # between the last two columns and the parity circuit.
    base = 24 if col == 6 else 16
    if not cached:
        # The near hint crosses the 64-byte gap between scratch groups.
        # Keep both bases in bounds even in the last two iterations.
        ahead,near_col = divmod(col + NEAR_COLUMNS, 8)
        assert ahead in (1, 2)
        for k in range(8):
            op(f'prefetcht2 [r8+{512*col+64*k}]')
        for k in range(8):
            op(f'prefetcht0 [r{8+ahead}+{512*near_col+64*k}]')
    for k in range(4):
        u,v = (2*k,2*k+1) if k < 3 else (base,base+1)
        # Before columns 6 and 7 occupy the high registers, give each
        # pack its own temporary so the four pairs can overlap.
        tmp = z((6,29,30,31)[k] if col < 6 else 6)
        addr = 512*col+128*k
        op(f'vmovdqu64 {z(u)}, [rdi+{addr}]')
        op(f'vmovdqu64 {z(v)}, [rdi+{addr+64}]')
        op(f'vmovdqa64 {tmp}, {z(u)}')
        op(f'vpermt2b {tmp}, zmm13, {z(v)}')
        op(f'vpermt2b {z(u)}, zmm14, {z(v)}')
        op(f'vgf2p8affineqb {z(v)}, zmm15, {z(u)}, 0')
        op(f'vgf2p8affineqb {z(u)}, zmm15, {tmp}, 0')
    products = []
    for h in range(2):
        a,b,c,d = h,2+h,4+h,base+h
        e,f,g,i,j = 6+2*h,base+2+h,7+2*h,base+4+h,base+6+h
        for dst,x,y in ((e,a,b),(f,c,d),(g,a,c),(i,b,d),(j,e,f)):
            op(f'vpxorq {z(dst)}, {z(x)}, {z(y)}')
        products.append((a,b,e,c,d,f,g,i,j))
    # Rotate coefficient broadcasts through three registers to let
    # the scheduler pull the next two coefficients ahead of the products.
    for r,idx in enumerate((1,4,0,3,6,2,5,7,8)):
        coeff = z(10+r%3 if col < 6 else 10)
        op(f'vpbroadcastb {coeff}, BYTE PTR [rdx+{col*9+idx}]')
        for half in products:
            p = z(half[idx])
            op(f'vgf2p8mulb {p}, {p}, {coeff}')
    for a,b,e,c,d,f,g,i,j in products:
        op(f'vpxorq {z(c)}, {z(c)}, {z(a)}')
        op(f'vpxorq {z(g)}, {z(g)}, {z(a)}')
        for dst,x,y in ((d,b,c),(f,e,c),(i,b,g),(j,e,g)):
            op(f'vpternlogq {z(dst)}, {z(x)}, {z(y)}, 0x96')
    if col < 6:
        for p in range(8):
            op(f'vmovdqa64 {slot(col,p)}, {z(base+p)}')


def schedule(cached=False, tiled=False):
    body = []
    op = body.append
    for i in range(3):
        op(f'vmovdqa64 {z(13+i)}, [rip+.Lt{i}]')
    for col in range(8):
        column(col,op,cached)
    # Schedule across column boundaries without bunching the prefetches.
    # Keep the parity circuit separate so the output pairs stay together.
    from generate_inner import schedule as reorder
    vectors = [line for line in body[1:] if not line.startswith('prefetch')]
    ordered = iter(reorder(vectors, mode=-30, seed=0, latency_scale=1))
    body[1:] = [line if line.startswith('prefetch') else next(ordered) for line in body[1:]]

    # ZMM24..31 and ZMM16..23 now contain columns 6 and 7. Combine
    # each plane with columns 4 and 5 as in parityValues. Fold the four
    # systematic loads into the final XORs. Save the even plane in
    # ZMM7..10 while evaluating the odd plane, then unpack both together.
    for i in range(5):
        op(f'vmovdqa64 {z(11+i)}, [rip+.Lt{3+i}]')
    store = "vmovdqu64" if cached or tiled else "vmovntdq"
    for p in range(8):
        a,b,c,d = map(z,(0,1,24+p,16+p))
        op(f'vmovdqa64 {a}, {slot(4,p)}')
        op(f'vmovdqa64 {b}, {slot(5,p)}')
        op(f'vpxorq zmm2, {b}, {d}')
        op(f'vpxorq zmm3, {c}, {d}')
        op(f'vpxorq zmm4, {a}, {c}')
        op('vpxorq zmm4, zmm4, zmm2')
        op('vgf2p8affineqb zmm5, zmm4, zmm14, 0')
        op('vgf2p8affineqb zmm2, zmm2, zmm14, 0')
        op('vgf2p8affineqb zmm3, zmm3, zmm15, 0')
        op('vgf2p8affineqb zmm6, zmm4, zmm15, 0')
        op('vpternlogq zmm4, zmm2, zmm3, 0x96')
        op('vpxorq zmm6, zmm6, zmm4')
        op(f'vpternlogq {a}, zmm6, {slot(0,p)}, 0x96')
        op(f'vpternlogq {c}, zmm4, {slot(2,p)}, 0x96')
        op(f'vpternlogq {b}, zmm6, zmm5, 0x96')
        op(f'vpternlogq {d}, zmm4, zmm5, 0x96')
        op(f'vpxorq {b}, {b}, {slot(1,p)}')
        op(f'vpxorq {d}, {d}, {slot(3,p)}')
        for j,r in enumerate((a,b,c,d)):
            op(f'vgf2p8affineqb {z(7+j) if p%2==0 else r}, zmm11, {r}, 0')
        if p%2:
            for j,r in enumerate((a,b,c,d)):
                op(f'vmovdqa64 {z(2+j)}, {z(7+j)}')
                op(f'vpermt2b {z(2+j)}, zmm12, {r}')
                op(f'vpermt2b {z(7+j)}, zmm13, {r}')
                op(f'{store} [rsi+{256*(p-1)+64*j}], {z(2+j)}')
                op(f'{store} [rsi+{256*p+64*j}], {z(7+j)}')
    return body


def assembly(body, cached=False, masm=False, tiled=False):
    symbol = SYMBOL + ("_tile" if tiled else "_cached" if cached else "")
    # rdi scratch, rsi output (aligned for streaming), rdx coefficients, rcx groups.
    # Scratch is read-only. The caller fences the streaming stores.
    code = ['.intel_syntax noprefix', '.text', '.p2align 6', f'.globl {symbol}',
            f'.hidden {symbol}', f'.type {symbol}, @function', symbol+':', '.cfi_startproc',
            'test rcx, rcx', 'jz .Ldone', 'push rbp', '.cfi_def_cfa_offset 16',
            '.cfi_offset rbp, -16', 'mov rbp, rsp', '.cfi_def_cfa_register rbp',
            'and rsp, -64', 'sub rsp, 3072']
    body_start = len(code)
    code.extend(['.p2align 6', '.Lgroup:'])
    if not cached:
        code.extend([
            f'lea r8, [rdi+{STRIDE*FAR}]', f'lea r9, [rdi+{STRIDE}]',
            f'lea rax, [rdx+{72*FAR}]', f'cmp rcx, {FAR}', 'cmovbe r8, rdi',
            'cmovbe rax, rdx', 'prefetcht0 [rax]', f'lea r10, [rdi+{2*STRIDE}]',
            'cmp rcx, 2', 'cmovbe r10, rdi', 'cmp rcx, 1', 'cmovbe r9, rdi'])
    code.extend(body)
    code.extend([f'add rdi, {STRIDE}', 'add rsi, 2048', 'add rdx, 72',
                 'dec rcx', 'jnz .Lgroup'])
    if masm:
        from win64 import emit
        table = {f't{i}':data for i, data in enumerate(tables())}
        return emit(symbol, table, code[body_start:], 4, scratch=3072)
    code.extend(['vzeroupper', 'mov rsp, rbp',
                 'pop rbp', '.cfi_def_cfa rsp, 8', '.cfi_restore rbp',
                 '.Ldone:', 'ret', '.cfi_endproc', f'.size {symbol}, .-{symbol}',
                 '.section .rodata', '.p2align 6'])
    for i,data in enumerate(tables()):
        code.extend([f'.Lt{i}:', '.byte '+','.join(map(str,data))])
    code.append('.section .note.GNU-stack,"",@progbits')
    return '\n'.join(x if x.startswith('.') or x.endswith(':') else '    '+x for x in code)+'\n'


def intrinsics(body, cached=False, tiled=False):
    symbol = SYMBOL + ("_tile" if tiled else "_cached" if cached else "")
    from intrinsics import start, registers, lower
    out = start({f't{i}': data for i,data in enumerate(tables())})
    out.append(f'''void {symbol}(const Block* __restrict input, Block* __restrict output,
    const std::array<std::uint8_t,9>* __restrict coeff, std::size_t groups) {{
    auto* data = reinterpret_cast<const unsigned char*>(input);
    auto* out = reinterpret_cast<unsigned char*>(output);
    alignas(64) __m512i packed[48];
    // Keep the aligned array addressable, as in Fast.cpp.
#if !defined(_MSC_VER)
    asm volatile("" : : "r"(packed));
#endif''')
    out.extend(registers())
    out.append('    while (groups) {')
    if not cached:
        out.append(f'''        const auto* r8 = data + (groups > {FAR} ? {FAR*STRIDE} : 0);
        const auto* r9 = data + (groups > 1 ? {STRIDE} : 0);
        const auto* r10 = data + (groups > 2 ? {2*STRIDE} : 0);
        SPIN_KERNEL_PREFETCH(coeff + (groups > {FAR} ? {8*FAR} : 0), 0, 3);''')
    for line in lower(body):
        if line.startswith('SPIN_KERNEL_PREFETCH') and line.endswith(', 0, 1);'):
            out.append('        std::atomic_signal_fence(std::memory_order_acq_rel);')
        out.append('        '+line)
    out.append(f'''        if (!--groups) break;
        data += {STRIDE};
        out += 2048;
        coeff += 8;
    }}
}}
''')
    return '\n'.join(out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    target = parser.add_mutually_exclusive_group()
    target.add_argument('--cpp', action='store_true', help='emit C++ AVX-512 intrinsics')
    target.add_argument('--masm', action='store_true', help='emit Windows x64 assembly')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--tile', action='store_true',
                      help='prefetch scratch and keep the output tile in cache')
    mode.add_argument('--cached', action='store_true',
                        help='omit prefetches and keep the small output in cache')
    args = parser.parse_args()
    body = schedule(args.cached, args.tile)
    source = intrinsics(body, args.cached, args.tile) if args.cpp else assembly(body, args.cached, args.masm, args.tile)
    if args.output:
        args.output.write_text(source)
    else:
        print(source, end='')
