#!/usr/bin/env python3
"""VEX.256 GFNI inner kernels. The two halves of each register hold adjacent records."""
import argparse
from pathlib import Path
from avx2_schedule import Epoch, allocate_epoch


def lower(epoch, reverse, stream, inplace):
    schedule, high = allocate_epoch(epoch)
    out = []
    emit = out.append
    for (_, inst, _, imm), moves, registers, r in schedule:
        folded = None
        for action, _, slot, reg in moves:
            mem = f'[rip+.L{slot}]' if isinstance(slot, str) else f'[rsp+{32*slot}]'
            if action == 'save':
                emit(f'vmovdqa {mem}, ymm{reg}')
            elif action == 'read':
                emit(f'vmovdqa ymm{reg}, {mem}')
            else:
                folded = mem
        src = [folded if reg is None else f'ymm{reg}' for reg in registers]
        if inst=='commit':
            emit(f'vmovdqa [rsp+{32*imm}], {src[0]}')
            continue
        if inst=='store':
            op = 'vmovntdq' if stream else 'vmovdqu'
            if reverse:
                emit(f'mov eax, DWORD PTR [r8+{4*imm}]')
            for i,s in enumerate(src):
                ptr = f'rsi+rax+{32*i}' if reverse else f'rsi+{64*imm+32*i}'
                emit(f'{op} [{ptr}], {s}')
            continue
        if r is None:
            continue
        if inst=='load':
            if reverse or inplace:
                ptr = f'rdi+{32*imm}'
            else:
                if imm%2==0:
                    emit(f'mov eax, DWORD PTR [r8+{2*imm}]')
                ptr = f'rdi+rax+{32*(imm%2)}'
            emit(f'vmovdqu ymm{r}, [{ptr}]')
        elif inst=='zero':
            emit(f'vpxor ymm{r}, ymm{r}, ymm{r}')
        elif inst=='vpbroadcastq':
            emit(f'vpbroadcastq ymm{r}, [rcx+{8*imm}]')
        else:
            suffix = '' if imm is None else f', {imm}'
            emit(f'{inst} ymm{r}, '+', '.join(src)+suffix)
    return out,high*32


def kernel(header, variant, masm=False, zen4=False):
    reverse = variant.startswith('reverse')
    stream = not variant.endswith('cached')
    inplace = variant=='inplace'
    scatter = reverse and not stream and not zen4
    ahead = 1 if scatter else 10
    epoch = Epoch(header)
    code,size = lower(epoch,reverse,stream,inplace)
    symbol = 'spin_pair_'+variant
    # rdi input, rsi output, rdx number of epochs, rcx packed rows, r8 route.
    # In reverse, input, rows and route point at the final epoch.
    body = ['vpxor ymm0, ymm0, ymm0']
    body += [f'vmovdqa [rsp+{32*i}], ymm0' for i in range(12)]
    body.extend(['.p2align 6','.Lepoch:'])
    sign = '-' if reverse else '+'
    # Clamp lookahead before dereferencing the route at either endpoint.
    if (reverse and not scatter) or inplace:
        body += [f'lea r9, [rdi{sign}{1024*ahead}]',f'cmp rdx, {ahead}','cmovbe r9, rdi']
        for k in reversed(range(16)):
            code.insert(k*len(code)//20,f'prefetcht0 [r9+{64*k}]')
    else:
        # Gather prefetches inputs. Cached reverse scatter prefetches the
        # next epoch's destinations in descending route order.
        base = 'rsi' if reverse else 'rdi'
        body += [f'lea r9, [r8{sign}{64*ahead}]',f'cmp rdx, {ahead}','cmovbe r9, r8']
        for k in reversed(range(16)):
            i = k*len(code)//20
            code[i:i] = [f'mov r10d, DWORD PTR [r9+{4*k}]',f'prefetcht0 [{base}+r10]']
    body.extend(code)
    op = 'sub' if reverse else 'add'
    if reverse or inplace:
        body.append(f'{op} rdi, 1024')
    if not reverse:
        body.append('add rsi, 1024')
    if not inplace:
        body.append(f'{op} r8, 64')
    body += [f'{op} rcx, 72','dec rdx','jnz .Lepoch']
    if stream:
        body.append('sfence')
    if masm:
        import win64
        return win64.emit(symbol, epoch.data, body, 5, scratch=size, count='rdx')
    out = ['.intel_syntax noprefix','.text','.p2align 6',f'.globl {symbol}',
           f'.hidden {symbol}',f'.type {symbol}, @function',symbol+':','.cfi_startproc',
           'test rdx, rdx','jz .Ldone','push rbp','.cfi_def_cfa_offset 16',
           '.cfi_offset rbp,-16','mov rbp, rsp','.cfi_def_cfa_register rbp',
           'and rsp, -32',f'sub rsp, {size}']
    out += body
    out += ['vzeroupper','mov rsp, rbp','pop rbp','.cfi_def_cfa rsp,8','.cfi_restore rbp',
            '.Ldone:','ret','.cfi_endproc',f'.size {symbol}, .-{symbol}',
            '.section .rodata','.p2align 5']
    for name,data in epoch.data.items():
        out += [f'.L{name}:','.byte '+','.join(map(str,data))]
    out.append('.section .note.GNU-stack,"",@progbits')
    return '\n'.join(out)+'\n'


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--header',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--masm', action='store_true')
    parser.add_argument('--zen4', action='store_true')
    parser.add_argument('--variant',choices=['inplace','reverse','reverse_cached','gather','gather_cached'],required=True)
    args = parser.parse_args()
    args.output.write_bytes(kernel(args.header,args.variant,args.masm,args.zen4).encode('ascii'))
