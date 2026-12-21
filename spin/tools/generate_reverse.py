"""Reverse the inner epoch traversal and scatter its packets to RS8 scratch.

Use the same expression graph, allocator and scheduler as the forward kernel.
Ordinary kernels start at the last epoch with zero incoming state. Feed
kernels read contiguous incoming epochs and resume from six carry vectors.
The update after epoch zero is discarded. The caller supplies the store fence.
"""
import re

# One epoch routes 1 KiB. On Zen 4 a 22 MiB cached prefix leaves
# headroom in the 32 MiB L3 for input, route and coefficient traffic.
CACHED_EPOCHS = 22 * 1024
WRITE_AHEAD = 16
ROW_AHEAD = 16
# In the early-store loop, stage the route before the destination lookup.
# Keep the two table streams from competing with cached scratch on Zen 4.
PREFIX_ROUTE_AHEAD = 20


def render(policy, cpp, table, loop, masks, code, prefix, masm=False):
    symbol = 'spin_reverse_' + policy.lower()
    table['rev'] = bytes(i ^ 7 for i in range(64))
    # Keep the state live across the change of store policy. Each tuple
    # gives the number of cached packets and the near/far input lookahead.
    banked = policy == 'Banked'
    if policy in ('FeedCached', 'FeedStream'):
        cached = policy == 'FeedCached'
        phase = epoch(prefix if cached else code, 16 if cached else 0, 0, 0, True)
        if cpp:
            return intrinsics(symbol, table, loop, masks, [phase], False, feed=True)
        return assembly(symbol, table, loop, masks, [phase], None, masm, False, feed=True)
    phases = {'Dense': [(12, 7, 40)], 'Split': [(16, 7, 40), (0, 7, 40)],
              'Stream': [(0, 5, 32)]}['Split' if banked else policy]
    schedule = [epoch(prefix if i == 0 else code, *phase, policy != 'Stream')
                for i, phase in enumerate(phases)]
    if cpp:
        return intrinsics(symbol, table, loop, masks, schedule, banked)
    large = epoch(code, *phases[0], True) if not banked and prefix is not code else None
    return assembly(symbol, table, loop, masks, schedule, large, masm, banked)


def epoch(code, cached, near, far, nta):
    lines = {i * 16 // cached for i in range(cached)} if cached else set()
    # Preserve the dependency order established for the in-place loop.
    # Only the store destination changes. Scratch and input are disjoint.
    body = []
    stores = set()
    for op in code:
        match = re.fullmatch(r'vmovdqa64 \[rdi\+(\d+)\], (zmm\d+)', op)
        if match:
            packet = int(match[1]) // 64
            stores.add(packet)
            op = 'vmovdqa64' if packet in lines else 'vmovntdq'
            # Use the same routed-store operand format as the outer generator.
            body.append(f'mov eax, [rcx+{4*packet}]\n{op} [rsi+rax], {match[2]}')
        else:
            body.append(op)
    assert stores == set(range(16))
    # Hint contiguous lines in traversal order across epoch boundaries.
    hint = 'prefetchnta' if nta else 'prefetcht0'
    for i in reversed(range(16 if near else 0)):
        offset = 64 * (15 - i)
        body.insert(14*i+4, f'{hint} [r8+{offset}]')
        body.insert(14*i, f'prefetcht1 [r9+{offset}]')
    return body, sorted(lines), near, far


def intrinsics(symbol, table, loop, masks, schedule, banked, feed=False):
    from intrinsics import start, registers
    out = start(table)
    extra = ', std::uint64_t cachedRegions' if banked else ''
    if feed:
        extra = ', unsigned char* __restrict carry'
    out.append(f'''void {symbol}(const Block* __restrict input, const std::uint64_t* __restrict row,
                    std::size_t epochs, Block* __restrict scratch, const std::uint32_t* __restrict route{extra}) {{
    if (!epochs) return;
    auto* out = reinterpret_cast<unsigned char*>(scratch);
    const auto* data = reinterpret_cast<const unsigned char*>(input);''')
    out.extend(registers())
    for name, r in loop.pin.items():
        out.append(f'    zmm{r} = _mm512_load_si512({name});')
    if feed:
        assert len(loop.state) == 6
        for i in range(6):
            out.append(f'    zmm{i} = _mm512_load_si512(carry + {i*64});')
        out.append('    while (epochs) {')
        emit_cpp_epoch(out, masks, *schedule[0], feed=True)
        for i in range(6):
            out.append(f'    _mm512_store_si512(carry + {i*64}, zmm{i});')
        out.append('}\n')
        return '\n'.join(out)
    for i in range(len(loop.state)):
        out.append(f'    zmm{i} = _mm512_setzero_si512();')
    if banked:
        out.append('''    const auto total = epochs;
    for (unsigned region = 64; region-- > 0;) {
        const auto stop = total * region / 64;
        if ((cachedRegions >> region) & 1) {
            while (epochs > stop) {''')
        emit_cpp_epoch(out, masks, *schedule[0])
        out.append('''        } else {
            while (epochs > stop) {''')
        emit_cpp_epoch(out, masks, *schedule[1])
        out.append('        }\n    }\n}\n')
        return '\n'.join(out)
    if len(schedule) == 2:
        out.append(f'    const auto tail = epochs > {CACHED_EPOCHS} ? epochs - {CACHED_EPOCHS} : 0;')
    for i, phase in enumerate(schedule):
        prefix = len(schedule) == 2 and i == 0
        if prefix:
            out.append('    while (epochs > tail) {')
        else:
            out.append('    while (epochs) {')
        emit_cpp_epoch(out, masks, *phase)
    out.append('}\n')
    return '\n'.join(out)


def emit_cpp_epoch(out, masks, body, lines, near, far, feed=False):
    from intrinsics import emit_loop
    if not feed:
        out.append(f'''        const auto* r8 = data - (epochs > {near} ? {near*1024} : 0);
        const auto* r9 = data - (epochs > {far} ? {far*1024} : 0);''')
    out.append(f'''        SPIN_KERNEL_PREFETCH(row - (epochs > {ROW_AHEAD} ? {ROW_AHEAD*9} : 0), 0, 3);
        SPIN_KERNEL_PREFETCH(route - (epochs > {ROW_AHEAD} ? {ROW_AHEAD*16} : 0), 0, 3);''')
    if lines:
        out.append(f'        const auto* future = route - (epochs > {WRITE_AHEAD} ? {WRITE_AHEAD*16} : 0);')
        for j in lines:
            out.append(f'        SPIN_KERNEL_PREFETCH(out + future[{j}], 0, 2);')
    out.extend(emit_loop(body, masks, unaligned=True))
    out.append('        if (!--epochs) break;' if feed else '        if (!--epochs) return;')
    out.append('        data += 1024;' if feed else '        data -= 1024;')
    out.append('''        row -= 9;
        route -= 16;
    }''')


def assembly(symbol, table, loop, masks, schedule, large, masm, banked, feed=False):
    # rdi input, rsi coefficients, rdx epochs, rcx scratch, r8 route.
    out = ['.intel_syntax noprefix', '.text', '.p2align 6', f'.globl {symbol}',
           f'.hidden {symbol}', f'.type {symbol}, @function', symbol + ':',
           '    test rdx, rdx', '    jz .Ldone']
    body_start = len(out)
    out.append('    mov r11, r8')
    for i, val in enumerate(masks, 1):
        out.extend([f'    mov eax, {val}', f'    kmovw k{i}, eax'])
    for name, r in loop.pin.items():
        out.append(f'    vmovdqa64 zmm{r}, [rip+.L{name}]')
    for i in range(len(loop.state)):
        out.append(f'    vmovdqa64 zmm{i}, [r9+{64*i}]' if feed else f'    vpxord zmm{i}, zmm{i}, zmm{i}')
    if banked:
        # r9 holds the live-region mask, last region first. Round boundaries
        # down to whole epochs. Keep the six carry registers live throughout.
        if not masm:
            out.extend(['    push rbx', '    push r12', '    push r13', '    push r14'])
        out.extend(['    mov r12, r9', '    mov r13, rdx', '    mov r14, rdx', '    shl r14, 6',
                    '.Lregion:', '    sub r14, r13', '    mov rbx, r14', '    shr rbx, 6',
                    '    shl r12, 1', '    jnc .Lepoch', '.p2align 6', '.Lprefix:'])
        emit_asm_epoch(out, *schedule[0], stream_tables=True)
        out.extend(['    cmp rdx, rbx', '    jne .Lprefix', '    jmp .Lnext'])
    elif len(schedule) == 2:
        # Use a separate loop bound so read lookahead can cross the split.
        if not masm:
            out.append('    push rbx')
        out.extend(['    mov rbx, rdx', f'    sub rbx, {CACHED_EPOCHS}',
                    '    ja .Lselect', '    xor ebx, ebx', '.Lselect:'])
        if large:
            # Beyond 40 MiB of input, the compact loop won on Peach.
            out.extend(['    cmp rdx, 40960', '    jbe .Lprefix',
                        '.p2align 6', '.Llarge:'])
            emit_asm_epoch(out, *large)
            out.extend(['    cmp rdx, rbx', '    jne .Llarge', '    jmp .Ltail'])
        out.extend(['.p2align 6', '.Lprefix:'])
        emit_asm_epoch(out, *schedule[0], stream_tables=True)
        out.extend(['    cmp rdx, rbx', '    jne .Lprefix', '.Ltail:'])
        if not masm:
            out.append('    pop rbx')
        out.extend(['    test rdx, rdx', '    jz .Lfinish'])
    out.extend(['.p2align 6', '.Lepoch:'])
    emit_asm_epoch(out, *schedule[-1], feed=feed, stream_tables=feed and bool(schedule[-1][1]))
    if banked:
        out.extend(['    cmp rdx, rbx', '    jne .Lepoch', '.Lnext:',
                    '    test rdx, rdx', '    jnz .Lregion'])
        if not masm:
            out.extend(['    pop r14', '    pop r13', '    pop r12', '    pop rbx'])
    else:
        out.extend(['    jnz .Lepoch', '.Lfinish:'])
    if feed:
        assert len(loop.state) == 6
        out.extend(f'    vmovdqa64 [r9+{64*i}], zmm{i}' for i in range(6))
    if masm:
        from win64 import emit
        return emit(symbol, table, out[body_start:], 6 if banked or feed else 5, split=len(schedule) == 2)
    out.extend(['    vzeroupper', '.Ldone:', '    ret',
                f'.size {symbol}, .-{symbol}', '.section .rodata', '.p2align 6'])
    for name, data in table.items():
        out.extend([f'.L{name}:', '    .byte ' + ','.join(map(str, data))])
    out.append('.section .note.GNU-stack,"",@progbits')
    return '\n'.join(out) + '\n'


def emit_asm_epoch(out, body, lines, near, far, *, stream_tables=False, feed=False):
    hint = 'prefetchnta' if stream_tables else 'prefetcht0'

    def ahead(dst, src, distance, stride):
        out.extend([f'    lea {dst}, [{src}-{distance*stride}]', f'    cmp rdx, {distance}',
                    f'    cmovbe {dst}, {src}'])

    if lines:
        # Stage random destinations in L2 without requesting ownership in L1.
        ahead('r10', 'r11', WRITE_AHEAD, 64)
        for j in lines:
            out.extend([f'    mov eax, [r10+{4*j}]', '    prefetcht1 [rcx+rax]'])
    ahead('rax', 'r11', PREFIX_ROUTE_AHEAD if stream_tables else ROW_AHEAD, 64)
    out.append(f'    {hint} [rax]')
    # The tile was just produced in cache. r9 holds the carry pointer.
    if not feed:
        ahead('r8', 'rdi', near, 1024)
        ahead('r9', 'rdi', far, 1024)
    ahead('r10', 'rsi', ROW_AHEAD, 72)
    out.append(f'    {hint} [r10]')
    for line in '\n'.join(body).splitlines():
        if line.startswith('vmovdqa64 ') and '[rdi+' in line:
            line = line.replace('vmovdqa64', 'vmovdqu64')
        out.append('    ' + line.replace('[rcx+', '[r11+').replace('[rsi+rax]', '[rcx+rax]'))
    out.extend(['    sub r11, 64', '    add rdi, 1024' if feed else '    sub rdi, 1024', '    sub rsi, 72',
                '    dec rdx'])
