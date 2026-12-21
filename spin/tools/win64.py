"""Emit the scheduled Intel-syntax loops for the Windows x64 ABI (ml64)."""
import re


def instruction(line):
    """Translate the memory sizes, broadcast syntax and labels used by SPIN."""
    if line == '.p2align 6':
        return 'ALIGN 64'
    line = line.replace('rip+', '').replace('.L', 'L_')
    line = re.sub(r'0x([0-9a-fA-F]+)', r'0\1h', line)
    if '{1to8}' in line:
        return line.replace('QWORD PTR', 'QWORD BCST').replace('{1to8}', '')
    if line.startswith('v') and '[' in line and 'PTR' not in line:
        size = 'YMMWORD' if 'ymm' in line else 'ZMMWORD'
        if line.startswith('vpbroadcastq '):
            size = 'QWORD'
        line = line.replace('[', size + ' PTR [')
    return line


def emit(symbol, table, body, nargs, *, scratch=0, split=False, count=None):
    # The schedules use rdi, rsi, rdx, rcx, r8 for arguments. Shuffle once,
    # after preserving the nonvolatile registers. Only bits 0..127 of
    # zmm6..15 are nonvolatile. Keep RSP fixed throughout the loop so the
    # Windows unwinder can describe every PC including the split traversal.
    saved = ['rdi', 'rsi']
    if scratch == 6144:
        saved += ['rbx', 'r12', 'r13', 'r14']
    elif nargs == 6:
        saved += ['rbx', 'r12', 'r13', 'r14']
    elif split:
        saved += ['rbx']
    frame = 160 + (48 + scratch if scratch else 0)
    frame += (8 - 8*len(saved)) % 16
    out = ['OPTION CASEMAP:NONE', "SPINCODE SEGMENT ALIGN(64) EXECUTE READ 'CODE'",
           'ALIGN 64', f'{symbol} PROC FRAME']
    for reg in saved:
        out.extend([f'push {reg}', f'.pushreg {reg}'])
    # The two-buffer scatter crosses a page. Touch it before allocating
    # the remainder, without introducing a call or changing the argument regs.
    if frame > 4096:
        out.extend(['sub rsp, 4096', '.allocstack 4096', 'mov BYTE PTR [rsp], 0'])
    tail = frame % 4096
    out.extend([f'sub rsp, {tail}', f'.allocstack {tail}'])
    for i in range(10):
        out.extend([f'vmovdqa XMMWORD PTR [rsp+{16*i}], xmm{6+i}',
                    f'.savexmm128 xmm{6+i}, {16*i}'])
    out.extend(['.endprolog', 'mov rdi, rcx', 'mov rsi, rdx', 'mov rdx, r8'])
    if nargs >= 4:
        out.append('mov rcx, r9')
    if nargs >= 5:
        out.append(f'mov r8, [rsp+{frame + 8*len(saved) + 40}]')
    if nargs == 6:
        out.append(f'mov r9, [rsp+{frame + 8*len(saved) + 48}]')
    if count is None:
        count = {3: 'rdx', 4: 'rcx', 5: 'r8' if scratch else 'rdx', 6: 'rdx'}[nargs]
    out.extend([f'test {count}, {count}', 'jz L_done'])
    if scratch:
        base = 'r13' if scratch == 6144 else 'r11'
        out.extend([f'lea {base}, [rsp+223]', f'and {base}, -64'])
        if scratch == 6144:
            out.append('lea r12, [r13+3072]')
    for raw in '\n'.join(body).splitlines():
        line = raw.strip()
        if scratch and scratch != 6144:
            line = line.replace('[rsp+', '[r11+')
        if re.search(r'\b(rsp|rbp|push|pop)\b', line):
            raise ValueError(f'unexpected stack operation in {symbol}: {line}')
        out.append(instruction(line))
    out.extend(['vzeroupper', 'L_done:'])
    for i in range(10):
        out.append(f'vmovdqa xmm{6+i}, XMMWORD PTR [rsp+{16*i}]')
    out.append(f'add rsp, {frame}')
    out.extend(f'pop {reg}' for reg in reversed(saved))
    out.extend(['ret', f'{symbol} ENDP'])
    for name, data in table.items():
        out.extend(['ALIGN 64', f'L_{name} LABEL BYTE'])
        for i in range(0, len(data), 16):
            out.append('DB ' + ','.join(map(str, data[i:i+16])))
    out.extend(['SPINCODE ENDS', 'END'])
    return '\n'.join(out) + '\n'
