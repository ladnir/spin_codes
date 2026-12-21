from pathlib import Path
import hashlib
import sys

# This is a benchmark adapter for the generated Linux SysV kernel at K=2^20.
# Refuse unfamiliar instruction schedules or ABI changes.
s=Path(sys.argv[1]).read_text()
if hashlib.sha256(s.encode()).hexdigest() != 'c6af4bdc44d580ae42f7e26528b7aecbadb86eb8ac2a90b7f9757257f8330826':
    raise SystemExit('Expected the measured SpinReverseSplit.S revision')
head=s[:s.index('    mov rbx, rdx')]
cached=s[s.index('.p2align 6\n.Lprefix:'):s.index('.Ltail:')]
stream=s[s.index('.p2align 6\n.Lepoch:'):s.index('    jnz .Lepoch')]
end=s[s.index('.Lfinish:'):]
assert cached.count('vmovdqa64 [r')==16 and stream.count('vmovntdq')==16
# Bit 63 describes the last physical region (visited first). A region
# comprises 512 epochs at K=2^20. Keep all carry registers live across it.
text=head+'''    push r12
    mov r12, r9
.Lregion:
    lea rbx, [rdx-512]
    shl r12, 1
    jnc .Lepoch
'''+cached+'''    jmp .Lnext
'''+stream+'''    cmp rdx, rbx
    jne .Lepoch
.Lnext:
    test rdx, rdx
    jnz .Lregion
    pop r12
    pop rbx
'''+end
Path(sys.argv[2]).write_bytes(text.replace('spin_reverse_split','bench_reverse_by_region').encode())
