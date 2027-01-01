"""Change region addressing only. Preserve both 64-output bodies verbatim."""
from pathlib import Path
import sys
s=Path('../final/gen_j3.S').read_text()
a=s.index('    lea r12,')
b=s.index('sub r10,128',a)
c=s.index('    add rdi, r12',b)
d=s.index('    pop r15',c)
t=s[:a]+'''    mov r11,rdi
    mov r12,rcx
    push rdx
    vmovdqa64 zmm31,[r9+576]
    vmovdqa64 zmm0,[rdx]
    vmovdqa64 zmm1,[rdx+64]
    vmovdqa64 zmm2,[rdx+128]
    vmovdqa64 zmm3,[rdx+192]
.LscanRegion:
    mov rdi,[r11]
    mov rdx,[r11+8]
    mov rcx,[r11+16]
    mov r13,[r11+24]
    lea r10,[rdx+r8]
'''+s[b:c]+'''    add r11,32
    cmp r11,r12
    jne .LscanRegion
    pop rdx
    vmovdqa64 [rdx],zmm0
    vmovdqa64 [rdx+64],zmm1
    vmovdqa64 [rdx+128],zmm2
    vmovdqa64 [rdx+192],zmm3
    sfence
'''+s[d:]
t='/* Inputs are descriptors, output, state, descriptor end, row length and matrix table. */\n'+t[t.index('.intel_syntax'):]
Path('probe.S').write_text(t.replace('joint3','scanRows'))
if len(sys.argv)>1:
    import re,subprocess,hashlib
    def body(fn):
        txt=subprocess.check_output(['objdump','-d','-Mintel','--insn-width=16','--disassemble='+fn,'wide'],text=True)
        block=txt[txt.index('prefetcht1'):].splitlines()
        assert '[rdx+0x80]' in block[0]
        # Match through the final output pointer increment of the peeled epoch.
        end,tail=[j for j,l in enumerate(block) if re.search(r'add +rsi,0x400',l)]
        lines=txt.splitlines()
        start=next(j for j,l in enumerate(lines) if 'prefetcht1' in l)
        body=lines[start:start+tail+1]
        assert not any('rsp' in l or 'rbp' in l for l in body)
        return b''.join(bytes.fromhex(l.split('\t')[1]) for l in body)
    x=body('joint3')
    assert len(x)>4000 and x==body('scanRows')
    print('identical body bytes',len(x),hashlib.sha256(x).hexdigest())
