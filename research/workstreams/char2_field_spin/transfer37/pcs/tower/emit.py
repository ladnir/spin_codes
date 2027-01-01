"""Generate straight-line GFNI fixed-coefficient multiply-adds for Zen 4."""
out=[".intel_syntax noprefix",".text"]
def emit(line):
    out.append("    "+line)
for which in range(4):
    # SysV input row, accumulator, packed diagonal key, count in ZMMs.
    partial=which>=2
    name=f"roll{which}"
    out.extend([".p2align 6",f".globl {name}",f".type {name}, @function",name+":"])
    for j in range(16):
        emit(f"vbroadcasti32x4 zmm{j},[rdx+{16*j}]")
    emit("xor eax,eax")
    emit("shl ecx,6")
    emit(".p2align 5")
    out.append(".L"+name+":")
    def block(i):
        # Input z16..19. z20..23 hold independent diagonal sums.
        # z24..31 are two alternating banks of four products each.
        src=f"[rdi+rax+{i*64}]"
        target=lambda j:f"[rsi+rax+{64*i+j*4096}]"
        stream=[]
        put=stream.append
        put(f"vmovdqu64 zmm16,{src}")
        if partial:
            for j in range(4):put(f"vmovdqa64 zmm{20+j},{target(j)}")
        else:
            put(f"vmovdqu64 zmm20,{target(0)}")
        for j in range(1,4):put(f"vpalignr zmm{16+j},zmm16,zmm16,{j}")
        for j in range(4):
            s=24+(j%2)*4
            for a in range(4):
                v=20+j if (j and a==0 and not partial) else s+a
                put(f"vgf2p8mulb zmm{v},zmm{16+a},zmm{4*j+a}")
            if j==0 or partial:
                put(f"vpternlogq zmm{20+j},zmm{s},zmm{s+1},0x96")
                put(f"vpternlogq zmm{20+j},zmm{s+2},zmm{s+3},0x96")
            else:
                put(f"vpternlogq zmm{20+j},zmm{s+1},zmm{s+2},0x96")
                put(f"vpxorq zmm{20+j},zmm{20+j},zmm{s+3}")
                # Each 128-bit lane holds one tower word.
                put(f"vpshufd zmm{20+j},zmm{20+j},{[0,0x39,0x4e,0x93][j]}")
            if partial:put(f"vmovdqa64 {target(j)},zmm{20+j}")
        if not partial:
            put("vpternlogq zmm20,zmm21,zmm22,0x96")
            put("vpxorq zmm20,zmm20,zmm23")
            put(f"vmovdqu64 {target(0)},zmm20")
        for line in stream: emit(line)
    unroll=2 if which%2==0 else 4
    for i in range(unroll):block(i)
    emit(f"add rax,{64*unroll}")
    emit("cmp rax,rcx")
    emit("jb .L"+name)
    emit("vzeroupper")
    emit("ret")
    out.append(f".size {name}, .-{name}")
out.append('.section .note.GNU-stack,"",@progbits')
print("\n".join(out))
