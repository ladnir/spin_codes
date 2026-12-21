#!/usr/bin/env python3
"""Generate the Linux x86-64 128-bit RS8 forward scatter, one group per loop."""
from pathlib import Path
import argparse
import re


def transpose(m):
    return sum(((m >> (8*(7-i)+j)) & 1) << (8*(7-j)+i)
               for i in range(8) for j in range(8))


# System V registers: rdi input, rsi disjoint aligned output, rdx adjoint
# matrices, rcx packet byte offsets (uint32), r8 remaining groups.
# The caller issues sfence before handing the output to the inner encoder.
# Even packet indices select pairs of cache lines. Only the two mixed
# schedules need explicit write-prefetches for their cached destinations.
POLICIES = {
    "cached": tuple(range(0, 64, 2)),
    "mixed": (2, 8, 14, 20, 26, 34, 40, 46, 52, 58),
    "sparse": (2, 18, 34, 50),
    "stream": (),
}
ORDER = (6, 7, 3, 2, 5, 4, 1, 0)


# Slots 8..23 carry the eight columns of a plane pair across the back edge.
# Each 3 KiB buffer holds planes 0..5. Planes 6 and 7 stay in ZMM8..23.
# The four packing phases follow columns 7, 2, 4 and 0 respectively.
# Each entry specifies (pack instructions completed, temporary register)
# for an output pair deferred into the next group's pack.
DEFER = (
    ((6, 7), (36, 23)),
    ((8, 13), (20, 20), (32, 21), (48, 6)),
    ((6, 6), (16, 12), (26, 13), (36, 14)),
    ((7, 2), (17, 2), (28, 2)),
)
# First four even symbols, then four odd symbols, then two parity temporaries.
# Registers are reused only after the deferred stores consuming them.
PACK_REGS = (
    (2, 3, 7, 21, 5, 4, 20, 22, 6, 0),
    (2, 7, 14, 5, 4, 13, 15, 20, 12, 3),
    (1, 6, 5, 3, 2, 7, 12, 13, 4, 0),
)


def stack(c, p):
    assert 0 <= p < 6
    return 64*(6*c+p)


def slot(c,h):
    return 8+2*c+h


def carry_pair():
    """Pack the last two planes directly into their loop-carried registers."""
    p = 6
    lines=[]
    op=lines.append
    for s in range(4):
        a=64*(4*p+s)
        x,y=slot(s,0),slot(s,1)
        op(f"vmovdqu64 zmm{x}, [rdi+{a}]")
        op(f"vmovdqu64 zmm{y}, [rdi+{a+256}]")
        op(f"vmovdqa64 zmm0, zmm{x}")
        op(f"vpermt2b zmm0, zmm29, zmm{y}")
        op(f"vpermt2b zmm{x}, zmm28, zmm{y}")
        op(f"vgf2p8affineqb zmm{y}, zmm31, zmm{x}, 0")
        op(f"vgf2p8affineqb zmm{x}, zmm31, zmm0, 0")
    for h in (0,1):
        a,b,c,d = (slot(i,h) for i in range(4))
        v0,v1,v2,v3 = (slot(i,h) for i in range(4,8))
        op(f"vpxorq zmm{v2}, zmm{c}, zmm{a}")
        op(f"vpxorq zmm{v3}, zmm{d}, zmm{b}")
        op(f"vpxorq zmm{v1}, zmm{b}, zmm{a}")
        op(f"vpxorq zmm{v3}, zmm{v3}, zmm{v2}")
        op(f"vgf2p8affineqb zmm{v0}, zmm{v1}, zmm24, 0")
        op(f"vgf2p8affineqb zmm0, zmm{v2}, zmm25, 0")
        op(f"vpternlogq zmm{v0}, zmm{a}, zmm{v3}, 0x96")
        op(f"vgf2p8affineqb zmm1, zmm{v3}, zmm25, 0")
        op(f"vpternlogq zmm{v0}, zmm0, zmm1, 0x96")
        op(f"vpternlogq zmm{v1}, zmm1, zmm{v0}, 0x96")
        op(f"vgf2p8affineqb zmm0, zmm{v3}, zmm24, 0")
        op(f"vpternlogq zmm{v2}, zmm0, zmm{v0}, 0x96")
        op(f"vpxorq zmm{v3}, zmm{v3}, zmm{v0}")
        op(f"vpternlogq zmm{v3}, zmm{v1}, zmm{v2}, 0x96")
    return lines


def spill_pair(p, dst, regs):
    """Write two of the six scratch planes of the next group."""
    lines = []
    op = lines.append

    def save(c, plane, reg):
        op(f"vmovdqa64 [{dst}+{stack(c,plane)}], zmm{reg}")

    for s in range(4):
        a = (4*p+s)*64
        x,y = regs[s],regs[s+4]
        t = regs[8]
        op(f"vmovdqu64 zmm{x}, [rdi+{a}]")
        op(f"vmovdqu64 zmm{y}, [rdi+{a+256}]")
        op(f"vmovdqa64 zmm{t}, zmm{x}")
        op(f"vpermt2b zmm{t}, zmm29, zmm{y}")
        op(f"vpermt2b zmm{x}, zmm28, zmm{y}")
        op(f"vgf2p8affineqb zmm{y}, zmm31, zmm{x}, 0")
        op(f"vgf2p8affineqb zmm{x}, zmm31, zmm{t}, 0")
        save(s,p,x)
        save(s,p+1,y)
    for h in range(2):
        q = p+h
        a,b,c,d = regs[4*h:4*h+4]
        t,u = regs[8:10]
        # v=y2+y0, w=y3+y1+v, u'=y1+y0. The last two results
        # overwrite the temporaries used for the byte multiplications.
        op(f"vpxorq zmm{c}, zmm{c}, zmm{a}")
        op(f"vpternlogq zmm{d}, zmm{b}, zmm{c}, 0x96")
        op(f"vpxorq zmm{b}, zmm{b}, zmm{a}")
        op(f"vgf2p8affineqb zmm{t}, zmm{b}, zmm24, 0")
        op(f"vgf2p8affineqb zmm{u}, zmm{c}, zmm25, 0")
        op(f"vpternlogq zmm{a}, zmm{d}, zmm{t}, 0x96")
        op(f"vgf2p8affineqb zmm{t}, zmm{d}, zmm25, 0")
        op(f"vpternlogq zmm{a}, zmm{t}, zmm{u}, 0x96")
        op(f"vpternlogq zmm{b}, zmm{t}, zmm{a}, 0x96")
        op(f"vgf2p8affineqb zmm{t}, zmm{d}, zmm24, 0")
        op(f"vpternlogq zmm{t}, zmm{c}, zmm{a}, 0x96")
        op(f"vpxorq zmm{u}, zmm{d}, zmm{a}")
        op(f"vpternlogq zmm{u}, zmm{b}, zmm{t}, 0x96")
        for j,r in enumerate((a,b,t,u)):
            save(4+j,q,r)
    return lines


def column(col, free, parallel):
    """Use the resident pair in place. No copy to or from scratch."""
    lines=[]
    op=lines.append
    def half(h, pool):
        seq=[]
        regs=list(pool[:8])
        assert len(regs)==8 and slot(col,h) not in regs
        regs.insert(3,slot(col,h))
        a,b,c,d,e,f,g,i,j=regs
        for k,v in enumerate((a,b,c,d)):
            p=2*k+h
            if k<3:
                seq.append(f"vmovdqa64 zmm{v}, [r13+{stack(col,p)}]")
        seq += [f"vpxorq zmm{e}, zmm{a}, zmm{b}",
                f"vpxorq zmm{f}, zmm{c}, zmm{d}",
                f"vpxorq zmm{g}, zmm{a}, zmm{c}",
                f"vpxorq zmm{i}, zmm{b}, zmm{d}",
                f"vpxorq zmm{j}, zmm{e}, zmm{f}"]
        for idx in (8,6,7,5,2,0,1,3,4):
            v = (j,g,i,e,a,b,f,c,d)[idx]
            m = f"QWORD PTR [rdx+{72*col+8*idx}]"
            m += "{1to8}"
            seq.append(f"vgf2p8affineqb zmm{v}, zmm{v}, {m}, 0")
        seq += [f"vpxorq zmm{f}, zmm{f}, zmm{d}",
                f"vpxorq zmm{c}, zmm{c}, zmm{d}"]
        for v,x,y in ((j,i,f),(g,i,c),(e,b,f),(a,b,c)):
            seq.append(f"vpternlogq zmm{v}, zmm{x}, zmm{y}, 0x96")
        for v in (j,g,e,a):
            seq.append(f"vgf2p8affineqb zmm{v}, zmm30, zmm{v}, 0")
        return seq,(j,g,e,a)
    left,lo=half(0,free)
    if parallel:
        right,hi=half(1,free[8:])
        for x,y in zip(left,right):
            op(x)
            op(y)
    else:
        pool=[r for r in free+[slot(col,0)] if r not in lo]
        # Column 7 must release the borrowed constants before packing starts.
        if col==7:
            pool=[r for r in pool if r<24]
            pool.insert(1,24)
        right,hi=half(1,pool)
        lines.extend(left+right)
    tmp=next(r for r in free if r not in lo+hi)
    return lines,list(zip(lo,hi)),tmp


def write_pair(col, k, pair, tmp, cached):
    x,y=pair
    assert tmp not in pair
    index = 8*col+2*k
    opcode = "vmovdqa64" if index in cached else "vmovntdq"
    lines = [f"vmovdqa64 zmm{tmp}, zmm{x}",
             f"vpermt2b zmm{tmp}, zmm27, zmm{y}",
             f"vpermt2b zmm{x}, zmm26, zmm{y}"]
    for j,r in enumerate((tmp,x)):
        lines.append(f"mov eax, DWORD PTR [rcx+{4*(index+j)}]\n    {opcode} [rsi+rax], zmm{r}")
    return lines


# Choose the registers for the first column so its last packets occupy
# registers that the next column won't touch until late in its arithmetic.
FIRST_REGS = (
    (31, 25, 3, 24, 2, 6, 7, 4, 1, 5, 0),
    (23, 22, 3, 21, 2, 7, 20, 5, 1, 6, 0, 4),
    (13, 23, 3, 12, 22, 15, 2, 14, 7, 21, 1, 6, 20, 5, 0, 4),
    (15, 22, 6, 13, 21, 23, 5, 0, 14, 20, 4, 12, 19, 16, 3, 7, 18, 2, 17, 1),
)
# (instructions completed in the second column, unpack temporary)
FIRST_STORES = (
    ((0, 0), (5, 20), (7, 20), (48, 21)),
    ((0, 0), (6, 14), (30, 6), (33, 14)),
    ((0, 0), (4, 2), (8, 4), (14, 18)),
    ((0, 1), (4, 0), (8, 0), (14, 10)),
)


def regs(line):
    return list(map(int, re.findall(r'zmm(\d+)', line)))


def overlap(stage, first_pairs, math, pairs, pool, cached):
    """Issue each first-column pair before the next use of either register."""
    # Check temporaries against the second column's live set at each cut.
    live = {r for pair in pairs for r in pair}
    cuts = [live.copy()]
    for line in reversed(math):
        dst, *src = regs(line)
        op = line.split()[0]
        assert op in ('vpternlogq', 'vmovdqa64', 'vpxorq', 'vgf2p8affineqb')
        if op != 'vpternlogq':
            live.discard(dst)
        live.update(src)
        cuts.append(live.copy())
    cuts.reverse()

    pending = {r for pair in first_pairs for r in pair}
    assert pending <= set(pool) and len(pending) == 8
    start = 0
    for k, (stop, tmp) in enumerate(FIRST_STORES[stage]):
        assert start <= stop <= len(math)
        assert all(pending.isdisjoint(regs(line)) for line in math[start:stop])
        assert tmp in pool and tmp not in pending | cuts[stop]
        yield from math[start:stop]
        yield from write_pair(ORDER[2*stage], k, first_pairs[k], tmp, cached)
        pending.difference_update(first_pairs[k])
        start = stop
    assert not pending
    yield from math[start:]


def group_body(cached):
    """Scatter g while packing g+1. Track live planes at generation time."""
    body = []
    free = list(range(8))
    for i,col in enumerate(ORDER):
        if i==7:
            # Avoid the first registers overwritten by carry_pair.
            free.sort(key=lambda r: (r==0 or 8<=r<16,r))
            free[15],free[14] = free[14],free[15]
        # Borrow three packing constants while both halves must run serially.
        pool = free+([24,25,31] if i<2 else [])
        stage = i//2
        if i%2 == 0:
            assert sorted(pool) == sorted(FIRST_REGS[stage])
            pool = list(FIRST_REGS[stage])
        math,pairs,tmp = column(col,pool,i>=4)
        free.extend((slot(col,0),slot(col,1)))
        if i%2 == 0:
            body.extend(math)
            first_pairs = pairs
            continue
        body.extend(overlap(stage, first_pairs, math, pairs, pool, cached))
        delayed = DEFER[stage]
        count = 4-len(delayed)
        for k in range(count):
            body.extend(write_pair(col,k,pairs[k],tmp,cached))
        if not delayed:
            continue

        pending = {v for pair in pairs[count:] for v in pair}
        assert pending <= set(free) and len(pending)==2*len(delayed)
        if i==1:
            for r in (24,25,31):
                body.append(f"vmovdqa64 zmm{r}, [rip+.Lconst{r}]")
        pack = (spill_pair(2*stage,"r12",PACK_REGS[stage]) if stage<3
                else carry_pair())
        # Reject a schedule touching a deferred output, an unconsumed plane
        # or a temporary still needed by this pack.
        def touched(lines):
            return set(map(int,re.findall(r'zmm(\d+)', ' '.join(lines)))) - set(range(24,32))
        assert touched(pack) <= set(free)
        start = 0
        for k,(stop,temp) in enumerate(delayed,count):
            assert start <= stop <= len(pack)
            assert not pending & touched(pack[start:stop])
            assert temp in free and temp not in pending | touched(pack[:stop])
            body.extend(pack[start:stop])
            body.extend(write_pair(col,k,pairs[k],temp,cached))
            pending.difference_update(pairs[k])
            start = stop
        assert not pending
        body.extend(pack[start:])
    return body


def space_stores(body, hints):
    """Slide second-column stores through the pack, retaining address pairs."""
    # Count individual instructions, including both input prefetches. Keep
    # address loads atomic with their consumers. No extra registers or loads.
    lines = []
    for op in body:
        if op.startswith("mov eax,"):
            lines.append(op)
        else:
            lines.extend(op.split("\n    "))
    issue = [[] for _ in range(len(lines)+1)]
    for i, line in enumerate(lines):
        if not line.startswith("mov eax,"):
            continue
        addr, store = line.split("\n    ")
        index = int(addr.split("+")[1][:-1])//4
        reg, = regs(store)
        delay = (8, 24)[index%2] if index//8 in ORDER[1::2] else 0
        j = i+1
        while delay and j < len(lines):
            op = lines[j]
            if not op.startswith("mov eax,"):
                if reg in regs(op):
                    break
                delay -= 1
            j += 1
        issue[j].append(line)
    ordered = []
    for i, op in enumerate(lines):
        ordered.extend(issue[i])
        if not op.startswith("mov eax,"):
            ordered.append(op)
    ordered.extend(issue[-1])

    # Spread prefetchw requests across 70% of a group, starting halfway
    # through it and wrapping at the loop end. A cut in a two-instruction
    # store rounds down so eax always reaches the corresponding store.
    length = sum(1+op.count("\n") for op in ordered)
    at = {(i*length*70//(100*len(hints)) + length//2) % length: op
          for i, op in enumerate(hints)}
    assert len(at) == len(hints)
    pos = 0
    for op in ordered:
        for _ in range(1+op.count("\n")):
            if pos in at:
                yield at[pos]
            pos += 1
        yield op


def generate(cpp=False, policy="mixed", masm=False):
    cached = POLICIES[policy]
    hints = cached if policy != "cached" else ()
    symbol = "spin_scatter_asm" if policy == "mixed" else "spin_scatter_" + policy
    code = []
    emit = code.append
    emit(""".intel_syntax noprefix
.section .rodata
.p2align 6""")
    constants = [bytes.fromhex("8040201008040201")*8, bytes.fromhex("0102040810204080")*8]
    constants += [bytes(16*(7-c)+8*i+b for b in range(8) for c in range(8)) for i in range(2)]
    constants += [bytes(8*b+4*i+c for c in range(4) for b in range(16)) for i in range(2)]
    constants += [transpose(m).to_bytes(8, "little")*8
                  for m in (0x060c0b0560c0b050, 0x0803060c803060c0)]
    for i, data in enumerate(constants):
        emit(f".Lconst{31-i}: .byte " + ",".join(map(str, data)))
    emit(""".text
.globl spin_scatter_asm
.hidden spin_scatter_asm
.type spin_scatter_asm, @function
.p2align 6
spin_scatter_asm:
    .cfi_startproc
    test r8, r8
    je .Ldone
    push rbp
    .cfi_def_cfa_offset 16
    .cfi_offset rbp, -16
    mov rbp, rsp
    .cfi_def_cfa_register rbp
    push rbx
    .cfi_offset rbx, -24
    sub rsp, 32
    mov [rbp-32], r14
    .cfi_offset r14, -48
    and rsp, -64
    sub rsp, 1536
    mov byte ptr [rsp], 0
    sub rsp, 1536
    mov byte ptr [rsp], 0
    sub rsp, 3072
    mov byte ptr [rsp], 0
    mov [rbp-16], r12
    .cfi_offset r12, -32
    mov [rbp-24], r13
    .cfi_offset r13, -40
    lea r12, [rsp+3072]
    mov r13, rsp""")
    body_start = len(code)
    for r in (*range(26,32),24,25):
        emit(f"    vmovdqa64 zmm{r}, [rip+.Lconst{r}]")

    prime_start = len(code)
    # Prime both the first scratch buffer and the loop-carried registers.
    for p in (0,2,4):
        code.extend("    "+s for s in spill_pair(p,"r13",list(range(10))))
    code.extend("    "+s for s in carry_pair())
    prime = code[prime_start:]
    # Clamp the final speculative pack and every prefetch to live groups.
    # rdi already points one group ahead, so a 12-group prefetch needs
    # more than 13 groups remaining. The same bound covers rdx and rcx.
    # The last speculative pack only updates scratch and registers.
    emit("""    .p2align 6
.Lgroup:
    lea rax, [rdi+2048]
    cmp r8, 1
    cmova rdi, rax
    cmp r8, 13""")
    pf = []
    for reg,src,n in (("r9","rdi",32),("r10","rdx",9),("r11","rcx",4)):
        emit(f"    lea {reg}, [{src}+{64*n*12}]\n    cmovbe {reg}, {src}")
        # Stage the sequential input through L2, then request it for L1
        # one pack ahead. Both pointers clamp under the same comparison.
        for j in range(n):
            request = f"prefetcht1 [{reg}+{j*64}]"
            if src == "rdi":
                request += f"\n    prefetcht0 [r14+{j*64}]"
            pf.append(request)
    emit("    lea r14, [rdi+2048]\n    cmovbe r14, rdi")
    emit("    lea rbx, [rcx+1024]\n    cmp r8, 4\n    cmovbe rbx, rcx")
    writes = [f"mov eax, DWORD PTR [rbx+{4*j}]\n    prefetchw [rsi+rax]"
           for k in hints for j in (k,k+1)]
    body = group_body(cached)
    # Preserve the input lookahead cadence across all prefetch slots.
    swap = ["mov rax, r12", "mov r12, r13", "mov r13, rax"]
    length = len(body) + len(swap)
    for i,s in reversed(list(enumerate(pf))):
        body.insert(i*length//(len(pf)+len(writes)),s)
    schedule = list(space_stores(body, writes))
    if cpp:
        from intrinsics import outer
        return outer(constants, prime, schedule, symbol)
    code.extend("    "+line for line in schedule)
    code.extend("    "+line for line in swap)
    emit("""    add rdx, 576
    add rcx, 256
    dec r8
    jne .Lgroup""")
    if masm:
        import win64
        table = {f'const{31-i}':data for i, data in enumerate(constants)}
        return win64.emit(symbol, table, code[body_start:], 5, scratch=6144)
    emit("""    vzeroupper
    mov r14, [rbp-32]
    .cfi_restore r14
    mov r12, [rbp-16]
    mov r13, [rbp-24]
    .cfi_restore r12
    .cfi_restore r13
    mov rbx, [rbp-8]
    .cfi_restore rbx
    mov rsp, rbp
    pop rbp
    .cfi_def_cfa rsp, 8
    .cfi_restore rbp
.Ldone:
    ret
    .cfi_endproc
.size spin_scatter_asm, .-spin_scatter_asm
.section .note.GNU-stack,"",@progbits""")
    return "\n".join(code).replace("spin_scatter_asm", symbol)+"\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    target = parser.add_mutually_exclusive_group()
    target.add_argument('--cpp', action='store_true', help='emit C++ AVX-512 intrinsics')
    target.add_argument('--masm', action='store_true', help='emit Windows x64 assembly')
    parser.add_argument("--policy", choices=POLICIES, default="mixed")
    args = parser.parse_args()
    args.output.write_bytes(generate(args.cpp, args.policy, args.masm).encode("ascii"))
