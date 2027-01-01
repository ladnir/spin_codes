/* SysV x86-64. The caller supplies 4 rows of 32 prefix ZMMs, advances
   dst and keys for the coset, aligns the output and owns the final sfence.
   rdi = prefix, rsi = dst, rdx = byte stride, rcx = keys, r8d = 0 or 32.

   Two columns stay live together. Each has registers for a,b,c,d,L,H,S,P,Q
   where L=a^c, H=b^d, S=L^H, P=a^b, Q=c^d. Keys 0..8 multiply
   S,H,L,P,b,a,Q,d,c in that order. Their products overwrite those nodes.
   Three pairs of key temporaries separate expansion from consumption. */
.intel_syntax noprefix
.section .rodata
.p2align 6
.LmixMasks:
.irp n,0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15
    .fill 16, 1, \n
.endr

.text
.macro expand2 e, o, ke, ko, mask
    vpshufb \e, \ke, \mask
    vpshufb \o, \ko, \mask
.endm
.macro mul2 e, o, ke, ko
    vgf2p8mulb \e, \e, \ke
    vgf2p8mulb \o, \o, \ko
.endm

.p2align 6
.globl mixAsm
.type mixAsm, @function
mixAsm:
    vmovdqa64 zmm28, [rip+.LmixMasks]
    vmovdqa64 zmm29, [rip+.LmixMasks+64]
    vmovdqa64 zmm30, [rip+.LmixMasks+128]
    vmovdqa64 zmm31, [rip+.LmixMasks+192]
    lea rax, [rdx+rdx*2]
    lea r9, [rcx+1152]
.p2align 5
.LmixPair:
    vpbroadcastb zmm27, r8d
    vmovdqu64 zmm9,  [rdi+64]
    vmovdqu64 zmm10, [rdi+2112]
    vmovdqu64 zmm11, [rdi+4160]
    vmovdqu64 zmm12, [rdi+6208]
    vbroadcasti32x4 zmm18, [rcx]
    vbroadcasti32x4 zmm19, [rcx+36]
    vgf2p8mulb zmm0, zmm9,  zmm27
    vgf2p8mulb zmm1, zmm10, zmm27
    vgf2p8mulb zmm2, zmm11, zmm27
    vgf2p8mulb zmm3, zmm12, zmm27
    vbroadcasti32x4 zmm20, [rcx+16]
    vbroadcasti32x4 zmm21, [rcx+52]
    expand2 zmm22, zmm23, zmm18, zmm19, zmm28
    vpxord zmm0, zmm0, [rdi]
    vpxord zmm1, zmm1, [rdi+2048]
    vpxord zmm2, zmm2, [rdi+4096]
    vpxord zmm3, zmm3, [rdi+6144]
    expand2 zmm24, zmm25, zmm18, zmm19, zmm29
    vpxord zmm9,  zmm9,  zmm0
    vpxord zmm10, zmm10, zmm1
    vpxord zmm11, zmm11, zmm2
    vpxord zmm12, zmm12, zmm3

    /* Even z0..8, odd z9..17. Peak 18 nodes + 4 packed keys +
       6 expanded keys + 4 resident shuffle masks = 32 ZMMs. */
    vpxord zmm4,  zmm0, zmm2
    vpxord zmm5,  zmm1, zmm3
    vpxord zmm13, zmm9, zmm11
    vpxord zmm14, zmm10, zmm12
    expand2 zmm26, zmm27, zmm18, zmm19, zmm30
    vpxord zmm6,  zmm4, zmm5
    vpxord zmm15, zmm13, zmm14
    vpxord zmm7,  zmm0, zmm1
    vpxord zmm8,  zmm2, zmm3
    vpxord zmm16, zmm9, zmm10
    vpxord zmm17, zmm11, zmm12
    mul2 zmm6, zmm15, zmm22, zmm23
    expand2 zmm22, zmm23, zmm18, zmm19, zmm31
    mul2 zmm5, zmm14, zmm24, zmm25
    expand2 zmm24, zmm25, zmm20, zmm21, zmm28
    mul2 zmm4, zmm13, zmm26, zmm27
    expand2 zmm26, zmm27, zmm20, zmm21, zmm29
    vpbroadcastd zmm18, [rcx+32]
    vpbroadcastd zmm19, [rcx+68]
    mul2 zmm7, zmm16, zmm22, zmm23
    expand2 zmm22, zmm23, zmm20, zmm21, zmm30
    mul2 zmm1, zmm10, zmm24, zmm25
    expand2 zmm24, zmm25, zmm20, zmm21, zmm31
    mul2 zmm0, zmm9, zmm26, zmm27
    expand2 zmm26, zmm27, zmm18, zmm19, zmm28
    vpxord zmm5,  zmm5,  zmm6
    vpxord zmm14, zmm14, zmm15
    mul2 zmm8, zmm17, zmm22, zmm23
    vpxord zmm4,  zmm4,  zmm6
    vpxord zmm13, zmm13, zmm15
    mul2 zmm3, zmm12, zmm24, zmm25
    mul2 zmm2, zmm11, zmm26, zmm27

    /* Finish the earlier low-row products first. Each output is a
       destructive three-way XOR, in row order d,c,b,a for both columns. */
    lea r10, [rsi+rdx*4]
    vpternlogd zmm1,  zmm7,  zmm5,  0x96
    vpternlogd zmm10, zmm16, zmm14, 0x96
    vpternlogd zmm0,  zmm7,  zmm4,  0x96
    vpternlogd zmm9,  zmm16, zmm13, 0x96
    add rdi, 128
    add rcx, 72
    add r8d, 2
    vpternlogd zmm3,  zmm8,  zmm5,  0x96
    vpternlogd zmm12, zmm17, zmm14, 0x96
    vpternlogd zmm2,  zmm8,  zmm4,  0x96
    vpternlogd zmm11, zmm17, zmm13, 0x96
    vmovntdq [rsi],       zmm3
    vmovntdq [rsi+rdx],   zmm2
    vmovntdq [rsi+rdx*2], zmm1
    vmovntdq [rsi+rax],   zmm0
    vmovntdq [r10],       zmm12
    vmovntdq [r10+rdx],   zmm11
    vmovntdq [r10+rdx*2], zmm10
    vmovntdq [r10+rax],   zmm9
    lea rsi, [rsi+rdx*8]
    cmp rcx, r9
    jne .LmixPair
    ret
.size mixAsm, .-mixAsm
.section .note.GNU-stack,"",@progbits
