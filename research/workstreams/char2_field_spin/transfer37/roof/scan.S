/* SysV x86-64. rdi=src, rsi=out, rdx=doubledRoute, rcx=stripedRefresh,
   r8=rows, r9=19-vector matrix table from initTable. Positive rows
   divisible by 64 and at most 32768. Aligned streaming destination.
   State carries across all 256 regions.

   z0..3 q, z4..7 feedback, z8..11 and z18..21 alternating X buffers,
   z12..17 products / output, z22..30 fixed matrices, z31 byte selector.
   Feed the transpose from X since A^T A = 0. The loads of X for the
   following coset overlap arithmetic on both branches of this one. */
.intel_syntax noprefix
.text

/* Insert the same lane of four independent vectors. The 16-bit route
   stores 2*i, so the scaled address is precisely src + 16*i bytes. */
.macro route4 base, lane, a, b, c, d
    movzx eax,  WORD PTR [rdx+\base+2*\lane]
    movzx ebx,  WORD PTR [rdx+\base+2*\lane+8]
    movzx r14d, WORD PTR [rdx+\base+2*\lane+16]
    movzx r15d, WORD PTR [rdx+\base+2*\lane+24]
.if \lane == 0
    vmovdqa32 xmm\a, [rdi+rax*8]
    vmovdqa32 xmm\b, [rdi+rbx*8]
    vmovdqa32 xmm\c, [rdi+r14*8]
    vmovdqa32 xmm\d, [rdi+r15*8]
.else
    vinserti32x4 zmm\a, zmm\a, [rdi+rax*8], \lane
    vinserti32x4 zmm\b, zmm\b, [rdi+rbx*8], \lane
    vinserti32x4 zmm\c, zmm\c, [rdi+r14*8], \lane
    vinserti32x4 zmm\d, zmm\d, [rdi+r15*8], \lane
.endif
.endm

/* Forward and transpose of the three nonspecial cosets. For the final
   coset the freed lookahead buffer takes the first diagonal instead. */
.macro coset j, t, u, v, a, b, c, d, na, nb, nc, nd
    vgf2p8affineqb zmm12, zmm2, \t, 0
    vgf2p8affineqb zmm13, zmm3, \t, 0
    prefetcht1 [r13+256*\j]
.if \j < 3
    route4 32*(\j+1), 0, \na, \nb, \nc, \nd
.else
    vpbroadcastd zmm8,  [rcx]
    vpbroadcastd zmm9,  [rcx+4]
    vpbroadcastd zmm10, [rcx+8]
    vpbroadcastd zmm11, [rcx+12]
.endif
    vpxord zmm14, zmm0, zmm12
    vpxord zmm15, zmm1, zmm13
    vpxord zmm16, zmm14, zmm2
    vpxord zmm17, zmm15, zmm3
    vgf2p8affineqb zmm12, zmm15, \u, 0
    vgf2p8affineqb zmm13, zmm17, \v, 0
    prefetcht1 [r13+256*\j+64]
.if \j < 3
    route4 32*(\j+1), 1, \na, \nb, \nc, \nd
.else
    vpshufb zmm8,  zmm8,  zmm31
    vpshufb zmm9,  zmm9,  zmm31
    vpshufb zmm10, zmm10, zmm31
    vpshufb zmm11, zmm11, zmm31
.endif
    vpxord zmm14, zmm14, zmm12
    vpxord zmm16, zmm16, zmm13
    vpxord zmm12, zmm14, \a
    vpxord zmm13, zmm16, \c
    vpternlogd zmm14, zmm15, \b, 0x96
    vpternlogd zmm16, zmm17, \d, 0x96
    vpxord \a, \a, \b
    vpxord \c, \c, \d
    vmovntdq [rsi+256*\j],     zmm12
    vmovntdq [rsi+256*\j+64],  zmm14
    vmovntdq [rsi+256*\j+128], zmm13
    vmovntdq [rsi+256*\j+192], zmm16
    vgf2p8affineqb zmm12, \a, \u, 0
    vgf2p8affineqb zmm13, \c, \v, 0
    vpxord \a, \a, \c
    prefetcht1 [r13+256*\j+128]
.if \j < 3
    route4 32*(\j+1), 2, \na, \nb, \nc, \nd
.else
    vmovdqa64 zmm14, [r9+10*64]
    vmovdqa64 zmm15, [r9+11*64]
    vmovdqa64 zmm16, [r9+12*64]
.endif
    vpxord \b, \b, zmm12
    vpxord \d, \d, zmm13
    vgf2p8affineqb zmm12, \a, \t, 0
    vpxord \b, \b, \d
    vpxord zmm4, zmm4, \a
    vgf2p8affineqb zmm13, \b, \t, 0
    prefetcht1 [r13+256*\j+192]
.if \j < 3
    route4 32*(\j+1), 3, \na, \nb, \nc, \nd
.endif
    vpxord zmm5, zmm5, \b
    vpternlogd zmm6, \c, zmm12, 0x96
    vpternlogd zmm7, \d, zmm13, 0x96
.endm

.p2align 6
.globl scanAsm
.type scanAsm, @function
scanAsm:
    push rbx
    push r12
    push r13
    push r14
    push r15
    mov eax, 0x33
    kmovw k1, eax
    shl r8, 1
    lea r12, [r8*8+64]
    mov r11, r8
    shl r11, 8
    add r11, rdx
    vmovdqa64 zmm22, [r9]
    vmovdqa64 zmm23, [r9+64]
    vmovdqa64 zmm24, [r9+128]
    vmovdqa64 zmm25, [r9+192]
    vmovdqa64 zmm26, [r9+256]
    vmovdqa64 zmm27, [r9+320]
    vmovdqa64 zmm28, [r9+384]
    vmovdqa64 zmm29, [r9+448]
    vmovdqa64 zmm30, [r9+512]
    vmovdqa64 zmm31, [r9+576]
    vpxord zmm0, zmm0, zmm0
    vpxord zmm1, zmm1, zmm1
    vpxord zmm2, zmm2, zmm2
    vpxord zmm3, zmm3, zmm3
.LscanRegion:
    lea r10, [rdx+r8]
    lea r13, [rdi+r12]
    cmp r10, r11
    cmove r13, rdi
.p2align 5
.LscanBatch:
    route4 0, 0, 8,9,10,11
    prefetcht1 [r13]
    vpxord zmm12, zmm1, zmm3
    vpxord zmm13, zmm0, zmm2
    route4 0, 1, 8,9,10,11
    vgf2p8affineqb zmm14, zmm12, zmm22, 0
    prefetcht1 [r13+64]
    route4 0, 2, 8,9,10,11
    vpxord zmm15, zmm0, zmm1
    prefetcht1 [r13+128]
    route4 0, 3, 8,9,10,11
    vpxord zmm13, zmm13, zmm14
    route4 32, 0, 18,19,20,21
    /* First coset has only one nonzero butterfly coefficient. */
    vpxord zmm14, zmm0, zmm8
    vpxord zmm15, zmm15, zmm9
    vpxord zmm16, zmm13, zmm10
    vpternlogd zmm12, zmm13, zmm11, 0x96
    vpxord zmm6, zmm10, zmm11
    vpxord zmm4, zmm8, zmm9
    vmovntdq [rsi], zmm14
    vmovntdq [rsi+64], zmm15
    vgf2p8affineqb zmm17, zmm6, zmm22, 0
    vmovntdq [rsi+128], zmm16
    vmovntdq [rsi+192], zmm12
    route4 32, 1, 18,19,20,21
    vpxord zmm4, zmm4, zmm6
    prefetcht1 [r13+192]
    route4 32, 2, 18,19,20,21
    vpxord zmm7, zmm11, zmm17
    vpxord zmm5, zmm9, zmm7
    route4 32, 3, 18,19,20,21

    coset 1, zmm24,zmm23,zmm24, zmm18,zmm19,zmm20,zmm21, 8,9,10,11
    coset 2, zmm29,zmm25,zmm26, zmm8,zmm9,zmm10,zmm11, 18,19,20,21
    coset 3, zmm30,zmm27,zmm28, zmm18,zmm19,zmm20,zmm21, 8,9,10,11

    /* Refresh. Apply the first 16 diagonal bytes, then inverse levels 0,1. */
    vpxord zmm0, zmm0, zmm4
    vpxord zmm1, zmm1, zmm5
    vpxord zmm2, zmm2, zmm6
    vpxord zmm3, zmm3, zmm7
    vgf2p8mulb zmm0, zmm0, zmm8
    vgf2p8mulb zmm1, zmm1, zmm9
    vgf2p8mulb zmm2, zmm2, zmm10
    vgf2p8mulb zmm3, zmm3, zmm11
    vmovdqa64 zmm17, [r9+13*64]
    vmovdqa64 zmm18, [r9+14*64]
    vmovdqa64 zmm19, [r9+15*64]
    vpxord zmm1, zmm1, zmm0
    vpxord zmm3, zmm3, zmm2
    vgf2p8affineqb zmm4, zmm1, zmm14, 0
    vgf2p8affineqb zmm5, zmm3, zmm15, 0
    vpxord zmm3, zmm3, zmm1
    vgf2p8affineqb zmm6, zmm3, zmm16, 0
    vpbroadcastd zmm8,  [rcx+16]
    vpbroadcastd zmm9,  [rcx+20]
    vpbroadcastd zmm10, [rcx+24]
    vpbroadcastd zmm11, [rcx+28]
    vpxord zmm0, zmm0, zmm4
    vpxord zmm2, zmm2, zmm5
    vpxord zmm2, zmm2, zmm0
    vpxord zmm1, zmm1, zmm6
    vgf2p8affineqb zmm7, zmm2, zmm16, 0
    vpshufb zmm8,  zmm8,  zmm31
    vpshufb zmm9,  zmm9,  zmm31
    vpshufb zmm10, zmm10, zmm31
    vpshufb zmm11, zmm11, zmm31
    vpxord zmm0, zmm0, zmm7

    /* Inverse level 2. Low qwords are records 0 and 2. */
    vshufi32x4 zmm4, zmm0, zmm0, 0xa0
    vshufi32x4 zmm5, zmm1, zmm1, 0xa0
    vshufi32x4 zmm6, zmm2, zmm2, 0xa0
    vshufi32x4 zmm7, zmm3, zmm3, 0xa0
    vshufi32x4 zmm0, zmm0, zmm0, 0xf5
    vshufi32x4 zmm1, zmm1, zmm1, 0xf5
    vshufi32x4 zmm2, zmm2, zmm2, 0xf5
    vshufi32x4 zmm3, zmm3, zmm3, 0xf5
    vpxord zmm0, zmm0, zmm4
    vpxord zmm1, zmm1, zmm5
    vpxord zmm2, zmm2, zmm6
    vpxord zmm3, zmm3, zmm7
    vgf2p8affineqb zmm12, zmm0, zmm17, 0
    vgf2p8affineqb zmm13, zmm1, zmm17, 0
    vgf2p8affineqb zmm14, zmm2, zmm17, 0
    vgf2p8affineqb zmm15, zmm3, zmm17, 0
    vmovdqa64 zmm16, [r9+16*64]
    vmovdqa64 zmm20, [r9+17*64]
    vmovdqa64 zmm21, [r9+18*64]
    vpxorq zmm0{k1}, zmm4, zmm12
    vpxorq zmm1{k1}, zmm5, zmm13
    vpxorq zmm2{k1}, zmm6, zmm14
    vpxorq zmm3{k1}, zmm7, zmm15

    /* Compose both level-3 butterflies as x + c*(x + swap_halves(x)). */
    vshufi32x4 zmm4, zmm0, zmm0, 0x4e
    vshufi32x4 zmm5, zmm1, zmm1, 0x4e
    vshufi32x4 zmm6, zmm2, zmm2, 0x4e
    vshufi32x4 zmm7, zmm3, zmm3, 0x4e
    vpxord zmm4, zmm4, zmm0
    vpxord zmm5, zmm5, zmm1
    vpxord zmm6, zmm6, zmm2
    vpxord zmm7, zmm7, zmm3
    vgf2p8affineqb zmm4, zmm4, zmm18, 0
    vgf2p8affineqb zmm5, zmm5, zmm18, 0
    vgf2p8affineqb zmm6, zmm6, zmm18, 0
    vgf2p8affineqb zmm7, zmm7, zmm18, 0
    add r13, 1024
    add rdx, 128
    add rcx, 32
    add rsi, 1024
    vpxord zmm0, zmm0, zmm4
    vpxord zmm1, zmm1, zmm5
    vpxord zmm2, zmm2, zmm6
    vpxord zmm3, zmm3, zmm7

    /* Forward levels 2,1,0, then the last diagonal. */
    vshufi32x4 zmm4, zmm0, zmm0, 0xf5
    vshufi32x4 zmm5, zmm1, zmm1, 0xf5
    vshufi32x4 zmm6, zmm2, zmm2, 0xf5
    vshufi32x4 zmm7, zmm3, zmm3, 0xf5
    vshufi32x4 zmm0, zmm0, zmm0, 0xa0
    vshufi32x4 zmm1, zmm1, zmm1, 0xa0
    vshufi32x4 zmm2, zmm2, zmm2, 0xa0
    vshufi32x4 zmm3, zmm3, zmm3, 0xa0
    vgf2p8affineqb zmm4, zmm4, zmm19, 0
    vgf2p8affineqb zmm5, zmm5, zmm19, 0
    vgf2p8affineqb zmm6, zmm6, zmm19, 0
    vgf2p8affineqb zmm7, zmm7, zmm19, 0
    vpxord zmm2, zmm2, zmm6
    vpxord zmm3, zmm3, zmm7
    vgf2p8affineqb zmm6, zmm2, zmm16, 0
    vgf2p8affineqb zmm7, zmm3, zmm16, 0
    vpxord zmm0, zmm0, zmm4
    vpxord zmm1, zmm1, zmm5
    vpxord zmm0, zmm0, zmm6
    vpxord zmm1, zmm1, zmm7
    vpxord zmm3, zmm3, zmm1
    vpxord zmm2, zmm2, zmm0
    vgf2p8affineqb zmm4, zmm1, zmm20, 0
    vgf2p8affineqb zmm5, zmm3, zmm21, 0
    vpxord zmm0, zmm0, zmm4
    vpxord zmm2, zmm2, zmm5
    vpxord zmm1, zmm1, zmm0
    vpxord zmm3, zmm3, zmm2
    vgf2p8mulb zmm0, zmm0, zmm8
    vgf2p8mulb zmm1, zmm1, zmm9
    vgf2p8mulb zmm2, zmm2, zmm10
    vgf2p8mulb zmm3, zmm3, zmm11
    cmp rdx, r10
    jne .LscanBatch
    add rdi, r12
    cmp rdx, r11
    jne .LscanRegion
    sfence
    pop r15
    pop r14
    pop r13
    pop r12
    pop rbx
    ret
.size scanAsm, .-scanAsm
.section .note.GNU-stack,"",@progbits
