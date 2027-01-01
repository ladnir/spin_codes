/* GNU as, Intel syntax, x86-64 SysV. Each entry point handles one coset.
   rdi = 128 source ZMM, rsi = 128 destination ZMM, both 64-byte aligned.
   rdx = uint64_t mats[256], mats[c] = rs8AffineMatrix(c).

   The prefix has strides 16,8,4,2. A fixed parity of a row is an entire
   independent 16-input network, with register strides 8,4,2,1.
   zmm0..15 data, 16..23 product wave, 24..30 loop-invariant matrices.

   At a node let u = x ^ c*y and v = y ^ u. When v will be the LOW
   operand of the next butterfly, defer its XOR. The high child goes
   first and forms its low result as y ^ u ^ product using vpternlogd.
   This consumes u before the low child overwrites it. Each of the
   first three wave boundaries saves four XORs per parity. */
.intel_syntax noprefix
.text

.macro mul dst, src, coeff
    vgf2p8affineqb zmm\dst, zmm\src, zmm\coeff, 0
.endm
.macro lastmul dst, src, coeff
    vgf2p8affineqb zmm\dst, zmm\src, QWORD PTR [rdx + 8*\coeff]{1to8}, 0
.endm
.macro accum dst, src
    vpxord zmm\dst, zmm\dst, zmm\src
.endm
.macro folded dst, sibling, product
    vpternlogd zmm\dst, zmm\sibling, zmm\product, 0x96
.endm
.macro readz n
    vmovdqa64 zmm\n, ZMMWORD PTR [rdi + 128*\n]
.endm
.macro writez n
    vmovdqa64 ZMMWORD PTR [rsi + 128*\n], zmm\n
.endm

/* Each coefficient is normalized(level, off + i*2^(level+1)).
   The subtree containing zero has identity lows at every level. */
.macro prefix off, a, b0,b1, c0,c1,c2,c3, d0,d1,d2,d3,d4,d5,d6,d7
.p2align 6
.globl parity\off
.type parity\off, @function
parity\off:
    mov eax,8
    mov ecx,64
    .if \off
    vpbroadcastq zmm24, QWORD PTR [rdx + 8*\a]
    vpbroadcastq zmm25, QWORD PTR [rdx + 8*\b0]
    vpbroadcastq zmm27, QWORD PTR [rdx + 8*\c0]
    .endif
    vpbroadcastq zmm26, QWORD PTR [rdx + 8*\b1]
    vpbroadcastq zmm28, QWORD PTR [rdx + 8*\c1]
    vpbroadcastq zmm29, QWORD PTR [rdx + 8*\c2]
    vpbroadcastq zmm30, QWORD PTR [rdx + 8*\c3]
.p2align 5
.Lwave\off:
    /* Start with the operands that feed the next product wave. */
    readz 14
    readz 15
    readz 12
    readz 13
    readz 10
    readz 11
    readz 8
    readz 9
    .if \off
    mul 22,14,24
    mul 23,15,24
    mul 20,12,24
    mul 21,13,24
    mul 18,10,24
    mul 19,11,24
    mul 16,8,24
    mul 17,9,24
    .endif
    readz 6
    readz 7
    readz 4
    readz 5
    readz 2
    readz 3
    readz 0
    readz 1
    .if \off
    accum 6,22
    accum 7,23
    accum 4,20
    accum 5,21
    accum 2,18
    accum 3,19
    accum 0,16
    accum 1,17
    .endif
    accum 14,6
    accum 15,7
    accum 12,4
    accum 13,5

    /* Stride 4. Registers 8..11 still need the parent XOR. */
    mul 22,14,26
    mul 23,15,26
    mul 20,12,26
    mul 21,13,26
    .if \off
    mul 18,6,25
    mul 19,7,25
    mul 16,4,25
    mul 17,5,25
    .endif
    folded 10,2,22
    folded 11,3,23
    folded 8,0,20
    folded 9,1,21
    accum 14,10
    accum 15,11
    .if \off
    accum 2,18
    accum 3,19
    accum 0,16
    accum 1,17
    .endif
    accum 6,2
    accum 7,3

    /* Stride 2. Both high children go before their low siblings. */
    mul 23,15,30
    mul 22,14,30
    mul 19,7,28
    mul 18,6,28
    mul 21,11,29
    mul 20,10,29
    .if \off
    mul 17,3,27
    mul 16,2,27
    .endif
    folded 13,9,23
    folded 12,8,22
    folded 5,1,19
    folded 4,0,18
    accum 15,13
    accum 7,5
    accum 9,21
    accum 8,20
    .if \off
    accum 1,17
    accum 0,16
    .endif
    accum 11,9
    accum 3,1

    /* Stride 1. Use the affine m64 broadcast form for single-use keys. */
    lastmul 23,15,\d7
    lastmul 19,7,\d3
    lastmul 21,11,\d5
    lastmul 17,3,\d1
    lastmul 22,13,\d6
    lastmul 18,5,\d2
    lastmul 20,9,\d4
    .if \off
    lastmul 16,1,\d0
    .endif
    folded 14,12,23
    folded 6,4,19
    folded 10,8,21
    folded 2,0,17
    accum 12,22
    accum 4,18
    accum 8,20
    .if \off
    accum 0,16
    .endif
    accum 15,14
    accum 7,6
    accum 11,10
    accum 3,2
    accum 13,12
    accum 5,4
    accum 9,8
    accum 1,0
    writez 0
    writez 1
    writez 2
    writez 3
    writez 4
    writez 5
    writez 6
    writez 7
    writez 8
    writez 9
    writez 10
    writez 11
    writez 12
    writez 13
    writez 14
    writez 15
    /* Alternate even -> odd (+64) and odd -> next row (+1984). */
    add rdi,rcx
    add rsi,rcx
    xor ecx,0x780
    dec eax
    jnz .Lwave\off
    ret
.size parity\off, .-parity\off
.endm

prefix 0,  0,  0,13,    0,22,103,113, 0,6,28,26,120,126,100,98
prefix 32, 83, 200,197, 82,68,53,35,  235,237,247,241,147,149,143,137

.section .note.GNU-stack,"",@progbits
