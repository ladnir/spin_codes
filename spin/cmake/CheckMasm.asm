; Compile only. Exercise the instruction and operand forms used by win64.py.
SPINCODE SEGMENT ALIGN(64) EXECUTE READ 'CODE'
ALIGN 64
vpermi2b zmm18, zmm17, zmm16
vgf2p8affineqb zmm20, zmm20, QWORD BCST [rdx+496], 0
vpxorq zmm3{k5}, zmm7, zmm15
prefetchw [rsi+rax]
SPINCODE ENDS
END
