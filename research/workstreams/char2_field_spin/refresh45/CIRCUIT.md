# Mapping the 45% construction to Peach

The [theorem](README.md) permits any fixed interpolation basis of the stated degrees and node sets. These choices keep most fixed operations in GF256. K = 2^20 records means 16 MiB input and 32 MiB output. Preparation is outside the proposed forward timer, as for the [37% baseline](../transfer37/roof/spacing/README.md).

## Outer

Take the AES byte field E, the degree-two extension J and degree-four extension F. The 512 nodes are the two roots of y²+y=a for every byte a. For the 128 bytes with roots in E the two roots differ by one. The remaining bytes are their translate by 0x20. If w²+w=0x20, adding w to the first set of roots supplies those of the translate. This selects 512 distinct points in J.

Represent the source by p₀(y²+y)+y p₁(y²+y) with each degree below 128. Even and odd leading degrees give an invertible representation. Evaluate both p on all bytes, then form p₀+y p₁ and its sum with p₁. This final butterfly is the only layer requiring fixed extension coefficients. Apply independent nonzero F scalings as the results go to routed scratch.

Each degree-below-128 polynomial can use an additive FFT directly. To reuse four RS[64,32] evaluations, the following equivalent factorization fixes the quotient nodes to bytes 0 through 63. Constants are hexadecimal byte values.

    L(t) = t⁴ + 7f t² + 6c t
    u = 24, v = 93, x = t/u, w₀ = (t²+ut)/(v²+uv)
    p(t) = p₀(L(t)) + x p₁(L(t)) + w₀ p₂(L(t)) + x w₀ p₃(L(t)).

Here p₀ through p₃ denote four degree-below-32 polynomials local to this factorization. The leading degrees are 4j through 4j+3. For each quotient point choose one preimage t. The four preimages are t, t+u, t+v, t+u+v. After evaluating p₀ through p₃ there are four fixed multiplies and eight XORs per column.

    a = p₀ + w₀ p₂             b = p₁ + w₀ p₃
    a' = a + p₂               b' = b + p₃
    l = a + x b               r = a' + (x + fb) b'
    return l, l+b, r, r+b'

[algebra.py](algebra.py) verifies the quotient, representatives and butterfly identities on the four basis vectors for all bytes. The direct FFT and the factored version can take different source bases. Fix the basis before testing equality of native and reference outputs.

## Local RS[4,2]

For two state values a,b the local emission is (a,b,a+s,b+s), where s=02·(a+b). The last two rows form a symmetric matrix B. Feedback from x is (x₀,x₁)+B(x₂,x₃). One multiply and three XORs produce each B application. Add payload and state separately.

Carry 64 records in 16 ZMMs. Process four blocks at once, reusing those state registers immediately for their feedback. The 37% scan carried four ZMMs. Holding the new input and output states in separate register sets would consume all 32 ZMMs. The important scheduling test is whether the 16 state registers can stay live while also issuing routed inserts, key expansion and independent products.

## Compressing the random keys

For the first native implementation use the existing 16-byte prepared table per independent scalar. Multiplication by that scalar is a 4×4 byte matrix. Four records share one vector instruction sequence but have independent coefficients. Per vector this takes four GFNI products, four byte shuffles to expand the cyclic diagonals, three dword rotations and two Boolean reductions.

A second implementation can use F = E[t]/(t⁴+t²+c t+1), c=06. In this quotient t^65536+t=33 is a nonzero byte. A linear or quadratic factor would divide both the modulus and X^65536+X, so there is none. Let Tr denote the trace to E. Use the basis P and its trace dual U.

    P = (1,t,t²,t³)
    U = (t³+t+c,t²+1,t,1)/c.

The checked pairings Tr(P_i U_j) form the identity. A product by scalar a from P coordinates to U coordinates has entries Tr(a P_i P_j). There are only seven distinct products P_i P_j. The reverse direction uses Tr(a U_i U_j). Symmetry and U₀ U₂ = U₃² leave nine products. The script verifies both directions on all 16 pairs of byte basis vectors by bilinearity and prints the four shuffle masks per direction.

* Outer input in P goes to U through the random scales. Pad seven bytes to eight. A widening load can place one key in each 128-bit lane.
* Emit and inject in U. Refresh D₁ maps U to P, H operates in P, and D₂ returns to U. Two independent prepared keys pack in 9+7 bytes per state coordinate. Use different offsets into each 16-byte lane for the two sets of masks. Reloading the packed keys after H may add L1 traffic.
* All byte-field matrices act unchanged on either representation. A contract requiring the same external basis at both ends must charge conversion. The sparse two-product J butterfly described below assumes a quadratic tower basis. In the power basis P, cost the J multiplication separately, for example as a fixed four-diagonal byte matrix. The key compression and fastest butterfly estimates have not been demonstrated together.

## Arithmetic budget

Use the [existing Peach issue model](../transfer37/roof/README.md) on a 4.5 GHz core. The table is a proposed circuit per 128 outputs, including the matching 64 inputs of outer work. Four records occupy one ZMM. This calculation assumes the ordinary 16-byte key tables. It counts vector arithmetic and permutations only. It omits mask moves, extra basis changes, prefetches, loop instructions, spills and timing dependencies.

| Stage | GFNI | Shuffles, inserts, rotates | Logic | Total |
|---|---:|---:|---:|---:|
| Two RS256 transforms | 96.125 | 0 | 208.125 | 304.25 |
| Quadratic butterfly | 24 | 8 | 40 | 72 |
| 128 outer products | 128 | 224 | 64 | 416 |
| 32 RS[4,2] blocks, both directions and additions | 16 | 0 | 112 | 128 |
| Interpolation H | 81 | 64 | 177 | 322 |
| 128 inner products | 128 | 224 | 64 | 416 |
| Routed record inserts | 0 | 96 | 0 | 96 |
| **Total** | **473.125** | **616** | **665.125** | **1754.25** |

The accounting uses the following hypotheses.

* Across four groups each RS256 evaluates both cosets with 896 vector butterflies. Choosing the zero subtree first skips 127 zero products and 127 XORs. Multiply by two and divide by 16 packets. The final 16 butterflies per packet split equally into byte and quadratic twiddles. A quadratic multiply takes two byte products, a swap and one extra XOR.
* Interpolation uses the inverse and shifted forward additive FFTs of size 64. The two central levels can be composed into (a+c(a+b),b+c(a+b)) for the normalized shift c. Eleven levels of eight vector butterflies, seven skipped zero products and eight extra central XORs give the listed arithmetic. The shuffle estimate uses two sets of four 4×4 transposes at eight shuffles each. This layout starts with index bits 2 and 3 in the record lanes and moves bits 0 and 1 into the lanes after the first two inverse levels. A matching forward change restores order.
* RS[8,4] is a second option. An estimate using its two four-point transforms gives 208 vector operations for local maps and additions, 80 more per packet. The smaller block is preferred for a first implementation.

For each stage separately the largest of V/2, GFNI, shuffles and 2(GFNI+shuffles)/3 is V/2. Thus 877.125 modeled cycles per 64 input records give **13.71 cycles/input or 3.19 ms** on this circuit. This is an optimistic issue estimate. The [37% result](../transfer37/roof/spacing/README.md) was 2.66 ms versus about 1.64 ms in the earlier model. Transferring the absolute gap gives about 4.2 ms. Transferring the ratio gives about 5.2 ms. Neither is a measured runtime. A 3.99 ms target would require about 80% of the ideal vector rate and a 5.32 ms target about 60%.

Payload input, scratch write/read, route and output total 116 MiB with 16-bit route indices and one source pass. Ordinary tables add 32 MiB each for outer and inner, giving 180 MiB or 47.2 GB/s at 4 ms. Packed tables add 16 MiB each, giving 148 MiB or 38.8 GB/s. Extra source passes and cache traffic can raise these figures. Compare the [memory controls](../transfer37/roof/hierarchy/README.md) only as reference points. Each routed region is now 64 KiB. A separate full materialization of the two RS256 streams would add a 64 MiB round trip.

**Next test.** Validate the RS[4,2] map against a dense oracle with normal prepared keys. Check the transmitted record order, continuous state, fixed multipliers and all lane assignments. Time the producer, scan and complete forward path serially. Inspect assembly for spills and measure whether vector issue, state latency or table traffic dominates before changing the representation.
