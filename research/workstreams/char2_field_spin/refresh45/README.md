# A rate-half, 45% scan with 64 state records

The [16-bit design comparison](frontier/README.md) gives a 43.8% bound at the same rate and reports matched Peach timings against the optimized 37% and 45% encoders.

The small local code is the first implementation candidate. At K = 2^20 its entire emission step uses one fixed GF256 multiplication and three XORs per four records. The price of the proof is a larger state and more frequent full-field products per record than in the 37% design. The [independent audit](audit/README.md) and [native benchmark](native/README.md) cover the RS[4,2] variant. Its first intrinsics implementation measured 9.24 ms on Peach. RS[8,4] remains untimed.

## Result

Let F have q = 2^32 elements, with byte subfield E and intermediate field J of size 2^16. Let K = 1,048,576 and N = 2K. A record contains four F coordinates. The encoder applies one sampled F-linear map to the four lanes. Weight counts nonzero records.

**Theorem.** Sample the outer scales, permutations and refresh diagonals independently as specified below, once for all inputs. Except with probability less than the listed bound, every nonzero input gives at least 943,719 nonzero output records, strictly more than 45% of N.

| Local emission | Copies per packet | State | Setup failure upper bound | Largest term |
|---|---:|---:|---:|---:|
| RS[4,2] | 32 | 64 | 2^-169 | 1 active group |
| RS[8,4] | 16 | 64 | 2^-390 | 1 active group |

These are two separate setup experiments. A 128-bit record word with a nonzero lane contains the support of that lane. Conversely a scalar word can be placed in one lane. Hence minimum record and scalar distances agree for each setup. No lane union is needed. The result concerns ideal draws. It gives no guarantee for any particular seed, pseudorandom sampler or shorter length.

## The map

1. Divide the input into R = 4,096 groups of 256 records. Each group independently encodes one RS[512,256] word on the same fixed set of 512 distinct J nodes. Use any fixed F-linear isomorphism of the group with polynomials of degree below 256. Scale every evaluation by its own independent uniform element of F excluding zero.
2. For each of the 512 evaluation positions form one region of length R. Apply an independent uniform permutation of the R records in that region. Concatenate the regions. No positions are deleted.
3. Process in packets of 128. For local length L in {4,8} set h=L/2, m=128/L. Let A be the direct sum of m systematic RS[L,h] evaluations, with values at byte nodes 0 through h−1 interpolated to nodes 0 through L−1. Set C=Aᵀ. The persistent state Q starts at zero. With X the packet input, emit Y and update by

       Y = X + A Q
       Q' = D₂ H D₁ (Q + C X).

   H interpolates from byte nodes 0 through 63 to 64 through 127. Both diagonal matrices have 64 independent uniform nonzero F entries drawn afresh for each packet in setup. The state persists through every region boundary. Discard the final state.

[Implementation notes](CIRCUIT.md) give an explicit set of outer nodes, coefficient packing and a Peach cost model.

## Why these parameters

The 37% proof uses a count by active outer groups and two classes of carried state. We kept that argument and changed how the local marks are counted. The new bound uses four polynomials of degree L and powers of a two-by-two polynomial matrix. It avoids enumerating occupancy tuples or computing principal nullity tables.

Widening only the random inner coefficients preserves the difficulty of proving a full-field count for the byte outer. A separate [earlier argument](../../one_route_coupled_scan/PARKED_SMALL_STATE.md) loses the field advantage at the projection to byte counts. Here independent full-field scalings after one larger MDS evaluation give the required count directly.

Keeping the old ratio of 16 state coordinates per 64 outputs was also problematic. At occupancy l, a local block pays only min(h,l) independent conditions to keep the state zero. At half occupancy a four-check block of length 16 has about eight opportunities. Eight checks in that block give substantially more constraints. The larger state also makes a return from a live state to zero more expensive. Doubling the outer length halves the number of groups and reduces the cost of choosing a set of active groups. The regional coefficient extraction preserves the exact number of opportunities in every region.

In exploratory calculations even the full-field outer comparison left positive log bounds with 256 output regions and a 16-state scan. The [floating screen](screen.py) is only for design suggestions. With NumPy and SciPy, `python -B screen.py --old-geometry --mode direct 60` returns about +400 bits at r=60 for the earlier geometry with the scalar outer comparison. The current length-four proposal gives about −528 bits at r=900 via `python -B screen.py 900`. Use the directed scripts below for decisions. Positive values for a tested inequality do not decide the distance. Neither the original byte-mixer variant nor a minimal state size is settled here.

## Proof

Work with one lane. Put D = floor(0.45 N) = 943,718. Fix an active group set S of size r and the route. The source in each active group is nonzero. The setup is still random in the outer scalings and the refreshes.

### From a group to independent uniform inputs

Fix a proposed nonzero group output w. Its zero positions are unchanged by scaling. With at least 256 zeros, w is impossible. Otherwise choose 256 positions containing all the zeros, using only w to choose them. Reveal the scales there. The resulting evaluations determine at most one polynomial. Every remaining position requires a specific nonzero scale, or the proposal is impossible. Thus the expected number of sources producing w is at most (q−1)^−256. This also bounds the count at w=0 when the source must be nonzero.

Consequently the expected counting measure on group outputs is bounded pointwise by β times uniform on F^512, where β=q^512/(q−1)^256. Multiply over the r groups. In this enlarged comparison, each routed position belonging to S is an independent uniform F element. Call these positions opportunities. All others are zero. This comparison applies to any nonnegative mark after fixing the refreshes. The actual RS outputs have dependencies.

For 0<z<1, let W be the expectation of z^wt(Y) in the comparison, including all refreshes, for the full output stream. A bad word supplies at least q−1 distinct nonzero scalar multiples with the same S and the same weight. Before averaging over routes, the probability of existence for S is bounded by

    min(1, β^r W / ((q−1) z^D)) ≤ (β^r W / ((q−1) z^D))^α,   0<α≤1.

### Refresh and local rank

Every square minor of H is nonzero. A dependence on a selected set of a columns vanishing on a selected rows would give a polynomial of degree below 64 with 64−a zeros on the first nodes and a on the second. It must vanish.

Write s=64, d=q^s−1 and b=d/(q−1)^s. For a fixed nonzero input of weight a to D₂ H D₁ and a specified nonzero target of weight u, D₁ makes the a active entries independent uniform nonzero. The s−u target zeros require that many independent equations if s−u<a, and are impossible otherwise. In the first case, assigning the a−(s−u) free entries gives at most one assignment of the pivots. The chance is at most (q−1)^−(s−u). The u remaining scalings cost at most (q−1)^−u. The total point probability is at most b/d.

Within a block the evaluation nodes form an additive subgroup. Its vanishing polynomial is linearized with a constant nonzero derivative. This follows inductively by adjoining one translate and multiplying the two vanishing polynomials. Lagrange interpolation then gives zero sum over these nodes for every polynomial of degree below L−1, by taking its degree L−1 coefficient. Products of columns have degree at most 2h−2=L−2. Hence CA=0, so P=I+AC satisfies P²=I. Every subset of j columns of a local C has rank min(h,j), by interpolation.

### Four local marks

For the fixed route, track the marked state measure after each packet. It is bounded by Z at zero and B/d at every nonzero point. The initial pair is (1,0). New packet inputs are independent of this measure in the comparison. Let t=z+(1−z)/q. For l opportunities in a local block put

    T_l = t^l
    K_l = Σ_{i=0}^l binom(l,i) z^(l−i) (1−z)^i q^(−i−min(h,l−i))
    J_l = min(T_l, K_l + z^max(0,L−h+1−l))
    F_n = Σ_{i=0}^n binom(n,i) z^(n−i) (1−z)^i q^−min(h,i)
    V_l = T_l F_(L−l).

Use a product across the m blocks to obtain K,T,J,V for a packet.

* From zero, the unrestricted mark is T. To stay at zero requires CX=0. Expand each mark as z+(1−z)·1[value=0] to obtain K. Each selected zero fixes one input. The other inputs have the stated syndrome rank.
* Returning to zero requires Q=CX in characteristic two. The resulting mark is that of PX. On the l-dimensional input subspace the local P is injective, so l output coordinates form a uniform information set. Dropping the other marks gives T_l as an upper bound. When the local CX vanishes the contribution is K_l. Otherwise ACX has at least L−h+1 nonzeros and X can cancel at most l. This proves the second bound in J_l. Including quiet blocks and even the entirely quiet packet is safe for this upper bound.
* To bound transitions between nonzero states, extend the sum over incoming Q to all q^s states. For uniform Q the opportunity coordinates average to T independently of Q. On the remaining n coordinates uniform evaluation has mark F_n by the same zero expansion. Thus V bounds the required average with the normalization for all states.

Applying the refresh point bound to transitions ending nonzero gives the row update

    (Z',B') ≤ (Z,B) [ K       b T                 ]
                    [ J / d   q^s V / (q−1)^s     ].

For example the unrestricted incoming sum for the lower right has mass at most B q^s V/d. Refresh multiplies its point cap by b/d, then the B' normalization restores a factor d. If the packet has no opportunities the two off-diagonal entries vanish exactly. This is the only subtraction needed.

### Averaging permutations

Raise the scalar comparison to α after fixing the route. Expand the positive matrix product over state paths and use (Σx_i)^α ≤ Σx_i^α. This raises the four transition entries separately to α. It leaves multiplicities outside the power.

For f in {K,T,J,V} use p_f(x)=Σ_l binom(L,l) f_l^α x^l. Write M(x) for the matrix above with each packet product replaced by p_f(x)^m and each scalar multiplier raised to α. Set the two off-diagonal constant coefficients to zero. Each region contains exactly r opportunities uniformly distributed among binom(R,r) masks. Thus its mean transfer is

    H_r = [x^r] M(x)^(R/128) / binom(R,r).

Independent permutations let us multiply these matrices across regions. For a fixed r, union over the choice of S once. The resulting upper bound is

    binom(R,r) (β^r / ((q−1)z^D))^α (1,0) H_r^512 (1,1)ᵀ.

Any allowed z and α can be used separately for each r. The final column sums zero and nonzero state bounds.

For all r≥3950 together, fix the route and refreshes. Identity feedthrough allows sequential inversion. Each proposed output specifies exactly one preimage before the scan and route, thus one active set if it is realizable. Its probability is at most (q−1)^(−256·3950). Multiply by a Hamming-ball upper bound and divide by q−1 for the orbit. The two checkers use respectively (1+(q−1)z)^N/z^D and 2^N q^D for the ball. No additional group-set factor occurs in this tail.

## Checks and reproduction

On Python 3.14.4 with python-flint 0.9.0, run serially from this directory. The scripts write no result trees.

~~~powershell
if ((Get-PSDrive C).Free -lt 21GB) { throw 'Storage guard' }
python -B algebra.py
python -B toy.py
python -B check.py 4 192
python -B integer_replay.py 4
python -B check.py 8 192
python -B integer_replay.py 8
~~~

[check.py](check.py) uses Arb interval arithmetic on the displayed positive expansion. [integer_replay.py](integer_replay.py) reconstructs quiet and projected marks by MDS support counts. It selects dyadic parameters, uses ceiling square roots, multiplies integer polynomials exactly before rounding up, and finishes with upward decimal arithmetic. Its integer tilt cancels degree by degree. Both start every count below the tail at probability one and sum the final bounds. The two implementations share the mathematical inequality and use distinct parameter grids. Displayed logarithms have no role in accepting a bound.

| Local length | Arb witnesses | Arb log₂ union | Second log₂ union |
|---|---:|---:|---:|
| 4 | 150 | −169.664669 | −169.664291 |
| 8 | 104 | −391.833848 | −391.833848 |

[algebra.py](algebra.py) checks the outer factorization, the two Gram matrices and trace-dual packing. [toy.py](toy.py) checks every mask of one GF(8) block at two marks and all nonzero refresh inputs. An identity matrix in place of the MDS refresh fails its point-cap check as expected. These are local sanity checks. The proof above accounts for all messages and all counts.

The next experiment is to reduce producer traffic while preserving full-size oracle agreement and the continuous state across cosets.
