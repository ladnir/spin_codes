# Independent audit of the RS[4,2] 45% construction

**Verdict.** I found no defect in the [whole-code argument](../README.md) for the length-four local map. For K = 2^20 and N = 2^21, under the specified ideal independent setup, the probability that any nonzero input has output weight at most 943,718 is less than 2^-169. Weight counts 128-bit records. This conclusion is specific to these parameters and distribution.

I clarified one phrase in the specification. The identification of the input with the outer polynomial must be an F-linear isomorphism for the stated linearity and scalar-orbit argument. An arbitrary invertible identification could send a nonzero input to the zero polynomial. The native polynomial basis is linear.

## Conditions that matter

* Fix the set of nonzero source groups and the route before averaging setup. The information set for the outer interpolation is chosen from a proposed output, including its zeros. No unexposed scale is used to choose it. The remaining 256 positions in each group are nonzero. Each requires a specific unrevealed scalar. The subsequent independent uniform inputs describe a dominating measure.
* Dividing by q−1 is valid within that group set. All lanes share one scalar map. Projecting onto any nonzero lane can only shrink support. There is no extra union over four lanes.
* In a block, A is the vertical concatenation of the identity and the symmetric matrix with rows (3,2) and (2,3) in the byte field. This matrix squares to the identity. Thus AᵀA=0 and (I+AAᵀ)²=I. The returning state is uniquely determined by the packet input before the fresh diagonals act.
* The lower-left transfer includes the density divisor q^64−1. For the lower right, extending the incoming sum to include zero incurs q^64/(q^64−1). Multiplying by the refresh point cap and normalizing the outgoing bound gives q^64/(q−1)^64. A missing factor here would be a systematic error across 16,384 packets. Both implementations use the correct factors.
* Apply the fractional power to the conditional probability bound and expand over state paths before averaging the route. It applies to matrix entries, excluding mask counts. Each region uses a separate binomial denominator, with a single overall group-set union. The state runs continuously. Dense counting can omit this union because sequential inversion fixes the unique preimage of each proposed output.

## Numerical pressure tests

The two existing programs were rerun serially. A third program, [rs4.py](rs4.py), imports neither implementation. It hardcodes the low-dimensional weight enumerators, squares the polynomial matrices with ordinary row-column products, and combines the regional denominators with the group-set count. It checks every count 1 through 3,949. Once an individual bound is below 2^-300 it may keep that bound without further refinement. The dense tail starts at 3,950 and uses the larger ball bound 2^N q^D. An absent count fails the coverage assertion.

| Calculation | log₂ of upper bound |
|---|---:|
| Original Arb replay | −169.66466895614 |
| Dyadic powers and integer polynomials | −169.66429139168 |
| Separate RS[4,2] replay | −169.66466895614 |
| Direct one-group calculation alone | −169.66466895614 |
| Other sparse counts together, separate replay | below −298 |
| Dense tail, separate replay | below −62,303 |

The log values are displays. Acceptance compares the positive bound with 2^-169. The margin of about 0.66 bit above this threshold is small enough that rounding the bit count to 170 would be incorrect.

The most consequential check bypassed coefficient extraction. For r=1 there is exactly one occupied packet per region. At z=2^(-1/128) and α=23/100, let E and B be the powered empty and one-opportunity matrices. The normalized transfer is the mean of E^j B E^(31−j) over j=0,...,31. The within-packet choice cancels by block symmetry. The 128-bit-precision Arb calculation checked overlap entry by entry with the degree-one extraction. Separately, the mathematical reviewer evaluated this average using 65-digit decimal arithmetic and obtained the same leading digits. The numerical reviewer also checked the local moment identities with rational arithmetic and tested 448 ceiling-root bounds.

From the parent folder with Python 3.14.4 and python-flint 0.9.0, run serially with assertions enabled.

~~~powershell
if ((Get-PSDrive C).Free -lt 21GB) { throw 'Storage guard' }
python -B check.py 4 192
python -B integer_replay.py 4
python -B audit/rs4.py
~~~

The third calculation shares Arb with the first and uses the same mathematical majorant. None of the calculations establishes the minimum distance for a deterministic test seed. The [native checks](../native/README.md) compare evaluations of the specified linear map.
