# SPIN and earlier interleavers

## What to change before ePrint

The strongest historical correction is on page 3. An outer block code feeding two interleaved accumulators predates the recent cryptographic implementations. The most specific precedent for the regional permutation is Han, Fonseka and Dowling. Both points deserve explicit credit. The literature I found supports retaining the answer to the Bazzi–Mahdian–Spielman question with its present qualification about termination.

### Suggested text for the introduction

> One way to approach the Gilbert–Varshamov bound is to add more accumulators to RAA, each with its own global permutation. Another is to improve the local code while keeping two permutations. Graell i Amat and Le Bidan studied this approach with Hamming codes. More recently, Kolesnikov et al. developed fast Block–Accumulate–Accumulate (BAA) encoders for cryptographic applications. At rate 1/2, Peceny and Rindal report distance estimates close to the bound for carefully chosen short codes.

Sources in order are [Kliewer et al.](https://arxiv.org/abs/0810.3422), [Graell i Amat and Le Bidan, Section II](https://arxiv.org/pdf/0905.4545#page=1), [Kolesnikov et al., Section 7](https://opencryptology.org/2025/1828/versions/20261114T035012Z.pdf#page=19) and [Peceny and Rindal](https://opencryptology.org/2026/1903). The estimate belongs to the chosen-block paper. The Hamming paper's examples have different rates.

### Suggested text for related work

> Han, Fonseka and Dowling send one bit from each outer codeword to each region of the accumulator input. They vary the order of the codewords across regions to keep two active codewords from repeatedly cancelling. In their construction the bit position determines the region. In Scalable and Turbo SPIN each group independently shuffles its bits or packets before assigning one to each region. We then shuffle the entries within each region. This randomness lets us bound the probability of a low-weight output for all messages by grouping outer words according to the packet values in each group.

For the first two sentences cite [Han et al., Fig. 1 and the interleaver design section](https://ietresearch.onlinelibrary.wiley.com/doi/full/10.1049/el.2013.0876). For SPIN see [the regional definition and packet symmetry lemma](structured_spin.tex) and [the finite proof overview](turbo_spin.tex). The one-per-region rule applies to the two regional constructions. Accumulator SPIN and Random SPIN use a uniform permutation of individual bits.

## What the closest papers establish

| Work | Overlap with SPIN | Scope of the comparison |
| --- | --- | --- |
| [Park and Yang, 2002](https://doi.org/10.1049/el:20020316) | Extended Hamming–accumulate codes already pair a short outer code with accumulation. | The abstract reports simulations. Cite for lineage only. |
| [Graell i Amat and Le Bidan, 2009](https://arxiv.org/pdf/0905.4545) | In Fig. 1 and Section II, the same short binary block code encodes successive message groups. Two uniform interleavers precede two accumulators. They derive finite ensemble weight enumerators. | Section III.B explicitly describes a numerical step in the asymptotic argument. Attribute the construction and analysis without overstating the proof. |
| [Ravazzi and Fagnani, 2010](https://doi.org/10.1109/ISTC.2010.5613807) | A more general analysis of an outer code followed by multiple rate-one recursive encoders. | The [abstract](https://www.researchgate.net/publication/224186520_Minimum_distance_properties_of_multiple-serially_concatenated_codes) gives sufficient conditions with two stages for outer free distance at least three, or at least three stages for outer free distance at least two. Neither is the single-stage regime. |
| [Rosnes and Graell i Amat, 2011 preprint, Eq. 1](https://arxiv.org/pdf/1101.5966#page=2) | A uniform symbol permutation preserves counts of each nonzero symbol. Their enumerator tracks these counts. | Turbo SPIN preserves a separate multiset of four-bit values per group. Its constrained assignment to regions and binary inner encoder require further analysis. Cite this paper if discussing the history of counting packet values. |
| [Han, Fonseka and Dowling, May 2013](https://doi.org/10.1049/el.2013.0876) | A block code, one structured interleaver and one accumulator. They address one and two active outer codewords explicitly. | Their Eq. 2 is an upper bound. Table 1 reports examples meeting it. For their unpadded rate-1/2 extended BCH example, 420 blocks of eight bits give length 3,360 and reported minimum distance 22. They make no general asymptotic claim for this design. |
| [Fonseka, Dowling, Han and Hu, July 2013](https://doi.org/10.1109/LCOMM.2013.052013.122654) | Their [Sections II–III](https://www.academia.edu/53511565/Constrained_Interleaving_of_Serially_Concatenated_Codes_with_Inner_Recursive_Codes) use randomized placement and additional constraints between rows to control distances with recursive inner codes, including accumulators. | Their rows can contain several outer codewords. For the first construction, they jointly shuffle all the bits assigned to a row. This need not put exactly one bit of each word in every column. |
| [Kolesnikov et al., Section 7](https://opencryptology.org/2025/1828/versions/20261114T035012Z.pdf#page=19) | The BA family permits a block diagonal map followed by a variable number of interleaved accumulators. Setting the depth to two leaves one accumulator. | The linear-distance argument in Section 7.2 uses two accumulators. Accumulator SPIN samples independent uniform injections on logarithmically growing blocks and proves a distance bound with one accumulator. |

### Why the one-interleaver result still matters

[Bazzi, Mahdian and Spielman, Sections III.A and IV](https://www.cs.yale.edu/homes/spielman/Research/tc.pdf#page=9) ask whether logarithmic outer memory permits positive asymptotic rate and relative distance in a depth-two serial concatenation. Counting permutations alone misses the issue. An earlier block code with one interleaver can have high distance at a particular length without answering that question.

The relevant witness in the draft is [Accumulator SPIN](spin_intuition.tex). Its block length grows logarithmically and its accumulator has one bit of state. The [streaming realization](supporting_bms.tex) uses a short flush and preserves the asymptotic parameters. The [Scalable SPIN construction](structured_proof.tex) goes further by performing the two local BAA permutations inside each growing block, keeping linear total work. Turbo SPIN's seven finite guarantees serve a separate purpose.

I found no earlier result in the sources checked that supplies the same logarithmic-memory, one-interleaver guarantee. Retain “we answer yes” with the termination condition. Historical priority would require more evidence. [Expand–Accumulate, Section 3.1](https://ntt-research.com/wp-content/uploads/2023/01/Correlated-Pseudorandomness-from-Expand-Accumulate-Codes.pdf#page=15) already motivates one accumulator on cache grounds, using a sparse expander for global mixing.

## What the citation trail says

The May letter and the July article are separate publications. Reference 7 of the July article points to the group's [2012 product-code paper](https://doi.org/10.1109/LCOMM.2012.071612.121125). Its seven references do not include the May letter. The indexed bibliographies of the [2014 optical paper](https://api.openalex.org/works/W1992448392) and [subsequent wireless paper](https://api.openalex.org/works/W2508009079) both point to the July article. Han's [dissertation contents, p. 75](https://dl.nanet.go.kr/detail/KDMT22021000000956) explicitly list the bit-by-bit construction. The contents establish coverage, not a bibliographic citation.

At the time of this search, [OpenAlex](https://api.openalex.org/works/W2131308174), [Crossref](https://api.crossref.org/works/10.1049/el.2013.0876), [Semantic Scholar](https://api.semanticscholar.org/graph/v1/paper/DOI:10.1049/el.2013.0876?fields=title,citationCount,citations.title) and [OpenCitations](https://api.opencitations.net/index/v2/citations/doi:10.1049/el.2013.0876) returned no indexed citing works for the May DOI. A Google Scholar count could not be verified. These databases can miss dissertations, preprints and unlinked references, including SPIN's own citation.

The search also covered the [BMS citation list](https://api.openalex.org/works?filter=cites:W2150212378&per_page=100), related papers by Han and Fonseka, and title and full-text searches for BBRCI, constrained interleavers, Hamming–accumulate, multiple serial concatenation, symbol interleavers, vector weight enumerators and logarithmic outer memory. The Park–Yang and Ravazzi–Fagnani comparisons rely on abstracts. No claim of an exhaustive search is intended.
