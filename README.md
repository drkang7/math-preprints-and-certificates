# Mathematical preprints and proof certificates

[中文导读](README.zh-CN.md) · [Verification guide](REPRODUCIBILITY.md) · [File manifest](RELEASE.json)

## Symmetry in Conway’s 99-graph problem

**[Automorphisms and rook grids in a putative Conway 99-graph](collections/conway/main.pdf)** brings together the order-three exclusion, the involution-fixed-point bound, and the global grid estimates. The existence of the graph remains open.

A putative graph admits no automorphism of order three. Together with the published group restrictions its automorphism group has order at most two. In the last branch, two row generators separately exhausted 146,872 incidence tables. They share some pruning arguments. Their search trees had different node counts for 82,884 tables. [Published group restrictions](https://alco.centre-mersenne.org/articles/10.5802/alco.418/) · [Complete replay records](papers/conway-order-three/audits/FINAL-EMPTY.md)

An earlier project announced the order-three exclusion in its summary. Its corrected chapter describes the fixed-point-free case as unfinished. The manuscript records both statements. [Earlier summary](https://github.com/tonykoval/hunting-srg99/blob/bfce55c0a02be132e0f85bfa38109fe3df72ea35/README.md) · [Corrected chapter, §6.3](https://github.com/tonykoval/hunting-srg99/blob/bfce55c0a02be132e0f85bfa38109fe3df72ea35/part3_frontier/ch06_frontier.html)

The three component reports retain their original numbering.

- **[No automorphism of order three in a Conway 99-graph](papers/conway-order-three/main.pdf).** Excludes the free order-three action by exhausting the orbit matrices. [Source and checks](papers/conway-order-three/)
- **[The contact graph of triangles in six rook grids](papers/conway-red-lines/main.pdf).** The contact components are isolated vertices, edges or triangles. At most seven grids pass through the unique fixed point of an involution. [Source and checks](papers/conway-red-lines/)
- **[Rook grids in a strongly regular graph with parameters (99,14,1,2)](papers/conway-grids/main.pdf).** At most 107 grids overall and 14 through a vertex. The global count gives at least 2,232 percolating nonadjacent pairs. [Source and checks](papers/conway-grids/)

## The ternary Hamming cube and a convolution counterexample

- **[Ternary Hamming subgraphs of strongly regular graphs with common-neighbor numbers one and two](papers/conway-hamming/main.pdf).** The 27-point ternary cube cannot embed in a Conway graph even after three deletions. The smallest strongly regular host with the stated common-neighbor numbers has 243 points. [Source and checks](papers/conway-hamming/) [Guseinov’s question, p. 14](https://ndownloader.figshare.com/files/41679612#page=14)
- **[Small norms of signed sums of translates of a nonnegative sequence](papers/hinrichs-vybiral/main.pdf).** A 35-term integer example violates Conjecture 6. Its squared energy is 3,976 against the proposed lower bound of 27,900/7. The paper also bounds the extremal norm when the negative mass is prescribed. [Source and checks](papers/hinrichs-vybiral/) [Original conjecture, eq. (14)](https://people.fjfi.cvut.cz/vybirja2/publ/Vybiral19.pdf#page=11)

## Nine-dimensional cap sets

- **[Rigidity of the FunSearch and Holden caps](papers/cap-rigidity/main.pdf).** A cap larger than Holden’s published example must delete at least 36 of the old points. In the specified 32-address template, deleting D regular points gives an upper bound of 1,104 − ⌈D/2⌉. [Source and checks](papers/cap-rigidity/) The record coordinates are due to Holden. [Construction](https://arxiv.org/abs/2611.19543) · [Data and license](papers/cap-rigidity/data/)

## Goldbach-related estimates

These papers concern particular singular series, divisor sums, residue classes and finite ranges. The unrestricted binary Goldbach conjecture and the pointwise estimate R2.H3 remain open.

- **[Prime factors and one-sided fluctuations in a truncated Goldbach singular series](papers/goldbach-short-divisors/main.pdf).** A general exponent in terms of the zeta-zero abscissa, its conditional RH specialization, and an exact minimizer. [Source and checks](papers/goldbach-short-divisors/)
- **[Oscillations and local bounds for a Goldbach divisor tail](papers/goldbach-long-divisors/main.pdf).** Two-sided oscillations and moment estimates for a Möbius divisor tail, with separate RH, Dirichlet GRH and minor-arc hypotheses. [Source and checks](papers/goldbach-long-divisors/)
- **[Goldbach divisor tails on polynomial values](papers/goldbach-polynomial-families/main.pdf).** Sparse polynomial inputs and correlations under the hypotheses and cutoff ranges in the paper. [Source and checks](papers/goldbach-polynomial-families/)
- **[Smooth divisor bands above the square root in the binary Goldbach convolution](papers/goldbach-smooth-moduli/main.pdf).** Unconditionally removes a family of smooth moduli above the square-root threshold. The complementary range remains open. [Source and checks](papers/goldbach-smooth-moduli/)
- **[A small Goldbach number in every admissible residue class](papers/goldbach-residue-classes/main.pdf).** Explicit bounds under Dirichlet GRH for the least sum of two distinct odd primes in an admissible class, with quantitative multiplicity. [Source and checks](papers/goldbach-residue-classes/)
- **[Large values of dilated prime-tuple singular series and the binary Goldbach function](papers/goldbach-large-values/main.pdf).** Rare upper tails, concentration and fluctuations of singular series and prime-pair counts in the stated ranges. [Source and checks](papers/goldbach-large-values/)
- **[A critical second moment for reflected perturbations of a Goldbach divisor sum](papers/goldbach-reflected-weights/main.pdf).** Perturbs weights on prime support to test what short sums can control. Its counterexamples use the perturbed weights. [Source and checks](papers/goldbach-reflected-weights/)
- **[The largest values of a Goldbach divisor tail up to 1.4 billion](papers/goldbach-finite-tail/main.pdf).** Certifies the finite range through 1.4 billion. The unique maximum occurs at 58,354, and 105 even integers exceed the normalized threshold 2/5 in the stated interval. [Source and checks](papers/goldbach-finite-tail/)

Two companion expositions treat the additive interval argument and the leading-class computation separately.

- **[An additive Selberg integral and numerical lengths for short Goldbach intervals](papers/goldbach-short-intervals/main.pdf).** Standalone exposition of the short-interval argument also included in the long-divisor paper. [Source and checks](papers/goldbach-short-intervals/)
- **[The five largest normalized least sums of two distinct odd primes in a residue class](papers/goldbach-five-leading-classes/main.pdf).** Companion exposition of the five leading residue classes and the explicit large-modulus multiplicity estimate. [Source and checks](papers/goldbach-five-leading-classes/)

The short-divisor decomposition also has a Lean contribution to the original public project. Its pull request credits the other contributors and identifies the formalized statements. [Original contribution](https://github.com/lefttosolve2/open-math-agents/pull/174324)

## Research provenance

OpenAI Codex developed the arguments, wrote the manuscripts, and prepared the computational checks in a human-directed project. The papers credit their mathematical inputs and reused data. These research preprints await external peer review.
