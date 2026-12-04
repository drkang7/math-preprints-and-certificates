# Excluding the free order-three action

For every finite simple strongly regular graph with parameters \((99,14,1,2)\), an automorphism of order three is impossible. Behbahani and Lam exclude all other prime orders except two. Cesarz and Woldar prove that an even automorphism-group order divides six. Cauchy's theorem therefore leaves the trivial group and the cyclic group of order two. The existence of the graph and the possibility of an involution remain open. [Behbahani and Lam](https://doi.org/10.1016/j.disc.2010.10.005) · [Cesarz and Woldar](https://doi.org/10.5802/alco.418)

## Logical dependencies and finite domains

Every bound is finite. There are no asymptotic parameters. Start with any such graph and any automorphism of order three. The free action gives a 33-row orbit matrix. Its integral and Eisenstein character blocks agree modulo the prime over three, which forces six triangular and twenty-seven independent orbits. Ishida's Proposition 8.7 already gives displacement count 18 in the free case. [Ishida](https://arxiv.org/html/2606.29183v2#S8.SS4)

For each graph on the six distinguished indices, the Gram and signed-root moment conditions leave 26 classes. The nonempty classes contribute 2,349 naturally terminated profiles. For the empty class the two moment equations admit 154,087 canonical word tables. One zero-exception class fails the congruence in the paper. The 14, 447 and 6,753 low-support tables have full-row search archives. The remaining 146,872 are covered below.

| Exceptional support | Classes | Zero completions at threshold 4 | Additional exclusions at threshold 3 |
|---:|---:|---:|---:|
| 15 | 36,222 | 36,222 | 0 |
| 18 | 66,729 | 66,728 | 1 |
| 21 | 38,673 | 38,597 | 76 |
| 24 | 5,162 | 4,903 | 259 |
| 27 | 86 | 68 | 18 |
| Total | 146,872 | 146,518 | 354 |

The primary terminal trees visited 42,062,174 nodes. The certificate gives the canonical word table, its stratum and index, successful threshold, node count and input digest for every case. Its SHA-256 is cbf7e3c1dee9aded488072a1379c073aee648426b633bb07d2c1ac6aac1c5ed8. [Corpus](../certificates/complete-empty/exhausted.tsv.gz) · [Standalone verifier](../certificates/complete-empty/verify_empty.py)

## Independent attacks

- Every full completion supplies its rows on all 27 columns. An index whose own row is omitted still appears in dot products and Schur-complement inequalities. A permutation of equal words preserves the cutoff because the weights are equal. At each pivot the signature partition is refined for all still-unfixed columns.
- The primary algorithm splits the coordinates into thirteen and fourteen. The second algorithm enumerates subsets of a prescribed size in strictly increasing order and matches the six coordinate sums directly. It reverses the 27 coordinates of each table and shares the proved Gram recurrence.
- A successful partial assignment advances to the lower cutoff. A timing interruption cannot close a case. The frozen archive uses only terminal exclusions, and the public native replay has no time limit.
- At exceptional support 24, index 54 has a genuine four-row assignment at threshold 4. An independent Python implementation verifies each diagonal, both doubled positions, all six support sums, all pair dot products and 27 positive-semidefinite principal matrices. The same table has no extension at threshold 3, by a 157-node reverse-coordinate search. [Positive partial witness](positive-partial-control.txt)
- The unrestricted C++ column census regenerates all 154,087 classes. Separate Python code recomputes canonical signature groups and stabilizers, verifies every binary incidence sum and input digest, and compares each representative with the freshly generated list. [Census receipt](empty-independent-census.txt)

## Source status

Tony Koval's public summary and appendix announced an order-three exclusion. The revised sixth chapter in the same September 26 commit describes the free order-three case as unfinished. The manuscript credits that announcement and the published predecessors. These searches do not establish exclusive priority. OpenAI Codex produced the arguments, article and software in a human-directed project. External human peer review remains outstanding. [Frozen public summary](https://github.com/tonykoval/hunting-srg99/blob/bfce55c0a02be132e0f85bfa38109fe3df72ea35/README.md) · [Revised Chapter 6](https://github.com/tonykoval/hunting-srg99/blob/bfce55c0a02be132e0f85bfa38109fe3df72ea35/part3_frontier/ch06_frontier.html)

## Final alternate replay

The second time-unlimited enumeration exhausted the same 146,872 tables and their normative thresholds. It visited 41,921,277 nodes. Its tree size differed from the primary run on 82,884 tables. Six early checks had used a different threshold and were repeated at the frozen threshold. The independent ordered-input digests and per-table node counts are part of the standard verification. All 7,214 earlier tables with six, nine or twelve exceptional words were also rechecked with the reversed-coordinate counted-subset implementation. [Independent final trees](independent-trees.tsv.gz) · [Totals](independent-trees.json) · [Earlier 7,214 independent trees](prior-empty-independent.tsv.gz)
