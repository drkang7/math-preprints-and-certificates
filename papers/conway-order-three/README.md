# No automorphism of order three in a Conway 99-graph

For a finite simple strongly regular graph with parameters \((99,14,1,2)\), the automorphism group is trivial or cyclic of order two. The order-three exclusion is proved in the manuscript. The deduction about the full group uses the prime-order restriction of Behbahani and Lam and the even-order bound of Cesarz and Woldar. The existence of a 99-graph and the existence of an involution on one remain open. The manuscript and computations were produced by OpenAI Codex in a human-directed project and have not received human peer review.

[English article](main.pdf) · [Main AMS source](main.tex) · [Six-column enumeration](exceptions.tex) · [Final exclusion](closure.tex) · [References](refs.bib) · [Proof ledger](audits/PROOF.md) · [Replay scope](audits/REPLAY-SCOPE.md) · [Cold audit](audits/FINAL-EMPTY.md)

Run the following from this directory with Python 3.10 or later. The default command uses only the Python standard library.

```text
python verify.py
python verify.py --census-only
python verify.py --full --jobs 8
python verify.py --full --empty-only --independent --jobs 8
```

The default command regenerates the small inputs and checks their receipts. On the large final corpus it checks all 146,872 individual input digests, binary incidences, canonical representatives, stabilizers, and stratum sizes. The census switch also compiles two standard C++17 word enumerators and regenerates the entire representative list. Full mode reconstructs the finite search trees. It can use any requested worker count for the final corpus. The preceding 9,563 instances run serially. The empty-only independent command uses a different row generator and reverses the twenty-seven outside coordinates in each table. It omits the 9,563 preceding cases.

The unrestricted incidence census yields 154,087 six-column classes. One zero-exception class fails a congruence. The quotient search covers 14 six-exception, 447 nine-exception, 6,753 twelve-exception and all 146,872 higher-exception classes. The additional 2,349 row searches handle the nonempty graph on the distinguished indices. All 156,435 required finite profiles have recorded natural endings. The selected high-weight-row searches still use all 27 columns. Their smaller enumerated row sets are sufficient to contradict full completion.

A C++17 compiler is required for the native commands. Pass `--compiler` to select one. The archived native implementations use only the C++ standard library and checked integer arithmetic. Temporary build products are written inside this directory. Additional arithmetic identities may be checked with Lean 4.33.1 by running `lean root_bounds.lean`.

A public summary by Tony Koval announced the same group-order-three exclusion. The revised sixth chapter in the same repository identifies the free order-three case as unfinished. The manuscripts cite that record and Ishida's displacement formula. This package supplies a separate reproducible proof and makes no exclusive priority claim. [Koval, dated revision](https://github.com/tonykoval/hunting-srg99/blob/bfce55c0a02be132e0f85bfa38109fe3df72ea35/part3_frontier/ch06_frontier.html) · [Ishida, Proposition 8.7](https://arxiv.org/html/2606.29183v2#S8.SS4)

