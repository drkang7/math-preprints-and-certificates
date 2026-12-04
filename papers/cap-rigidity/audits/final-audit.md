# Rigidity of the FunSearch and Holden caps

The nineteen-page local manuscript characterizes the FunSearch 512-cap with common-center regular fibers and eight free unit fibers. It characterizes Holden's 1104-cap in three different fiber families, including thirty-two independent translations and independent full-template labels. If the original regular blocks are trimmed independently at individual addresses, a total deletion of D regular points gives the explicit upper bound 1104 minus the ceiling of D/2. In the unrestricted nine-dimensional space, any enlargement of Holden's cap must omit at least 36 original points and have a full affine span of changed points. The general nine-dimensional cap number remains open here. [Manuscript](../main.pdf) · [AMS source](../main.tex) · [Summary of the distinct family hypotheses](../README.md)

| Verification | Evidence |
| --- | --- |
| Geometry and data | The standard-library verifier reconstructs the published input, all 29,523 hyperplane cases, the radius-35 matching tree and 96,075,874 normalized shear choices. [Main command](../verify.py) · [Run with Section 7](verify-final-cap.txt) |
| Template and translation theorems | All 54 critical domains were checked by the exact verifier. A separate model found all 52 nontrivial alternatives infeasible. Every 40-cap centered-hole symmetry and all 50 deletion sums were checked. The two independent codings gave the same 64 ordered triple-sum identities. [Template audit](unfixed-templates.md) · [Translation mutation output](shifted-attack.json) |
| Independent labels | An eight-clique partition forces the four type frequencies. The six mixed-hole integer line certificates put weight 96 at every point. [Proof audit](free-labels.md) |
| Pointwise losses | The primary verifier checks 596 symmetry representatives. An independent, unreduced implementation excludes 45 points in every one of the 47,704 labelled exceptional cases. [Proof and source attribution](pointwise-deletions.md) · [Unreduced output](trimmed-attack.json) |
| Other counterexample tests | Eleven damaged certificates were rejected. Independent calculations validated 120 minimum covers, 214 matching masks and 1,600 ordered pairs of projective directions. [Output](mutation-checks.json) |
| Formal fragment | Lean 4.33.1 accepted the five-address propagation and ternary triangle lemmas. [Source](../AddressChain.lean) · [Axioms](lean.txt) |
| PDF and editing | Nineteen pages were rendered and visually reviewed. The final TeX and BibTeX logs are clean. The Chinese-corpus score is inapplicable to the English text. The four final candidate counts are all zero. Page review · English editing |
| Sources and priority | The coordinates are Holden's. The five-dimensional section theorem is cited. No specialist human review or submission took place. [Original literature review](priority.md) · [Section 7 sources](priority-section7.md) |

The PDF SHA-256 is `22798f6ce5dcebf4f3983e4e830094d48e5b972fbbcfd0c55f4cf0691fc72fac`. The radius-35 matching certificate SHA-256 is `ad7a64c301e9caf37da6492777517434c4f2e24d118e27fcf123d6dcec74bab8`.
