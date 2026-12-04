# Rigidity of the FunSearch and Holden caps

The [manuscript](main.pdf) characterizes the FunSearch 512-cap when the four regular fibers share a center of symmetry and the eight signed unit fibers are arbitrary. Theorem 7.2 characterizes Holden's 1104-cap under a different hypothesis. Each three-coordinate support takes its own linear image of a subset of any one of the four original five-dimensional templates. Its eight signs can each translate that shape independently. All eight unit fibers can vary independently as well. At equality one affine shear controls all forty translations. In the full nine-dimensional space an enlargement of Holden's cap must remove at least 36 of its points, and the changed points affinely span the space.

## Verify all finite steps

From this directory, run

~~~console
python -B verify.py
~~~

Use Python 3.10 or newer with assertions enabled. The computation uses integer arithmetic and the Python standard library. It reads the local files and needs no network connection, solver or compiler. Allow several minutes for the conditional deletion check and the 96,075,874 normalized four-column shear tests. The last line of a successful run is “All exact cap-rigidity checks passed.”

| Component | Input and result |
| --- | --- |
| [Affine hyperplanes](checks/geometry.py) | Verifies the cap, computes eligible insertions from all secants, checks 6,287 disjoint matching certificates and two rational flat-cover certificates, and transfers the latter to eight hyperplanes. |
| [Deletion radius](checks/multiple_anchors.py) | Reconstructs the conditional matching tree through radius 35, including all 17,143 second choices and 11,315 third choices. Checks 590,174 matched secants and each exclusion. An additional [single-anchor verification](checks/radius.py) recovers radius 31 without using the tree. |
| [Fiber orientations](checks/fibers.py) | Computes all 4,960 unordered fiber triple sums, the rank of the 112 address equations, the 144 assignments, and the two disjoint-line upper bounds for middle layers of size 92. |
| [Shears](checks/shears.py) | Establishes 34 orbits, generates every independent column-sign representative and tests the threshold of 80 middle positions for equality. The degree gap forces the 80-point middle, and the coordinates check the linear equivalence of the two normalized completions. |
| [Line equations](checks/line_equations.py) | Checks the all-dimension rank formulas on 34 support hypergraphs, directly checks all odd-support point sets in dimensions three to six, and replays a five-address propagation certificate. |
| [Reflection lift](checks/reflections.py) | Checks the secant multiplicities of the Hill 112-cap. Proposition 5.1 also uses cited classification theorems in dimensions four and six. |
| [FunSearch characterization](checks/funsearch.py) | Verifies the projective transfers from their linear maps, enumerates the regular fiber quartets, includes the singleton-at-zero boundary and reconstructs the unique equality case. |
| [Independent regular templates](checks/independent_templates.py) | Tests all 243 translation counts for the 40-cap, its 128 symmetries, and the four regular templates and their 50 critical deletions. Exhausts 26,060 line-free, nonempty insertion sets. |
| [Thirty-two separate translations](checks/shifted_templates.py) | Reconstructs all 112 occupied address lines, all twenty unordered three-template sums and all fifty critical one-point deletions. An [independent attack](audits/shifted-attack.py) verifies a nonconstant affine shear and finds an explicit forbidden triple for a single perturbed translation at each of the forty addresses. |
| [Thirty-two separate labels](checks/free_labels.py) | For Theorem 7.3, checks the explicit eight-clique partition, all 24 largest independent sets of the regular-address graph and every weighted line in the six mixed holes. Each hole point has total integer weight 96. |
| [Pointwise losses](checks/trimmed_sections.py) | For Theorem 7.4, deleting a total of \(D\) regular points, with independent subsets and translations at all 32 addresses and free unit fibers, leaves at most \(1104-\lceil D/2\rceil\) points. The all-label [second implementation](audits/trimmed-attack.py) checks 47,704 four-deletion cases. |

The coordinate list is an unchanged copy of `data/cap1104.csv` from the pinned Holden repository. Its upstream SHA-256 is `5a5077411a9123d4e013c3f808bc159649e2acaeac153d271eba54c7617bd791`. The upstream data carry the MIT license. [Coordinate provenance](data/sources.json) · [License](data/UPSTREAM-LICENSE)

The optional [Lean certificate](AddressChain.lean) proves that two functions satisfying the same third-point rule on the forty addresses agree everywhere if they agree at five specified addresses. It also proves the ternary triangular step used in the general rank theorem, coordinate by coordinate. It needs only Lean's standard library. Run `lean AddressChain.lean` to check it independently of the Python implementation.

## Build the paper

~~~console
tectonic --keep-logs main.tex
~~~

An AMS-enabled TeX installation with BibTeX can also run `latexmk -pdf main.tex`. The paper is an anonymous local manuscript. Its verification and literature review are included in [audits](audits).
