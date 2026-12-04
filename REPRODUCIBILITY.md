# Reproducing the release

Use Python 3.11 or later with assertions enabled. Start in the corresponding paper's directory. The analytic statements and hypotheses are in the manuscripts.

| Paper | Command | Scope |
|---|---|---|
| [No automorphism of order three in a Conway 99-graph](papers/conway-order-three/) | `python -B verify.py` | Default validates stored evidence. See its README for the C++17 full census and alternate row replay. |
| [Rook grids in a strongly regular graph with parameters (99,14,1,2)](papers/conway-grids/) | `python -B verify.py` | Integer and Boolean certificates. The global inequalities also have an independent JavaScript implementation. |
| [The contact graph of triangles in six rook grids](papers/conway-red-lines/) | `python -B verify.py` | Finite arithmetic checks described in the paper. |
| [Ternary Hamming subgraphs of strongly regular graphs with common-neighbor numbers one and two](papers/conway-hamming/) | `python -B verify.py` | Finite deletions and Golay constructions. The additional Lean proof uses 4.33.1. |
| [Small norms of signed sums of translates of a nonnegative sequence](papers/hinrichs-vybiral/) | `python -B verify.py` | Integer counterexample and rational bounds. The optional Lean check uses 4.8.0. |
| [Rigidity of the FunSearch and Holden caps](papers/cap-rigidity/) | `python -B verify.py` | Exact cap, secant and fiber checks. Allow time for the shear enumeration. |
| [Prime factors and one-sided fluctuations in a truncated Goldbach singular series](papers/goldbach-short-divisors/) | `python -B verify.py` | Finite arithmetic checks described in the paper. |
| [Oscillations and local bounds for a Goldbach divisor tail](papers/goldbach-long-divisors/) | `python -B verify.py` | Finite arithmetic checks described in the paper. |
| [Goldbach divisor tails on polynomial values](papers/goldbach-polynomial-families/) | `python -B verify.py` | Finite arithmetic checks described in the paper. |
| [Smooth divisor bands above the square root in the binary Goldbach convolution](papers/goldbach-smooth-moduli/) | `python -B verify.py` | Finite arithmetic checks described in the paper. |
| [A small Goldbach number in every admissible residue class](papers/goldbach-residue-classes/) | `python -B verify.py` | Finite arithmetic checks described in the paper. |
| [The largest values of a Goldbach divisor tail up to 1.4 billion](papers/goldbach-finite-tail/) | `python -B verify.py` | Full native replay needs C++17 with 128-bit integer support and several GiB of scratch. On Windows the original mapped-file implementation uses drive D. Add --quick to check the stored intervals and the extreme points. |
| [A critical second moment for reflected perturbations of a Goldbach divisor sum](papers/goldbach-reflected-weights/) | `python -B verify.py` | Finite arithmetic checks described in the paper. |
| [Large values of dilated prime-tuple singular series and the binary Goldbach function](papers/goldbach-large-values/) | `python -B verify.py` | The default check is exact. gaussian_diagnostic.py reports a separate floating-point test. |
| [An additive Selberg integral and numerical lengths for short Goldbach intervals](papers/goldbach-short-intervals/) | `python -B spectral_window.py` | Finite arithmetic checks described in the paper. |
| [The five largest normalized least sums of two distinct odd primes in a residue class](papers/goldbach-five-leading-classes/) | `python -B verify.py` | Exact checks use the standard library. Optional attack.py uses mpmath for numerical diagnostics. |

The combined Conway manuscript retains the mathematical proof sections of the component reports with a common bibliography and renumbered references. Its three sets of computations can be run separately. The fixed-root supplement contains additional finite reductions that can be checked independently. [Supplement](supplements/fixed-root/)

The short-interval companion overlaps with the long-divisor article. The leading-classes companion treats part of the residue-class project separately. Each paper includes the AMS LaTeX sources and cites prior work. The 1,104-point coordinate file retains its original [MIT license](papers/cap-rigidity/data/UPSTREAM-LICENSE).
