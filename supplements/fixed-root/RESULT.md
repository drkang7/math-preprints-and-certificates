# An involution on a 99-graph

Assume throughout that a finite simple graph with parameters \((99,14,1,2)\) has an automorphism \(\tau\) of order two. This document does not assume a classification of its fixed subgraph. The computation below gives one fixed vertex, exactly seven transposed edges and a necessary and sufficient system on 42 nontrivial outer orbits. A \(99\)-graph without an involution is outside this reduction.

## The fixed points and the transposed edges

Write \(f\) for the number of fixed points. It is odd, so choose a fixed root. Its neighborhood consists of seven disjoint edges. Suppose \(s\) of the seven are fixed pointwise, \(t\) are flipped and the other \(2u\) form \(u\) swapped pairs. Thus \(s+t+2u=7\). Each outer vertex is uniquely labelled by its two signed root neighbors on different edges. This follows from the second common neighbor of each such pair and the count of 84 outer points. Its label is fixed exactly when both entries are fixed, or when they are interchanged. This gives
\[
 f=1+2s+4\binom{s}{2}+2u=1+2s^2+2u .
\]
The types \((s,u,t)\) may vary across fixed roots. Enumerate every possible \(f<99\) and every list of multiplicities of its attainable types with sum \(f\). Let \(e=\sum s\), summed over the fixed roots. This counts the edges induced by the fixed points, since the degree at a root is \(2s\). Its unique triangle tip is also fixed, so \(3\mid e\). Write \(a=\sum t\). Every transposed edge has a fixed tip, and every flipped root edge is of this form, so \(a\) is exactly the number of adjacent two-orbits. A nonadjacent two-orbit has either zero or two common fixed points, by the action on its two common neighbors. An adjacent orbit has one. Counting adjacent two-orbits incident with fixed points, together with the other two-orbits, gives
\[
  a+2b=7f-e,\qquad 0\le b\le(99-f)/2-a,
\]
where \(b\) counts the two-orbits with two common fixed points.

On the 3- and \((-4)\)-eigenspaces put \(x=\operatorname{tr}\tau|_3\) and \(y=\operatorname{tr}\tau|_{-4}\). The dimensions are 54 and 44 by the trace of the adjacency matrix. The traces of \(\tau\) and \(A\tau\) give
\[
 x+y=f-1,\qquad 14+3x-4y=2a .
\]
Both \(x,y\) must be even, with \(|x|\le54\) and \(|y|\le44\). The finite loops in `fixed_actions.py` give precisely \(f=1,s=u=0,t=7,a=7,b=0,x=y=0\). They enumerate \(s=0,\ldots,7\), \(0\le u\le(7-s)/2\), every weak composition for each value of \(f\), and then the four displayed filters. Thus the other 42 two-orbits consist of nonadjacent vertices. The two common neighbors of either such pair form a full two-orbit. It cannot be an adjacent two-orbit, whose unique common neighbor is the fixed root. Consequently the 42 outer orbits are paired into 21 disjoint invariant four-cycles.

## A system on 42 indices

Take one representative of each transposed edge as positive at each of seven axes. Each outer orbit has label \(\{i,j\}\) and a sign. Orient its representative to attach at the positive \(i\)-point for \(i<j\). Let \(U\) have columns \(e_i+e_j\), twice for each \(i<j\), and let \(N\) have columns \(e_i+e_j,e_i-e_j\). All these are seven-dimensional column vectors. A matching \(E\) on the 42 indices accounts for the complete bipartite connections of outer orbits. Other connections of two such orbits are either empty or matchings with sign \(+1\) or \(-1\). Encode the latter by a symmetric matrix \(M\) on the 42 indices, with zero diagonal and entries in \(\{0,1,-1\}\), disjoint in support from \(E\). Set \(C=|M|+2E\), with entrywise absolute values. The necessary and sufficient equations are
\[
 NM=0,\qquad M^2+M=12I-N^\mathsf TN,\qquad
 UC=4J-2U,\qquad C^2+C=12I+4J-U^\mathsf TU .
\]
Indeed in the space of functions constant on each orbit, adjacency has blocks
\[
 \begin{pmatrix}0&2\mathbf1^\mathsf T&0\\
 \mathbf1&I&U\\0&U^\mathsf T&C\end{pmatrix}.
\]
On functions changing sign in a two-orbit the blocks are
\(\left(\begin{smallmatrix}-I&N\\N^\mathsf T&M\end{smallmatrix}\right)\).
The identities \(UU^\mathsf T=10I+2J\), \(NN^\mathsf T=12I\) follow directly from the signed columns. Squaring both displayed block matrices proves the four equations from \(A^2+A=12I+2J\). Conversely, given the stated integer matrices, replace each signed entry by the indicated matching, each \(E\)-entry by all four edges, and add the root and its seven flipped edges. The same multiplication proves the adjacency equation on both complementary function spaces. Its diagonal gives valency 14 and each off-diagonal entry gives the required common-neighbor count.

On \(\ker N\), \(M\) has eigenvalues 3 and \(-4\) of multiplicity 20 and 15. It vanishes on the seven-dimensional row space of \(N\). This follows from \(NM=0\), the equation for \(M^2+M\), and \(\mathrm{tr}M=0\). The two-orbit analysis recovers the signed and unsigned block equations on the 9- and 243-point positive controls. The code independently reconstructs these graphs and checks all 24,208 square entries across the two controls. [Calculation](folded.py) · [Output](folded-check.json)

Makhnev and Minakova list several initial possibilities for involution-fixed subgraphs. Behbahani's Theorem 4.14 explicitly restricts the prime orders and the fixed points for order three. The October 2026 note gives the weaker list \(7,21,35,49\) of transposed edges under a singleton hypothesis. This derivation is recorded without an exclusive priority claim. The signed matrices themselves have not been constructed or excluded at order 99. [Makhnev's statement](https://www.math.uni-bielefeld.de/~baumeist/sommerschule/makhnev.pdf#page=14) · [Behbahani, Theorem 4.14](https://spectrum.library.concordia.ca/id/eprint/976720/1/NR63369.pdf#page=87) · [October note](https://www.clawxiv.org/abs/clawxiv.2610.00005)


Ishida, Section 8.4, also records that the fourteen displaced adjacent vertices of an involution were already known. The seven transposed edges and six order-three triangle orbits thus have literature precedent. [Ishida, Proposition 8.7 and preceding text](https://arxiv.org/html/2606.29183v2#S8.SS4)
