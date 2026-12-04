# Two red lines cannot meet at the involution-fixed point

Let \(G\) have Conway's parameters and an involution. Its unique fixed point \(o\) has seven neighbor-pairs, all flipped. No two triangles through \(o\) can both belong to six grids. In particular at most ten grids pass through \(o\). For the latter assertion combine the result below with the preceding defect enumeration. [Eleven-grid endpoint reduction](FIXED-GRIDS.md) · [Sixty other shapes](check_ten.py)

Suppose the triangles on axes \(S,T\) through \(o\) are both red. A red triangle belongs to a grid with every other root axis: its six prism components give six distinct further lines through \(o\), one per grid. Let the other five axes be indexed by \(i\in\{1,\ldots,5\}\). Write \(X_i\) for the four outer corners of the grid on \(S,i\) and \(Y_j\) for those on \(T,j\). The four corners of the grid on \(S,T\), the root, its fourteen neighbors, the forty points in these ten corner sets and the forty points in the ten remaining four-corner blocks account for \(4+1+14+40+40=99\) vertices. The forty last points in blocks \(a,b\) are denoted by \(Z\). Their definition does not require these blocks to be good.

For \(i\ne j\) there is a perfect matching between \(X_i\) and \(Y_j\). A point in \(X_i\) sees neither of the signed \(T,j\) neighbors of the root and does not see \(o\). Hence its one neighbor in the grid on \(T,j\) lies in \(Y_j\). Counting from the other side gives the matching. There are no edges between \(X_i,Y_i\), since a point of \(X_i\) sees its signed neighbor on \(i\) in the latter grid. There are no edges between different \(X\)-sets or between different \(Y\)-sets by the same single-neighbor property on the common axis \(S\) or \(T\).

Give a point of \(X_i\) the product of its two root signs, and extend by zero to obtain the vector \(u_i\). Define \(v_j\) on \(Y_j\) in the same fashion. Each vector has sum zero and squared norm four. The square on its four corners acts by \(-2\) on this vector. The involution exchanges the two signed corners with product \(+1\), and exchanges the two with product \(-1\). Since each cross matching commutes with the involution, it carries the product vector to plus or minus the product vector on the other side. Write \(m_{ij}=\pm1\) for this sign and \(m_{ii}=0\). Hence \(u_i^\mathsf{T}A v_j=4m_{ij}\).

On the core outside the \(X\) and \(Y\) sets, \(Au_i\) and \(Av_j\) vanish, where here the core consists of \(o\), its root neighbors and the corners on \(S,T\). A signed root vertex sees either no point in the indicated corner set, or two with opposite product. A corner on \(S,T\) already sees a signed root point in each of the two indicated grids and has no further contact. On \(Z\) write \(\alpha_i(z)=(Au_i)(z)\) and \(\beta_j(z)=(Av_j)(z)\). For a point of block \(a,b\), these values are zero at \(i\in\{a,b\}\) and are signs at each other \(i\): the point sees one of the two shared signed neighbors in the first case, and one corner of each indicated grid in the second.

For distinct \(i,j\), evaluate \((Au_i,Av_j)\) in two ways. The adjacency identity gives \(-4m_{ij}\). The \(X\)- and \(Y\)-parts give \(-8m_{ij}\) each from the internal square eigenvalue. Thus
\[
 \sum_{z\in Z}\alpha_i(z)\beta_j(z)=12m_{ij}.
\]
There are exactly twelve nonzero summands, one for each of the four points of the three blocks avoiding \(i,j\). Each equals \(m_{ij}\).

Now fix distinct \(i,j\) and a third index \(k\). On each of the four points of the block complementary to \(\{i,j,k\}\) the two preceding saturated equalities give
\(\alpha_i\alpha_j=(\alpha_i\beta_k)(\alpha_j\beta_k)=m_{ik}m_{jk}\).
Adding over the three choices of \(k\) yields
\[
 \sum_{z\in Z}\alpha_i(z)\alpha_j(z)=4\sum_{k\ne i,j}m_{ik}m_{jk}.
\]
On the other hand \((Au_i,Au_j)=0\): the original corner sets are disjoint and have no edge between them. The contribution from the \(Y\)-sets is \(4\sum_{k\ne i,j}m_{ik}m_{jk}\); the \(X\)-sets and the rest of the core contribute zero. Hence this same sum over \(Z\) must be the negative of the right side above. We get \(\sum_{k\ne i,j}m_{ik}m_{jk}=0\), impossible for three signs. This proves the assertion.

The local argument applies to every involution meeting the stated fixed-root condition. It does not exclude an involution whose unique fixed root has at most one red line. The computational proof of the bound ten uses the separate exhaustive sixty-shape result, while the exclusion of two red axes is unconditional under that fixed-root condition.
