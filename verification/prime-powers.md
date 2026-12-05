# An arithmetic certificate for the count on 20 labels

Write \(P(n)\) for labeled orders and \(G(m,1)\) for the sum of ideal counts over all labeled orders on \(m\) points. Let \(C_n\) count orders on \(n\) labels in which a specified unordered pair forms a cover.

## A cover identity

We have \(C_n=G(n-1,1)\) for \(n\ge2\). Here is a proof. Adjoin an isolated label \(r\) to an order, and select an old label \(a\). Encode the strict comparison from \(x\) to \(y\) by \(s(x,y)\) in \(\mathbb F_3\), using \(1\) for less, \(-1\) for greater and zero for incomparable or equal. Set
\[
s_a(x,y)=s(a,x)+s(x,y)+s(y,a).
\]
The new relation is a poset and \(a\) is isolated. To see the former, partition the old elements into \(D\) strictly below \(a\), \(U\) strictly above \(a\), and the rest \(K\). Comparisons within these blocks are unchanged. Every element of \(U\) precedes every element of \(D\). For the old pairs between \(U,K\) and \(K,D\), the formerly incomparable pairs acquire the indicated new direction, and the formerly comparable pairs become incomparable. This is the poset rotation of Pach, Pinsker, Pongrácz and Szabó. Transitivity within a mixed two-block triple follows from closure of the original down- and up-sets. For all three blocks it follows from \(U<D\). Applying the same transformation at \(r\) restores the original comparison function by cancellation in \(\mathbb F_3\).

For old \(a<b\), the new order has \(b<r\) and the new strict predecessors of \(b\) are exactly the old points of the open interval \((a,b)\). Deleting the isolated \(a\) therefore gives a bijection between orders with \(a\prec b\) and orders with \(b\) minimal and \(b<r\). Among orders with \(b\) minimal, exactly half have \(b<r\). Reverse the order induced off \(b\), complement the strict upper set of \(b\) there, and keep \(b\) minimal. This involution exchanges \(b<r\) with \(b\parallel r\). The total with \(b\) minimal is \(G(n-1,1)\), since any filter can be attached above \(b\). Summing both cover orientations proves the identity.

## Two 7-cycles

Burnside's lemma for two disjoint cyclic groups of order 7 gives
\[
P(20)\equiv-12P(14)-36\{P(8)+126C_8\}\pmod{49}.
\]
For one active cycle all members are twins, so it contracts to one point. For two active cycles, collapse both. Comparable orbits may use all offsets or a nonempty proper subset of the seven offsets. A proper subset is possible exactly when the two quotient vertices form a cover, and gives \(2^7-2=126\) choices. The independent count \(C_8=135499898\) yields \(P(20)\equiv3\pmod{49}\).

## Four 5-cycles

Act by \(H=(C_5)^4\) on four disjoint 5-blocks. With \(F_j\) the number fixed by a permutation with \(j\) nontrivial disjoint 5-cycles,
\[
P(20)\equiv-\sum_{j=1}^4 {4\choose j}4^j F_j\pmod{625}.
\]

| \(j\) | Fixed count |
|---|---:|
| 1 | \(P(16)=83480529785490157813844256579\) |
| 2 | \(P(12)+30G(11,1)=3697780102711255239\) |
| 3 | 153594526449 |
| 4 | 42967959 |

The fixed counts can be computed using offset subsets. After contraction there are \(q=20-4j\) quotient vertices. The within-orbit order is empty. The orbit relation, defined by existence of an original comparison, is a partial order. If \(A<B<C\) at the orbit level, transitivity of the group on \(B\) aligns the intermediate elements, proving \(A<C\). A cycle of orbits would consequently produce an order relation inside one orbit.

If two comparable orbits \(A,B\) both have size 5, attach a nonempty mask \(S_{AB}\subseteq\mathbb F_5\) encoding the offsets \(y-x\) of the comparable pairs. An edge incident with a singleton is full whenever present. A singleton strictly between two large orbits forces their mask to be full. For every intermediate large orbit \(T\), require
\[
S_{AT}+S_{TB}\subseteq S_{AB}.
\]
These conditions are sufficient because every transitivity requirement of the expanded order involves a triple of orbit vertices. The two-orbit case yields the cover formula in the table. The last two cases require ordinary quotient orders on eight and four points. For each unlabeled quotient, sum the mask assignments over all subsets of \(j\) marked large vertices. Multiply by \(q!/|\operatorname{Aut}|\) and divide the total by \({q\choose j}\) to fix the marked labels.

The resulting residue is \(219\pmod{625}\). Together with the preprint's Table 4 and the residue modulo 49 this gives
\[
P(20)\equiv68\,328\,543\,870\,219\pmod{117\,327\,450\,240\,000}.
\]
The four final decimal digits are 0219. The result uses known counts up through 16 and the published \(G(11,1)\). It is independent of the computed \(P(19)\), since the original Table 4 residue is also independent of \(P(19)\).

## Reproduction and checks

Compile and run the C++17 certificate in this package.

```sh
c++ -O3 -std=c++17 src/prime_power_certificate.cpp -o cert
./cert
```

It generates all ordinary quotient posets through eight points and verifies every label-weighted total. The same method recovers \(P(n)\) modulo \(5^{\lfloor n/5\rfloor}\) for \(10\le n\le19\), and modulo 49 for \(14\le n\le19\).

The independent checker `scripts/orbit_f4_check.py` generates invariant posets on up to three disjoint 5-orbits by adding maximal orbits. Requiring one specified orbit to be maximal permits any single ideal on the remaining points, since the five lower sets are translates of the chosen ideal. Inclusion–exclusion over maximal orbits gives
\[
F_4=4(13909628)-6(2133604)+4(32768)-1=42967959.
\]
The separate `scripts/orbit_certificate.py` checks the 7-power result via an independent six-point base census and a preliminary lift modulo 125 via twin-free orders.

## Sources

- R. Ayala, “The number of labeled partial orders and topologies on 19 points,” 2026, and the associated moment table [A397542](https://oeis.org/A397542).
- G. Tuffal, *Congruences modulo pᵉ des nombres P(i,j,n) et P′(i,j,n) et automorphismes des ordres sans jumeaux*, Zenodo, 2026, [doi:10.5281/zenodo.24496521](https://doi.org/10.5281/zenodo.24496521). See Table 4.
- P. P. Pach, M. Pinsker, A. Pongrácz and C. Szabó, [A new operation on partially ordered sets](https://arxiv.org/abs/1208.3504), 2013.
