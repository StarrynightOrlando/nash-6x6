# Simultaneous deletion of universal vertices with one or two restorations

Assume a simplicial convex four-polytope $K$ on $m\ge13$ vertices, $m$ odd, in general position, with a generic rank-three Gale list. Use the notation of the paper. Assume $f_3(K)>4m-16$, as is automatic if $N>(m-3)^2/2$ in this range. Write
$$U(m)=m(m-3)/2,\qquad q_i=b_i+a_i,\qquad W=\{i\in Z:q_i\le2\}.$$
Every $i\in W$ is universal, meaning that $b_i=0$. Indeed $a_i\ge1$, and $a_i=1$ requires even missing degree. Write $S_i$ for the one or two edges restored on deleting $i$.

## Local incidence facts

The earlier one- and two-restoration lemmas describe the visible ball $A_i$. With one restoration this is the join of an edge and its link cycle of length $m-3$. With two restorations the two edge stars meet in exactly one tetrahedron, the union of the two restored edges. The lengths of their cycles are odd and sum to $m-1$. There are no other common labels. We call this shared tetrahedron the center. In either case all vertices of $A_i$ except the endpoints of $S_i$ lie on a unique one of the cycles. For such a vertex $j$ the two tetrahedra through $j$ are $ejx,ejy$, where $e\in S_i$ and $x,y$ are the neighbors of $j$ on that cycle. In particular the edge link in $K$ at $ij$ is a four-cycle with opposite pairs $e$ and $xy$.

We record why two restorers of an edge $e$ occur on each other's cycle at $e$. Quotient by the line of $e$ as in Lemma 2. If $i,j$ restore $e$, after deleting $i$ the ray of $j$ must be extreme in the resulting pointed cone. Otherwise substituting a nonnegative expression for that ray into a positive obstruction would leave an obstruction avoiding $j$. Thus $ej$ is a triangle of $K_{-i}$. With a third restorer $k$, the two vertices $j,k$ are consecutive on this cycle. In fact every further image is a strictly negative linear combination of the three restorer images. To see this, choose a positive four-circuit, necessarily containing $i,j,k$. It positively spans the quotient. Express the negative of any further image using at most three members of that circuit. They must be the three restorers. A functional zero on $j,k$ and negative on $i$ thus exposes $ejk$ after deleting $i$.

The sets $S_i$ for $i\in W$ are distinct. Two double restorers cannot restore the same two edges, since each would have to belong to both cycles of the other, and a universal vertex is no endpoint of a missing edge. If two single restorers of $xy$ existed, both would have full degree in the link of $x$. Two adjacent full-degree vertices in a triangulated two-sphere cover all its triangles by counting. The same holds in the link of $y$. Thus a facet contains one of the two restorers if and only if it meets $xy$. These facets form a nonempty family closed across every ridge, so would exhaust the boundary. But the two stars together have only $2(2m-6)-4=4m-16$ facets, a contradiction.

Let $T\subset W$ have $h$ elements and leave at least five vertices. No endpoint of a restored edge is in $T$. For $i,j\in T$, if $S_i,S_j$ are disjoint, the two opposite pairs of the four-cycle at $ij$ are an edge $e\in S_i$ and an edge $f\in S_j$. If the sets intersect, the two restorers occur on each other's cycle at their unique common edge. A triple in $T$ spans a triangle of $K$ exactly when the three labels restore the same edge $e$, in which case that triangle has the endpoints of $e$ as its link. Indeed in a triangle $ijk$ the neighbors $j,k$ are consecutive on the same cycle at $i$. The edge link at $ij$ contains $k$, so its two opposite pairs cannot both be missing edges. Thus $i,j$ share the restored edge of that cycle, and the same holds for $i,k$. The converse follows from consecutiveness for three restorers. In particular there is no tetrahedron entirely in $T$.

## Facets exposed by deletion of several labels

For a tetrahedron on the remaining labels that supports their convex hull, its **blockers** are the deleted labels strictly on the other side of its supporting hyperplane. This definition uses a fifth remaining point to fix the side. The tetrahedron is present after a subdeletion exactly if all its blockers have been deleted. In particular a facet with a single blocker $i$ belongs to $A_i$.

First delete just $i,j\in T$. The facets known so far are the old ones avoiding $i,j$, those of $A_i$ avoiding $j$, and those of $A_j$ avoiding $i$. These are disjoint lists by their blocker sets. Work with triangular boundaries modulo two. For a triangle on the remaining labels, the boundary contributions of the original facets and the two visible balls cancel apart from those of the two tetrahedra removed at $j$ in $A_i$ and the two removed at $i$ in $A_j$. This follows also by adding the boundary identities for $K,K_{-i},K_{-j}$ on the remaining triangles. The first pair contributes $ex,ey$, with the notation of the local facts. If $S_i,S_j$ intersect the second pair contributes the very same two triangles. Otherwise it contributes the other two faces of $ef$, with $f=xy$.

Thus the facets having both blockers have zero boundary, or the boundary of $ef$, respectively. In the first case there are none, since the facet graph of the hull is connected and some facet is already known. In the second case any remaining vertex outside $ef$ occurs on a known facet: it occurs in $A_i$ and neither tetrahedron deleted there contains it. Its incident facet graph is connected, and none of the four boundary triangles contains it. So it cannot occur on a facet with both blockers. Those facets therefore consist precisely of $ef$.

There is no facet with three or more blockers in $T$. Induct on the size of a deletion $D\subseteq T$, $|D|\ge3$. For a triangle on the surviving labels add modulo two its incidence counts across the hulls for all subdeletions of $D$. Each count is zero or two. An incident tetrahedron with fourth vertex outside $D$ survives on an odd number of these hulls only if it requires all of $D$ as blockers. With fourth vertex $j\in D$, it survives an odd number of times only if it requires all of $D\setminus\{j\}$, by summing just the subdeletions avoiding $j$. This latter case is impossible by induction, including the two-blocker case since a two-blocker facet has only missing-edge endpoints. Consequently the facets requiring all of $D$ have zero boundary. They cannot exhaust the hull: for $j\in D$, the hull before the last deletion has a facet avoiding $j$, which persists. Connectivity proves the claim.

## Counts and a matching of restorers to edges

Let $E=\bigcup_{i\in T}S_i$, $R=|E|$, $r_e=|\{i\in T:e\in S_i\}|$, and let $\tau$ count edges with $r_e=3$. The number of old facets avoiding $T$ is
$$U(m)-s-h(2m-6)+4\binom h2-2\tau.$$
The facets of $A_i$ avoiding the other deleted labels number $m-4+|S_i|-2(h-1)+\tau_i$, where $\tau_i$ counts shared triples containing $i$. Indeed the two tetrahedra through each other label overlap in one tetrahedron precisely at such a triple. There are exactly $\binom h2-\sum_e\binom{r_e}2$ two-blocker facets. Summing and using $\sum_i\tau_i=3\tau$ yields
$$f_3(K_{-T})=U(m-h)-s+R.$$
Thus no missing edges other than $E$ are restored. In the smaller hull every facet contains at most two edges of $E$. Those containing two are exactly the centers for double restorers and the two-blocker facets. Both edges in each are disjoint. Their total number is
$$p=\binom h2-h+R-\tau\ \le\ \binom R2.$$

In particular the members of $W$ can be assigned distinct restored edges. To check Hall's condition take an inclusion-minimal violating family. Then $R=h-1$ and the displayed inequality gives $\tau\ge h-2$. Also $2h\ge \sum_i|S_i|\ge R+2\tau$, so $h\le5$. For $h=5$ equality would require five distinct two-subsets of four elements, whose occurrence counts are $3,3,2,2$ and hence give only two triples. For $h=4$ at least seven incidences are necessary, hence there must be all three two-subsets of the three elements and a singleton, giving only one triple. For $h=3,R=2$ the three nonempty subsets of two elements give no triple, and smaller families cannot violate Hall by distinctness. The requirement of five surviving vertices causes no exception: if the minimal violating family left at most four, all its restored edges would be among those vertices and $R\le6$, hence $h\le7$, contradicting $m\ge13$.

## Inverse enumeration for thirteen labels at 56 marks

**Claim.** If $m=13$, $N=56$ and $s\in\{4,5\}$, then some $i\in Z$ has $q_i\ge3$.

Suppose otherwise. Since $u=9-s$, the projected defect count gives $|Z|\ge 13-2u=2s-5$. For $s=4$ choose three members of $Z$. For $s=5$ choose five first. They have at most ten restorations altogether, so some missing pair has at most two restorers among them. Choose three avoiding this pair. In either case the chosen triple $T$ has $3\le R\le4$. Its deletion gives a ten-vertex hull with $35-s+R$ facets. Of these $17-s-2\tau$ have no edge of $E$, and $R-\tau$ have two. Hence the sum of the degrees of the edges in $E$ is $18+2R+\tau$. For $R=3$ this forces $\tau=0$ since a ten-vertex edge has degree at most eight.

The standard-library program `low_three.py` iterates the ten-point catalogue. For each of the possible base sizes it tries each set $E$ of $R$ edges satisfying these counts. Search in decreasing edge degree, pruning if the degree sum is out of reach, the union of edge stars is already too large, or any two edges contained in one tetrahedron meet or a third also occurs. Try each choice of three different one- or two-element restoration sets with union $E$, up to permuting the three deleted labels. A two-element restoration set requires the corresponding center. Assign the remaining doubly covered tetrahedra bijectively to the pairs of disjoint restoration sets, assigning one edge in the tetrahedron to each of the two restorers in a compatible way.

Here is the remaining cycle rule. On the cycle of $e$ in the ten-point base, assign each cyclic edge to a restorer of $e$. In a one-blocker facet use its unique blocker. In a two-blocker facet use the blocker that restores $e$. Thus centers and two-blocker facets have their assignments fixed. Each restorer gets one nonempty cyclic interval. To see this, start with the link cycle of $e$ in its visible ball $A_i$. A deleted label $j$ on that cycle that also restores $e$ is removed. If there are two such labels, they occur consecutively. Removing this block deletes $r_e$ cyclic edges when $r_e>1$. Any other deleted label $j$ on this cycle is flanked by the endpoints of the missing edge $f$ for the pair of disjoint restoration sets at $i,j$. Replace the two cyclic edges at $j$ by the single edge $f$ of the two-blocker tetrahedron. Such replacements do not interfere, since their flanking labels survive. What remains is connected and nonempty. For a single restoration the original cycle had length ten. For a double restoration its center is still present. These are precisely the base tetrahedra assigned to $i$ around $e$.

Consequently, to recover the original cycle length add to the assigned interval length one for each two-blocker tetrahedron in that interval, and also $r_e$ if $r_e>1$. Require length ten for a single restorer and an odd length in $\{3,5,7,9\}$ for a double restorer. The program can omit the further sum test, thereby retaining extra candidates.

The reconstruction retains the base tetrahedra avoiding $E$. Each base tetrahedron with just one restored edge $e$ and assignment $i$ yields the two original facets obtained by replacing either endpoint of $e$ by $i$. These are exactly the two boundary triangles of its noncentral cycle tetrahedron, coned from $i$. For a disjoint pair of restoration sets at $i,j$, the four original tetrahedra through $ij$ are obtained from all cross-pairs of the two assigned missing edges. For a common restored edge $e$ each transition between the assigned intervals for $i$ and $j$ at a base-cycle vertex $v$ gives the two original facets made of $i,j,v$ and either endpoint of $e$. These are exactly the surviving flank labels of the removed block. With three restorers of $e$, include also the three deleted labels extended by either endpoint of $e$.

Count the reconstructed lists, retaining only $65-s$ distinct facets, $78-s$ edges each of degree at least three, and at most $2(9-s)$ degree-three edges and $4(9-s)$ odd-degree edges. Test for a bipartite induced subset of size 56 by the odd-cycle rule in the paper. The table counts records including possible repetitions.

| $s$ | $R$ | $\tau$ | Base and edge set | Reconstructed | Distinct facets | Edge tests | Degree caps | Bipartite |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4|3|0|1,104|519,852|58,608|16,560|1,455|0|
|4|4|0|3,144|49,325|10,408|4,409|1,206|0|
|4|4|1|10,007|1,296|23|0|0|0|
|5|3|0|378|188,954|17,485|5,670|0|0|
|5|4|0|21,710|131,871|13,525|3,695|0|0|
|5|4|1|40,419|13,624|280|0|0|0|

The identical counts are obtained with `--relabel`, which permutes each base by its row number and reverses the order of its facets. The calculation uses the classification of the ten-point inputs, just as in the seven-column proof.

## A bound on the number of low-cost vertices

Let $c=m-h\ge5$ and let $M$ be the missing graph on the surviving labels. The total degree of the edges of $E$ in the smaller hull is
$$h(c-4)+2R+\tau.$$
Indeed subtract the number of surviving old facets from the facet count of the smaller hull, then add $p$ for the doubly covered tetrahedra. In that hull the link of $e=xy\in E$ cannot use another neighbor of $x$ or $y$ in $M$. Such a tetrahedron would require either an un-restored missing edge or two restored edges meeting at a vertex. Consequently, writing $d_E(v)$ for degree in the restored-edge graph,
$$ (R-h)(c-4)\ge \tau+\sum_{xy\in E}|(N_M(x)\cup N_M(y))\setminus\{x,y\}|\ge \tau+\sum_v\binom{d_E(v)}2.$$
For the second inequality each union has size at least $(d_E(x)+d_E(y)-2)/2$. In particular $R\ge h$ already follows from this stronger estimate whenever $c\ge5$. To apply Hall to a minimal violating family with fewer than five surviving vertices, use the small-family argument above.

At $m=13$ there are at most four members of $W$. Otherwise take five of them. The old facets avoiding them number $5-s-2\tau$, so Hall forces $R=s=5$. The degree estimate would make all five restored edges disjoint among eight labels, impossible. Taking four similarly gives $9-s-2\tau\ge0$, so $s\ge10$ allows at most three members of $W$.
