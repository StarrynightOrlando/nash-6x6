# Notes on the 13-label computations

Numerical convention throughout this directory. The number of positive
circuits that are facets is N, one more than the number of equilibria. For
thirteen labels s+u=65-N. A bound on s+u refers to this total, never to u
alone. Records below include multiplicity under the stated generation rule.

## Correction to the certificate reader

The previous version of code/rup.c is in the Git history. Its
declaration of mark added N to an untyped calloc result. With byte arithmetic
this does not reserve N integers on the negative side. The read or write
of a perfectly legal negative literal might then be out of bounds. The
corrected source assigns the three typed arrays first and shifts them
separately. It checks sizes, deduplicates safely, and compiles with
-Werror=pointer-arith. Nothing in the CNF or proofs was altered for this fix.
On 26 December recheck_rup.py replayed the four stored main certificates,
the three additional small flip certificates and the eight-edge path proof
with the corrected C program. Separately minicheck.py used incremental
MiniSat unit propagation on every addition with no call to the SAT search.
Both routes passed all eight files. The two logs are retained. The C
program is not a Lean formalization.

## Finite reduction at N=56

The earlier manuscript excludes s=0,1,2,3,6. At s=4,5 write q_i=a_i+b_i.
If q_i<=2 on Z, use three of these universal vertices in the simultaneous
deletion test of work/induction/low_three.py and simultaneous.md. In the
s=5 case there are at least five choices, so avoid restoring one fixed
edge by taking three vertices outside its set of restorers whenever
possible. More precisely some edge has at most two restorers among five
vertices unless each of the five edges uses at least three, impossible
with at most ten restorations. This bounds the number R of distinct
restored edges by four. Both orders (including --relabel) passed.
See the proof and totals beside the source.

Otherwise fix a full projected vertex with q_i>=3. Its deletion has
r=s-q_i<=2 missing edges. The visible ball is the union of complete stars
of its a_i restored edges, and uses d=12-b_i labels and d-3+a_i
tetrahedra. Each used label must occur an even number of times in the ball.
Indeed, its link there is a disk with an even number of boundary vertices,
and the triangle count of a disk is twice its number of interior vertices
plus its boundary length minus two. This explains the XOR check. An old
edge meeting t patch tetrahedra loses t incidences and gains two if it is
on the boundary. An old edge of degree three can therefore cease to have
degree three only when restored or met exactly once. In the latter case it
is opposite a restored edge in the unique patch tetrahedron containing it.
A restored edge sharing a vertex with it would already contribute both
tetrahedra at the common triangle. Put on each possible restored edge a
bit mask of itself (if of degree three) and the old degree-three edges
opposite it. The union of the masks must have size at least D3-2u, where
D3 refers to the base. Sorting by this upper estimate permits exact branch
cuts. A set of a stars has to use 9+2a+r-s tetrahedra. The direct programs
also check the edge update, connectedness and the even boundary degrees.
Additional conditions such as geometric realizability can be ignored in
an upper-bound test.

| r | base construction | base records | candidates for s=4 | candidates for s=5 |
|---|---|---:|---:|---:|
|0|neighborly catalogue|556062|3025|157|
|1|insert tree over 11 complete|47231640|232219|23429|
|2|common endpoint|31741375|0|1138|
|2|one opposite restoration|106475372|0|19120|
|2|no opposite restoration|2275562532|0|1155566|

Here r=2 requires q_i=3 and s=5. The final row first generates 604922
11-point records with one missing edge by inserting a tree of six cells
over the 431 neighborly 10-point types. For a common endpoint delete that
endpoint. For disjoint missing pairs delete either endpoint. Reinsertion
is a tree, or a full cycle plus single introductions when it restores the
opposite pair. This is the same unicyclic construction as in the main
paper. None of the 1434654 candidates passes the induced bipartite graph
test at 56. This check was repeated using the alternative graph code.
The template route uses the list of triangulated 2-spheres generated
by edge splitting and the triangulations with allowed interior edges.
The direct route only uses the degree bound just proved.

## Further checks at N=54

The following rows use no assumption of realizability for intermediate
records. All final sign counts use the same Gale determinant necessities
as the seven-column proof. Multiple rows can overlap.

|case|records passed by graph|selected sets|orientations|sign pass|
|---|---:|---:|---:|---:|
|s0, old saturated path|82171|3332591|3356002|0|
|s1, Z nonempty|1078|15955|15987|0|
|s1, Z empty|34406|1874027|1882060|0|
|missing star s2 through s6|2348|75328|75416|0|
|s2 disjoint, Z restores one|1456|53270|53340|0|
|s2 disjoint, Z restores two|89|1057|1057|0|
|s2 disjoint, Z empty, cross-restoration|6142|133365|133531|0|
|s2 disjoint, Z empty, no cross-restoration|929|4279|4279|0|
|s3, Z, q=3|12|65|65|0|
|s3, Z, q=2|81|1034|1034|0|
|s3, Z, q=1, common|77|723|723|0|
|s3, Z, q=1, one opposite restoration|77|654|654|0|
|s3, Z, q=1, no opposite restoration|1090|10257|10257|0|
|s3, Z empty, triangle or four-vertex path|452|2460|2460|0|

For the last row choose the two nonadjacent central vertices of the
path in the graph of missing edges (or any two triangle vertices).
Their degree in the polytope is ten. The remaining graph on eleven
labels is complete. Both visible patches are disjoint trees of seven
cells, and their two insertions give the full hull. In pairtrees.c
we formed 80171371113 unordered pairs, of which 28621289854 passed the
disjointness and initial charge tests. Of these 1693668 required a
graph test. An old edge gains the sum of the two single changes
2-t when met in a patch, zero when untouched. At a new neighbor its
degree in the link is two plus its number of tree cells. At Z empty
the sum over labels of the excess of max(1,ceil(t3/2),ceil(odd/4))
over one cannot exceed 2u-13.

## Why nonadjacent vertices can be inserted independently

If x,y are not adjacent, no facet supporting the hull without both
can be strictly visible from both. Otherwise the two highest vertices
for a suitable small perturbation of its functional would be x,y, which
are adjacent by the improving-edge property of a linear functional.
Moreover no facet through x in the hull without y can be visible from
y, since every vertex of a visible ball stays on its boundary when all
vertices stay extreme. Thus the stars at both points and every old
facet not in either visible patch have the claimed descriptions.
In particular a missing pair among old vertices that is restored on
deleting both must be restored by at least one of the two single
deletions. For this last assertion take the newly supported edge,
whose star cycle in the smaller hull is entirely covered by the two
patches. The cycle cannot pass from one patch to the other without
yielding a coned triangle on the edge in the full hull.

## Four overlapping charts for s=2

Let the two missing edges be ab and cd. Suppose deleting no endpoint
restores the opposite edge. Let T be the other nine labels. Each choice
of one label in each pair gives a neighborly 11-point hull with T.
Every subhull is neighborly. Deletion in a neighborly hull is uniquely
determined by the facets. The exposed ball is stacked and its tetrahedra
are the maximal cliques on four labels in its boundary graph (peel a
degree-three corner repeatedly). The program charts.c tries the 55
distinguished pairs on all 13935 types. It brings the nine-label core
to a common labeling using deterministic rooted facet traversals, retaining
all tied best frames. tabulate.py keeps both orders. The 766425 choices
produce 1220192 frames and 23 possible nine-label cores.

For each core encode a ten-point extension by its six visible facets.
An ordered 11-point chart specifies the two single extensions and the
seven-facet patch for inserting either label over the other. The masks
are unambiguous in the sorted ten-facet lists. Choose a and b with disjoint
visibility on T, taking a to have the smallest single-extension index
among all four labels (interchange the pairs and their endpoints if
necessary). This determines the 43-facet hull Y=T+a+b. For c join the
charts (a,c),(b,c). The visibility masks of a and b on T+c must be
disjoint because deleting d alone leaves ab missing. On every facet
of Y avoiding b, the visibility of c is read from the chart (a,c).
Read the other facets from (b,c), demanding agreement on the overlap.
This works since facets of Y persist on deleting an unused label.
The patch must be a spanning tree of eight tetrahedra as ab remains
absent after deleting d. Apply the same rule to d and require c,d
to have disjoint masks on T,T+a,T+b,Y where they are nonadjacent.
The final two cones over Y are now determined. join.c counted
2283517129 such combinations before the edge tests and used 8093147
graph tests at threshold 54. On the four endpoints there are no
restorations; on the nine others at most six total. A label with
no restored edge and delta=2 must have exactly two edges of degree
three and, at degree twelve, four odd edges. The failure of this
condition costs an excess unit or a restoration.
