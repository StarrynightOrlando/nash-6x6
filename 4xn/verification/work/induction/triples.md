# Additional simultaneous-deletion tests

Run `py -B work/induction/triples.py --s 4 5 6 7 8 9 10` with the ten-point catalogue available. The program uses its companion `triples.c` for the first edge-union search. The optional `--relabel` changes the labels on each input independently and reverses the order of its facets. The input classification is that in the seven-column proof.

The simultaneous-deletion argument applies to **any** three distinct members of $W$. Their restoration sets are nonempty, of size at most two. The union has $3\le R\le6$. For $R\ge5$ a triple restoration is impossible because the remaining slot in each of the three sets can add at most three further edges to the common one. In all cases the reconstruction and arc rules in `simultaneous.md` use the same sum $18+2R+\tau$. The C program enumerates base edge sets in decreasing degree order. In addition to the precise counts, it checks that doubly covered tetrahedra use disjoint restored edges, and that no cell is covered three times. It drops impossible triple restorations for $R\ge5$. The Python program then tries the restoration sets, labels the centers and two-blocker facets, and assigns the cyclic intervals. It checks the reconstructed edge count and lower degree bound. The final two numerical filters bound the number of degree-three edges by $2(65-s-N)$ and odd-degree edges by $4(65-s-N)$. The final graph search tests a bipartite induced subset of $N$ facets. Here $N=54$ for $s=4$ and $N=52$ for $s\ge5$.

Counts below include repeated records. The column for 54 counts the records passing the degree bounds at 54, and the column for 52 counts the records passing the weaker bounds at 52 before testing the graph. The last column uses the weaker target except in the two rows for $s=4$. The $s=4$ counts use the original cataloguing order and the $s\ge5$ counts the independently relabeled order. Omitting rows at $R>s$ has no effect.

| $s$ | $R$ | Base and edge set | Assignable centers | Reconstructed | Distinct facets | Edge tests | 52 | 54 | Bipartite |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4|3|1104|1104|519852|58608|16560|—|15930|0|
|4|4|13151|6122|50621|10431|4409|—|4393|0|
|5|3|378|378|188954|17485|5670|5445|2685|0|
|5|4|62129|33631|145495|13805|3695|3695|2158|0|
|5|5|9002|4894|9556|728|180|180|90|0|
|6|3|62|62|31894|2427|930|915|150|0|
|6|4|144170|89003|341127|24487|1696|1664|245|0|
|6|5|60178|36774|27236|2165|279|273|63|0|
|6|6|23714|8701|643|58|5|5|0|0|
|7|3|6|6|3402|218|90|60|0|0|
|7|4|161162|136930|779498|49787|485|265|0|0|
|7|5|190744|128038|103572|7362|114|56|0|0|
|7|6|160051|60873|3066|188|3|0|0|0|
|8|3|0|0|0|0|0|0|0|0|
|8|4|153776|147334|690003|44876|98|39|0|0|
|8|5|400190|276892|182885|12837|23|10|0|0|
|8|6|600023|230559|9960|645|0|0|0|0|
|9|3|0|0|0|0|0|0|0|0|
|9|4|69457|68867|350469|21852|0|0|0|0|
|9|5|452314|321527|139303|8230|6|0|0|0|
|9|6|1145551|444979|12891|722|0|0|0|0|
|10|3|0|0|0|0|0|0|0|0|
|10|4|27256|25996|176253|11437|0|0|0|0|
|10|5|452890|322546|127679|6780|0|0|0|0|
|10|6|1576079|600330|18310|859|0|0|0|0|

Thus in the specified ranges $|W|\le2$. At 54 marks the projection count gives $|Z|\ge 2s-9$, and at 52 marks it gives $|Z|\ge2s-13$. This forces a member of $Z$ of cost at least three for $s\ge6$ at 54 marks and for $s\ge8$ at 52 marks. For the larger values one may instead use the direct bound $|W|\le4$ in `simultaneous.md`.
