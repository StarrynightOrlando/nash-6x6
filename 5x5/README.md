# A local proof of the 5 × 5 bound on the number of Nash equilibria

> **Research draft · Pending independent verification · 待独立复核**  
> 25 December 2026 · Computer-assisted argument for a known result

[Six-page draft](local-links-5x5.pdf) · [LaTeX source](local-links-5x5.tex) · [Main check](verify.py) · [Second implementation](audit.py)

Ickstadt, Theobald and von Stengel [proved the sharp bound of 31](https://arxiv.org/abs/2411.12385v3) for nondegenerate 5 × 5 bimatrix games. This draft proposes another proof. It uses their equilibrium-index argument, then studies just one polytope. The vertex-deletion count adapts [Section 3 of the 6 × 6 preprint](https://doi.org/10.5281/zenodo.25466972).

**Proposed obstruction.** The graph of any simple five-polytope with at most ten facets contains no induced bipartite subgraph on 34 vertices. For best-response polytopes the number of equilibrium vertices is even, including one artificial pair. This gives at most 32 pairs and 31 genuine equilibria. The coordination game attains 31.

The proposed obstruction concerns bipartite induced subgraphs. We make no claim here that every individual independent set has size at most 16.

## What is enumerated

The proof avoids the catalogue of 159,375 dual-neighborly simple five-polytopes and uses no external four-polytope lists. Finite searches are still essential.

1. Generate possible vertex links from a square or hexagonal bipyramid. The main program retains 10 keys on eight vertices and 207 on nine. A key encodes an entire tetrahedron family up to a relabeling. Some candidates may be extraneous.
2. Test all required markings by graph two-coloring. The resulting local restrictions settle missing edges by counting. For the complete graph, vertex deletion further reduces the local possibilities.
3. Form incidence matrices for the eight omitted facets. The two endpoints of an edge must agree on the number of facets containing it. This rejects every remaining matrix.

| Minimum row weight | Main check | Second check, more column orders | Survivors in either check |
| --- | ---: | ---: | ---: |
| 3 | 18 | 180 | 0 |
| 4 | 103 | 1,944 | 0 |

These are candidate matrices after filtering. They do not count distinct five-polytopes. The numbers cannot be used as a runtime comparison with the earlier proof.

## Reproduce

Run in this directory with Python 3.10 or later. Both programs use only the standard library and read no input files.

```sh
python3 verify.py
python3 audit.py
```

Compare the full outputs with [checks.txt](checks.txt) and [audit.txt](audit.txt). The final lines should read `PASS` and `AUDIT PASS`. The main program tries all small marking sets and propagates constraints between rows. The second implementation keeps labeled completions, uses odd cycles to constrain markings and searches directly for symmetric assignments. Both share the same mathematical reduction. To compare their full local tables in memory, run the following optional check.

```sh
python3 -c 'import verify, audit; print(dict(verify.local()) == dict(audit.collect()))'
```

The last line should be `True`. To rebuild the note, run `pdflatex local-links-5x5.tex` twice with a standard LaTeX installation.

## Review and provenance

The most useful review targets are the new-facet assignment after deleting a vertex (Section 2), coverage by the starting stars (Section 3), the small marking cases (Section 4), and the matrix symmetries and possible incidence counts (Section 5). Reports of gaps or counterexamples are welcome in [Issues](https://github.com/StarrynightOrlando/nash-6x6/issues).

The repository owner proposed using vertex deletion for this problem and directed the investigation. OpenAI ChatGPT/Codex generated the mathematics, code and manuscript in the same research session. The two runs provide a computational cross-check. Independent review is pending.

**中文摘要**　这份草稿尝试用顶点删除和局部链接重证非退化 5×5 双矩阵博弈的已知精确最大值 31。程序从零生成局部候选，无须读取 159,375 种五维多面体分类表。证明仍有有限枚举。两份程序在同一次研究中编写，尚待外部独立复核。
