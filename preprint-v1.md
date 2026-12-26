# Nash equilibria in nondegenerate 6 × 6 bimatrix games

[![DOI 10.5281/zenodo.25466972](https://zenodo.org/badge/DOI/10.5281/zenodo.25466972.svg)](https://doi.org/10.5281/zenodo.25466972)

**Shicheng Cao** · Independent Researcher · December 2026

[**Read the nine-page preprint**](preprint.pdf) · [LaTeX source](source/main.tex) · [Optional incidence check](source/check_cyclic.py)

> **Preprint v1 · Awaiting independent review · 待审预印本**
> The manuscript proposes an upper bound. The exact maximum remains open. Comments on specific proof steps are welcome in [Issues](https://github.com/StarrynightOrlando/nash-6x6/issues).

## What the paper claims

The paper asks how many distinct Nash equilibria, pure or mixed, a nondegenerate bimatrix game with six strategies for each player can have.

| Setting | Bound on genuine Nash equilibria | Location |
| --- | ---: | --- |
| All nondegenerate 6 × 6 games | At most **85** | Theorem 1, Sections 2–5 |
| One simplicial polar has twelve vertices and every triple is a face | At most **83** | Corollary 9 |
| One polar is cyclic or has one round of the disjoint replacements specified in Section 6 | At most **75**, attained in the family | Theorem 10 |

The example with **75** equilibria is due to [von Stengel (1999)](https://doi.org/10.1007/PL00009438). The discussion of cyclic polytopes builds on [Ickstadt, Theobald and von Stengel, Theorem 6](https://arxiv.org/pdf/2609.24878#page=20). Section 6 extends the count to the specified replacements. It makes no claim about arbitrary sequences of flips.

## How the main argument works

A game with 85 Nash equilibria has **86** complementary pairs after including the artificial pair. In the proof, each selected facet on one side corresponds to one such pair.

1. **Count deletions.** Each old facet through a deleted vertex belongs to a unique group indexed by a newly exposed facet. The opposite polytope allows at most two selections per group.
2. **Count missing triangles.** A missing triangle can be restored by at most four single-vertex deletions. Each triangle attaining four forces a distinct unselected facet.
3. **Exclude equality.** At 88 complementary pairs, the restoring sets would force a graph on twelve vertices to be a union of complete graphs on five vertices. The parity of the number of pairs then gives the claimed bound when one graph is complete.
4. **Handle the other graphs.** Local bipartite bounds on two vertex figures handle the case in which both graphs are incomplete.

## Reproduce the document or the optional check

From the repository root, run the following in a shell with Tectonic and Python installed.

```sh
cd source
tectonic main.tex
python check_cyclic.py
```

The figure is included as a vector PDF. Regenerating it with `python transition.py` is optional and requires ReportLab. The incidence check uses the Python standard library only, with assertions enabled. It checks all 322 admissible sets of starts in Section 6 and the count of 76 complementary pairs for the swap labeling.

The check covers finite incidence statements in Section 6 only. The general upper bound is a mathematical argument in the paper and has not been formally verified.

## Citation and disclosure

To cite this version, use the Zenodo DOI for v1.0.0.

> Cao, S. (2026). *At most 85 Nash equilibria in a nondegenerate 6 × 6 bimatrix game* (Version 1.0.0) [Preprint]. Zenodo. [https://doi.org/10.5281/zenodo.25466972](https://doi.org/10.5281/zenodo.25466972)

For the work across all versions, use [10.5281/zenodo.25466971](https://doi.org/10.5281/zenodo.25466971). This DOI resolves to the latest version. [CITATION.cff](CITATION.cff) recommends the specific version above.

### Statement on human and AI contributions

I selected the problem, initiated this project, and coordinated the research. OpenAI's GPT-6.3, working through Codex, developed nearly all of the mathematical arguments and proofs in this preprint. It also explored alternative proof strategies, checked intermediate claims, and drafted the manuscript. I used ChatGPT to help me understand the arguments as they developed.

I have not independently verified the proofs in full. I welcome independent scrutiny of all the results and invite readers to flag any gaps or errors in [Issues](https://github.com/StarrynightOrlando/nash-6x6/issues).

### A personal note

During my master's studies, I tried to solve this problem on my own. I took a fairly conventional approach that relied heavily on computation. I tried to write programs to narrow the range of possible values for the maximum number of equilibria. I did not succeed, and at the time I attributed that failure to gaps in my mathematical training.

What struck me about GPT-6.3's approach was how much it could infer about the whole polytope by removing just one vertex at a time. Watching it move back and forth between geometry and counting, I felt as though I, too, could see the AI dance.

I wish my token budget had allowed me to follow that line of inquiry further. Corollary 9 gives a conditional upper bound of 83, but one question I had hoped to settle remains open in this work. Can we rule out exactly 83 Nash equilibria in a nondegenerate 6 × 6 game?
