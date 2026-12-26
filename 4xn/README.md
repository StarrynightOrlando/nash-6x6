# Counting Nash equilibria in nondegenerate 4 × n bimatrix games

**Shicheng Cao · GitHub revision of 26 December 2026 · Preprint open for review**

[**Read the 64-page manuscript**](FourRow.pdf) · [LaTeX source](FourRow.tex) · [Reproduction guide](verification/README.md) · [Verification files](verification/)

For every even number of columns, the maximum is $n(n+4)/2-1$. For seven columns, a computer-assisted argument gives **31**. For nine columns, the remaining possibilities are **49, 51 and 53**. The unrestricted maximum for odd $n\ge9$ remains open.

## Results

Let $M(4,n)$ be the maximum number of distinct Nash equilibria of a nondegenerate four-row bimatrix game, counting pure and mixed equilibria. The manuscript counts one artificial pair as well. Thus a configuration with $N$ complementary pairs represents $N-1$ genuine equilibria.

| Columns or hypothesis | Genuine equilibria | Manuscript |
| --- | --- | --- |
| Even $n\ge2$ | $M(4,n)=n(n+4)/2-1$ | Theorem 1, vertex deletion and edge links |
| $n=1,3,5$ | $1,7,17$, respectively | Section 1, direct argument and cited results |
| $n=7$ | $31$ | Theorem 2, classification and certificates |
| $n=9$ | $49\le M(4,9)\le53$ | Theorem 12, Sections 12–13 |
| $n=11$ | $71\le M(4,11)\le79$ | Sections 1 and 10 |
| Odd $n$, cyclic first polar on $n+4$ vertices | $(n+1)^2/2-1$ exactly, with the second polar unrestricted | Theorem 3 |
| Deleting one vertex leaves a cyclic first polar, $n=9$ or $11$ | $49$ or $71$, respectively, as the sharp upper bound in that class | Propositions 2 and 3 |

For odd $n\ge9$, the construction and Theorem 10 give

$$
\frac{(n+1)^2}{2}-1
\le M(4,n)\le
2\left\lfloor\frac{(n+4)(9n-1)}{36}\right\rfloor-1.
$$

The nine-column calculation improves on this general inequality. If a game has 53 equilibria, the first polar must have exactly five missing edges. The existence of such a game has not been established. The conjectured equality at the lower bound remains open.

## What changed in this revision

The previous GitHub draft gave intervals of 49–57 and 71–81 for nine and eleven columns. The revised manuscript narrows both intervals and proves the cyclic first-polar result for every odd size.

- **Section 6** also treats one round of the specified nonconsecutive changes to a cyclic facet list. The result does not cover arbitrary sequences of changes.
- **Sections 7–11** derive structural restrictions on even maximizers, a perfect matching of universal edges, a bound on gains from inserting a vertex, and an obstruction to exceeding the conjectured odd maximum with fewer than four unmarked facets.
- **Sections 12–13** treat the largest outstanding counts on thirteen labels. The [computational notes](verification/work/phase3/coverage.md) and [three-center audit](verification/work/induction/core_review.md) describe the finite reductions.
- **Sections 14–15** give exact counterexamples to two proposed proof strategies, a cubic identity for facet dependencies and a rank formula for quadratic evaluations. The counterexamples concern auxiliary arguments. They do not disprove the conjectured odd maximum.

## Evidence and scope

The [verification guide](verification/README.md) explains how to inspect the rational games, replay terminal certificates, and reproduce the longer searches. The stored seven-column certificates cover 187 distinct ordered facet lists. The [Lean files](verification/lean/) cover conditional lemmas and the terminal certificate checks. The reduction to polytopes, classification inputs, completeness of the searches and the full manuscript have not been formalized in Lean.

This revision corrects a pointer offset in the [C proof reader](verification/code/rup.c). Earlier runs with the corrected reader and a separate MiniSat implementation are preserved in the [verification records](verification/records/phase3/runs/). The four proof files distributed with the previous version are unchanged.

## Versions and attribution

- **Current GitHub revision**, 26 December 2026. Cite this branch at the specific Git commit for the 64-page text. SHA-256 of [FourRow.pdf](FourRow.pdf) is `52539a690bb5a2395fffd75bcdf0665818bf10cb076f8c65575af30220b49d50`.
- **Earlier 14-page draft**, 25 December 2026. [Git snapshot](https://github.com/StarrynightOrlando/nash-6x6/tree/21390d8fbb399a2f32421476ac0710c63d27862a/4xn) · [Zenodo record linked by that draft](https://doi.org/10.5281/zenodo.25637218). The GitHub revision has no new Zenodo version.
- **Initial four-page draft**. [Original files](https://github.com/StarrynightOrlando/nash-6x6/tree/b3c5078793957c8a7d88a8ce00c938a77bf9fea5/4xn) are preserved for comparison.

The repository's top-level manuscript and citation metadata concern a separate [six-row paper](https://doi.org/10.5281/zenodo.25466972). Cao directed the extension to four rows, requested an independent review of the initial argument and pursued the odd-column problem. OpenAI ChatGPT and Codex developed and checked mathematical arguments, wrote and ran computation and verification programs, and prepared the manuscript. No peer review or independent human verification is claimed.
