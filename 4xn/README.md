# Vertex deletion for 4 × n bimatrix games with even n

> **Unverified research draft · 待独立复核**  
> 25 December 2026 · Four pages · Even numbers of columns only

[Read the draft (PDF)](vertex_deletion_4xn.pdf) · [LaTeX source](vertex_deletion_4xn.tex)

For a nondegenerate game with four rows and an even number $n \ge 2$ of columns, the draft proposes that the maximum number of distinct Nash equilibria is

$$
M(4,n)=\frac{n(n+4)}{2}-1.
$$

This count includes pure and mixed equilibria and excludes the artificial pair. The draft makes no claim for odd $n$.

## What needs checking

[Ickstadt, Theobald and von Stengel](https://arxiv.org/abs/2609.24878v3) give the construction in Section 5.1, equation (16), and prove optimality within the dual cyclic setting in Theorem 5. The proposed upper bound here would apply to arbitrary nondegenerate games with four rows and even $n$, addressing the four-row case of their Conjecture 2. [Wadhawan's manuscript](https://github.com/SoulSniper-V2/nash-equilibria-4x6/blob/d51df8f9bb49bc047a165fe61aa1012b129237cb/equilibria-4x6.tex) treats the 4 × 6 case by finite classification.

The argument applies the [vertex-deletion count in Section 3 of the 6 × 6 manuscript](https://doi.org/10.5281/zenodo.25466972) to missing edges in dimension four. It does not assume the 6 × 6 upper bound. Two points on page 3 deserve particular scrutiny.

- Does equality in the deletion count force the entire vertex link to be a bipyramid, as asserted in Lemma 3?
- Does comparing the two descriptions of the same edge link give the claimed contradiction in every remaining case?

## Status and disclosure

OpenAI's ChatGPT and Codex developed the proposed argument and drafted the manuscript. The repository owner has not independently verified the proof. This GitHub draft is shared for scrutiny. It makes no claim of priority or peer review.

To build from this directory, run `pdflatex vertex_deletion_4xn.tex` twice.
