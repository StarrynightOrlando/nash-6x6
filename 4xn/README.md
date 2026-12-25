# Counting Nash equilibria in nondegenerate 4 × n bimatrix games

**Shicheng Cao · December 25, 2026 · Version 1.0.0-draft**  
[Read the 14-page manuscript](FourRow.pdf) · [LaTeX source](FourRow.tex) · [Verification materials](verification/) · [Zenodo DOI](https://doi.org/10.5281/zenodo.25637218)

This research preprint is open for review. The repository's top-level manuscript and citation file concern a separate 6 × 6 paper. Please use the title and DOI above for this work.

## Results in the manuscript

Let $M(4,n)$ be the largest number of distinct Nash equilibria in a nondegenerate four-row bimatrix game, counting pure and mixed equilibria.

| Columns | Result | Method |
| --- | --- | --- |
| Even $n \ge 2$ | $M(4,n)=n(n+4)/2-1$ | Vertex deletion and comparison of edge links. The upper bound uses no catalogue. |
| $n=7$ | $M(4,7)=31$ | A computer-assisted upper bound using published classifications, a finite search and determinant certificates. |
| Odd $n \ge 9$ | $(n+1)^2/2-1 \le M(4,n) \le (n^2+4n-3)/2$ | The general bounds leave a gap of $n-1$. |

The unrestricted intervals are **49–57** for nine columns and **71–81** for eleven. Section 6 obtains exact results under additional hypotheses. The proposed lower-bound formula for every odd number of columns remains a conjecture. The balanced coloring example in Section 8 is an abstract obstruction and gives no counterexample game.

## Checking the computations

From [verification](verification/), run these two commands with Python 3 and assertions enabled. Both use only the standard library.

```sh
python code/support_audit.py
python code/check.py
```

The first compares the rational payoff examples for two through nine columns with their listed equilibria. The second checks the last stage of the seven-column upper bound. Read the [reproduction guide](verification/README.md) for the preceding enumeration, four RUP proofs for restricted cases, the optional second search, and the scope of the Lean proofs.

## Research history and AI use

This project grew out of Shicheng Cao's research on [six-row games](https://doi.org/10.5281/zenodo.25466972) and his investigation of using vertex deletion to avoid polytope enumeration in smaller games. Cao directed the extension to four rows and requested a separate review of the initial argument and an investigation of odd column counts. OpenAI ChatGPT and Codex developed and checked the mathematical arguments, wrote and ran the computation and verification programs, and prepared the manuscript. The computational checks and partial Lean formalization leave mathematical steps open to independent human review. No peer review or independent human verification is claimed.

The [original four-page draft](https://github.com/StarrynightOrlando/nash-6x6/tree/b3c5078793957c8a7d88a8ce00c938a77bf9fea5/4xn) is preserved for comparison. The files named `vertex_deletion_4xn` belong to that earlier draft. Use **FourRow.pdf** for the current text.

SHA-256 of FourRow.pdf  
`08d9d7eb397cb5d2f1f59e885592bcddb3aea08b88d9865f6a411ee5a69bbeaf`
