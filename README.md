# Nash equilibria in nondegenerate bimatrix games

**Shicheng Cao** · Independent Researcher · December 2026

## Nash equilibria in five-row bimatrix games and the 6 × 6 maximum

[**Read the English preprint**](five-rows/Cao-Nash-Five-Rows-and-Six-by-Six.pdf) · [LaTeX source](five-rows/english/main.tex) · [Reproduce the proofs](five-rows/README.md) · [Cite this manuscript](CITATION.cff)

The new manuscript presents computer-assisted proofs that the largest numbers of Nash equilibria are **75 in nondegenerate 6 × 6 games** and **39 in nondegenerate 5 × 6 games**. The [75-equilibrium example of von Stengel](https://doi.org/10.1007/PL00009438) attains the square upper bound. The paper also gives rational five-row counterexamples to the proposed value n² + 1 for every even n ≥ 6.

The preprint awaits independent review. [Questions about a proof step or a verification run](https://github.com/StarrynightOrlando/nash-6x6/issues) are welcome.

### From the earlier bound to the exact maximum

| Bound for 6 × 6 | Argument | Where to look |
| ---: | --- | --- |
| 111 | Count all vertices on one side | Introduction |
| 85 | Delete vertices and count restored triangles | Proposition 4.2 |
| 79 | Project to five rows, then average over labels | Lemma 2.4 and Theorem 12.1 |
| **75** | Test which projected families can lift to six rows | Lemma 13.4 and Theorem 13.5, pp. 51–52 |

The pair count includes one artificial pair. A game with more than 75 equilibria would have at least 78 pairs. One five-row projection would have 40 pairs, and the lifting certificates exclude that possibility. Theorem 13.6 gives further restrictions at equality.

To reproduce the calculations, download the repository including the data files and work in [five-rows](five-rows/). The [verification guide](five-rows/README.md) distinguishes direct checks of examples, replays from stored inputs, and the complete computation from simplices. The latter includes two covering searches. The [recorded checks](five-rows/data/upper/verification.json) also include independent terminal arguments and a second implementation of the 40-pair traversal.

### Disclosure

OpenAI ChatGPT and Codex were used extensively to develop and check mathematical arguments, find examples, prepare the software and draft the manuscript. The independent checks use different algorithms or implementations at specified steps. Some geometric arguments are common to the checks. The full proof has not been formalized or externally peer-reviewed.

## Earlier preprint on the bound of 85

[**Read the original nine-page preprint**](preprint.pdf) · [Original LaTeX](source/main.tex) · [Incidence check](source/check_cyclic.py) · [Original citation](source/CITATION-v1.cff) · [Original project notes](preprint-v1.md)

Cao, S. (2026). *At most 85 Nash equilibria in a nondegenerate 6 × 6 bimatrix game* (Version 1.0.0). [DOI 10.5281/zenodo.25466972](https://doi.org/10.5281/zenodo.25466972).

The linked DOI identifies the earlier paper. The newer manuscript has a different title and includes the finite upper-bound proofs. Its proof of 75 does not require 85 as a premise.

The following account accompanies the earlier preprint and describes the state of the work when that paper was written.

### Statement on human and AI contributions

I selected the problem, initiated this project, and coordinated the research. OpenAI's GPT-6.3, working through Codex, developed nearly all of the mathematical arguments and proofs in this preprint. It also explored alternative proof strategies, checked intermediate claims, and drafted the manuscript. I used ChatGPT to help me understand the arguments as they developed.

I have not independently verified the proofs in full. I welcome independent scrutiny of all the results and invite readers to flag any gaps or errors in [Issues](https://github.com/StarrynightOrlando/nash-6x6/issues).

### A personal note

During my master's studies, I tried to solve this problem on my own. I took a fairly conventional approach that relied heavily on computation. I tried to write programs to narrow the range of possible values for the maximum number of equilibria. I did not succeed, and at the time I attributed that failure to gaps in my mathematical training.

What struck me about GPT-6.3's approach was how much it could infer about the whole polytope by removing just one vertex at a time. Watching it move back and forth between geometry and counting, I felt as though I, too, could see the AI dance.

I wish my token budget had allowed me to follow that line of inquiry further. Corollary 9 gives a conditional upper bound of 83, but one question I had hoped to settle remains open in this work. Can we rule out exactly 83 Nash equilibria in a nondegenerate 6 × 6 game?
