# Nash equilibria in five-row bimatrix games and the 6 × 6 maximum

**Shicheng Cao** · Independent Researcher · December 2026

[English manuscript, 150 pages](Cao-Nash-Five-Rows-and-Six-by-Six.pdf) · [LaTeX source](english/main.tex) · [Build instructions](english/BUILD.txt) · [Verification totals](data/upper/verification.json)

This preprint gives computer-assisted proofs of the exact maxima **39 for 5 × 6** and **75 for 6 × 6** among nondegenerate bimatrix games. The example attaining 75 is due to [von Stengel (1999)](https://doi.org/10.1007/PL00009438). The argument for the upper bound uses a projection to five rows, an enumeration covering the possible five-row selections, and a test for compatibility with a lift.

The preprint awaits external review. Its geometric reductions and the connection between those reductions and the programs are part of the mathematical argument.

## Reading the proof

| Pages | Result | Role |
| --- | --- | --- |
| 1–3 | Theorem 1.1 and overview | Main claims and dependencies |
| 5–12 | Labeled realization, projection, deletion and restored faces | Accounting for the artificial pair and the labels |
| 13–18 | The earlier 85 bound and the cyclic constructions | Background and attainment of 75 |
| 18–22 | A small integer example and the seven-label family | Attainment of 39 and counterexamples for all even column counts from six onward |
| 38–45 | Signs and the covering construction | Why the search includes every relevant realizable table |
| 45–48 | Theorem 12.1 | Exclusion of 42 pairs and coverage of the families of 40 |
| 48–54 | Lemmas 13.1–13.4 and Theorems 13.5–13.6 | Lifting, sharpness of 75 and restrictions at equality |
| 145–149 | Appendix X | Verification levels, integer checks and limits of the software |

The number of pairs includes one artificial pair. A game with more than 75 equilibria would have at least 78 pairs by parity. A one-label projection would then have exactly 40 pairs. After boundary cancellation, the exterior contribution in every such lift is at most 35. This gives at most 75 pairs, hence at most 74 by parity, in that branch. The 76-pair attaining game has no 40-pair projection.

The arguments for larger five-row games are separate. For even n ≥ 6 the construction attains n² + 2n − 9 equilibria. The unrestricted intervals in this manuscript are 71–77 for eight columns, 111–117 for ten, and 159–167 for twelve.

## Reproducing the calculations

Work from the directory containing this file. Use Python 3.11 or later with the standard library and assertions enabled. The runs used Python 3.13 and Zig 0.14.1 on a 64-bit system. The C and C++ checks require C17, C++20 and GCC or Clang integer builtins. Set CC and CXX to suitable compiler executables, or put Zig on PATH. The optional --zig argument specifies its full path. No precompiled executables or external polytope catalogs are needed.

### 1. Check the two attaining games

~~~sh
python -B certificates/verify39.py
python -B certificates/six.py 6
python -B checks/article_tables.py --check
~~~

The complete lists of exact probabilities are in [game39.json](certificates/game39.json) and [swap6x6.json](certificates/swap6x6.json).

### 2. Choose a coverage level for the two exact upper bounds

These commands are alternative entry points. Choose a fresh scratch directory for each independent run.

~~~sh
python -B ReplayUpper.py --mode selected --extra --jobs 4 --scratch work/selected
python -B ReplayUpper.py --mode terminal --extra --jobs 4 --scratch work/terminal
python -B ReplayUpper.py --mode all --extra --jobs 8 --scratch work/rebuild
~~~

- **selected** checks the 29,975 relabelings, the 7,806 representatives and the sixteen lifting packets. It assumes completeness of the input set and the five-row upper bound.
- **terminal** starts with the archived final inputs, checks the filters and runs the subsequent verifications. It assumes coverage up to that point.
- **all** starts from simplices, constructs the parent lists and the four-dimensional link bounds, enumerates the eleven-label extensions, and runs the final filters, relabelings and lifting checks. This is the complete replay. It can take many hours. Use --portable if the processor lacks BMI2. Add --goal 42 to isolate the five-row exclusion.

The complete runs used 400,061 parent tables at each threshold. The 42-pair search passed 49,778 records to the last stage. The 40-pair search passed 1,497,719. The [coverage data](data/upper/input_coverage.json) include the actual input splits and counts. The [reference totals](data/upper/totals.json) describe the original traversal. Reassembling the two groups of six and eight streams reproduced every parent line. The repeat also matched every terminal input line and the final integer totals.

### 3. Inspect independent checks after a full run

~~~sh
python -B checks/input_coverage.py work/rebuild
python -B checks/evidence.py --replay work/rebuild --check-only
python -B checks/extra_upper.py --parents work/rebuild/work/g10.txt
python -B ReplayUpper.py --mode cross --jobs 8 --scratch work/rebuild
~~~

The last command uses a different implementation of the 40-pair extension search. It requires the parent list and full outputs at the indicated location. The two searches give [the same 1,493,444 distinct labeled tables](logs/cross_compare.txt) after removing repetitions. They share the geometric reduction. The C17 and Python lift checkers reconstruct conflicts independently. For the earlier auxiliary array correction, see Appendix X.4.

### 4. Check the other results

~~~sh
python -B Verify.py --extended --structures
python -B certificates/strong.py --proof-only
python -B certificates/sequence.py --audit
python -B checks/ranks_seven.py
python -B checks/signed_moments.py
python -B Verify8.py --cpp
python -B Verify10.py --full --independent
python -B audit/adversarial/defect17.py
python -B VerifyRadius.py --full
~~~

The radius check needs unsigned 128-bit integer support and concerns a specified neighborhood of one first polar. The exact six-column proof is independent of that result. The Lean 4.12.0 files under [lean](lean/) verify selected finite integer calculations. They do not formalize the full upper bounds.

[MANIFEST.sha256](MANIFEST.sha256) lists the distributed files and is checked by Verify.py. A failed assertion, interrupted traversal or mismatched record invalidates the corresponding replay.

## Provenance

The [earlier preprint](https://doi.org/10.5281/zenodo.25466972) gives an upper bound of 85 and motivates the deletion method. Its DOI identifies that earlier manuscript. The proof of 75 is independent of the numerical upper bound 85.

OpenAI ChatGPT and Codex were used extensively to develop the mathematical arguments, construct examples, write and test the verification programs, and prepare the manuscript. External mathematical scrutiny is welcome.
