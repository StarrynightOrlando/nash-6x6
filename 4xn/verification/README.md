# Reproducing the four-row computations

This directory accompanies [Section 16 of the 64-page manuscript](../FourRow.pdf). It contains the public reproduction materials for the results reported there. All commands start in `4xn/verification` unless a command changes directories. Use a working copy for full runs, since some programs regenerate data. Keep Python and C assertions enabled.

In the programs, $m=n+4$ and $N$ includes the artificial pair. In particular, the 56-pair exclusion rules out **55** genuine equilibria. The 54-pair calculations restrict **53** genuine equilibria to the case of five missing edges. They do not complete that case.

## Reading the evidence

| Question | Files | What they establish |
| --- | --- | --- |
| How are the lower bounds attained? | [Seven-column game](data/game7.json), [nine-column game](data/game9.json), [support audit](code/support_audit.py) | Explicit rational matrices and strategy vectors |
| What remains after the seven-column search? | [Terminal tables](data/screen17/), [certificates](data/proof.json), [checker](code/check.py) | Determinant contradictions on 187 ordered lists |
| Which restricted cases use Boolean proofs? | [Four primary traces](data/), [small changes and path traces](work/geometric/), [C reader](code/rup.c) | Unsatisfiability of the encoded necessary conditions |
| What supports the eleven-column cyclic-deletion result? | [Replay](work/witness/phase2/replay_extension.py), [per-instance digests](work/witness/phase2/proof_digests.txt), [two recorded runs](work/witness/phase2/combined.log) | The 15,955 terminal instances of Proposition 3 |
| How is the unrestricted nine-column bound obtained? | [Search notes](work/phase3/coverage.md), [three-center review](work/induction/core_review.md), [stored records](records/phase3/) | Finite reductions and sign tests, subject to the catalogue and the geometric arguments |
| Which auxiliary claims fail? | [Double deletion](work/witness/direct_check.py), [common height](work/phase3/check_lift.py) | Exact integer examples for Propositions 6 and 10 |

## Quick checks

With Python 3.10 or later, the following commands use only the standard library.

```sh
python code/support_audit.py
python code/check.py
python code/relax.py
python code/family.py
python work/witness/direct_check.py
python work/phase3/check_lift.py
```

The support enumeration compares all equilibrium vectors for the rational games in `data/game2.json` through `data/game9.json`. Their counts are 5, 7, 15, 17, 29, 31, 47 and 49. The two scripts on colorings and the family construction concern a combinatorial relaxation.

The 42 files in `data/screen17/` contain 461 surviving records. Empty files represent blocks with no survivors. The 187 distinct ordered lists reduce to 170 sign conflicts and 17 strict-product contradictions. Coverage depends on the preceding search and published classifications.

## Environment and seven columns

The recorded workflow used Windows x64, PowerShell, Python 3.13 with the `py` launcher, Zig 0.14.1 and Lean 4.12.0. Standard output and line endings on Windows affect the hashes of regenerated tables. The following full procedure is substantially more expensive than the quick checks.

```powershell
py -m pip install --target tmp/deps numpy==2.5.5 scipy==1.18.1 networkx==3.7 requests
$env:PYTHONPATH = (Resolve-Path tmp/deps).Path
& .\Verify.ps1 -Bootstrap -RebuildData -Full -Relabel
```

The bootstrap downloads tools when needed. The data step obtains the [ten-vertex export](https://github.com/csabamedgyeswork/inscribed-polytopes/tree/maxvol-d4-n10-v1/results/certificates/d4-n10/types) and the [eleven-vertex realizations](https://github.com/mo271/polytope-data/blob/main/inscribe/neighborly/neighborly11_4inscribed.txt). The hashes in [Verify.ps1](Verify.ps1) and [inputs.py](code/inputs.py) identify the inputs. These classifications contain 162,004 and 13,935 types respectively. With tools and inputs in place, the shorter command is `& .\Verify.ps1 -Full -Relabel`.

The primary seven-column search gives 58,076 candidate records and 2,387,625 selections. The relabeling run changes the label and facet order. Full mode also covers the four original proof traces and the nine-column one-vertex extension of the cyclic base. Further computations for the new sections are separate.

## Proof reader correction and auxiliary checks

In the earlier C reader, allocation and pointer arithmetic did not consistently use the element type of the scratch array. The corrected [rup.c](code/rup.c) establishes typed bases before applying offsets. The original formulas and proof files were retained. See the [corrected C log](records/phase3/runs/recheck_rup.log) and [independent propagation log](records/phase3/runs/mini_rup.log) from the research runs. No new proof checks were run to prepare this GitHub update.

To check just the four primary traces on Linux with a C compiler and Python, run

```sh
mkdir -p tmp
cc -O3 -UNDEBUG code/rup.c -o tmp/rup.exe
python code/odd_sat.py 13 52 0 0
python code/odd_sat.py 13 52 1 0
python code/odd_sat.py 13 52 3 0
python code/odd_sat.py 15 74 0 0
```

For the Windows auxiliary checks, use the environment above. The independent checker and the fifteen-label replay also require python-sat.

```powershell
py -m pip install --target tmp/lib python-sat==1.9.dev27
$env:PYTHONPATH = (Resolve-Path tmp/lib).Path + ';' + (Resolve-Path tmp/deps).Path
py -B work/phase3/recheck_rup.py
py -B work/phase3/minicheck.py
& .\Audit.ps1
```

The first two Python commands cover four main traces, three small simultaneous-change traces and one local eight-edge path trace. The last script runs the alternate seven-column search after the primary workflow. The independent propagation check is limited to the encoded clauses. It does not establish the geometric reduction.

## Nine columns and thirteen labels

The following sequence assumes the toolchain and processed data above. Use a copy with enough space for intermediate tables. Long runs can take many hours. The setting `--jobs` controls the stages that expose that option.

```powershell
py -B work/top/replay.py --extended
py -B work/top/two_three.py
py -B work/phase3/replay9.py --stage 56 --both --jobs 4
py -B work/phase3/replay9.py --stage small --jobs 4
py -B work/phase3/replay9.py --stage roots --jobs 4
py -B work/phase3/replay9.py --stage middle --jobs 4
py -B work/phase3/checkunit.py
```

- [The first driver](work/top/replay.py) decompresses [catalogue12.bin.z](work/top/catalogue12.bin.z), a processed list of facet masks for 556,061 rational configurations from [Firsching's data](https://github.com/mo271/polytope-data/releases/tag/v1.0) and [one additional abstract record](https://github.com/SoulSniper-V2/nash-equilibria-4x6/blob/d51df8f9bb49bc047a165fe61aa1012b129237cb/four-by-eight/unresolved374225.facets.txt). Add `--inputs` to download the public coordinate sources and check their support signs. The additional abstract record is included for coverage without assuming realizability.
- The remaining drivers implement the 56-pair exclusions and the completed 54-pair reductions. The public middle-stage schedule omits the unfinished five-missing-edge search. The existence of 54 pairs is unresolved.
- The last command uses a known 50-mark example as a positive control on the reconstruction after the roots stage. It follows a known branch only.

A shorter route checks the stored terminal outputs without regenerating the large enumeration. Run these in a clean copy with the processed ten- and eleven-point inputs and the compiler installed. The optional Boolean audit needs python-sat. The three center scripts use [the stored star data](records/phase3/three/) when no newly generated core file is present.

```powershell
py -B work/phase3/replay9.py --stored
py -B work/phase3/audit54.py
py -B work/induction/audit_core.py
py -B work/induction/audit_orbits.py
py -B work/induction/audit_expansion.py
```

The [stored graph records](records/phase3/graph54/) test the final sign stage only. The three-center audit treats the 917 types and their labeled expansions separately. The 103 terminal records for six and seven missing edges have 1,253 component orientations in total.

## Eleven columns and fifteen labels

Proposition 3 assumes that one deletion leaves a cyclic first polar. Use the Windows setup above, including python-sat.

```powershell
Push-Location work/witness/phase2
py -B replay_extension.py --jobs 4
Pop-Location
```

The driver reconstructs the visible patches and generates and checks the proof traces. The recorded full runs used 17,921,589 reverse-unit-propagation additions. Add `--checkpoint` to start from [the stored terminal input](work/witness/phase2/shell14.txt). The `--smoke` option exercises a small sample only.

## Lean and the scope of verification

With Lean 4.12.0 on the path, the following commands use the supplied outputs and trace directly.

```sh
lean lean/Lemmas.lean
lean lean/EdgeLinks.lean
lean --run lean/Check.lean test
```

The first two files prove conditional counting and link statements. The executable checks the terminal seven-column certificates and runs negative controls. The game-to-polytope reduction, the geometry of deletion, realization of the lower bound and completeness of the searches remain outside the formalization. The new analytic sections are also outside that scope.

[SHA256SUMS](SHA256SUMS) covers the distributed files in this verification directory except the manifest itself, as stored in Git. To compare the files on systems with GNU coreutils, use `sha256sum -c SHA256SUMS` before regenerating data.
