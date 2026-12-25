# Reproducing the four-row computations

Run all commands from this directory. Keep assertions enabled. Work on a copy if you want to preserve the original evidence because full runs overwrite some generated files. [Section 9 of the manuscript](../FourRow.pdf) explains how these checks fit together.

## Quick checks

With Python 3.10 or later and no third-party packages, run

```sh
python code/support_audit.py
python code/check.py
python code/relax.py
python code/family.py
```

- The support enumeration compares all equilibrium vectors for the rational examples in `data/game2.json` through `data/game9.json`. The counts should be 5, 7, 15, 17, 29, 31, 47 and 49. It relies on nondegeneracy as justified in the paper. These examples establish attainability.
- The 42 files in `data/screen17/` contain 461 surviving records. Empty files represent search blocks with zero survivors. The 187 distinct ordered facet lists reduce to 170 sign conflicts and 17 strict-product contradictions. The integer weights are in `data/proof.json`. This step checks the exclusions, while coverage depends on the earlier search and the classifications.
- The last two scripts check examples of balanced colorings and the construction through 201 labels. These checks concern a combinatorial relaxation.

## Seven columns and restricted odd cases

The original workflow uses Windows x64, PowerShell, Python 3.13 with the `py` launcher, Lean 4.12.0 and Zig 0.14.1. The processed catalogue tables are regenerated from cited public data on the first full run. The four compressed RUP proofs are included.

```powershell
py -m pip install --target tmp/deps numpy==2.5.5 scipy==1.18.1 networkx==3.7 requests
$env:PYTHONPATH = (Resolve-Path tmp/deps).Path
& .\Verify.ps1 -Bootstrap -RebuildData -Full -Relabel
```

The bootstrap downloads the Windows toolchain into `tmp/` when needed. The data step downloads the [ten-vertex export](https://github.com/csabamedgyeswork/inscribed-polytopes/tree/maxvol-d4-n10-v1/results/certificates/d4-n10/types) and the [eleven-vertex realizations](https://github.com/mo271/polytope-data/blob/main/inscribe/neighborly/neighborly11_4inscribed.txt). The source checks in `code/inputs.py` and the Windows CRLF table hashes in `Verify.ps1` identify the inputs. The two classifications contain 162,004 and 13,935 types respectively. Once the toolchain and tables are available, use the shorter command from the paper.

```powershell
& .\Verify.ps1 -Full -Relabel
```

The primary search should give 58,076 candidate records and 2,387,625 selections. The relabeling run changes label and facet order. The restricted nine- and eleven-column checks regenerate Boolean formulas and verify the four proof traces without a SAT solver. The nine-column visible-patch computation also runs in full mode.

To check just the four RUP traces on Linux with a C compiler and Python, use

```sh
mkdir -p tmp
cc -O3 -UNDEBUG code/rup.c -o tmp/rup.exe
python code/odd_sat.py 13 52 0 0
python code/odd_sat.py 13 52 1 0
python code/odd_sat.py 13 52 3 0
python code/odd_sat.py 15 74 0 0
```

## Optional cross-checks

With Lean 4.12.0 on the path, the following commands use the supplied search outputs and trace directly.

```sh
lean lean/Lemmas.lean
lean lean/EdgeLinks.lean
lean --run lean/Check.lean test
```

The first two files prove conditional counting and link statements. The executable checks the final certificates and runs negative controls. The reduction from games, the geometry of deletion, the lower-bound realization and search completeness lie outside this formalization.

After the full Windows run, the alternate search uses the same catalogues and compares its output to the primary search.

```powershell
py -m pip install --target tmp/lib python-sat==1.9.dev27
& .\Audit.ps1
```

For the optional certificate discovery scripts, add `tmp/lib` to your Python path alongside `tmp/deps`. The supplied certificates suffice for verification. The script `code/makeproof.py` can propose new integer weights, and `code/leantrace.py` can rebuild the Lean trace. Run the checkers again after regenerating any evidence.

[SHA256SUMS](SHA256SUMS) covers the distributed verification files as stored in Git. Check it before running programs that rewrite data. On systems with GNU coreutils, run `sha256sum -c SHA256SUMS` from this directory.
