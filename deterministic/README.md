# Calculations for Appendix F

This folder holds the programs and stored data used in Appendix F of the paper, "What a deterministic optimum would have to satisfy with two bidders and two goods". All results of that appendix are for two additive bidders, two goods and four independent values uniform on [0,1]. Whether a deterministic auction can be optimal among all truthful auctions, lotteries included, stays open.

## Run everything

You need Python 3 with SymPy, a GNU C++17 compiler (OpenMP optional), a POSIX shell and `diff`. From the repository root:

    sh deterministic/rerun.sh

Keep Python assertions enabled (never `-O`). Some of the calculations take several minutes. Each output is compared with the stored one, and the script stops at the first difference. The new outputs are written to files named `*-replay.txt` in this folder and `*.log` in `verifyforce/`. For version 1.4 all calculations were run once and gave the stored outputs. That run was made on Windows, where the two menu programs need their standard input in binary mode.

## What each calculation verifies

| Program | Stored output | Used in | What is checked |
|---|---|---|---|
| `check.py` | `checks.txt` | proofs throughout Appendix F | 295 identities, derivatives and numerical comparisons, with SymPy |
| `corner/check_corner.py` | `corner/results.txt` | Theorem F.112 | the upper certificate on 36 intervals, the savings at the sums 3/2 and 4/3, and the exact revenue of the menu of Appendix A |
| `verifyforce/check.py`, started by `verifyforce/run.sh` | `verifyforce/results.txt` | Theorem F.113 | signs and support of the charges, and the bound on the corrected revenue, with two implementations of the path recursion (`path.cpp`, `path-audit.cpp`) |
| `bound/check.py` and `bound/audit.py` | `bound/results.txt` | Theorem F.116, Corollary F.117 | the bound on the corrected scores, the four sums in the text and the boundary cases; the second program integrates the scores in a different way |
| `menu/check.py` and `menu/audit.py` | `menu/results.txt`, `menu/independent.txt` | Theorem F.133, Corollary F.134 | the revenue ceiling 61017344880033675584/69578470195200000000 under the price conditions of the theorem, the exact revenue of the comparison auction and of the menu of Appendix A; the second program (with `audit.cpp`) rebuilds the scores and scans in the other direction |

The certificates are checked with integers and rational numbers. The programs check the arithmetic for the stored data. They do not check the passage from cells to continuous values, the feasibility of the changed menus, the arguments about sets of measure zero, or the results cited from other parts of the paper and from the two-bidder text (Atashbar, 2026a). Those parts are in the written proofs. There is no formal proof verification.

The ceiling of Theorem F.133 holds only under all five lines of its price conditions. It is not an upper bound for every deterministic auction.

## Stored data

All `.z` files are zlib-compressed signed 32-bit little-endian integers in row-major order, with the last index fastest.

* `corner/stream.z` is the array of `certificates/stream.z`.
* `verifyforce/field0.z`, `verifyforce/field1.z`: dimensions 35 x 35 x 36 x 36, first the two interior own vertices, then the two rival cells; zero on the own boundary; unit 1/100000000. `verifyforce/charges.z`: dimensions 36 x 36 x 36 x 36, unit 1/200000000.
* `bound/field0.z`, `bound/field1.z`, `bound/charges.z`: the same dimensions and units. The program computes an additional charge on the complementary part of the support.
* `menu/field.z`: dimensions 48 x 48 x 47 x 47, first the two rival cells, then the two interior own vertices. `menu/charges.z`: dimensions 48 x 48 x 48 x 48, rival cells first. Unit 1/100000000. The denominator of the result is 16 x 192^4 x 8 x 10^8 x 4.

## Single calculations

    python3 -B deterministic/menu/check.py
    python3 -B deterministic/menu/audit.py

The first compiles `menu/verify.cpp` in a temporary folder. Set `OMP_NUM_THREADS` to choose the number of threads, or `SERIAL=1` to build without OpenMP. The second needs about 170 MB of temporary disk space.

## Optional searches

`verifyforce/search.py`, `bound/search.py` and `menu/search/` show how such data can be found by floating-point optimization (NumPy, SciPy and a C++ compiler with OpenMP). They are not needed for the checks, and a new search can give different integers. They were not run for version 1.4.

## Sources and licence

`corner/check_upper.py`, `corner/stream.z`, `verifyforce/path.cpp` and `verifyforce/path-audit.cpp` come unmodified from the repository of the two-bidder text, [revenue-optimal-dsic-auction-two-bidders-two-items](https://github.com/tatashbar/revenue-optimal-dsic-auction-two-bidders-two-items) (commit 21c42a8). `corner/check_corner.py` adapts `code/research/corner_check.py` of that repository, and the searches adapt its score and field methods. `corner/lower/lower.py` equals `code/lower.py` of this repository. The `LICENSE` file in each folder states the terms: CC BY 4.0 for texts and data, MIT for programs.
