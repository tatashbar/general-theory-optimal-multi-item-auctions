# Optional field search

The mathematical checks at the package root use only integer witnesses and do not require this search. This directory gives the discovery code for new candidates. Run sh search/run.sh from a fresh extraction with Python 3.12, NumPy, SciPy, GNU C++17, OpenMP and a POSIX shell. Allow several minutes and several GB of memory. The code writes separate outputs under search and never replaces the original certificates.

The initial stream is reconstructed at resolution 1e-8 from the included triangular field. The original exploratory run used its floating precursor. Different seeds, rounding, numerical libraries and parallel reductions can yield different witnesses. The search fits a smooth objective on whole cells and uses representative prices for preconditioning. The small-premium search uses 0.025 and a conservative slope of 1/4. The rigorous test uses the proved slope of 1/3 and both endpoints on the actual split cells.

After fitting, freeze.py writes the three new integer streams to candidates/certificates. Both sets of exact checks run against those candidates. Acceptance requires the inequalities in the checkers, without a requirement that the bytes or printed ceilings match the distributed witnesses. See candidates/*.txt for the actual numerical bounds from a run. A small value of the floating search objective has no independent proof status.

The initialization uses the triangular field from Atashbar, version 1.3. The integer files, code adaptations and their source licenses are described in the top-level README and previous/audit/Atashbar_LICENSE.txt.
