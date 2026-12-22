# Changes

## Version 1.1 (22 December 2026)

- **Text.** Added: a joint restriction on all optimal menus with one coupling (Proposition 4, Corollary 1); the scaling of randomization costs when inactive bidders are added (Corollary 2); the selection of a best deterministic auction and of a least-frequently randomized optimum (Proposition 5); the deterministic value with two goods and any number of bidders, with cubic bounds on the frequency and extent of randomization (Theorem 5, Corollaries 3 and 4); a limit of the rounding method for three or more goods (Proposition 6); a new Section 9 on the accuracy of recovery (Theorem 6, Proposition 7, Corollary 5); in Appendix C the first equally spaced grids that require lotteries and the exact minimum lottery frequency on three unequally spaced values (Propositions 8 to 10). Proposition 2 now states that the common region equals the cube, with the reverse inclusion proved. No other statement of version 1.0 changed, and the statement numbers of version 1.0 are kept. The benchmarks are now Section 10 and "How this work was carried out" is Section 11.
- **Supplementary notes.** `supplements/singleton_floor` and `supplements/upper_edge`: further necessary conditions on a deterministic optimal auction for two bidders and two goods. The main text does not use them.
- **Programs.** Ten new programs in `code/` and their expected outputs in `certificates/`; the grid certificates `grid_2_2_4` to `grid_2_2_7` were replaced by integral witnesses with the same values; `search/` holds optional search programs. `code/upper.cpp`, `certificates/stream.z` and `certificates/upper.txt` are unchanged.

## Version 1.0 (21 December 2026)

First public version of "A General Theory of Optimal Multi-Item Auctions: Virtual Values, Dominant Strategies, and Revenue Maximization with Arbitrarily Many Bidders and Goods". Not yet peer reviewed.

- **Text.** Sections 1 to 9, Appendices A to D, and Section 10 ("How this work was carried out", with the status of every result, what remains open, the limits, the programs and earlier work). Four theorems, four lemmas and three propositions, each type with its own counter.
- **Programs.** `code/` (thirteen Python programs and `upper.cpp`), `certificates/` (grid certificates, the integer array `stream.z` and the expected outputs), `audit/` (comparison with the earlier text), run by `verify.sh`.
