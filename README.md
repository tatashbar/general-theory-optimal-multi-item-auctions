# A General Theory of Optimal Multi-Item Auctions: Virtual Values, Dominant Strategies, and Revenue Maximization with Arbitrarily Many Bidders and Goods

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Tohid Atashbar. Version 1.0, 21 December 2026. Not yet peer reviewed.
DOI (all versions): [10.5281/zenodo.25513089](https://doi.org/10.5281/zenodo.25513089). Version 1.0: [10.5281/zenodo.25513090](https://doi.org/10.5281/zenodo.25513090).

## What this is

A paper (`paper/general_theory_of_optimal_multi_item_auctions.pdf`, with its LaTeX source in the same folder, one file with the reference list inside; the paper has no figures), the programs that recompute its numbers (`code/`), the stored certificates and expected outputs (`certificates/`), the logs of the comparison with the earlier text (`audit/`), and the script `verify.sh` that runs all checks.

## The question

With two or more goods, a separate reserve for each good is insufficient: a bidder who changes a bid for one item can change the price of another. We study the sale of any finite number of goods to any finite number of bidders with additive values, each value an independent draw, uniform on $[0,1]$. Truthful reporting must be a dominant strategy, and each bidder's utility must be nonnegative against every report of the others (ex post participation); only the seller's lottery is averaged. We give an implicit allocation rule that is optimal among all dominant-strategy incentive compatible, individually rational auctions. At positive quadratic regularization, a single threshold per item converts corrected virtual values into probabilities. A path and cycle algorithm computes these probabilities with an explicit mean-square error bound. As regularization vanishes the allocations converge strongly to a specified unrestricted optimum. No finite stopping rule is claimed for an arbitrary report in the unregularized auction. We prove an attained continuous dual with participation measures and positive semidefinite matrix measures. We derive a region of exclusion that, for almost every rival report, is common to all optimal menus, an exact reduction in the number of bidders there, and a finite-witness criterion for a strict revenue gain from randomization. Termination of this test in the equality case is unresolved. For two bidders and two goods we certify, by exact computations with the accompanying certificates, that the optimal revenue lies strictly between 0.87697798291547 and 0.87791789145341. For two bidders and three goods we show by an exact computation a strict randomization gap on a three-value grid. The continuous asymmetric determinism question, including for two bidders and two goods, remains unresolved. The paper has not yet been peer reviewed.

## Results and their status

1. **Theorem 1 (construction and global optimality).** An implicit allocation and payment rule for any finite numbers of bidders and goods, optimal among dominant-strategy incentive compatible, individually rational auctions, with a certified revenue interval at each finite stage. *Proved; analytic. `code/scores.py` and `code/lift.py` compute small finite stages exactly and are not premises of the proof.*
2. **Lemmas 1 to 4 and Proposition 1.** Restoring incentive comparisons at every report, truthful repair, finite stopping, the transfer error, and all optimal allocations by changing the center. *Proved; analytic.*
3. **Theorem 2 (attained continuous dual).** Virtual surplus and curvature, with participation measures and positive semidefinite matrix measures. *Proved; analytic.*
4. **Proposition 2 and Theorem 3.** A region of exclusion common to all optimal menus for almost every rival report, and the deletion of inactive bidders there. *Proved; analytic.*
5. **Theorem 4.** A finite-witness criterion for a strict revenue gain from lotteries, and the least lottery frequency. *Proved; analytic. No finite decision algorithm for the equality case is proved.*
6. **The interval 0.87697798291547 < optimal revenue < 0.87791789145341 for two bidders and two goods.** *Computer-assisted: the lower end by an explicit rational rule and exact quadrature (`code/lower.py`), the upper end by an integer computation (`code/upper.cpp`) on the stored array `certificates/stream.z`.*
7. **Proposition 3.** On one three-value grid with two bidders and three goods, every optimum uses lotteries. *Computer-assisted (`code/check_grids.py`, `code/parity.py`).*
8. **Benchmarks.** Lower and upper comparisons for other numbers of bidders and goods. *Computed by `code/benchmarks.py`, rounded outwards.*

The paper's last section, "How this work was carried out", gives the status of every statement, how each was checked, and what was followed in outline only.

## What is known and is used as such

The one-good formula is the result of Myerson (1981). The text builds on the author's earlier text on two bidders and two goods, [A Revenue-Optimal DSIC Auction for Two Bidders and Two Items with Independent Uniform Values](https://github.com/tatashbar/revenue-optimal-dsic-auction-two-bidders-two-items) (version 1.3, [hexagon:2612.04693v4](https://hexagonmath.org/2612.04693v4), DOI [10.5281/zenodo.25440374](https://doi.org/10.5281/zenodo.25440374)): its normalization, smoothing and repair arguments are rederived and extended in dimension, and its integer array is reused for the upper end of the interval. The array argument for lotteries uses the theorem of Aldous and Hoover in the form given by Kallenberg (2005). The Bayesian interval quoted in the benchmark section comes from the author's text on the [gap between Bayesian and dominant-strategy auctions](https://github.com/tatashbar/bic-dsic-gap-two-bidders-two-uniform-items). The paper's appendix on the source comparison says which arguments of the earlier text are used and which are not.

## Limits

The results cover any finite numbers of bidders with additive values and of goods, with all values independent and uniform on [0,1], dominant-strategy incentive compatibility, and participation against every report of the others. Other distributions and other preferences are not covered. The rule is defined by limits: there is a finite stopping rule for revenue and for the regularized allocation in mean square, and none for the allocation at an arbitrary report in the unregularized auction. Whether a deterministic auction attains the optimal revenue in the continuous problem with two bidders and two goods is open. The interval, the benchmark bounds and the finite-grid example rest on exact computations with the stored certificates. The proofs have not been formally verified.

## How to check

From the repository root, with Python 3.11 or later (standard library only), a POSIX shell and `diff`:

    sha256sum -c SHA256SUMS
    sh verify.sh quick

The quick run takes a few minutes and recomputes the exact finite tests, the lower end of the interval, the benchmark bounds and the grid certificates, and compares each output with the expected file in `certificates/`. Keep assertions enabled (never `-O`). The full run

    sh verify.sh

also builds `code/upper.cpp` (GNU C++17 with OpenMP and the zlib development headers) and recomputes the upper end of the interval at two mesh sizes; on eight threads the two runs took 23 and 79 seconds. The last line of a complete run is `All requested checks passed.` The programs `code/build_grids.py`, `code/build_symmetric.py`, `code/search_prices.py` (NumPy and SciPy) and `code/sparse.py` are optional searches and diagnostics; they are not needed for the checks. `audit/replay.sh` replays the checks of the earlier repository against its pinned commit.

To rebuild the PDF: `pdflatex` three times on `paper/general_theory_of_optimal_multi_item_auctions.tex` (standard packages only).

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the programs and the first version of the text were obtained with Astra, building on the author's earlier text (Atashbar, 2026a); separate checks, made with Claude Fable 5.2, went through the proofs in separate readings, one for each part of the text, reran from a copy every check of the script verify.sh (the optional search programs were not run), recomputed the lower end of the certified interval for two bidders and two goods with a separately written program, and compared the cited results with their sources, and led to corrections: the abstract now states the setting and the class of auctions among which the rule is optimal; the claim on separate reserves is restricted to two or more goods, in the abstract and in Section 9; the common exclusion region is stated for almost every rival report; the gap on the three-value grid is described as the result of an exact computation; the hypothesis of the lower comparison of Section 4 (nonnegative utilities and prices) is stated; the limit allocation of Theorem 1 is named as the revenue-maximizing allocation of least $L^2$ norm, its parameters are assigned to the iteration and to the transfer, and its recovery step is said to use the allocation averages as well; the reason why walk utilities vanish at the least grid point is given; the source of the lower bound zero in the proof of Theorem 1 is named; two clashes of notation in Sections 2 and 5 and three in Appendix B are removed; the zero set and the maximality statement after Proposition 1 are made exact; the binomial identity after Theorem 3 now defines $R_n$ and starts its upper bound from an exact optimum; the reserve of a sure bundle is stated as a lower bound; Theorem 3 is stated for every optimal auction; the quantitative bound in the proof of Theorem 4 is derived from the penalized comparison, not from duality; the one-buyer, two-good menu and its calibration are credited to their sources; the sentence on known single-buyer optima is restated; the bidders of the composite lower bound of Section 9 are named; the earlier variations combined in Appendix A are named one by one; one sentence on the pair in Appendix A is restated and one missing step in its revenue computation is added; the comparison with the dual of Atashbar (2026a) and the report of its lottery result for symmetric optimizers are corrected; and in the references one link is pinned to a release, three titles are completed, bibliographic data are added and the sentences on Okada and Mikami (2026) and Thelen (2026) are corrected. The threshold program of Appendix B was rerun from a copy that reads its input array already decompressed; its two outputs agree with the stored ones digit for digit. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments in separate readings and corrected them where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the paper.

The views expressed in this paper are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Text, certificates and saved outputs: CC BY 4.0. Programs: MIT. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *A General Theory of Optimal Multi-Item Auctions. Virtual Values, Dominant Strategies, and Revenue Maximization with Arbitrarily Many Bidders and Goods.* Version 1.0, 21 December 2026. https://doi.org/10.5281/zenodo.25513089 (all versions); https://github.com/tatashbar/general-theory-optimal-multi-item-auctions. See `CITATION.cff`.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
