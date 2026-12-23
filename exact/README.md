# Programs for Appendix G

These programs belong to Appendix G ("Can an optimal auction be computed at every report?") of the text in `paper/`. They use exact arithmetic with SymPy. No floating-point number enters a check.

- `uniform_region.py` evaluates the auction and the scores of Theorem G.11 for two bidders, two goods and independent values uniform on [0,1]. At least one bidder must report both values at or below 1/3. For every other profile it stops with a message, because no closed formula is given there. The output lists the scores, the probabilities, the expected payment and the whole lottery. This program evaluates a rule; it is not a check.
- `separated.py` evaluates the auction of Corollary G.19 (first values uniform on [0,1], the second bidder's value for the second good uniform on [4,5]) at every profile, in the additive and in the unit-demand model. Ties go to the lower bidder index, as in Theorem G.16. It is an evaluator as well.
- `verify.py` checks the two polynomial laws of Proposition G.18 by counting roots of polynomials with rational coefficients; the score formula (G.10), its balance identity, the revenue of Lemma G.13 and the probability in Theorem G.11; the lotteries and payments at six reports; the divergence and boundary identities for the designated additive bidder in the proof of Theorem G.16; and, for the example of Corollary G.19, 150 grid profiles in each of the two models (300 in all) against all other assignments and against misreports of the first value only.
- `checks.txt` is the stored output of `verify.py`.

The programs check algebra and special cases. The results on what no algorithm can compute, the conditional rule of Theorem G.10 and the general proofs of optimality are analytic, and no program checks them. Theorem G.10 uses exact zero tests, which are not algorithms in general, so there is no program for it. For two uniform goods nothing is computed for the profiles, of total probability 64/81, at which both bidders report outside [0,1/3]^2.

For version 1.5 `verify.py` was run with Python 3.11.0 and SymPy 1.14.0 and reproduced `checks.txt`.

## How to run

With Python 3 and SymPy (`requirements.txt` names the version used for the stored output), from this folder:

    python3 verify.py > replay.txt
    diff checks.txt replay.txt
    python3 uniform_region.py 9/10 c 1/5 1/4
    python3 separated.py additive 7/10 3/5 4/5 9/2
    python3 separated.py unit 7/10 3/5 4/5 9/2

The order of the reports is: bidder 1 good 1, bidder 1 good 2, bidder 2 good 1, bidder 2 good 2. Enter integers or fractions. The first program also accepts `a`, `b` and `c` for the cutoffs 2/3, (4 - sqrt 2)/3 and (2 - sqrt 2)/3, so that ties can be entered exactly.

Licence: MIT, as for the other programs (see `LICENSE` in the main folder).
