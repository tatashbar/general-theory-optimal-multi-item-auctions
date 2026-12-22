# Weighted finite stages

These programs use Python 3.11 or later, the standard library and exact fractions. Run the following commands in this directory.

~~~sh
sh verify.sh
python3 -B run_general.py instance.json
python3 -B run_general.py instance.json --detail
~~~

The verification script also needs a POSIX shell, mktemp and diff. The command with --detail returns the final scores S, projected allocation X, truthful repaired allocation Y and least utilities U at every grid profile. The other command omits the arrays. Fractions are printed as strings. A benchmark with two different one-item laws is in instance.json and its exact output is in instance_output.json.

## Input conventions

- lo and hi are bidder-by-item matrices of interval endpoints in physical units. All intervals have positive length. Enter integers, exact decimals or quoted fractions. Use matching=true for unit demand with nonnegative values and at most one item per buyer. The default is additive, allowing signed values with subsidies.
- The normalized coordinates y run from 0 to 1 and physical values are lo+(hi−lo)y component by component. Grid resolution b and histogram resolution J are positive integers with J dividing b. J defaults to b. The weighted grid refines each histogram box uniformly.
- For independent linear densities, slopes gives a matrix with entries |s|<1. The corresponding density on the normalized axis is 1+s(2y−1). Its CDF is y+s(y²−y). On an interval of length 1/J the difference from the average is 2s(y−midpoint), so summing the half integrals of its absolute value over J intervals gives |s|/(4J). Telescoping products gives the total variation bound min(1, sum |s|/(4J)).
- For arbitrary histograms replace slopes with boxes and tv. The boxes array lists strictly positive rational probabilities summing to one in lexicographic order of the J-grid coordinates, bidders first and items within each bidder, last coordinate fastest. The required tv is a supplied upper bound on total variation distance between the target law and this histogram. A value of 0 represents the exact histogram. A bound for a different law needs independent justification from its primitives.
- tau is the penalty in (0,1], delta the positive stopping tolerance, and L the lift width in (0,1). The optional profile gives physical reports with the same shape as lo. The resulting expected rows contain an allocation vector and payment. Lottery rows contain the probability, the list of zero-based bidder-item pairs and the realized charges.

## What the calculations certify

Each call to Grid.step checks capacity, all grid deviation inequalities after repair, the weighted flow identity, the gap bound and the squared-distance inequality. Grid.solve checks descent until the requested tolerance. The score budget uses the smallest physical width. Its conservative round bound uses R=K+Wmax(N+B)/pmin, C=4nm R²/tau and 1+ceil(4(mK+m)C/delta²). Projection for unit demand enumerates independent sets of tight normals, verifies a nonnegative multiplier solution and checks every inequality.

For an uncentered stage, D is the penalized dual value, g the finite gap, rev the repaired grid revenue and value its penalized version. The certificate function uses the manuscript's transfer loss on the histogram. Taking the unpenalized revenue of the resulting continuous mechanism costs at most 2mK tv when changing the law, since the normalized total payment lies in [−mK,mK]. The upper comparison uses the same unpenalized change of law. The raw lower bound applies to the lifted rule itself. The interval for the optimum also uses the empty auction and the maximum feasible total value. On the tiny supplied examples the resulting lower bound is zero. The computations are tests of the construction and can be prohibitively expensive at finer grids.

The test suite compares the walk and cycle calculations with exhaustive enumeration, tests a center causing a positive cycle, checks distribution and support changes, solves both additive and matching instances, and evaluates exact lifted payments and a sample of deviations. The analytic proof in the manuscript establishes truthfulness at every report. For a separate direct comparison with the original uniform engine, substitute the location of the accompanying code/scores.py directory below. The three compared rounds in each grid have zero positive cycle budget used.

~~~sh
PYTHONPATH=../code python3 -B -c 'import scores; from test_general import uniform; uniform(scores)'
~~~

The scripts adapt the v1.2 score and polytope-integration algorithms of Tohid Atashbar. See LICENSE for the original notice. The weighted implementation changes the edge counts, physical widths, reference allocation, cost bounds and lift, and adds a matching projection, realization and tests.

## Unpenalized calculation in Section 10.6

The heterogeneous demonstration uses two bidders, two items, four distinct linear densities, two allocation models and the true continuous law.

- unpenalized.py solves the compact grid LP. It verifies all incentive constraints, capacity, dual inequalities and primal-dual equality with rational arithmetic. The LP equals the score minimax value in Corollary 11. The first column in Section 10.6 comes from this program. The argument tau=1 in the calls to Grid sets up a data container. The LP never uses a penalty.
- integrate_lift.py computes the exact expected revenue of the resulting continuous rules at smoothing width 1/3. It uses barycentric moments of simplex polynomials. It also checks a single-good threshold calculation by direct integration. These are the second column.
- face_bound.py gives outward bounds for the true optimum by comparing implementable posted prices and ordinary score bounds under the continuous prior. These are the third column.

The verification script replays all three programs and checks their outputs. For a new non-polynomial prior, the regularized CLI accepts a histogram and a justified error enclosure. The exact integration example uses linear densities. It does not establish a total variation bound for an arbitrary user-supplied density.
