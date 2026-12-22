# Additional candidate generation

These optional scripts require NumPy and SciPy with `scipy.optimize.milp`.
Run from the replication root. Each writes a `candidate_*.json.gz` file
in the current directory and checks it with exact arithmetic. The supplied
certificates are retained unchanged.

```sh
python3 search/unequal.py
for b in 4 5 6 7; do python3 search/integral.py 2 2 "$b"; done
python3 search/integral.py 3 2 4
```

The unequal script solves both the full primal and a mixed-integer version.
The integral script loads capacity prices from the corresponding stored
grid certificate, computes maximum-net menu choices, then searches for
one compatible option per slice. It replaces only the primal in the
candidate file. The underlying dual can be generated with
`code/build_symmetric.py n 2 b` in a separate working copy. Changing
an optimal dual may change how much menu elimination is required.
Solver-generated candidates need not be byte identical.

The eight-point deterministic solution is reconstructed by
`code/eight.py` using exact arithmetic. The explicit menu in
`certificates/menu8.txt` is checked separately by `code/menu8.py`.

Run `python3 search/frontier.py` to generate and verify a one-lottery
candidate on the unequal three-value grid and the two added dual bounds.
