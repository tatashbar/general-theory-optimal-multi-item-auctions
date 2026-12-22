# Exact benchmark checks

Run `python3 ironingcheck/check.py` from the package root with Python 3.8 or newer and the standard library. The script uses rational arithmetic. Assertions must be enabled.

The first check expands the tail quantile, revenue curve, ironing gap and derivative identities of the example on [3,6]. It compares the original virtual surplus of the efficient and ironed rules with the concave majorant integral. The optimal revenue gain is 1/60.

For the menu on [4,16] × [4,7], the second check integrates the payments on each purchase region, separately integrates the three positive score contributions, and verifies the polynomial defining curvature on the top edge. It tests the balance identity on every monomial of total degree at most ten, including the constant. Edge measures enter with respect to length. The common factor 1/36 cancels in these tests and is restored in the revenue comparison. These finitely many moments are diagnostic checks. The paper proves the identity for all smooth tests by integration by parts.

Expected output

```
One good, two bidders: efficient 52/15, optimal 209/60, gain 1/60
Two goods, one buyer: revenue and score bound 88/9
Balance verified on all 66 monomials of total degree <= 10
```
