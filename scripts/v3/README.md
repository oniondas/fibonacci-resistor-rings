# Scripts for the new results in version 3 of the paper (Sections 6-8)

Python 3 with `sympy`, `mpmath`, `numpy`, `scipy` and `python-flint`; `gap.sing` needs
[Singular](https://www.singular.uni-kl.de). Run each from this folder.

| Claim in the paper | Script | How to run |
|---|---|---|
| Theorem 6.2 / Corollary 6.3 (identities on x_k = 0), 60-digit check for k = 5..11 | `thmS.py` | `python3 thmS.py` |
| Proposition 7.3 (ratios 2, 6/7, 7/8) and the Zeckendorf offsets of Table 4 | `ratios_offsets.py` | `python3 ratios_offsets.py` |
| Table 3 (points with x_k = 0, x_{k-3} = ±1, k = 7..10) | `fam.py` | `python3 fam.py k k-3 1 N` and `python3 fam.py k k-3 -1 N` (lists the degenerate lengths n ≤ N) |
| Minimal polynomials of b/a, lengths at the k = 7 points and at the SL2(Z) point b/a ≈ 1.0570824 | `pts.py` | `python3 pts.py` |
| Theorem 7.4 (SL2(Z) identities) and the n ≤ 100000 claim | `sl2z.py` | `python3 sl2z.py 6 1 100000`, `python3 sl2z.py 6 -1 100000` |
| Remark 7.5 (second family, n = 3L_k) | `second_family.py` | `python3 second_family.py` |
| Proposition 8.3(2): Φ(P_146) = I exactly over Q(√2) | `exact146.py` | `python3 exact146.py` |
| Gap 9 at n = 90 (b/a ≈ 0.7091945, 1.2918677) | `g9.py` | `python3 g9.py` |
| Gap-7 solution set (Gröbner basis, saturated by the Fricke invariant) | `gap.sing` | `Singular gap.sing` |
| Ratio 2, gaps 7 and 9, j ≤ 26 (gcd mod a prime) | `scan.py` | `python3 scan.py 2147483647 26` and `python3 scan.py 2305843009213693951 26` |
| Ratio 2: x_k = c, x_j = d with c, d ∈ {0, ±1}, j < k ≤ 24 | `tors2.py` | `python3 tors2.py 24` |
| Ratio 2: x_k ∈ {0, ±1} with x_j² ∈ {2, 3} or golden, j, k ≤ 20 | `tors3.py` | `python3 tors3.py 20` |
| Ratio 2: second family, 3 ≤ k ≤ 23 | `rev2.py` | `python3 rev2.py` |
| Table 5 (all degenerate rings n ≤ 54, both conductances free) | `e3b.py` | `python3 e3b.py 54 4 1 0` (arguments: N, first n, then only n ≡ RES mod NP, to split runs) |
| No whole curve of double eigenvalues for n ≤ 920, n ≠ 4F_k | `gcurve.py` | `python3 gcurve.py 920` (slow) |

The certificate for gaps 8 and 10 in Theorem 8.2 is `../twoterm_certificate.py`.
