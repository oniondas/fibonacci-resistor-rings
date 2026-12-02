# Scripts for version 4 of the paper

Version 4 reframes the main theorem in terms of closed spectral gaps of periodic Jacobi operators
and adds two statements to Theorem 1.2:

- **(2)** the F_k double eigenvalues of the ring of length 4F_k are the Bloch eigenvalues at
  quasi-momentum 1/4 of the ring of length F_k (boundary condition p_{j+F_k} = i p_j);
- **(3)** the ring of length 4F_k has no antiperiodic double eigenvalues, so the period-4F_k chain has
  exactly F_k closed gaps, all of periodic type.

Both are proved in the paper. `verify_v4.py` checks them in exact arithmetic (sympy, about one minute)
for (a, b) = (1, 2) and (1, 3) and k = 4..7, and checks that the cyclic word of length 4F_k has
minimal period 4F_k for k ≤ 30.

```
python3 scripts/v4/verify_v4.py
```

## Numbering in version 4

Sections 7 and 8 of version 3 are now Appendices A and B, so the theorem numbers in
`scripts/v3/README.md` map as follows: Proposition 7.3 → A.3, Theorem 7.4 → A.4, Remark 7.5 → A.5,
Theorem 8.2 → B.1, Proposition 8.3 → B.2. Section 6 (Theorem 6.2, Corollaries 6.3 and 6.4) keeps its numbers.
