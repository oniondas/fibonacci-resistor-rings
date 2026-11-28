# Degenerate modes of Fibonacci resistor rings

Code and paper for **"Degenerate Modes of Fibonacci Resistor Rings"** by Shounak Das,
which proves the conjecture in OEIS [A401899](https://oeis.org/A401899).

A ring of *n* nodes is wired with conductances *a* (letter A) and *b* (letter B) following the
Fibonacci word ABAABABAAB… A401899 counts the distinct eigenvalues of its Laplacian
(nodal admittance matrix) for (a, b) = (1, 2).

## Results

- **Theorem 1.2.** For any a ≠ b and k ≥ 4, the ring of length 4F(k) has exactly F(k) double
  eigenvalues and all others simple, so a(4F(k)) = 3F(k). The double eigenvalues are the roots of
  tr Φ(S_k)(λ).
- **Theorem 1.3.** Rings of Fibonacci length F(k) have simple spectrum.
- **Theorem 1.4.** For (1, 2): λ = 1 is a double eigenvalue only for n = 20, 33, 53, 106; λ = 2 only for
  n = 32; no other rational λ is ever a double eigenvalue.
- **Theorem 7.2.** For any a ≠ b, rings of length F(k) + F(j) with 2 ≤ k − j ≤ 6 have simple spectrum.
- **Conjecture 1.5** (verified exactly for n ≤ 6000, and by a rigorous mod-p computation for n ≤ 50000): a(n) = n except a(4F(k)) = 3F(k) and
  a(33) = 32, a(53) = 52, a(106) = 105.

## Contents

| Path | What it does |
|---|---|
| `paper/` | LaTeX source, PDF and figures |
| `scripts/verify_main_theorem.py` | Checks the OEIS data a(3..42), the transfer-matrix criterion for n ≤ 60, Theorem 1.2 for k = 4..12, the trace map, the Fricke invariant and the word identity (sympy, about 1 min) |
| `scripts/escape_check.py` | The finite checks in the proof of Theorem 1.4 (Table 2), plus all n < F_K (exact arithmetic) |
| `scripts/scan_doubles.py N` | Exact scan of all ring lengths n ≤ N (python-flint); `data/scan_n_le_6000.txt` is the output for N = 6000 |
| `scripts/scan_doubles_modp.py N [p]` | Rigorous parallel scan mod a prime (default 2^31 − 1); a trivial mod-p gcd proves simple spectrum. `data/scan_modp_n_le_50000.txt` is the output for N = 50000 (40 min on 16 cores) |
| `scripts/two_term_groebner.py` | Gröbner-basis certificate for Theorem 7.2 (gaps 4–6; gaps 2–3 are proved by hand) |
| `scripts/doubles_other_conductances.py N a b` | The same scan for other conductances (Table 1) |
| `scripts/exceptional_points.py` | Lengths with Φ = ±I at the three exceptional points of Table 1 |
| `scripts/make_figures.py` | Regenerates the figures |

## Running

```
pip install -r requirements.txt
python3 scripts/verify_main_theorem.py
python3 scripts/escape_check.py
python3 scripts/scan_doubles.py 1000
```

## License

Code: MIT. Paper: all rights reserved by the author until publication.
