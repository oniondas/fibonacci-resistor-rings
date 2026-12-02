"""Checks for the new statements of version 4 (Theorem 1.2, parts 2 and 3).

Exact arithmetic over Q[lambda] (sympy), for (a, b) = (1, 2) and (1, 3) and k = 4..7:

(a) The double eigenvalues of the ring of length 4F_k are exactly the roots of tr Phi(S_k):
    gcd of the entries of Phi(W) - I equals tr Phi(S_k) up to a constant, and it is squarefree of
    degree F_k. These roots are the Bloch eigenvalues at quasi-momentum 1/4 of the ring of length F_k:
    the characteristic polynomial of the twisted Laplacian (boundary condition p_{j+F_k} = i p_j)
    is a constant multiple of tr Phi(S_k).
(b) No antiperiodic double eigenvalues: the entries of Phi(W) + I have trivial gcd, so the
    period-4F_k chain has exactly F_k closed gaps, all of periodic type.

Also checks that the prefix of length 4F_k of the Fibonacci word has minimal cyclic period 4F_k for k <= 30.

Run: python3 scripts/v4/verify_v4.py   (about a minute)
"""
from sympy import symbols, Matrix, Rational, gcd, Poly, I, eye, sqf_part, expand

lam = symbols("lam")


def fibword(n):
    w = "A"
    while len(w) < n:
        w = "".join("AB" if c == "A" else "A" for c in w)
    return w[:n]


F = [0, 1, 1]
while len(F) < 32:
    F.append(F[-1] + F[-2])


def minper(w):
    n = len(w)
    return min(d for d in range(1, n + 1) if n % d == 0 and w == w[:d] * (n // d))


def T(w):
    return Matrix([[1 - lam / w, -Rational(1) / w], [lam, 1]])


def monodromy(word, a, b):
    M = eye(2)
    for c in word:
        M = (T(a if c == "A" else b) * M).applyfunc(expand)
    return M


def entries_gcd(M):
    g = 0
    for e in M:
        g = gcd(g, e)
    return Poly(g, lam)


def twisted_charpoly(word, a, b, phase):
    n = len(word)
    L = Matrix.zeros(n, n)
    for i, c in enumerate(word):
        w = a if c == "A" else b
        j = (i + 1) % n
        ph = phase if j == 0 else 1
        L[i, i] += w
        L[j, j] += w
        L[i, j] -= w * ph
        L[j, i] -= w * ph.conjugate() if ph != 1 else w
    return Poly(expand((lam * eye(n) - L).det(method="berkowitz")), lam)


assert all(minper(fibword(4 * F[k])) == 4 * F[k] for k in range(4, 31))
print("minimal period 4F_k: ok for k <= 30")

for a, b in [(1, 2), (1, 3)]:
    for k in range(4, 8):
        n = 4 * F[k]
        W = fibword(n)
        Sk = fibword(F[k])
        PhiW = monodromy(W, a, b)
        trk = Poly(monodromy(Sk, a, b).trace(), lam)

        # (a) periodic doubles
        gp = entries_gcd(PhiW - eye(2))
        assert gp.degree() == F[k], (a, b, k, gp.degree())
        assert sqf_part(gp.as_expr()).as_poly(lam).degree() == F[k]
        assert (gp.monic() - trk.monic()).is_zero
        cp = twisted_charpoly(Sk, a, b, I)
        assert cp.degree() == F[k] and (cp.monic() - trk.monic()).is_zero

        # (b) no antiperiodic doubles
        gm = entries_gcd(PhiW + eye(2))
        assert gm.degree() == 0, (a, b, k, gm)
        print(f"(a,b)=({a},{b}) k={k} n={n}: {F[k]} doubles = roots of tr Phi(S_k) "
              f"= quarter-twist Bloch eigenvalues; no antiperiodic doubles")

print("all checks passed")
