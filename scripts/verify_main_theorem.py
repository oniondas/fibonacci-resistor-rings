# Verification for A401899: a(4F(k)) = 3F(k), k>=4.
import sympy as sp
from functools import reduce
lam = sp.symbols('lambda')

def fib_word(n):
    s, t = "A", "AB"
    while len(t) < n: s, t = t, t + s
    return t[:n]

def a_direct(n):            # definition: # distinct eigenvalues of weighted cycle Laplacian
    w = fib_word(n); M = sp.zeros(n)
    for i, c in enumerate(w):
        wt = 1 if c == "A" else 2; j = (i + 1) % n
        M[i, i] += wt; M[j, j] += wt; M[i, j] -= wt; M[j, i] -= wt
    p = sp.Poly(M.charpoly(lam).as_expr(), lam)
    return p.degree() - sp.gcd(p, p.diff(lam)).degree()

P = lambda e: sp.Poly(e, lam, domain='QQ')
def mul(X, Y):
    return [[X[i][0] * Y[0][j] + X[i][1] * Y[1][j] for j in range(2)] for i in range(2)]

def T(w):                    # transfer matrix (voltage, current) across one edge of weight w
    return [[P(1 - lam / w), P(-sp.Rational(1, w))], [P(lam), P(1)]]

def Phi(word):               # Phi(c1...cn) = T(cn)...T(c1)
    R = [[P(1), P(0)], [P(0), P(1)]]
    for c in word: R = mul(T(1 if c == "A" else 2), R)
    return R

def a_transfer(n):           # n - #{lambda : Phi(W)(lambda) = I}
    G = Phi(fib_word(n))
    g = reduce(sp.gcd, [G[0][0] - 1, G[0][1], G[1][0], G[1][1] - 1])
    sqf = sp.quo(g, sp.gcd(g, g.diff(lam)))
    return n - sqf.degree(), g

F = [0, 1]
while len(F) < 20: F.append(F[-1] + F[-2])

# 0. definition agrees with OEIS DATA (offset 3)
DATA = [3,4,5,6,7,8,9,10,11,9,13,14,15,16,17,18,19,15,21,22,23,24,25,26,27,28,29,30,31,24,32,34,35,36,37,38,39,40,41,42]
for i, v in enumerate(DATA): assert a_direct(i + 3) == v, i + 3
print("definition reproduces DATA a(3..42)")

# 1. transfer-matrix count agrees with the definition for all n <= 60
for n in range(3, 61):
    assert a_transfer(n)[0] == a_direct(n), n
print("transfer-matrix count == charpoly count for n = 3..60")

# 2. the conjecture, and g = const * x_k with x_k = tr Phi(S_k) squarefree, k = 4..12
for k in range(4, 13):
    n = 4 * F[k]
    an, g = a_transfer(n)
    Xk = Phi(fib_word(F[k])); xk = Xk[0][0] + Xk[1][1]
    assert an == 3 * F[k]
    assert sp.gcd(xk, xk.diff(lam)).degree() == 0 and xk.degree() == F[k]
    assert sp.quo(g, xk).degree() == 0 and sp.rem(g, xk).is_zero
    print(f"k={k}: n={n}, a(n)={an}=3*F(k); gcd(Phi(W)-I) = const * tr Phi(S_k), squarefree of degree F(k)")

# 3. identities used in the proof (symbolic): trace map and Fricke invariant = lambda^2/4
Ph = {1: sp.Matrix([[1 - lam/2, -sp.Rational(1, 2)], [lam, 1]]), 2: sp.Matrix([[1 - lam, -1], [lam, 1]])}
for j in range(3, 12): Ph[j] = sp.expand(Ph[j-2] * Ph[j-1])
x = {j: sp.expand(Ph[j].trace()) for j in Ph}
for j in range(4, 12): assert sp.expand(x[j] - (x[j-1]*x[j-2] - x[j-3])) == 0
for j in range(3, 12):
    a, b, c = x[j-1], x[j-2], x[j]
    assert sp.expand(a**2 + b**2 + c**2 - a*b*c - 4 - lam**2/4) == 0
# 4. word identity S_{k+3}[:4F(k)] = S_k S_{k-1} S_k S_k S_{k-2}
S = {1: "B", 2: "A"}
for j in range(3, 22): S[j] = S[j-1] + S[j-2]
for k in range(4, 19): assert S[k+3][:4*len(S[k])] == S[k] + S[k-1] + S[k] + S[k] + S[k-2]
print("trace map, Fricke invariant and word identity verified")
