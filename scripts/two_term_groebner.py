"""Certificate for the two-term theorem (Section 7): Zeckendorf lengths n = F_k + F_j with gap 2 <= k-j <= 6.

Reduction. By Lemma 5.1, Phi(P_n) = M_j M_k. Put X = M_j, Y = M_{j+1}; then M_{j+i} = W_i(X, Y) with
W_0 = X, W_1 = Y, W_{i+1} = W_{i-1} W_i, so Phi(P_n) = I says X W_g(X, Y) = I with g = k - j.
By Lemma 2.3, tr[X, Y] - 2 = I(lambda) != 0 when a != b and lambda != 0 (and lambda = 0 is simple).

Claim. No pair X, Y in SL_2(C) with tr[X, Y] != 2 satisfies X W_g(X, Y) = I, for 2 <= g <= 6.

Normal form. If tr[X, Y] != 2 the pair is irreducible (a common eigenvector would make the commutator
unipotent). Let v be an eigenvector of XY, (XY)v = mu v. Then v is not an eigenvector of X, so
e1 = v, e2 = -X^{-1} v is a basis, and Cayley-Hamilton gives, in this basis,
    X = [[x, -1], [1, 0]],   Y = [[0, t], [-1/t, y]],   t = 1/mu != 0,
with x = tr X, y = tr Y. So it suffices to show that the polynomial system
    numerators of X W_g - I,   u * t * kappa - 1      (kappa = tr[X,Y] - 2, Rabinowitsch variable u)
has reduced Groebner basis {1} over Q, i.e. no complex solution.
"""
import sympy as sp, sys, time
x, y, t, u = sp.symbols('x y t u')
X = sp.Matrix([[x, -1], [1, 0]]); Y = sp.Matrix([[0, t], [-1 / t, y]])
z = t + 1 / t                                                     # tr XY
assert sp.simplify((X * Y).trace() - z) == 0
kappa = sp.numer(sp.together(x**2 + y**2 + z**2 - x * y * z - 4))  # Fricke: tr[X,Y] - 2, times t^2
assert sp.simplify((X * Y * X.inv() * Y.inv()).trace() - 2 - (x**2 + y**2 + z**2 - x*y*z - 4)) == 0
G_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
W = [X, Y]
for i in range(2, G_MAX + 1): W.append(sp.expand(W[i - 2] * W[i - 1]))
for g in range(2, G_MAX + 1):
    eqs = [sp.numer(sp.together(e)) for e in sp.expand(X * W[g] - sp.eye(2))]
    t0 = time.time()
    G = sp.groebner(eqs + [u * t * kappa - 1], u, x, y, t, order='grevlex')
    ok = list(G.exprs) == [1]
    print(f'gap g={g}: Groebner basis = {{1}}: {ok}  ({time.time() - t0:.1f}s)', flush=True)
    assert ok
print('verified: no pair with tr[X,Y] != 2 satisfies X W_g(X,Y) = I for 2 <= g <=', G_MAX)
