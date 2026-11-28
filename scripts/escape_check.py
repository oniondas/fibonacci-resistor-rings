"""Rigorous finite check for Theorem 1.4 (rational double eigenvalues of the (1,2) Fibonacci ring).
For each lambda in 1..6: find a place (archimedean or 2-adic) where Lemma 5.3's hypotheses hold,
verify them with exact rationals (archimedean logs with 60-digit mpmath and a safety margin),
then check every n < F_K directly with exact matrix products."""
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 60
MARGIN = mp.mpf('1e-30')

def mul(X, Y): return [[X[i][0]*Y[0][j] + X[i][1]*Y[1][j] for j in range(2)] for i in range(2)]
I2 = [[Fr(1), Fr(0)], [Fr(0), Fr(1)]]
def T(w, lam): return [[1 - Fr(lam, w), Fr(-1, w)], [Fr(lam), Fr(1)]]

def v2(q):
    if q == 0: return None
    n, d, v = q.numerator, q.denominator, 0
    while n % 2 == 0: n //= 2; v += 1
    while d % 2 == 0: d //= 2; v -= 1
    return v

def blocks(lam, top):
    M = {1: T(2, lam), 2: T(1, lam)}
    for j in range(3, top + 1): M[j] = mul(M[j-2], M[j-1])  # M_{j} = M_{j-2} M_{j-1}
    return M

def place_data(M, top, place):
    """returns dicts ell[j] = log|x_j|, Lam[j] = log N(M_j); None for log 0"""
    ell, Lam = {}, {}
    for j in range(1, top + 1):
        x = M[j][0][0] + M[j][1][1]
        ents = [M[j][a][b] for a in range(2) for b in range(2)]
        if place == 'arch':
            ell[j] = None if x == 0 else mp.log(abs(mp.mpf(x.numerator) / x.denominator))
            s = sum(e*e for e in ents)
            Lam[j] = mp.log(s) / 2
        else:  # 2-adic: |q| = 2^{-v2(q)}
            ell[j] = None if x == 0 else mp.mpf(-v2(x)) * mp.log(2)
            Lam[j] = max(mp.mpf(-v2(e)) * mp.log(2) for e in ents if e != 0)
    return ell, Lam

def try_place(lam, place, top=26):
    M = blocks(lam, top)
    ell, Lam = place_data(M, top, place)
    eta = mp.log(mp.mpf(4) / 3) if place == 'arch' else mp.mpf(0)
    logk = mp.log(2) / 2 if place == 'arch' else mp.mpf(0)
    thr = mp.log(4) if place == 'arch' else mp.mpf(0)
    xs = {j: M[j][0][0] + M[j][1][1] for j in range(1, top + 1)}
    def size(q):  # exact absolute value at this place, as a Fraction
        if q == 0: return Fr(0)
        return abs(q) if place == 'arch' else (Fr(2) ** (-v2(q)))
    for J in range(4, top - 6):
        a, b, c3 = size(xs[J-2]), size(xs[J-1]), size(xs[J])
        # hypotheses of Lemma 5.2, checked exactly
        if not (0 < a <= b <= c3): continue
        if place == 'arch' and not (b >= 4): continue
        if place == '2adic' and not (b > 1): continue
        # hypotheses of Lemma 5.3(b) hold at J; constant c
        rho = [Lam[j] - ell[j] for j in (J-2, J-1, J)]
        c = max(rho) + (mp.mpf(5) / 3 if place == 'arch' else 0)
        J0 = J - 2
        G0 = sum(max(Lam[i], 0) for i in range(2, J0))
        bound = G0 + logk
        for K in range(max(J, J0 + 3), top - 2):
            if ell[K-3] is None or ell[K-3] - 2*eta - c < MARGIN: continue
            ok = True; slack = mp.inf
            if place == 'arch': slack = ell[K-3] - 2*eta - c
            for k in (K, K + 1):
                tmax = (k - J0) // 2
                for t in range(0, tmax + 1):
                    D = ell[k] - sum(ell[k - 2*i] for i in range(1, t + 1)) - t*c
                    if not (D > bound + MARGIN): ok = False
                    slack = min(slack, D - bound)
            if ok: return dict(place=place, J=J, K=K, c=float(c), G0=float(G0), slack=float(slack))
    return None

def fib(k):
    a, b = 0, 1
    for _ in range(k): a, b = b, a + b
    return a

def direct(lam, N):
    s, t = 'A', 'AB'
    while len(t) < N: s, t = t, t + s
    P, hits = I2, []
    for n in range(1, N):
        P = mul(T(1 if t[n-1] == 'A' else 2, lam), P)
        if n >= 3 and P == I2: hits.append(n)
    return hits

# By Gershgorin the eigenvalues lie in [0,6] (no factor BB), so lambda in 1..6 suffices.
for lam in range(1, 7):
    res = try_place(lam, 'arch') or try_place(lam, '2adic')
    assert res, lam
    hits = direct(lam, fib(res['K']))
    print(f"lambda={lam}: place={res['place']} J={res['J']} K={res['K']} c={res['c']:.3f} G0={res['G0']:.3f} min slack={res['slack']:.3f}; "
          f"n < F_K={fib(res['K'])} with Phi(P_n)=I: {hits}")
