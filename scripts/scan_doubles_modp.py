"""Rigorous fast scan for double eigenvalues of the (1,2)-Fibonacci ring, working modulo a prime p.

Why reduction mod p is rigorous. f = 2^{#B(P_n)} (Phi(P_n)_{00} - 1) has integer coefficients and
leading coefficient +-1, since the lambda^n coefficient of Phi(P_n)_{00} is prod_i(-1/w_i). If g in Z[lambda]
is a primitive common factor of the entries of Phi(P_n) - I, Gauss's lemma gives lc(g) | lc(f) = +-1, so g
keeps its degree modulo every prime p and divides every reduced entry. Hence

    #(double eigenvalues of the ring of length n) <= deg gcd_Q(entries) <= deg gcd_{F_p}(Phi_00 - 1, Phi_01, Phi_10),

and a mod-p gcd of degree 0 proves that the ring of length n has simple spectrum (p odd, so 1/2 exists).
Lengths with a nontrivial mod-p gcd are printed; those other than 4F_k must be re-checked exactly
(scan_doubles.py does that over Q; 33, 53, 106 are the known ones).

The matrices are built sequentially; the gcds run in parallel worker processes.
usage: python3 scan_doubles_modp.py N [p] [workers]
"""
import sys, time, multiprocessing as mp
from flint import nmod_poly

def gcd_job(args):
    n, p, c00, c01, c10 = args
    g = nmod_poly(c01, p).gcd(nmod_poly(c10, p))
    if g.degree() > 0:                      # Phi = -I also kills the off-diagonal entries; use Phi_00 - 1 too
        g = g.gcd(nmod_poly(c00, p) - 1)    # (Phi_11 - 1 is then implied: det Phi = 1 and Phi_01 = Phi_10 = 0)
    return n, g.degree()

def fw(n):
    a, b = 'A', 'AB'
    while len(b) < n: a, b = b, b + a
    return b[:n]

def main():
    N = int(sys.argv[1])
    p = int(sys.argv[2]) if len(sys.argv) > 2 else 2147483647          # 2^31 - 1, prime
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else max(1, mp.cpu_count() - 1)
    assert p % 2 == 1 and pow(3, p - 1, p) == 1
    inv2 = pow(2, -1, p)
    W = fw(N)
    one, zero, x = nmod_poly([1], p), nmod_poly([0], p), nmod_poly([0, 1], p)
    coef = {1: (nmod_poly([1, p - 1], p), nmod_poly([p - 1], p)),          # T_w = [[1 - x/w, -1/w], [x, 1]]
            2: (nmod_poly([1, p - inv2], p), nmod_poly([p - inv2], p))}
    F = [1, 2]
    while F[-1] < N: F.append(F[-1] + F[-2])
    fourF = {4 * f: f for f in F if f >= 3}
    M00, M01, M10, M11 = one, zero, zero, one
    t0 = time.time(); results = {}; pending = []
    with mp.Pool(workers) as pool:
        for n in range(1, N + 1):
            a, b = coef[1 if W[n - 1] == 'A' else 2]
            M00, M01, M10, M11 = a * M00 + b * M10, a * M01 + b * M11, x * M00 + M10, x * M01 + M11
            if n < 3: continue
            pending.append(pool.apply_async(gcd_job, ((n, p, [int(c) for c in M00.coeffs()], [int(c) for c in M01.coeffs()], [int(c) for c in M10.coeffs()]),)))
            if len(pending) >= 4 * workers:                                  # bound memory
                for r in pending[:2 * workers]:
                    m, d = r.get(); results[m] = d
                pending = pending[2 * workers:]
            if n % 5000 == 0: print(f'# built n={n}, {time.time()-t0:.0f}s', flush=True)
        for r in pending:
            m, d = r.get(); results[m] = d
    other = sorted((n, d) for n, d in results.items() if d > 0 and n not in fourF)
    wrong4F = sorted((n, results[n]) for n in fourF if n <= N and results[n] < fourF[n])
    for n in sorted(fourF):
        if n <= N: print(n, results[n], 'at 4F_k, F_k =', fourF[n])
    print(f'# N={N}, p={p}: lengths 3..N with nontrivial mod-p gcd other than 4F_k: {other}')
    print(f'# 4F_k lengths with fewer than F_k doubles mod p (should be none): {wrong4F}')
    print(f'# total {time.time()-t0:.0f}s with {workers} workers')

if __name__ == '__main__':
    main()
